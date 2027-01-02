"""计量经济学子包：公式化 OLS、HC0-HC3 稳健标准误、工具变量 2SLS 与面板固定效应。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import math  # 导入数学模块用于对数与常数
import re  # 导入正则用于公式解析
import warnings  # 导入警告控制用于公式求值期间静默运行期警告

import numpy as np  # 导入 NumPy 数值内核
from scipy import stats as _sps  # 导入 SciPy 统计用于 t/F 分布

from ..core.exceptions import ValidationError  # 导入输入校验异常
from ..core.validate import as_array  # 导入输入校验函数

__all__ = ["OLSResult", "ols", "iv_2sls", "panel_fe"]  # 公开导出列表

_HC_TYPES = ("HC0", "HC1", "HC2", "HC3")  # 支持的异方差稳健协方差类型

_SAFE_BUILTINS = {  # 公式求值的受限内建白名单（不含 __import__/eval/exec）
    "__builtins__": {  # globals 字典的 builtins 键
        "abs": abs, "min": min, "max": max, "round": round,  # 数值工具
        "float": float, "int": int, "bool": bool, "len": len,  # 类型与长度
    },  # 白名单结束
}  # 受限内建结束


class OLSResult:  # 回归结果类（不可变）
    """OLS / 2SLS / 面板固定效应回归结果：系数、标准误、检验统计量与摘要。"""  # 类文档字符串

    __slots__ = (  # 限定字段集合
        "names", "params", "bse", "tvalues", "pvalues", "conf_int",  # 系数与推断
        "cov", "cov_type", "resid", "fittedvalues", "ess", "ssr",  # 协方差与残差分解
        "r2", "adj_r2", "r2_within", "aic", "bic", "fvalue", "fpvalue",  # 拟合优度与检验
        "n", "k", "df_model", "df_resid",  # 样本量与自由度
    )  # 字段集合结束

    def __init__(self, names, params, cov, resid, cov_type, *, r2_within=None):  # 构造结果
        beta = as_array(params, "params", ndim=1)  # 系数向量
        covm = np.asarray(cov, dtype=np.float64)  # 协方差矩阵
        e = as_array(resid, "resid", ndim=1)  # 残差向量
        if covm.ndim != 2 or covm.shape != (beta.size, beta.size):  # 协方差必须为方阵
            raise ValidationError(f"cov 必须为 {beta.size}×{beta.size} 方阵，实际形状 {covm.shape}")  # 抛出形状异常
        if beta.size != covm.shape[0] or e.size < beta.size:  # 维度一致性
            raise ValidationError("params/cov/resid 维度不一致")  # 抛出一致性异常
        names = tuple(str(n) for n in names)  # 系数名元组
        if len(names) != beta.size:  # 名字数量必须一致
            raise ValidationError(f"系数名数量 ({len(names)}) 与参数个数 ({beta.size}) 不一致")  # 抛出一致性异常
        se = np.sqrt(np.diag(covm))  # 标准误
        tval = np.divide(beta, se, out=np.full(beta.shape, np.nan), where=se > 0)  # t 值（防零除）
        df_resid = e.size - beta.size  # 残差自由度
        if df_resid <= 0:  # 自由度必须为正才能推断
            raise ValidationError(f"残差自由度 {df_resid} ≤ 0，样本量不足或参数过多")  # 抛出自由度异常
        pval = 2.0 * _sps.t.sf(np.abs(tval), df_resid)  # 双侧 t 检验 p 值
        crit = _sps.t.ppf(0.975, df_resid)  # 95% 置信临界值
        ci = np.column_stack([beta - crit * se, beta + crit * se])  # 置信区间
        n, k = e.size, beta.size  # 样本量与参数个数
        ssr = float(np.sum(e * e))  # 残差平方和
        object.__setattr__(self, "names", names)  # 系数名
        object.__setattr__(self, "params", beta)  # 系数
        object.__setattr__(self, "bse", se)  # 标准误
        object.__setattr__(self, "tvalues", tval)  # t 统计量
        object.__setattr__(self, "pvalues", pval)  # p 值
        object.__setattr__(self, "conf_int", ci)  # 95% 置信区间
        object.__setattr__(self, "cov", covm)  # 协方差矩阵
        object.__setattr__(self, "cov_type", str(cov_type))  # 协方差类型标签
        object.__setattr__(self, "resid", e)  # 残差
        object.__setattr__(self, "fittedvalues", None)  # 拟合值（由 finalize 注入）
        object.__setattr__(self, "ess", float("nan"))  # 解释平方和（由构造方注入）
        object.__setattr__(self, "ssr", ssr)  # 残差平方和
        object.__setattr__(self, "r2", float("nan"))  # R²（由构造方注入）
        object.__setattr__(self, "adj_r2", float("nan"))  # 调整 R²（由构造方注入）
        object.__setattr__(self, "r2_within", r2_within)  # 组内 R²（仅面板，其他为 None）
        object.__setattr__(self, "aic", n * math.log(ssr / n) + 2 * k)  # AIC（高斯似然，省常数项）
        object.__setattr__(self, "bic", n * math.log(ssr / n) + k * math.log(n))  # BIC
        object.__setattr__(self, "fvalue", float("nan"))  # F 统计量（由构造方注入）
        object.__setattr__(self, "fpvalue", float("nan"))  # F p 值（由构造方注入）
        object.__setattr__(self, "n", n)  # 样本量
        object.__setattr__(self, "k", k)  # 参数个数
        object.__setattr__(self, "df_model", k - 1)  # 模型自由度（不含截距）
        object.__setattr__(self, "df_resid", df_resid)  # 残差自由度

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("OLSResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return (f"OLSResult(n={self.n}, k={self.k}, cov_type='{self.cov_type}', "  # 摘要样本与协方差
                f"r2={self.r2:.4f})" if math.isfinite(self.r2) else f"OLSResult(n={self.n}, k={self.k})")  # 摘要 R²

    def finalize(self, y, fitted, has_intercept, df_model, denom_df):  # 注入派生统计量
        """由构造流程注入拟合优度与 F 统计量并返回自身。"""  # 方法文档字符串
        y = as_array(y, "y", ndim=1)  # 因变量
        ybar = float(np.mean(y))  # 因变量均值
        tss = float(np.sum((y - ybar) ** 2))  # 总平方和
        ess = tss - self.ssr  # 解释平方和
        r2 = ess / tss if tss > 0 else float("nan")  # R²
        adj = 1.0 - (1.0 - r2) * (self.n - 1) / denom_df if tss > 0 else float("nan")  # 调整 R²
        num_df = df_model  # F 的分子自由度
        if num_df > 0 and self.df_resid > 0 and math.isfinite(ess):  # 能计算 F
            fval = (ess / num_df) / (self.ssr / self.df_resid)  # F 统计量
            fp = float(_sps.f.sf(fval, num_df, self.df_resid))  # F p 值
        else:  # 无法计算
            fval, fp = float("nan"), float("nan")  # 填 NaN
        object.__setattr__(self, "fittedvalues", fitted)  # 拟合值
        object.__setattr__(self, "ess", ess)  # 解释平方和
        object.__setattr__(self, "r2", r2)  # R²
        object.__setattr__(self, "adj_r2", adj)  # 调整 R²
        object.__setattr__(self, "fvalue", fval)  # F 统计量
        object.__setattr__(self, "fpvalue", fp)  # F p 值
        object.__setattr__(self, "df_model", num_df)  # 模型自由度
        return self  # 链式返回

    def summary(self) -> str:  # 文本摘要
        """返回 R/statsmodels 风格的文本回归表。"""  # 方法文档字符串
        lines = [  # 摘要头部
            f"ols:  n = {self.n},  k = {self.k},  cov_type = {self.cov_type}",  # 样本与协方差
            f"R² = {_fmt(self.r2)}    调整R² = {_fmt(self.adj_r2)}    AIC = {_fmt(self.aic)}    BIC = {_fmt(self.bic)}",  # 拟合优度
            f"F = {_fmt(self.fvalue)} (p = {_fmt(self.fpvalue)})    df_resid = {self.df_resid}",  # F 检验
            "",  # 空行
            f"{'变量':<14}{'系数':>12}{'标准误':>12}{'t值':>10}{'p值':>10}  {'95%置信区间':<20}",  # 表头
            "-" * 80,  # 分隔线
        ]  # 头部结束
        for name, b, se, t, p, (lo, hi) in zip(  # 逐系数行
            self.names, self.params, self.bse, self.tvalues, self.pvalues, self.conf_int  # 解包统计量
        ):  # 遍历
            lines.append(f"{name:<14}{b:>12.4f}{se:>12.4f}{t:>10.3f}{p:>10.4f}  [{lo:.4f}, {hi:.4f}]")  # 格式化行
        if self.r2_within is not None:  # 面板结果附加组内 R²
            lines.append(f"R² within = {_fmt(self.r2_within)}")  # 附加行
        return "\n".join(lines)  # 拼接文本


def _fmt(x) -> str:  # 数值格式化
    """把统计量格式化为四位小数，非有限值显示为 nan。"""  # 函数文档字符串
    return f"{x:.4f}" if isinstance(x, (int, float)) and math.isfinite(x) else str(x)  # 条件格式化


def _norm_data(data) -> dict:  # 归一化数据容器
    """把 dict / pandas DataFrame 归一化为 列名→一维 float 数组 的字典。"""  # 函数文档字符串
    cols = {}  # 输出字典
    if hasattr(data, "columns"):  # pandas DataFrame 分支
        for c in data.columns:  # 遍历列
            cols[str(c)] = np.asarray(data[c], dtype=np.float64).reshape(-1)  # 转数组
        return cols  # 返回
    if isinstance(data, dict):  # 字典分支
        for key, val in data.items():  # 遍历键值
            cols[str(key)] = np.asarray(val, dtype=np.float64).reshape(-1)  # 转数组
        return cols  # 返回
    raise ValidationError(f"data 必须为字典或 pandas DataFrame，实际为 {type(data).__name__}")  # 抛出类型异常


def _split_terms(rhs: str):  # 公式右侧分词
    """按顶层 + / - 拆分公式右侧项，返回 (项列表, 是否含截距)。"""  # 函数文档字符串
    terms, sign_terms = [], []  # 项与符号
    depth = 0  # 括号深度
    buf, sign = "", 1  # 缓冲与当前符号
    for ch in rhs:  # 逐字符扫描
        if ch == "(":  # 开括号
            depth += 1  # 深度加一
            buf += ch  # 累积
        elif ch == ")":  # 闭括号
            depth -= 1  # 深度减一
            buf += ch  # 累积
        elif ch in "+-" and depth == 0:  # 顶层加减号
            if buf.strip():  # 缓冲非空收项
                sign_terms.append((sign, buf.strip()))  # 带符号收项
            buf = ""  # 清缓冲
            sign = 1 if ch == "+" else -1  # 更新符号
        else:  # 普通字符
            buf += ch  # 累积
    if buf.strip():  # 收尾项
        sign_terms.append((sign, buf.strip()))  # 收项
    intercept = True  # 默认含截距
    for sgn, term in sign_terms:  # 遍历符号项
        if term in ("1", "0"):  # 截距控制项
            if sgn < 0 or term == "0":  # "-1" 或 "0" 表示去掉截距
                intercept = False  # 关闭截距
            continue  # 不作为协变量
        if sgn > 0:  # 正号项
            terms.append(term)  # 收协变量
        else:  # 负号项
            raise ValidationError(f"公式不支持负号协变量项 '-{term}'，仅支持 '- 1' 去截距")  # 抛出语法异常
    return terms, intercept  # 返回项与截距标志


_EVAL_NAMES = {  # 公式表达式求值的受限命名空间
    "np": np, "numpy": np,  # NumPy 命名
    "log": np.log, "exp": np.exp, "sqrt": np.sqrt, "abs": np.abs,  # 常用函数
}  # 命名空间结束


def _eval_terms(terms, data: dict):  # 项求值为设计矩阵列
    """把公式右侧项逐个求值为一维数组并拼接为设计矩阵（不含截距列）。"""  # 函数文档字符串
    cols, labels = [], []  # 数据列与标签
    nref = None  # 参考长度
    for term in terms:  # 遍历项
        expr = term  # 待求值表达式
        if term.startswith("I(") and term.endswith(")"):  # I(...) 原样数学表达式
            expr = term[2:-1]  # 剥掉 I() 外壳
        elif term.startswith("np."):  # np.log(x) 形式
            expr = term  # 保留原样供 eval
        elif term in data:  # 纯变量名
            col = data[term]  # 取列
            if nref is None:  # 记录首个长度
                nref = col.size  # 长度
            if col.size != nref:  # 长度必须一致
                raise ValidationError(f"列 {term!r} 长度 {col.size} 与因变量长度 {nref} 不一致")  # 抛出一致性异常
            cols.append(col.astype(np.float64))  # 收列
            labels.append(term)  # 收标签
            continue  # 下一项
        else:  # 其他情况尝试作为表达式求值
            if not any(tok in term for tok in ("(", "[")):  # 无函数调用的未知名字直接报错
                raise ValidationError(f"公式引用了数据中不存在的列: {term!r}")  # 抛出引用异常
        names = dict(_EVAL_NAMES)  # 复制受限命名空间
        names.update(data)  # 注入所有数据列
        try:  # 受限求值
            with np.errstate(all="ignore"), warnings.catch_warnings():  # 抑制 np.log(负数) 等运行期警告
                warnings.simplefilter("ignore")  # 警告机制在受限内建下会触发 __import__ 查找失败，故静默
                val = eval(expr, _SAFE_BUILTINS, names)  # noqa: S307 - 仅数值表达式（最小内建白名单）
        except Exception as exc:  # 求值失败
            raise ValidationError(f"公式项 {term!r} 求值失败: {exc}") from exc  # 抛出语法异常
        arr = np.asarray(val, dtype=np.float64).reshape(-1)  # 数组化
        if not np.all(np.isfinite(arr)):  # 结果含 NaN/无穷大（如对负数取对数）
            raise ValidationError(f"公式项 {term!r} 求值结果包含 NaN 或无穷大，请检查变换定义域（如 log 要求正数）")  # 抛出非有限异常
        if nref is None:  # 记录长度
            nref = arr.size  # 长度
        if arr.size != nref:  # 长度一致
            raise ValidationError(f"公式项 {term!r} 结果长度 {arr.size} 与因变量长度 {nref} 不一致")  # 抛出一致性异常
        cols.append(arr)  # 收列
        labels.append(term)  # 收标签
    return cols, labels  # 返回列与标签


def _hc_cov(X: np.ndarray, beta: np.ndarray, resid: np.ndarray, hc_type: str) -> np.ndarray:  # 稳健协方差
    """计算 HC0-HC3 异方差稳健协方差矩阵（White 夹心估计）。"""  # 函数文档字符串
    XtX_inv = np.linalg.inv(X.T @ X)  # (X'X)⁻¹
    u2 = resid**2  # 残差平方
    n = resid.size  # 样本量
    if hc_type == "HC0":  # White 原始估计
        w = u2  # 权重为残差平方
    elif hc_type == "HC1":  # 自由度修正
        w = u2 * n / (n - X.shape[1])  # 乘 n/(n-k)
    elif hc_type == "HC2":  # 杠杆修正
        lever = np.einsum("ij,jk,ik->i", X, XtX_inv, X)  # 杠杆值 hᵢ
        w = u2 / np.maximum(1.0 - lever, 1e-12)  # 除以 1-hᵢ
    elif hc_type == "HC3":  # jackknife 修正
        lever = np.einsum("ij,jk,ik->i", X, XtX_inv, X)  # 杠杆值
        w = u2 / np.maximum((1.0 - lever) ** 2, 1e-18)  # 除以 (1-hᵢ)²
    else:  # 未知类型
        raise ValidationError(f"未知协方差类型 {hc_type!r}，可选 {_HC_TYPES}")  # 抛出校验异常
    meat = X.T @ (w[:, None] * X)  # 三明治夹心内层
    return XtX_inv @ meat @ XtX_inv  # 三明治协方差


def ols(formula: str, data, cov_type="nonrobust") -> OLSResult:  # 公式化 OLS
    """用 R 风格公式拟合普通最小二乘回归。

    参数:
        formula: 形如 ``"y ~ x1 + x2 + I(x**2)"`` 的公式，``- 1`` 或 ``0`` 去截距
        data: dict 或 pandas DataFrame，列为变量
        cov_type: ``"nonrobust"`` 或 ``"HC0"``/``"HC1"``/``"HC2"``/``"HC3"``

    示例:
        >>> import numpy as np
        >>> rng = np.random.default_rng(0)
        >>> d = {"wage": rng.normal(10, 1, 50), "edu": rng.normal(12, 2, 50), "exp": rng.normal(5, 2, 50)}
        >>> res = ols("wage ~ edu + exp + I(exp**2)", d)
        >>> res.n, res.k
        (50, 4)
        >>> 0.0 <= res.pvalues.min() <= res.pvalues.max() <= 1.0
        True
    """  # 函数文档字符串
    if "~" not in str(formula):  # 必须含波浪号
        raise ValidationError("formula 必须形如 'y ~ x1 + x2'")  # 抛出语法异常
    lhs, rhs = str(formula).split("~", 1)  # 拆分左右
    dep = lhs.strip()  # 因变量名
    cols = _norm_data(data)  # 归一化数据
    if dep not in cols:  # 因变量必须存在
        raise ValidationError(f"因变量 {dep!r} 不在数据中")  # 抛出引用异常
    y = cols[dep]  # 因变量数组
    terms, intercept = _split_terms(rhs)  # 拆分右侧项
    xcols, labels = _eval_terms(terms, cols)  # 协变量列
    parts = [np.ones(y.size)] if intercept else []  # 截距列在前
    names = ["Intercept"] if intercept else []  # 截距标签
    if xcols:  # 有协变量时拼接
        parts.extend(xcols)  # 追加列
        names.extend(labels)  # 追加标签
    if not parts:  # 右侧为空
        raise ValidationError("公式右侧没有任何解释变量")  # 抛出内容异常
    X = np.column_stack(parts)  # 设计矩阵
    if X.shape[0] < X.shape[1]:  # 观测数不少于参数数
        raise ValidationError(f"观测数 {X.shape[0]} 小于参数个数 {X.shape[1]}，模型欠定")  # 抛出自由度异常
    beta, _, rank, sv = np.linalg.lstsq(X, y, rcond=None)  # 最小二乘求解
    if rank < X.shape[1]:  # 完全共线检测
        raise ValidationError(f"设计矩阵不满秩（秩 {rank} < 列数 {X.shape[1]}），存在完全共线性")  # 抛出共线异常
    fitted = X @ beta  # 拟合值
    resid = y - fitted  # 残差
    n, k = y.size, X.shape[1]  # 样本量与参数数
    df_resid = n - k  # 残差自由度
    sigma2 = float(resid @ resid) / df_resid  # 误差方差估计
    if cov_type == "nonrobust":  # 经典协方差
        cov = sigma2 * np.linalg.inv(X.T @ X)  # σ²(X'X)⁻¹
    elif cov_type in _HC_TYPES:  # 稳健协方差
        cov = _hc_cov(X, beta, resid, cov_type)  # 三明治估计
    else:  # 未知类型
        raise ValidationError(f"未知 cov_type {cov_type!r}，可选 'nonrobust' 与 {_HC_TYPES}")  # 抛出校验异常
    result = OLSResult(names, beta, cov, resid, cov_type)  # 构造结果
    return result.finalize(y, fitted, intercept, k - intercept, df_resid)  # 注入派生统计量


def iv_2sls(formula: str, data, robust=True) -> OLSResult:  # 工具变量两阶段最小二乘
    """拟合工具变量 2SLS 回归，公式内用方括号标注内生变量与工具。

    语法: ``"y ~ x1 + [w ~ z1 + z2]"``，方括号左侧为内生变量、右侧为工具变量，
    方括号外的项作为外生协变量（自动与工具一起进入第一阶段）。

    参数:
        formula: 如上语法的公式字符串
        data: dict 或 pandas DataFrame
        robust: 是否使用 HC1 稳健标准误（默认 True）
    """  # 函数文档字符串
    m = re.search(r"\[([^\[\]]+)\]", str(formula))  # 查找内生块
    if not m:  # 缺少内生块
        raise ValidationError("2SLS 公式必须包含内生块，如 'y ~ x1 + [w ~ z1 + z2]'")  # 抛出语法异常
    block = m.group(1)  # 内生块文本
    if "~" not in block:  # 块内必须有波浪号
        raise ValidationError(f"内生块 {block!r} 必须形如 'w ~ z1 + z2'")  # 抛出语法异常
    endog_str, instr_str = block.split("~", 1)  # 拆内生与工具
    outside = str(formula)[: m.start()] + str(formula)[m.end():]  # 方括号外的公式
    if "~" not in outside:  # 外部公式异常
        raise ValidationError("公式缺少主波浪号")  # 抛出语法异常
    lhs, rhs_out = outside.split("~", 1)  # 拆左右
    dep = lhs.strip()  # 因变量名
    cols = _norm_data(data)  # 归一化数据
    if dep not in cols:  # 因变量存在性
        raise ValidationError(f"因变量 {dep!r} 不在数据中")  # 抛出引用异常
    y = cols[dep]  # 因变量
    terms, intercept = _split_terms(rhs_out)  # 外生协变量项
    xcols, labels = _eval_terms(terms, cols)  # 外生协变量列
    endog_terms, _ = _split_terms(endog_str)  # 内生变量项
    instr_terms, _itc = _split_terms(instr_str)  # 工具变量项（截距标志忽略，工具集自动并入外生项）
    ecols, elabels = _eval_terms(endog_terms, cols)  # 内生列
    zcols, zlabels = _eval_terms(instr_terms, cols)  # 工具列
    parts = [np.ones(y.size)] if intercept else []  # 截距
    names = ["Intercept"] if intercept else []  # 截距标签
    parts.extend(xcols)  # 外生
    names.extend(labels)  # 外生标签
    parts.extend(ecols)  # 内生
    names.extend(elabels)  # 内生标签
    X = np.column_stack(parts)  # 结构方程设计矩阵
    zparts = [np.ones(y.size)] if intercept else []  # 工具矩阵同样含截距/外生
    zparts.extend(xcols)  # 外生协变量进入工具集
    zparts.extend(zcols)  # 工具变量
    Z = np.column_stack(zparts)  # 工具设计矩阵
    if Z.shape[1] < X.shape[1]:  # 工具数识别条件
        raise ValidationError(f"工具数 + 外生数 ({Z.shape[1]}) 小于参数个数 ({X.shape[1]})，模型不可识别")  # 抛出识别异常
    beta_z, _, rank_z, _ = np.linalg.lstsq(Z, X, rcond=None)  # 第一阶段系数
    if rank_z < X.shape[1]:  # 工具与内生共线
        raise ValidationError("第一阶段设计矩阵不满秩，工具变量与外生项存在共线")  # 抛出共线异常
    Xhat = Z @ beta_z  # 第一阶段拟合
    beta, _, rank_x, _ = np.linalg.lstsq(Xhat, y, rcond=None)  # 第二阶段
    if rank_x < X.shape[1]:  # 不满秩
        raise ValidationError("第二阶段设计矩阵不满秩")  # 抛出共线异常
    fitted = X @ beta  # 结构方程拟合值（用真实 X）
    resid = y - fitted  # 残差
    n, k = y.size, X.shape[1]  # 样本量与参数数
    df_resid = n - k  # 自由度
    ZtZ_inv = np.linalg.inv(Z.T @ Z)  # (Z'Z)⁻¹
    PzX = Z @ (ZtZ_inv @ (Z.T @ X))  # Pz X
    bread = np.linalg.inv(Xhat.T @ Xhat)  # (X'Pz X)⁻¹
    if robust:  # 稳健协方差（第二阶段三明治估计）
        meat = Xhat.T @ (resid[:, None] * resid[:, None] * Xhat)  # 以 2SLS 残差平方为权重的夹心内层
        cov = bread @ meat @ bread  # 三明治协方差
    else:  # 经典协方差
        sigma2 = float(resid @ resid) / df_resid  # 误差方差
        cov = sigma2 * bread  # σ²(X'Pz X)⁻¹
    result = OLSResult(names, beta, cov, resid, "HC1-2SLS" if robust else "2SLS")  # 构造结果
    return result.finalize(y, fitted, intercept, k - intercept, df_resid)  # 注入统计量


def panel_fe(formula: str, data, entity, time=None) -> OLSResult:  # 面板固定效应
    """拟合双向可控的个体固定效应（组内/within）面板回归。

    通过按实体去均值消除个体固定效应，可选加入时间虚拟变量。

    参数:
        formula: 形如 ``"y ~ x1 + x2"`` 的公式（截距被组内变换吸收）
        data: dict 或 pandas DataFrame
        entity: 实体标签序列（个体/公司/国家等，可为字符串）
        time: 可选时间标签序列，给出时则加入时间固定效应
    """  # 函数文档字符串
    if "~" not in str(formula):  # 公式校验
        raise ValidationError("formula 必须形如 'y ~ x1 + x2'")  # 抛出语法异常
    lhs, rhs = str(formula).split("~", 1)  # 拆左右
    dep = lhs.strip()  # 因变量名
    cols = _norm_data(data)  # 归一化数据
    if dep not in cols:  # 因变量存在性
        raise ValidationError(f"因变量 {dep!r} 不在数据中")  # 抛出引用异常
    y = cols[dep]  # 因变量
    terms, intercept = _split_terms(rhs)  # 右侧项
    if not intercept:  # 组内变换要求公式含截距语义
        pass  # 截距被吸收，允许 "- 1" 写法但视为含截距
    xcols, labels = _eval_terms(terms, cols)  # 协变量列
    ent = np.asarray(entity).reshape(-1)  # 实体标签数组
    if ent.size != y.size:  # 长度一致
        raise ValidationError(f"entity 长度 {ent.size} 与因变量长度 {y.size} 不一致")  # 抛出一致性异常
    uniq_e = np.unique(ent)  # 唯一实体
    g = uniq_e.size  # 实体个数
    def demean(arr, key):  # 按组去均值
        """返回 arr 减去按 key 分组的组均值后的数组。"""  # 嵌套函数文档
        out = arr.astype(np.float64).copy()  # 输出副本
        for u in np.unique(key):  # 遍历组
            m = key == u  # 组掩码
            out[m] -= out[m].mean()  # 组内去均值
        return out  # 返回
    yw = demean(y, ent)  # 因变量组内变换
    parts = [demean(c, ent) for c in xcols]  # 协变量组内变换
    if time is not None:  # 加入时间固定效应
        t = np.asarray(time).reshape(-1)  # 时间标签
        if t.size != y.size:  # 长度一致
            raise ValidationError(f"time 长度 {t.size} 与因变量长度 {y.size} 不一致")  # 抛出一致性异常
        uniq_t = np.unique(t)  # 唯一时间
        for u in uniq_t[1:]:  # 首期作基准省略虚拟变量
            parts.append((t == u).astype(np.float64))  # 时间虚拟变量（不去均值）
        labels_t = [f"T({u})" for u in uniq_t[1:]]  # 时间虚拟标签
    else:  # 无时间效应
        labels_t = []  # 空标签
    if not parts:  # 无协变量
        raise ValidationError("公式右侧没有任何解释变量")  # 抛出内容异常
    X = np.column_stack(parts)  # 设计矩阵
    if X.shape[0] < X.shape[1] + g:  # 自由度检查
        raise ValidationError(f"观测数 {X.shape[0]} 不足以支持 {g} 个实体固定效应与 {X.shape[1]} 个协变量")  # 抛出自由度异常
    beta, _, rank, _ = np.linalg.lstsq(X, yw, rcond=None)  # 组内最小二乘
    if rank < X.shape[1]:  # 共线检测
        raise ValidationError("组内设计矩阵不满秩，协变量与实体/时间效应共线")  # 抛出共线异常
    fitted = X @ beta  # 拟合值（组内）
    resid = yw - fitted  # 组内残差
    k = X.shape[1]  # 参数个数
    df_resid = y.size - g - k  # 自由度扣除实体数
    if df_resid <= 0:  # 自由度校验
        raise ValidationError(f"残差自由度 {df_resid} ≤ 0，请减少协变量或实体数")  # 抛出自由度异常
    sigma2 = float(resid @ resid) / df_resid  # 误差方差
    cov = sigma2 * np.linalg.inv(X.T @ X)  # 经典协方差
    tss = float(np.sum((yw - yw.mean()) ** 2))  # 组内总平方和
    r2w = 1.0 - float(resid @ resid) / tss if tss > 0 else float("nan")  # 组内 R²
    names = list(labels) + labels_t  # 系数名
    result = OLSResult(names, beta, cov, resid, "within")  # 构造结果
    object.__setattr__(result, "r2_within", r2w)  # 覆盖组内 R²
    df_model = k  # 模型自由度（不含被吸收截距）
    return result.finalize(yw, fitted, False, df_model, df_resid)  # 注入统计量（基于组内 y）
