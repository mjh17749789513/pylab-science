"""电化学子包：EIS 等效电路解析与拟合、电池循环数据分析和谱图基线校正。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import re  # 导入正则用于电路字符串解析

import numpy as np  # 导入 NumPy 数值内核
from scipy.optimize import leastsq as _sp_leastsq  # 导入 SciPy 非线性最小二乘
from scipy.sparse import diags as _sp_diags  # 导入稀疏对角阵用于基线求解
from scipy.sparse.linalg import spsolve as _sp_spsolve  # 导入稀疏线性求解

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常
from ..core.validate import as_array, require_positive  # 导入输入校验函数

__all__ = [  # 公开导出列表
    "CircuitParser", "EISFitResult", "fit_eis", "simulate_eis",  # EIS 等效电路
    "CycleResult", "cycle_analysis", "dqdv",  # 电池循环数据
    "baseline_als", "baseline_arpls",  # 基线校正
]  # 导出列表结束

_ELEMENT_RE = re.compile(r"^(R|C|CPE|W)(?:_(\d+))?$")  # 元件名模式：R、C、CPE、W 可带下标
_ELEMENT_NPARAM = {"R": 1, "C": 1, "CPE": 2, "W": 1}  # 每种元件的参数个数
_ELEMENT_LABEL = {"R": "R", "C": "C", "CPE": ("Q", "alpha"), "W": "sigma"}  # 拟合参数名称模板


class CircuitParser:  # 等效电路解析器
    """把等效电路字符串解析为参数化阻抗函数。

    支持语法：
      - 串联用 ``-`` 连接，如 ``R_0-p(R_1,C_1)-W_1``
      - 并联组写作 ``p(元件-元件-...)``
      - 元件名：R（电阻）、C（理想电容）、CPE（常相位元件，参数 Q 与 alpha）、W（半无限 Warburg）
    """  # 类文档字符串

    def __init__(self, circuit: str):  # 构造解析器
        if not isinstance(circuit, str) or not circuit.strip():  # 必须为非空字符串
            raise ValidationError("circuit 必须为非空字符串，如 'R_0-p(R_1,C_1)-W_1'")  # 抛出类型异常
        self.circuit = circuit.strip()  # 保存原文
        self._tree, self.param_names = self._parse(self.circuit)  # 解析出树结构与参数名表
        self.param_names = tuple(self.param_names)  # 参数名固化为元组
        if not self.param_names:  # 无任何参数说明电路为空
            raise ValidationError("电路字符串没有解析出任何元件")  # 抛出内容异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"CircuitParser('{self.circuit}', n_params={self.n_params})"  # 摘要输出

    @property  # 属性访问器
    def n_params(self) -> int:  # 参数总数
        """返回电路的自由参数个数。"""  # 属性文档字符串
        return len(self.param_names)  # 参数名表长度

    def _parse(self, text: str):  # 递归解析电路字符串
        """递归解析串联-并联嵌套结构，返回 (树, 参数名列表)。"""  # 方法文档字符串
        tree = []  # 当前层的元件序列
        names = []  # 参数名累积
        stack = [tree]  # 嵌套栈，栈顶为当前写入目标
        i = 0  # 扫描位置
        buf = ""  # 元件名缓冲
        while i < len(text):  # 逐字符扫描
            ch = text[i]  # 当前字符
            if ch == "p" and i + 1 < len(text) and text[i + 1] == "(":  # 并联组开始
                if buf.strip():  # 缓冲中尚有未收的元件
                    self._flush(buf, stack[-1], names)  # 先收入缓冲
                    buf = ""  # 清空缓冲
                group = []  # 新建并联组容器
                stack[-1].append(group)  # 挂到当前层
                stack.append(group)  # 进入组内层
                i += 2  # 跳过 "p("
                continue  # 继续
            if ch == "(":  # 裸括号非法（并联必须写作 p(...)）
                raise ValidationError(f"电路字符串位置 {i} 出现非法 '('，并联组应写作 p(...)")  # 抛出语法异常
            if ch == ")":  # 并联组结束
                if buf.strip():  # 收入组内最后元件
                    self._flush(buf, stack[-1], names)  # 收元件
                    buf = ""  # 清空缓冲
                if len(stack) < 2:  # 括号不配对
                    raise ValidationError("电路字符串括号不配对：多余的 ')'")  # 抛出语法异常
                if not stack.pop():  # 弹层且要求组非空
                    raise ValidationError("电路字符串存在空并联组 p()")  # 抛出语法异常
                i += 1  # 跳过 ')'
                continue  # 继续
            if ch == "-" or ch == ",":  # 串联分隔符（并联组内惯用逗号，此处两者等价）
                if buf.strip():  # 缓冲非空
                    self._flush(buf, stack[-1], names)  # 收元件
                    buf = ""  # 清空
                i += 1  # 跳过 '-'
                continue  # 继续
            buf += ch  # 累积元件名字符
            i += 1  # 前进
        if buf.strip():  # 收尾元件
            self._flush(buf, stack[-1], names)  # 收元件
        if len(stack) != 1:  # 扫描结束仍有未闭括号
            raise ValidationError("电路字符串括号不配对：缺少 ')'")  # 抛出语法异常
        return tree, names  # 返回树与参数名

    @staticmethod  # 静态方法：仅操作传入参数
    def _flush(buf: str, layer: list, names: list) -> None:  # 收入单个元件
        """把缓冲中的元件名登记到当前层并登记其参数名。"""  # 方法文档字符串
        m = _ELEMENT_RE.match(buf.strip())  # 匹配元件名模式
        if not m:  # 不匹配即非法
            raise ValidationError(f"未知电路元件: {buf.strip()!r}，支持 R、C、CPE、W（可带 _n 下标）")  # 抛出语法异常
        kind, idx = m.group(1), m.group(2)  # 元件类型与下标
        suffix = idx if idx else str(len([n for n in names if n.split("_")[0].rstrip("0123456789") == kind.lower()]))  # 无下标时自动编号
        layer.append(kind)  # 元件类型入层
        if kind in ("R", "C", "W"):  # 单参数元件
            names.append(f"{kind.lower()}_{suffix}")  # 参数名如 r_0
        else:  # CPE 双参数
            names.append(f"Q_{suffix}")  # 参数 Q
            names.append(f"alpha_{suffix}")  # 参数 alpha


def _element_impedance(kind: str, pvals: list, omega: np.ndarray) -> np.ndarray:  # 单元件阻抗
    """计算单个元件在角频率数组上的复阻抗，pvals 按顺序消费参数。"""  # 函数文档字符串
    if kind == "R":  # 电阻
        r = pvals.pop(0)  # 取参数
        return np.full(omega.shape, r, dtype=np.complex128)  # Z = R
    if kind == "C":  # 理想电容
        c = pvals.pop(0)  # 取参数
        return 1.0 / (1j * omega * c)  # Z = 1/(iωC)
    if kind == "CPE":  # 常相位元件
        q, alpha = pvals.pop(0), pvals.pop(0)  # 取 Q 与 alpha
        if alpha <= 0.0 or alpha > 1.0:  # alpha 必须在 (0, 1]
            raise ValidationError(f"CPE 的 alpha 必须在 (0, 1] 内，实际为 {alpha}")  # 抛出校验异常
        return 1.0 / (q * (1j * omega) ** alpha)  # Z = 1/(Q (iω)^α)
    if kind == "W":  # 半无限 Warburg
        sigma = pvals.pop(0)  # 取 Warburg 系数
        return sigma / np.sqrt(omega) * (1.0 - 1j)  # Z = σ ω^(-1/2) (1 - i)
    raise ValidationError(f"未知元件类型: {kind}")  # 防御分支


def _tree_impedance(tree: list, pvals: list, omega: np.ndarray) -> np.ndarray:  # 树求阻抗
    """按串联相加、并联倒数求和的规则递归计算整棵电路树的阻抗。"""  # 函数文档字符串
    total = np.zeros(omega.shape, dtype=np.complex128)  # 累计串联阻抗
    for node in tree:  # 遍历当前层节点
        if isinstance(node, list):  # 并联组
            terms = [_tree_impedance([sub], pvals, omega) if isinstance(sub, list) else _element_impedance(sub, pvals, omega) for sub in node]  # 组内各项阻抗
            total += 1.0 / np.sum([1.0 / t for t in terms], axis=0)  # 并联：1/Z = Σ 1/Zᵢ
        else:  # 单元件
            total += _element_impedance(node, pvals, omega)  # 串联相加
    return total  # 返回总阻抗


class EISFitResult:  # EIS 拟合结果类（不可变）
    """EIS 等效电路拟合结果：参数、标准误、残差、卡方与收敛状态。

    支持序列解包以兼容 SciPy 习惯：``params, cov = fit_eis(...)`` 中
    的 ``result.params`` 与 ``result.stderr``。"""  # 类文档字符串

    __slots__ = ("circuit", "param_names", "params", "stderr", "residuals", "chi_square", "success", "message")  # 限定字段集合

    def __init__(self, circuit, param_names, params, stderr, residuals, chi_square, success, message):  # 构造结果
        arr = np.asarray(params, dtype=np.float64)  # 参数数组化
        if arr.ndim != 1 or not np.all(np.isfinite(arr)):  # 必须为有限一维
            raise ValidationError("params 必须为有限一维数组")  # 抛出校验异常
        object.__setattr__(self, "circuit", str(circuit))  # 电路原文
        object.__setattr__(self, "param_names", tuple(param_names))  # 参数名元组
        object.__setattr__(self, "params", arr)  # 参数值
        object.__setattr__(self, "stderr", None if stderr is None else np.asarray(stderr, dtype=np.float64))  # 参数标准误
        object.__setattr__(self, "residuals", np.asarray(residuals, dtype=np.float64))  # 实部/虚部堆叠残差
        object.__setattr__(self, "chi_square", float(chi_square))  # 加权卡方（残差平方和/自由度）
        object.__setattr__(self, "success", bool(success))  # 是否收敛
        object.__setattr__(self, "message", str(message))  # 求解器消息
        self._check()  # 构造期校验

    def _check(self):  # 校验构造结果
        if not np.all(np.isfinite(self.residuals)):  # 残差必须有限
            raise ConvergenceError("EIS 拟合得到非有限残差，请检查初始猜测的量级")  # 抛出收敛异常
        if self.stderr is not None and self.stderr.shape != self.params.shape:  # 标准误形状须一致
            raise ValidationError("stderr 形状与 params 不一致")  # 抛出形状异常

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("EISFitResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"EISFitResult(circuit='{self.circuit}', chi_square={self.chi_square:.3e}, success={self.success})"  # 摘要输出

    def predict(self, frequencies) -> np.ndarray:  # 由拟合参数重构阻抗
        """按拟合参数计算给定频率（Hz）数组上的复阻抗。"""  # 方法文档字符串
        parser = CircuitParser(self.circuit)  # 重新解析电路
        if parser.n_params != self.params.size:  # 参数个数必须一致
            raise ValidationError("拟合参数个数与电路不匹配")  # 抛出一致性异常
        f = as_array(frequencies, "frequencies", ndim=1)  # 校验频率
        omega = 2.0 * np.pi * f  # 角频率
        return _tree_impedance(parser._tree, list(self.params), omega)  # 计算阻抗


def simulate_eis(frequencies, circuit, params) -> np.ndarray:  # 由参数生成 EIS 谱
    """按给定电路与参数计算频率（Hz）数组上的复阻抗谱（无噪声）。"""  # 函数文档字符串
    f = as_array(frequencies, "frequencies", ndim=1)  # 校验频率数组
    parser = CircuitParser(circuit)  # 解析电路
    p = as_array(params, "params", ndim=1)  # 校验参数数组
    if p.size != parser.n_params:  # 参数个数必须与电路一致
        raise ValidationError(f"电路 {circuit!r} 需要 {parser.n_params} 个参数，实际给出 {p.size} 个")  # 抛出一致性异常
    omega = 2.0 * np.pi * f  # 角频率
    return _tree_impedance(parser._tree, list(p.astype(float)), omega)  # 计算并返回阻抗


def fit_eis(frequencies, Z, circuit, initial_guess) -> EISFitResult:  # EIS 等效电路拟合
    """把等效电路拟合到实测阻抗谱。

    参数:
        frequencies: 频率数组（Hz），必须为正
        Z: 复阻抗数组，长度与频率一致
        circuit: 等效电路字符串，如 ``R_0-p(R_1,C_1)-W_1``
        initial_guess: 初始参数猜测，个数须与电路一致
    """  # 函数文档字符串
    f = as_array(frequencies, "frequencies", ndim=1)  # 校验频率
    if np.any(f <= 0.0):  # 频率必须为正
        raise ValidationError("frequencies 必须全部为正数（Hz）")  # 抛出校验异常
    z = np.asarray(Z, dtype=np.complex128)  # 阻抗复数化
    if z.ndim != 1 or z.size != f.size:  # 形状必须匹配
        raise ValidationError(f"Z 必须为与 frequencies 等长的一维复数组，实际长度 {z.size} vs {f.size}")  # 抛出形状异常
    if not np.all(np.isfinite(z.real)) or not np.all(np.isfinite(z.imag)):  # 阻抗必须有限
        raise ValidationError("Z 包含 NaN 或无穷大")  # 抛出有限性异常
    parser = CircuitParser(circuit)  # 解析电路
    p0 = as_array(initial_guess, "initial_guess", ndim=1)  # 校验初始猜测
    if p0.size != parser.n_params:  # 个数必须一致
        raise ValidationError(f"电路 {circuit!r} 需要 {parser.n_params} 个初始猜测，实际给出 {p0.size} 个")  # 抛出一致性异常
    omega = 2.0 * np.pi * f  # 角频率

    def residual(pvals):  # 实部虚部堆叠残差
        try:  # 求阻抗可能因参数越界失败
            zmodel = _tree_impedance(parser._tree, list(pvals), omega)  # 模型阻抗
            if not np.all(np.isfinite(zmodel)):  # 非有限视为坏参数
                return np.full(2 * f.size, 1e12)  # 返回大惩罚
        except Exception:  # 参数非法时的兜底
            return np.full(2 * f.size, 1e12)  # 返回大惩罚
        scale = max(np.abs(z).max(), 1e-12)  # 以实测最大阻抗归一避免量级失衡
        return np.concatenate([(zmodel.real - z.real) / scale, (zmodel.imag - z.imag) / scale])  # 归一化残差

    popt, _cov_x, _info, _mesg, ier = _sp_leastsq(residual, p0.astype(float), full_output=True)  # 执行最小二乘（ier 为收敛标志）
    success = int(ier) > 0  # 正值即收敛
    resid = residual(popt)  # 最终残差
    dof = max(2 * f.size - parser.n_params, 1)  # 自由度
    chi = float(np.sum(resid**2) / dof)  # 卡方
    stderr = None  # 标准误占位
    try:  # 由雅可比估计协方差
        eps = np.sqrt(np.finfo(float).eps) * max(np.abs(popt).max(), 1.0)  # 数值微分步长
        jac = np.empty((resid.size, parser.n_params))  # 雅可比矩阵
        for k in range(parser.n_params):  # 逐参数数值微分
            pp = popt.copy()  # 复制参数
            pp[k] += eps  # 前向扰动
            jac[:, k] = (residual(pp) - resid) / eps  # 差商列
        cov = np.linalg.inv(jac.T @ jac) * chi  # 协方差 = (JᵀJ)⁻¹·χ²
        stderr = np.sqrt(np.abs(np.diag(cov)))  # 参数标准误
    except np.linalg.LinAlgError:  # 雅可比奇异时放弃标准误
        stderr = None  # 保持空
    if not success:  # 未收敛时给出明确错误
        raise ConvergenceError(f"EIS 拟合未收敛（ier={ier}），请调整 initial_guess 或简化电路")  # 抛出收敛异常
    return EISFitResult(circuit, parser.param_names, popt, stderr, resid, chi, success, "leastsq converged")  # 构造结果


class CycleResult:  # 电池循环分析结果类（不可变）
    """电池循环数据分析结果：库仑效率、容量保持率、衰减率与最优/最差循环。"""  # 类文档字符串

    __slots__ = ("n_cycles", "coulombic_efficiency", "capacity_retention", "fade_rate_per_cycle", "mean_ce", "best_cycle", "worst_cycle")  # 限定字段集合

    def __init__(self, coulombic_efficiency, capacity_retention, fade_rate_per_cycle, best_cycle, worst_cycle):  # 构造结果
        ce = as_array(coulombic_efficiency, "coulombic_efficiency", ndim=1)  # 库仑效率数组
        ret = as_array(capacity_retention, "capacity_retention", ndim=1)  # 保持率数组
        fade = as_float_scalar(fade_rate_per_cycle, "fade_rate_per_cycle")  # 平均每循环衰减率
        if ce.size != ret.size or ce.size == 0:  # 形状一致性
            raise ValidationError("库仑效率与容量保持率数组尺寸必须一致且非空")  # 抛出形状异常
        object.__setattr__(self, "n_cycles", int(ce.size))  # 循环数
        object.__setattr__(self, "coulombic_efficiency", ce)  # 库仑效率（%）
        object.__setattr__(self, "capacity_retention", ret)  # 容量保持率（%，首循环=100）
        object.__setattr__(self, "fade_rate_per_cycle", fade)  # 平均衰减率（%/循环）
        object.__setattr__(self, "mean_ce", float(np.mean(ce)))  # 平均库仑效率
        object.__setattr__(self, "best_cycle", int(best_cycle))  # 放电容量最大的循环号（从 1 起）
        object.__setattr__(self, "worst_cycle", int(worst_cycle))  # 放电容量最小的循环号（从 1 起）

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("CycleResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return (f"CycleResult(n_cycles={self.n_cycles}, mean_ce={self.mean_ce:.2f}%, "  # 摘要循环数与效率
                f"fade={self.fade_rate_per_cycle:.3f}%/cycle)")  # 摘要衰减率


def as_float_scalar(value, name: str) -> float:  # 标量校验辅助
    """把标量输入转为有限浮点数，非标量抛 ValidationError。"""  # 函数文档字符串
    from ..core.validate import as_float  # 委托核心校验
    return as_float(value, name)  # 直接转发


def cycle_analysis(capacity_charge, capacity_discharge) -> CycleResult:  # 电池循环分析
    """分析充放电循环数据：库仑效率、容量保持率与平均衰减率。

    参数:
        capacity_charge: 每循环充电容量序列（mAh/g 或 Ah 等任意一致单位）
        capacity_discharge: 每循环放电容量序列，长度与充电容量一致
    """  # 函数文档字符串
    qc = as_array(capacity_charge, "capacity_charge", ndim=1)  # 充电容量
    qd = as_array(capacity_discharge, "capacity_discharge", ndim=1)  # 放电容量
    if qc.size != qd.size:  # 长度必须一致
        raise ValidationError(f"充放电容量长度不一致：charge {qc.size} vs discharge {qd.size}")  # 抛出形状异常
    if np.any(qc <= 0.0) or np.any(qd <= 0.0):  # 容量必须为正
        raise ValidationError("容量数据必须全部为正数")  # 抛出数值异常
    ce = qd / qc * 100.0  # 库仑效率（%）
    if np.any(ce > 110.0):  # 效率超过 110% 提示数据可疑
        raise ValidationError(f"检测到库仑效率大于 110%（max {ce.max():.1f}%），请检查充放电容量是否颠倒")  # 抛出数值异常
    retention = qd / qd[0] * 100.0  # 以首循环放电容量为基准的保持率
    n = qd.size  # 循环数
    if n >= 2:  # 多于一个循环才能估衰减率
        cycles = np.arange(1, n + 1, dtype=np.float64)  # 循环号 1..n
        slope, _ = np.polyfit(cycles, retention, 1)  # 线性拟合保持率斜率（%/循环）
        fade = float(-slope)  # 衰减率取负斜率
    else:  # 单循环
        fade = 0.0  # 衰减率无定义取 0
    best = int(np.argmax(qd)) + 1  # 最大放电容量循环号
    worst = int(np.argmin(qd)) + 1  # 最小放电容量循环号
    return CycleResult(ce, retention, fade, best, worst)  # 构造结果


def dqdv(voltage, capacity, window=5) -> tuple:  # 微分容量曲线
    """计算 dQ/dV 微分容量曲线，返回 (V, dQdV) 两个一维数组。

    先对电压排序，再用中心差分求导并以滑动平均平滑（窗口为奇数）。"""  # 函数文档字符串
    v = as_array(voltage, "voltage", ndim=1)  # 电压数组
    q = as_array(capacity, "capacity", ndim=1)  # 容量数组
    if v.size != q.size:  # 长度一致
        raise ValidationError(f"voltage 与 capacity 长度不一致：{v.size} vs {q.size}")  # 抛出形状异常
    if v.size < 3:  # 至少三个点才能差分
        raise ValidationError("dQ/dV 至少需要 3 个数据点")  # 抛出形状异常
    order = np.argsort(v)  # 按电压升序重排
    v, q = v[order], q[order]  # 重排
    dv = np.diff(v)  # 电压增量
    if np.any(dv <= 0.0):  # 电压必须严格递增
        raise ValidationError("voltage 排序后必须严格递增，请检查数据是否有重复电压点")  # 抛出数值异常
    dqdv_raw = np.diff(q) / dv  # 差商
    v_mid = 0.5 * (v[:-1] + v[1:])  # 区间中点电压
    w = int(window)  # 平滑窗口
    if w % 2 == 0:  # 偶数窗口归一到奇数
        w += 1  # 加一
    w = max(w, 3)  # 至少为 3
    if w > dqdv_raw.size:  # 窗口不大于数据长
        w = dqdv_raw.size if dqdv_raw.size % 2 == 1 else dqdv_raw.size - 1  # 收缩为合法奇数
    if w >= 3:  # 执行滑动平均
        pad = w // 2  # 边缘填充数
        padded = np.pad(dqdv_raw, pad, mode="edge")  # 边缘复制填充
        kernel = np.ones(w) / w  # 均匀核
        smooth = np.convolve(padded, kernel, mode="valid")  # 卷积平滑
    else:  # 数据过短不平滑
        smooth = dqdv_raw  # 原样返回
    return v_mid, smooth  # 返回中点电压与平滑微分容量


def baseline_als(y, lam=1e5, p=0.01, niter=10) -> tuple:  # 非对称最小二乘基线
    """AsLS（Eilers）基线校正，返回 (baseline, corrected)。

    参数:
        y: 一维谱线数据
        lam: 平滑度惩罚（越大基线越平滑），常用 1e2 ~ 1e7
        p: 非对称权重（峰被视为基线上方偏离），常用 0.001 ~ 0.1
        niter: 权重迭代次数
    """  # 函数文档字符串
    return _baseline_sparse(as_array(y, "y", ndim=1), lam, p, niter)  # 转发稀疏实现


def baseline_arpls(y, lam=1e5, ratio=1e-6, nmax=50) -> tuple:  # arPLS 基线
    """arPLS（Baek 2020）自适应基线校正，返回 (baseline, corrected)。

    相比 AsLS 对宽峰与基线漂移更稳健，不需要人工设非对称权重 p。"""  # 函数文档字符串
    yarr = as_array(y, "y", ndim=1)  # 校验输入
    lam = as_float_positive(lam, "lam")  # 平滑惩罚
    ratio = as_float_positive(ratio, "ratio")  # 收敛比
    n = yarr.size  # 数据长
    if n < 3:  # 至少三点
        raise ValidationError("基线校正至少需要 3 个数据点")  # 抛出形状异常
    diff0 = _second_diff_matrix(n)  # 二阶差分稀疏矩阵
    h = lam * (diff0 @ diff0.T)  # 平滑项 H = λ (D'D)
    w = np.ones(n)  # 初始全 1 权重
    z_prev = yarr  # 初始基线猜测
    for _ in range(int(nmax)):  # 迭代
        z = _sp_spsolve(_sp_diags(w) + h, w * yarr)  # 加权平滑求解
        d = yarr - z  # 残差
        dn = d[d < 0]  # 基线下方残差
        if dn.size < 2:  # 下方点过少提前收敛
            break  # 退出
        m, s = float(dn.mean()), float(dn.std()) + 1e-12  # 负残差统计
        expo = np.clip(2.0 * (d - (2.0 * s - m)) / s, -500.0, 500.0)  # 截断指数防止 exp 溢出
        w_new = 1.0 / (1.0 + np.exp(expo))  # logistic 权重
        if np.linalg.norm(w_new - w) / max(np.linalg.norm(w), 1e-12) < ratio:  # 收敛判定
            w = w_new  # 采纳权重
            break  # 退出
        w = w_new  # 更新权重
    z = _sp_spsolve(_sp_diags(w) + h, w * yarr)  # 最终基线
    return z, yarr - z  # 返回基线与扣除结果


def as_float_positive(value, name: str) -> float:  # 正标量校验
    """校验输入为严格正标量并返回浮点值。"""  # 函数文档字符串
    from ..core.validate import require_positive  # 委托核心校验
    return require_positive(value, name)  # 直接转发


def _baseline_sparse(y: np.ndarray, lam, p, niter) -> tuple:  # AsLS 稀疏实现
    """AsLS 核心迭代：反复求解 (W + λ DᵀD) z = W y，W 按非对称权重更新。"""  # 函数文档字符串
    lam_v = as_float_positive(lam, "lam")  # 平滑惩罚校验
    p_v = float(p)  # 非对称权重
    if not 0.0 < p_v < 1.0:  # 权重必须在 (0, 1) 内
        raise ValidationError(f"p 必须在 (0, 1) 内，实际为 {p_v}")  # 抛出范围异常
    niter_v = int(niter)  # 迭代次数
    if niter_v < 1:  # 至少一次
        raise ValidationError("niter 必须为正整数")  # 抛出校验异常
    n = y.size  # 数据长
    if n < 3:  # 至少三点
        raise ValidationError("基线校正至少需要 3 个数据点")  # 抛出形状异常
    diff0 = _second_diff_matrix(n)  # 二阶差分矩阵
    h = lam_v * (diff0 @ diff0.T)  # 平滑项
    w = np.ones(n)  # 初始权重
    z = y.copy()  # 初始基线
    for _ in range(niter_v):  # 迭代
        z = _sp_spsolve(_sp_diags(w) + h, w * y)  # 加权平滑
        wn = np.where(y > z, p_v, 1.0 - p_v)  # 峰上方权重 p、下方 1-p
        if np.allclose(wn, w):  # 权重不再变化
            break  # 提前退出
        w = wn  # 更新权重
    return z, y - z  # 返回基线与校正结果


def _second_diff_matrix(n: int):  # 二阶差分稀疏矩阵
    """构造 n×n 二阶差分稀疏矩阵 D，使 D z 为基线的二阶导数近似。"""  # 函数文档字符串
    from scipy.sparse import identity as _sp_identity  # 局部导入单位阵
    e = np.ones(n)  # 全 1 向量
    data = [e[:-2], -2.0 * e[1:-1], e[2:]]  # 二阶差分系数 1, -2, 1
    return _sp_diags(data, [0, 1, 2], (n - 2, n)).T.tocsr()  # 转置得到 n×(n-2) 的 Dᵀ 形式
