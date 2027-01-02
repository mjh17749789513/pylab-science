"""最优化子包：无约束极小化（Nelder-Mead / BFGS）、非线性最小二乘与曲线拟合。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import inspect  # 导入签名检查用于推断拟合参数个数
import warnings  # 导入告警控制（屏蔽 SciPy 协方差奇异告警后自行报错）

import numpy as np  # 导入 NumPy 数值内核
from scipy.optimize import curve_fit as _sp_curve_fit  # 导入 SciPy 曲线拟合
from scipy.optimize import least_squares as _sp_least_squares  # 导入 SciPy 非线性最小二乘
from scipy.optimize import minimize as _sp_minimize  # 导入 SciPy 通用极小化

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与参数校验异常
from ..core.validate import as_array, as_float  # 导入输入校验函数

__all__ = ["OptimizeResult", "CurveFitResult", "minimize", "curve_fit", "leastsq"]  # 公开导出列表

_MINIMIZE_METHODS = {"bfgs": "BFGS", "nelder-mead": "Nelder-Mead", "simplex": "Nelder-Mead"}  # 支持的方法映射


def _check_x0(x0) -> np.ndarray:  # 校验优化起点
    """校验起点为有限一维数组并返回 float64 副本。"""  # 函数文档字符串
    arr = as_array(np.atleast_1d(x0), "x0")  # 转为有限浮点数组
    if arr.ndim != 1 or arr.size == 0:  # 必须是一维非空
        raise ValidationError("x0 必须为非空一维数组")  # 抛出形状异常
    return arr.astype(np.float64)  # 统一为 float64


def _check_callable(fn, name: str):  # 校验可调用对象
    """确认输入为可调用函数，否则抛 ValidationError。"""  # 函数文档字符串
    if not callable(fn):  # 不可调用即非法
        raise ValidationError(f"{name} 必须为可调用对象，实际为 {type(fn).__name__}")  # 抛出类型异常
    return fn  # 返回原函数便于链式调用


class OptimizeResult:  # 优化结果数据类（不可变）
    """无约束极小化/最小二乘结果：最优解、目标值、状态、迭代与函数调用次数。"""  # 类文档字符串

    __slots__ = ("x", "fun", "success", "message", "nit", "nfev", "jac", "residual")  # 限定字段集合

    def __init__(self, x, fun, success, message, nit, nfev, jac=None, residual=None):  # 构造结果对象
        object.__setattr__(self, "x", np.asarray(x, dtype=np.float64))  # 最优解向量
        object.__setattr__(self, "fun", float(fun))  # 目标函数最优值
        object.__setattr__(self, "success", bool(success))  # 是否成功
        object.__setattr__(self, "message", str(message))  # 求解器状态消息
        object.__setattr__(self, "nit", int(nit))  # 迭代次数
        object.__setattr__(self, "nfev", int(nfev))  # 目标函数调用次数
        object.__setattr__(self, "jac", None if jac is None else np.asarray(jac, dtype=np.float64))  # 梯度估计（可能为空）
        object.__setattr__(self, "residual", None if residual is None else np.asarray(residual, dtype=np.float64))  # 残差向量（仅 leastsq）

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("OptimizeResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"OptimizeResult(x={self.x!r}, fun={self.fun:.6g}, success={self.success}, nit={self.nit})"  # 摘要输出


class CurveFitResult:  # 曲线拟合结果数据类（不可变）
    """曲线拟合结果：参数、协方差、标准误、残差、决定系数与状态。

    支持序列解包以兼容 SciPy 习惯：``params, cov = curve_fit(...)``。
    """  # 类文档字符串

    __slots__ = ("params", "cov", "stderr", "residuals", "r2", "success", "message", "nfev")  # 限定字段集合

    def __init__(self, params, cov, stderr, residuals, r2, success, message, nfev):  # 构造拟合结果
        object.__setattr__(self, "params", np.asarray(params, dtype=np.float64))  # 最优参数向量
        object.__setattr__(self, "cov", np.asarray(cov, dtype=np.float64))  # 参数协方差矩阵
        object.__setattr__(self, "stderr", np.asarray(stderr, dtype=np.float64))  # 参数标准误（sqrt(diag(cov))）
        object.__setattr__(self, "residuals", np.asarray(residuals, dtype=np.float64))  # 残差 y − f(x; p)
        object.__setattr__(self, "r2", float(r2))  # 决定系数 R²
        object.__setattr__(self, "success", bool(success))  # 是否成功
        object.__setattr__(self, "message", str(message))  # 状态消息
        object.__setattr__(self, "nfev", int(nfev))  # 函数调用次数
        self._check_finite()  # 构造期校验有限性

    def _check_finite(self):  # 校验构造结果的有限性
        if not np.all(np.isfinite(self.params)):  # 参数必须有限
            raise ConvergenceError("curve_fit 得到非有限参数，请检查初值与模型量级")  # 抛出收敛异常
        if not np.all(np.isfinite(self.residuals)):  # 残差必须有限
            raise ConvergenceError("curve_fit 残差含非有限值，模型在数据区间发散")  # 抛出收敛异常

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("CurveFitResult 为不可变对象")  # 抛出属性异常

    def __iter__(self):  # 支持序列解包
        yield self.params  # 第一个元素为参数向量
        yield self.cov  # 第二个元素为协方差矩阵

    def __repr__(self) -> str:  # 开发者友好表示
        return f"CurveFitResult(params={self.params!r}, r2={self.r2:.6f}, nfev={self.nfev})"  # 摘要输出


def minimize(fun, x0, *, method: str = "bfgs", jac=None, tol: float = 1e-8,  # 无约束极小化入口
             maxiter: int | None = None) -> OptimizeResult:  # 返回优化结果
    """求标量目标函数 ``fun(x)`` 的局部极小点，返回 ``OptimizeResult``。

    ``method`` 支持 ``"bfgs"``（拟牛顿，适合平滑问题，默认）、
    ``"nelder-mead"`` / ``"simplex"``（单纯形，无需梯度，适合含噪或非光滑目标）。
    未收敛时抛 ``ConvergenceError``（而不是返回 success=False 让调用方忽略）。
    BFGS 接近机器精度时 SciPy 可能以 "precision loss" 结束，此时若返回点梯度无穷范数
    已满足 ``≤ 10·tol·max(1, |fun|)``，视为已收敛。

    >>> res = minimize(lambda v: (v[0] - 1.0) ** 2 + (v[1] + 2.0) ** 2, [0.0, 0.0])
    >>> np.allclose(res.x, [1.0, -2.0], atol=1e-5)
    True
    """  # 函数文档字符串
    _check_callable(fun, "fun")  # 校验目标函数可调用
    key = method.lower() if isinstance(method, str) else ""  # 规范化方法名
    if key not in _MINIMIZE_METHODS:  # 校验方法白名单
        raise ValidationError(f"method 必须为 {' / '.join(sorted(_MINIMIZE_METHODS))} 之一，实际为 {method!r}")  # 抛出方法异常
    t = as_float(tol, "tol")  # 校验容差
    if t <= 0:  # 容差必须为正
        raise ValidationError(f"tol 必须为正，实际为 {tol!r}")  # 抛出容差异常
    if maxiter is not None and (not isinstance(maxiter, int) or maxiter <= 0):  # 迭代次数必须为正整数
        raise ValidationError(f"maxiter 必须为正整数，实际为 {maxiter!r}")  # 抛出自定义异常
    start = _check_x0(x0)  # 校验起点
    options = {}  # 组织求解器选项
    if maxiter is not None:  # 显式指定最大迭代
        options["maxiter"] = maxiter  # 写入选项
    if key == "nelder-mead":  # 单纯形法使用拐点/函数值容差
        options.setdefault("xatol", t)  # 自变量容差
        options.setdefault("fatol", t)  # 目标值容差
    scipy_method = _MINIMIZE_METHODS[key]  # 映射到 SciPy 方法名
    res = _sp_minimize(fun, start, method=scipy_method, jac=jac if key != "nelder-mead" else None,  # 调用 SciPy 极小化
                       options=options, tol=t)  # 传入容差
    if not res.success:  # SciPy 报告未成功
        grad = getattr(res, "jac", None)  # 读取返回点梯度
        grad_norm = float(np.max(np.abs(grad))) if grad is not None and np.all(np.isfinite(grad)) else float("inf")  # 梯度无穷范数
        stationary = grad_norm <= max(10.0 * t, 1e-12) * max(1.0, abs(float(res.fun)))  # 返回点是否已满足一阶最优性
        if not (key in ("bfgs", "l-bfgs-b") and stationary):  # 仅 BFGS 的线搜索精度耗尽可用梯度达标兜底
            raise ConvergenceError(f"{scipy_method} 未收敛：{res.message}（nit={res.nit}，fun={res.fun:.6g}）")  # 抛出收敛异常
    return OptimizeResult(res.x, res.fun, True, str(res.message), res.nit, res.nfev, getattr(res, "jac", None))  # 包装结果对象


def _infer_n_params(f) -> int:  # 推断拟合函数参数个数
    """按签名推断 ``f(x, *params)`` 的参数个数（不含自变量 x）。"""  # 函数文档字符串
    try:  # 尝试读取签名
        sig = inspect.signature(f)  # 获取函数签名
    except (TypeError, ValueError) as exc:  # 无法读取签名
        raise ValidationError(f"无法推断 {f!r} 的参数个数，请显式传入 p0") from exc  # 提示显式给初值
    n = len(sig.parameters) - 1  # 减去自变量 x
    if n < 1:  # 至少需要 1 个待拟合参数
        raise ValidationError("拟合函数必须至少包含 1 个待拟合参数，形如 f(x, a, b, ...)")  # 抛出签名异常
    return n  # 返回待拟合参数个数


def curve_fit(f, xdata, ydata, p0=None, *, sigma=None, maxfev: int | None = None) -> CurveFitResult:  # 非线性最小二乘曲线拟合
    """用非线性最小二乘拟合模型 ``y = f(x, *params)``，返回 ``CurveFitResult``。

    支持解包：``params, cov = curve_fit(f, x, y, p0=[...])``。
    ``sigma`` 为观测标准差（可选）。协方差奇异（参数不可辨识或数据点不足）时
    抛 ``ConvergenceError``，不返回 inf 协方差。

    >>> fit = curve_fit(lambda x, a, b: a * np.exp(-b * x), np.linspace(0, 2, 21), 2.0 * np.exp(-1.5 * np.linspace(0, 2, 21)), p0=[1.0, 1.0])
    >>> np.allclose(fit.params, [2.0, 1.5], atol=1e-6)
    True
    """  # 函数文档字符串
    _check_callable(f, "f")  # 校验模型可调用
    xd = as_array(xdata, "xdata")  # 校验自变量
    yd = as_array(ydata, "ydata")  # 校验观测值
    if xd.ndim != 1 or yd.ndim != 1 or xd.size != yd.size:  # 要求一维等长
        raise ValidationError(f"xdata 与 ydata 必须为等长一维数组，实际形状 {xd.shape} 与 {yd.shape}")  # 抛出形状异常
    if p0 is None:  # 未给初值时按签名推断
        p0_arr = np.ones(_infer_n_params(f), dtype=np.float64)  # 默认全 1 初值
    else:  # 显式给定初值
        p0_arr = as_array(np.atleast_1d(p0), "p0")  # 校验初值
        if p0_arr.ndim != 1:  # 初值必须一维
            raise ValidationError("p0 必须为一维数组")  # 抛出形状异常
    if p0_arr.size > xd.size:  # 待拟合参数多于数据点必然欠定
        raise ValidationError(f"待拟合参数个数 {p0_arr.size} 超过数据点数 {xd.size}，问题欠定，无法唯一确定参数")  # 抛出欠定异常
    if sigma is not None:  # 可选观测标准差
        sd = as_array(np.atleast_1d(sigma), "sigma")  # 校验标准差
        if np.any(sd <= 0):  # 标准差必须为正
            raise ValidationError("sigma 必须全为正数")  # 抛出参数异常
    else:  # 未给标准差
        sd = None  # 保持 None 走等权最小二乘
    keyword = {}  # 组织可选参数
    if maxfev is not None:  # 限制函数调用次数
        if not isinstance(maxfev, int) or maxfev <= 0:  # 校验正整数
            raise ValidationError(f"maxfev 必须为正整数，实际为 {maxfev!r}")  # 抛出参数异常
        keyword["maxfev"] = maxfev  # 写入选项
    with warnings.catch_warnings():  # 屏蔽并自行处理协方差奇异告警
        warnings.simplefilter("ignore")  # 改为显式检测后报错
        popt, pcov, infodict, mesg, ier = _sp_curve_fit(f, xd, yd, p0=p0_arr, sigma=sd,  # 执行拟合
                                                         full_output=True, **keyword)  # 返回完整诊断
    if ier not in (1, 2, 3, 4):  # SciPy 收敛码 1–4 视为成功
        raise ConvergenceError(f"curve_fit 未收敛：{mesg}（ier={ier}）")  # 抛出收敛异常
    popt = np.asarray(popt, dtype=np.float64)  # 参数规范为数组
    pcov = np.asarray(pcov, dtype=np.float64)  # 协方差规范为数组
    if not np.all(np.isfinite(pcov)):  # 协方差非有限说明参数不可辨识
        raise ConvergenceError("curve_fit 协方差矩阵奇异（参数不可辨识或数据点不足），请检查模型与初值")  # 抛出收敛异常
    stderr = np.sqrt(np.clip(np.diag(pcov), 0.0, None))  # 参数标准误
    predicted = np.asarray(f(xd, *popt), dtype=np.float64)  # 模型预测值
    if predicted.shape != yd.shape:  # 模型输出形状必须与观测一致
        raise ValidationError(f"模型输出形状 {predicted.shape} 与 ydata 形状 {yd.shape} 不一致")  # 抛出形状异常
    residuals = yd - predicted  # 计算残差
    ss_res = float(residuals @ residuals)  # 残差平方和
    ss_tot = float(((yd - yd.mean()) ** 2).sum())  # 总平方和
    r2 = 1.0 if ss_tot == 0.0 else 1.0 - ss_res / ss_tot  # 决定系数（常值数据记为 1）
    return CurveFitResult(popt, pcov, stderr, residuals, r2, True, str(mesg), int(infodict.get("nfev", 0)))  # 返回拟合结果


def leastsq(func, x0, *, jac=None, tol: float = 1e-8, maxiter: int | None = None) -> OptimizeResult:  # 非线性最小二乘（残差向量形式）
    """最小化残差向量 ``func(x)`` 的平方和，返回 ``OptimizeResult``。

    ``fun`` 字段为 ``0.5·Σ r_i²``（SciPy ``least_squares`` 的 cost 口径），
    ``residual`` 字段保存最终残差向量。未收敛时抛 ``ConvergenceError``。

    >>> r = leastsq(lambda v: np.array([v[0] - 3.0, v[1] + 1.0]), [0.0, 0.0])
    >>> np.allclose(r.x, [3.0, -1.0], atol=1e-6)
    True
    """  # 函数文档字符串
    _check_callable(func, "func")  # 校验残差函数可调用
    start = _check_x0(x0)  # 校验起点
    t = as_float(tol, "tol")  # 校验容差
    if t <= 0:  # 容差必须为正
        raise ValidationError(f"tol 必须为正，实际为 {tol!r}")  # 抛出容差异常
    if maxiter is not None and (not isinstance(maxiter, int) or maxiter <= 0):  # 迭代次数必须为正整数
        raise ValidationError(f"maxiter 必须为正整数，实际为 {maxiter!r}")  # 抛出参数异常

    def _residual(v):  # 包装残差并校验形状有限性
        out = np.asarray(func(v), dtype=np.float64)  # 求值并转数组
        if out.ndim != 1 or out.size == 0:  # 残差必须是一维非空
            raise ValidationError(f"残差函数必须返回非空一维数组，实际形状 {out.shape}")  # 抛出形状异常
        if not np.all(np.isfinite(out)):  # 残差必须有限
            raise ConvergenceError("残差函数出现 NaN 或无穷大")  # 抛出收敛异常
        return out  # 返回规范残差

    ls_kwargs = {"jac": jac} if jac is not None else {}  # 未给雅可比时使用 SciPy 默认 2-point 差分
    res = _sp_least_squares(_residual, start, xtol=t, ftol=t, gtol=t, max_nfev=maxiter, **ls_kwargs)  # 调用 SciPy 信赖域最小二乘
    if not res.success:  # 未成功即报错
        raise ConvergenceError(f"leastsq 未收敛：{res.message}（nfev={res.nfev}，cost={res.cost:.6g}）")  # 抛出收敛异常
    return OptimizeResult(res.x, res.cost, res.success, res.message, int(getattr(res, "njev", 0) or 0),  # 迭代次数用雅可比次数近似
                          res.nfev, res.jac, res.fun)  # 携带梯度与残差
