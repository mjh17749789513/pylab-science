"""数值分析子包：数值微分、数值积分（含多维与蒙特卡罗）、方程求根与插值。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器
import warnings  # 导入告警捕获（用于识别积分未收敛）

import numpy as np  # 导入 NumPy 数值内核
from scipy.integrate import IntegrationWarning, dblquad as _sp_dblquad, tplquad as _sp_tplquad  # 导入多维积分（SciPy 原生）
from scipy.interpolate import CubicSpline  # 导入三次样条插值
from scipy.optimize import brentq, newton  # 导入求根算法

from ..core.exceptions import ConvergenceError, ValidationError  # 导入参数校验与收敛异常
from ..core.validate import as_array  # 导入有限数组转换函数

__all__ = [  # 公开导出列表
    "derivative", "second_derivative", "gradient",  # 数值微分
    "integrate", "integrate_values",  # 一维数值积分
    "dblquad", "tplquad", "monte_carlo_integrate", "MonteCarloResult",  # 多维数值积分
    "find_root", "newton_root",  # 方程求根
    "interpolate",  # 插值
]  # 导出列表结束


def derivative(f, x, *, dx: float = 1e-6) -> float:  # 一阶数值导数
    """中心差分求 f 在 x 处的一阶导数，精度 O(dx²)。

    >>> round(derivative(lambda x: x ** 2, 3.0), 5)    # 解析值 6.0
    6.0
    """  # 函数文档字符串
    if dx <= 0:  # 校验步长
        raise ValidationError("dx 必须为正")  # 抛出步长异常
    x = float(x)  # 转换求值点
    return float((f(x + dx) - f(x - dx)) / (2.0 * dx))  # 中心差分公式


def second_derivative(f, x, *, dx: float = 1e-4) -> float:  # 二阶数值导数
    """三点公式求 f 在 x 处的二阶导数，精度 O(dx²)。

    >>> round(second_derivative(lambda x: x ** 3, 2.0), 5)    # 解析值 12.0
    12.0
    """  # 函数文档字符串
    if dx <= 0:  # 校验步长
        raise ValidationError("dx 必须为正")  # 抛出步长异常
    x = float(x)  # 转换求值点
    return float((f(x + dx) - 2.0 * f(x) + f(x - dx)) / (dx * dx))  # 三点二阶差分


def gradient(y, x=None, *, dx: float = 1.0) -> np.ndarray:  # 数组梯度
    """对采样数组求梯度（np.gradient 二阶精度中心差分）。"""  # 函数文档字符串
    arr = as_array(y, "y")  # 校验采样数组
    if arr.ndim != 1 or arr.size < 2:  # 校验形状
        raise ValidationError("y 必须为长度不小于 2 的一维数组")  # 抛出形状异常
    if x is not None:  # 若给定坐标
        coords = as_array(np.asarray(x, dtype=np.float64), "x")  # 校验坐标
        if coords.shape != arr.shape or np.any(np.diff(coords) <= 0):  # 校验形状与升序
            raise ValidationError("x 必须与 y 等长且严格升序")  # 抛出坐标异常
        return np.gradient(arr, coords, edge_order=2)  # 按坐标求梯度（端点二阶精度）
    if dx <= 0:  # 校验均匀步长
        raise ValidationError("dx 必须为正")  # 抛出步长异常
    return np.gradient(arr, dx, edge_order=2)  # 按均匀步长求梯度（端点二阶精度）


def integrate(f, a: float, b: float, *, n: int = 1000, method: str = "simpson") -> float:  # 函数积分
    """在 [a, b] 上对函数 f 数值积分。

    method 可选 ``"simpson"``（默认，四阶精度，n 取偶数）或
    ``"trapz"``（二阶精度）。

    >>> integrate(lambda x: x ** 2, 0.0, 1.0)    # 解析值 1/3
    0.333...
    """  # 函数文档字符串
    methods = {"simpson", "trapz"}  # 支持的方法
    if method not in methods:  # 校验方法名
        raise ValidationError("method 必须为 'simpson' 或 'trapz'")  # 抛出方法异常
    if not (np.isfinite(a) and np.isfinite(b)):  # 校验端点
        raise ValidationError("积分端点必须有限")  # 抛出端点异常
    if b < a:  # 处理反向区间
        a, b = float(b), float(a)  # 交换端点
        return -_integrate_grid(f, a, b, n, method)  # 返回负值
    return _integrate_grid(f, float(a), float(b), n, method)  # 正向积分


def _integrate_grid(f, a: float, b: float, n: int, method: str) -> float:  # 网格积分内部实现
    """在 [a, b] 均匀网格上按指定方法积分。"""  # 函数文档字符串
    if not isinstance(n, int) or n < 2:  # 校验点数
        raise ValidationError("n 必须为不小于 2 的整数")  # 抛出点数异常
    xs = np.linspace(a, b, n)  # 均匀网格
    ys = np.asarray([f(float(x)) for x in xs], dtype=np.float64)  # 采样
    if not np.all(np.isfinite(ys)):  # 检查有限性
        raise ValidationError("被积函数在区间内出现 NaN 或无穷大")  # 抛出采样异常
    if method == "simpson":  # 辛普森公式
        if n % 2 == 0:  # Simpson 要求偶数子区间
            xs = np.linspace(a, b, n + 1)  # 补一个点
            ys = np.asarray([f(float(x)) for x in xs], dtype=np.float64)  # 重新采样
        from scipy.integrate import simpson  # 延迟导入
        return float(simpson(ys, x=xs))  # 返回积分值
    return float(np.trapezoid(ys, xs))  # 梯形公式返回


def integrate_values(y, x=None, *, dx: float = 1.0, method: str = "simpson") -> float:  # 数组积分
    """对离散采样数组数值积分（给定 x 或均匀步长 dx）。"""  # 函数文档字符串
    arr = as_array(y, "y")  # 校验采样数组
    if arr.ndim != 1 or arr.size < 2:  # 校验形状
        raise ValidationError("y 必须为长度不小于 2 的一维数组")  # 抛出形状异常
    if method not in {"simpson", "trapz"}:  # 校验方法名
        raise ValidationError("method 必须为 'simpson' 或 'trapz'")  # 抛出方法异常
    if x is not None:  # 给定坐标
        coords = as_array(np.asarray(x, dtype=np.float64), "x")  # 校验坐标
        if coords.shape != arr.shape or np.any(np.diff(coords) <= 0):  # 校验形状升序
            raise ValidationError("x 必须与 y 等长且严格升序")  # 抛出坐标异常
        if method == "simpson":  # Simpson 路径
            from scipy.integrate import simpson  # 延迟导入
            return float(simpson(arr, x=coords))  # 返回积分值
        return float(np.trapezoid(arr, coords))  # 梯形路径
    if dx <= 0:  # 校验步长
        raise ValidationError("dx 必须为正")  # 抛出步长异常
    if method == "simpson":  # Simpson 路径
        from scipy.integrate import simpson  # 延迟导入
        return float(simpson(arr, dx=dx))  # 返回积分值
    return float(np.trapezoid(arr, dx=dx))  # 梯形路径


@dataclass(frozen=True)  # 定义不可变蒙特卡罗积分结果
class MonteCarloResult:  # 蒙特卡罗积分结果
    """蒙特卡罗积分估计值、标准误、样本数与维数。"""  # 类文档字符串

    value: float  # 积分估计值
    error: float  # 标准误（= 体积 × 样本标准差 / √n）
    n: int  # 总样本数
    dim: int  # 积分维数


def _as_limit(fn, name: str):  # 把常数或回调统一为积分限回调
    """积分限既可为常数也可为回调（回调arity 由 SciPy 决定，如 gfun(x)、qfun(x, y)）。"""  # 函数文档字符串
    if callable(fn):  # 回调原样返回
        return fn  # 使用用户回调
    if isinstance(fn, (int, float, np.number)) and not isinstance(fn, bool):  # 常数包成常值回调
        c = float(fn)  # 固化常数
        return lambda *args: c  # 返回接受任意参数个数的常值函数
    raise ValidationError(f"{name} 必须为常数或可调用对象，实际为 {type(fn).__name__}")  # 抛出类型异常


def _check_quad_tol(epsabs, epsrel):  # 校验积分容差
    """校验 epsabs 与 epsrel 为正有限数。"""  # 函数文档字符串
    a = float(epsabs)  # 绝对误差容限
    r = float(epsrel)  # 相对误差容限
    if not (np.isfinite(a) and a > 0):  # 绝对容差必须为正有限数
        raise ValidationError(f"epsabs 必须为正有限数，实际为 {epsabs!r}")  # 抛出容差异常
    if not (np.isfinite(r) and r > 0):  # 相对容差必须为正有限数
        raise ValidationError(f"epsrel 必须为正有限数，实际为 {epsrel!r}")  # 抛出容差异常
    return a, r  # 返回校验后的容差


def _wrap_quad(call, name: str) -> float:  # 执行 SciPy 多维积分并统一异常
    """调用 SciPy 积分器，未收敛或结果非有限时抛 ConvergenceError。"""  # 函数文档字符串
    with warnings.catch_warnings(record=True) as caught:  # 捕获积分告警
        warnings.simplefilter("always", IntegrationWarning)  # 仅关心积分未收敛告警
        value, abserr = call()  # 执行积分，得到估计值与误差上界
    for item in caught:  # 检查是否出现积分告警
        if issubclass(item.category, IntegrationWarning):  # 未收敛告警
            raise ConvergenceError(f"{name} 未收敛：{item.message}")  # 抛出收敛异常
    value = float(value)  # 规范为标量
    if not np.isfinite(value):  # 结果必须有限
        raise ConvergenceError(f"{name} 结果非有限（{value!r}），请检查被积函数与积分区间")  # 抛出收敛异常
    return value  # 返回积分值


def dblquad(func, a, b, gfun, hfun, *, epsabs: float = 1e-8, epsrel: float = 1e-8) -> float:  # 二重积分
    """计算二重积分 ∫_a^b dx ∫_{gfun(x)}^{hfun(x)} func(y, x) dy。

    参数顺序与 SciPy 一致：``func(y, x)``，即内层积分变量在前。``gfun`` / ``hfun``
    可为常数或 ``x`` 的回调；未收敛或结果非有限时抛 ``ConvergenceError``。

    >>> round(dblquad(lambda y, x: x * y, 0.0, 1.0, 0.0, lambda x: x), 8)   # ∫₀¹ x·(x²/2) dx = 1/8
    0.125
    """  # 函数文档字符串
    if not callable(func):  # 被积函数必须可调用
        raise ValidationError("func 必须为可调用对象")  # 抛出类型异常
    ea, er = _check_quad_tol(epsabs, epsrel)  # 校验容差
    lo, hi = _as_limit(gfun, "gfun"), _as_limit(hfun, "hfun")  # 规范化积分限
    return _wrap_quad(lambda: _sp_dblquad(func, float(a), float(b), lo, hi, epsabs=ea, epsrel=er), "dblquad")  # 委托 SciPy


def tplquad(func, a, b, gfun, hfun, qfun, rfun, *, epsabs: float = 1e-8, epsrel: float = 1e-8) -> float:  # 三重积分
    """计算三重积分 ∫_a^b dx ∫_{gfun(x)}^{hfun(x)} dy ∫_{qfun(x,y)}^{rfun(x,y)} func(z, y, x) dz。

    参数顺序与 SciPy 一致：``func(z, y, x)``；未收敛或结果非有限时抛 ``ConvergenceError``。

    >>> round(tplquad(lambda z, y, x: 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0), 8)   # 单位立方体体积
    1.0
    """  # 函数文档字符串
    if not callable(func):  # 被积函数必须可调用
        raise ValidationError("func 必须为可调用对象")  # 抛出类型异常
    ea, er = _check_quad_tol(epsabs, epsrel)  # 校验容差
    limits = [_as_limit(fn, name) for fn, name in ((gfun, "gfun"), (hfun, "hfun"), (qfun, "qfun"), (rfun, "rfun"))]  # 规范化四个积分限
    return _wrap_quad(lambda: _sp_tplquad(func, float(a), float(b), limits[0], limits[1], limits[2], limits[3], epsabs=ea, epsrel=er), "tplquad")  # 委托 SciPy


def monte_carlo_integrate(func, bounds, *, n: int = 100_000, seed: int | None = None) -> MonteCarloResult:  # 蒙特卡罗积分
    """在矩形区域 ``bounds`` 上用均匀随机采样估计多重积分。

    ``bounds`` 为 ``[(lo_1, hi_1), ..., (lo_d, hi_d)]``，维数可为任意正整数。
    被积函数应接受形状 ``(k, d)`` 的样本矩阵（每行一个点）并返回长度 ``k`` 的数组；
    若只支持逐点调用 ``func(point)``，会自动退回逐点求值（较慢）。结果带标准误估计，
    使用固定 ``seed`` 可复现。

    >>> r = monte_carlo_integrate(lambda p: p[:, 0] ** 2, [(0.0, 1.0)], n=200_000, seed=1)
    >>> abs(r.value - 1.0 / 3.0) < 5 * r.error        # 估计在标准误 5 倍内命中 1/3
    True
    """  # 函数文档字符串
    if not callable(func):  # 被积函数必须可调用
        raise ValidationError("func 必须为可调用对象")  # 抛出类型异常
    if isinstance(bounds, (tuple, list)) and len(bounds) == 2 and all(np.isscalar(v) for v in bounds) and not isinstance(bounds[0], (tuple, list)):  # 允许一维简写 (lo, hi)
        bounds = [bounds]  # 包成区间列表
    try:  # 展开并校验各维区间
        pairs = [(float(lo), float(hi)) for lo, hi in bounds]  # 逐维解析
    except (TypeError, ValueError) as exc:  # 结构不合法
        raise ValidationError("bounds 必须为 [(lo, hi), ...] 形式的区间序列") from exc  # 抛出格式异常
    if not pairs:  # 至少一维
        raise ValidationError("bounds 不能为空")  # 抛出空输入异常
    for lo, hi in pairs:  # 逐维检查有限性与方向
        if not (np.isfinite(lo) and np.isfinite(hi)):  # 端点必须有限
            raise ValidationError(f"bounds 端点必须有限，实际为 {(lo, hi)!r}")  # 抛出区间异常
        if hi <= lo:  # 区间必须正向
            raise ValidationError(f"bounds 每维必须满足 lo < hi，实际为 {(lo, hi)!r}")  # 抛出方向异常
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:  # 样本数至少 2
        raise ValidationError(f"n 必须为不小于 2 的整数，实际为 {n!r}")  # 抛出样本数异常
    dim = len(pairs)  # 积分维数
    lows = np.array([p[0] for p in pairs], dtype=np.float64)  # 各维下限
    highs = np.array([p[1] for p in pairs], dtype=np.float64)  # 各维上限
    volume = float(np.prod(highs - lows))  # 采样区域体积
    rng = np.random.default_rng(seed)  # 随机数发生器（固定种子可复现）
    chunk = min(n, 50_000)  # 分块大小，限制单次内存占用
    total = 0.0  # 样本和
    total_sq = 0.0  # 样本平方和

    def _eval(points):  # 先尝试向量化调用，失败则退回逐点调用
        try:  # 向量化路径
            out = np.asarray(func(points), dtype=np.float64).reshape(-1)  # 求值并展平
            if out.size == points.shape[0]:  # 长度匹配才可采用
                return out  # 返回向量化结果
        except Exception:  # 向量化调用失败（例如函数只支持单点）
            pass  # 转入逐点回退
        return np.asarray([func(p) for p in points], dtype=np.float64)  # 逐点求值

    remaining = n  # 剩余样本数
    while remaining > 0:  # 分块采样
        k = min(chunk, remaining)  # 本块样本数
        pts = lows + (highs - lows) * rng.random((k, dim))  # 均匀采样点
        vals = _eval(pts)  # 被积函数值
        if vals.shape != (k,):  # 逐点回退也要保证长度一致
            raise ValidationError(f"被积函数返回形状 {vals.shape} 与样本数 ({k},) 不符")  # 抛出形状异常
        if not np.all(np.isfinite(vals)):  # 非有限函数值
            raise ConvergenceError("被积函数在采样点出现 NaN 或无穷大")  # 抛出收敛异常
        total += float(vals.sum())  # 累加样本和
        total_sq += float((vals * vals).sum())  # 累加平方和
        remaining -= k  # 更新剩余样本数
    mean = total / n  # 样本均值
    var = max((total_sq - n * mean * mean) / (n - 1), 0.0)  # 无偏样本方差（裁剪负舍入）
    value = volume * mean  # 积分估计值
    error = volume * float(np.sqrt(var / n))  # 标准误
    return MonteCarloResult(float(value), float(error), int(n), int(dim))  # 返回结果对象


def find_root(f, a: float, b: float, *, xtol: float = 2e-12) -> float:  # 布尔丹诺求根
    """在 [a, b] 上用 Brentq 方法求 f 的根（要求 f(a)·f(b) < 0）。

    >>> find_root(lambda x: x ** 2 - 2, 0.0, 2.0)    # √2
    1.414...
    """  # 函数文档字符串
    fa, fb = f(float(a)), f(float(b))  # 端点函数值
    if not (np.isfinite(fa) and np.isfinite(fb)):  # 检查有限性
        raise ValidationError("端点函数值必须有限")  # 抛出端点异常
    if fa * fb > 0:  # 检查变号条件
        raise ValidationError("f(a) 与 f(b) 必须变号（异号）才能保证区间内有根")  # 抛出区间异常
    return float(brentq(f, float(a), float(b), xtol=xtol))  # Brentq 求根


def newton_root(f, x0: float, fprime=None, *, tol: float = 1e-10, maxiter: int = 100) -> float:  # 牛顿迭代求根
    """牛顿迭代（fprime 省略时用割线法）求 f 在 x0 附近的根。"""  # 函数文档字符串
    return float(newton(f, float(x0), fprime=fprime, tol=tol, maxiter=maxiter))  # 委托 scipy


def interpolate(x, y, x_new, method: str = "cubic") -> np.ndarray:  # 插值
    """对离散数据插值。method 可选 ``"cubic"``（三次样条，默认）、
    ``"linear"``（线性）。

    返回与 ``x_new`` 等长的插值数组；``x_new`` 超出 [x0, xn] 时按
    端点值外推（linear）或样条自然外推（cubic）。
    """  # 函数文档字符串
    if method not in {"cubic", "linear"}:  # 校验方法名
        raise ValidationError("method 必须为 'cubic' 或 'linear'")  # 抛出方法异常
    xs = as_array(np.asarray(x, dtype=np.float64), "x")  # 校验节点
    ys = as_array(np.asarray(y, dtype=np.float64), "y")  # 校验函数值
    if xs.ndim != 1 or ys.shape != xs.shape or xs.size < 2:  # 校验形状
        raise ValidationError("x 与 y 必须为等长（长度不小于 2）的一维数组")  # 抛出形状异常
    if np.any(np.diff(xs) <= 0):  # 校验节点升序
        raise ValidationError("x 必须严格升序")  # 抛出节点异常
    new_pts = as_array(np.asarray(x_new, dtype=np.float64), "x_new")  # 校验目标点
    if method == "cubic":  # 三次样条
        return CubicSpline(xs, ys)(new_pts)  # 样条求值
    return np.interp(new_pts, xs, ys)  # 线性插值
