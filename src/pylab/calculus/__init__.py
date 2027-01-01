"""数值分析子包：数值微分、数值积分、方程求根与插值。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 数值内核
from scipy.interpolate import CubicSpline  # 导入三次样条插值
from scipy.optimize import brentq, newton  # 导入求根算法

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.validate import as_array  # 导入有限数组转换函数

__all__ = [  # 公开导出列表
    "derivative", "second_derivative", "gradient",  # 数值微分
    "integrate", "integrate_values",  # 数值积分
    "find_root", "newton_root",  # 方程求根
    "interpolate",  # 插值
]  # 导出列表结束


def derivative(f, x, *, dx: float = 1e-6) -> float:  # 一阶数值导数
    """中心差分求 f 在 x 处的一阶导数，精度 O(dx²)。

    >>> derivative(lambda x: x ** 2, 3.0)    # 解析值 6.0
    6.0
    """  # 函数文档字符串
    if dx <= 0:  # 校验步长
        raise ValidationError("dx 必须为正")  # 抛出步长异常
    x = float(x)  # 转换求值点
    return float((f(x + dx) - f(x - dx)) / (2.0 * dx))  # 中心差分公式


def second_derivative(f, x, *, dx: float = 1e-4) -> float:  # 二阶数值导数
    """三点公式求 f 在 x 处的二阶导数，精度 O(dx²)。

    >>> second_derivative(lambda x: x ** 3, 2.0)    # 解析值 12.0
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
