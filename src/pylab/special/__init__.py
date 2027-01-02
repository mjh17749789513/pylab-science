"""特殊函数子包：Bessel J/Y、Legendre、Hermite、Laguerre、Gamma/Beta 与 erf/erfc。

实现说明：底层委托 ``scipy.special``（SciPy 已是核心依赖），对外统一提供
标量/数组双形态入参校验与非有限值拦截，避免直接传入 NaN 或越界定义域时静默返回 nan。
"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import numpy as np  # 导入 NumPy 数值内核
from scipy import special as _sp  # 导入 SciPy 特殊函数实现

from ..core.exceptions import ValidationError  # 导入参数校验异常

__all__ = [  # 公开导出列表
    "bessel_j", "bessel_y",  # 第一类/第二类 Bessel 函数
    "legendre_p", "hermite_h", "laguerre_l",  # 正交多项式
    "gamma", "beta", "erf", "erfc",  # Gamma/Beta 与误差函数
]  # 导出列表结束


def _as_x(x, name: str = "x") -> np.ndarray:  # 校验实变量输入
    """把标量或数组转为有限 float64 数组。"""  # 函数文档字符串
    try:  # 尝试数值化
        arr = np.asarray(x, dtype=np.float64)  # 转换为 float64 数组
    except (TypeError, ValueError) as exc:  # 捕获无法数值化的输入
        raise ValidationError(f"{name} 无法转换为数值数组: {exc}") from exc  # 抛出带参数名异常
    if arr.size == 0:  # 拒绝空数组
        raise ValidationError(f"{name} 不能为空")  # 抛出空输入异常
    if not np.all(np.isfinite(arr)):  # 拒绝 NaN/Inf
        raise ValidationError(f"{name} 包含 NaN 或无穷大")  # 抛出非有限值异常
    return arr  # 返回校验后的数组


def _check_order(n, name: str = "n") -> int:  # 校验阶数
    """校验阶数为非负整数，返回 Python int。"""  # 函数文档字符串
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)):  # 拒绝浮点与布尔
        raise ValidationError(f"{name} 必须为非负整数，实际为 {n!r}")  # 抛出类型异常
    if int(n) < 0:  # 拒绝负阶数
        raise ValidationError(f"{name} 必须为非负整数，实际为 {n!r}")  # 抛出取值异常
    return int(n)  # 返回规范化整数


def _out(result, x):  # 统一标量/数组返回形态
    """标量输入返回 float，数组输入返回 ndarray。"""  # 函数文档字符串
    if np.ndim(x) == 0:  # 输入为标量
        return float(result)  # 返回 Python float
    return np.asarray(result, dtype=np.float64)  # 返回 float64 数组


def bessel_j(n: int, x):  # 第一类 Bessel 函数 J_n(x)
    """第一类 Bessel 函数 J_n(x)，n 为非负整数阶，x 可为标量或数组。

    整数阶下 J_n 对负 x 有定义（J_n(−x) = (−1)^n J_n(x)），因此不限制 x 的符号。

    >>> bessel_j(0, 0.0)              # J_0(0) = 1
    1.0
    """  # 函数文档字符串
    order = _check_order(n, "n")  # 校验阶数
    arr = _as_x(x, "x")  # 校验自变量
    return _out(_sp.jv(order, arr), x)  # 委托 SciPy 并还原返回形态


def bessel_y(n: int, x):  # 第二类 Bessel 函数 Y_n(x)
    """第二类 Bessel 函数（Neumann 函数）Y_n(x)，要求 n 为非负整数且 x > 0。

    实数阶下 Y_n 仅在 x > 0 有定义；传入非正实数值会抛 ``ValidationError``
    而不是静默返回 NaN。

    >>> round(bessel_j(0, 1.0) * bessel_y(1, 1.0) - bessel_j(1, 1.0) * bessel_y(0, 1.0), 6)  # Wronskian J0·Y1 − J1·Y0 = −2/(πx)
    -0.63662
    """  # 函数文档字符串
    order = _check_order(n, "n")  # 校验阶数
    arr = _as_x(x, "x")  # 校验自变量
    if np.any(arr <= 0):  # 实数阶 Y_n 定义域为 x > 0
        raise ValidationError("bessel_y 要求自变量 x > 0（实数阶下 x ≤ 0 无定义）")  # 抛出定义域异常
    return _out(_sp.yv(order, arr), x)  # 委托 SciPy 并还原返回形态


def legendre_p(n: int, x, m: int = 0):  # Legendre 多项式/连带函数
    """Legendre 多项式 P_n(x)（``m=0``）或连带 Legendre 函数 P_n^m(x)（``m>0``）。

    约定：``m > 0`` 时与 SciPy 一致，包含 Condon–Shortley 相位 (−1)^m，且要求 |x| ≤ 1；
    ``m = 0`` 时 P_n(x) 为多项式，x 可在全实轴取值。

    >>> legendre_p(2, 0.5)            # (3x² − 1)/2 = −0.125
    -0.125
    >>> round(legendre_p(1, 0.5, 1), 6)   # P_1^1(x) = −√(1 − x²)
    -0.866025
    """  # 函数文档字符串
    order = _check_order(n, "n")  # 校验次数
    degree_m = _check_order(m, "m")  # 校验伴随阶
    if degree_m > order:  # 伴随阶不得超过次数
        raise ValidationError(f"m 必须满足 0 ≤ m ≤ n，实际 n={n}, m={m}")  # 抛出取值异常
    arr = _as_x(x, "x")  # 校验自变量
    if degree_m == 0:  # 普通 Legendre 多项式
        return _out(_sp.eval_legendre(order, arr), x)  # 直接求值
    if np.any(np.abs(arr) > 1.0):  # 连带函数定义域限制
        raise ValidationError("legendre_p 在 m > 0 时要求 |x| ≤ 1")  # 抛出定义域异常
    return _out(_sp.lpmv(degree_m, order, arr), x)  # 含 Condon–Shortley 相位


def hermite_h(n: int, x):  # 物理学家 Hermite 多项式
    """物理学家 Hermite 多项式 H_n(x)，满足 H_0=1、H_1=2x、H_2=4x²−2。

    >>> round(hermite_h(3, 1.0), 12)  # 8x³ − 12x
    -4.0
    """  # 函数文档字符串
    order = _check_order(n, "n")  # 校验次数
    arr = _as_x(x, "x")  # 校验自变量
    return _out(_sp.eval_hermite(order, arr), x)  # 物理学家约定 H_n


def laguerre_l(n: int, x, alpha: float = 0.0):  # （广义）Laguerre 多项式
    """（广义）Laguerre 多项式 L_n^{(α)}(x)，``alpha=0`` 时即普通 Laguerre 多项式。

    α 须满足 α > −1（广义 Laguerre 的正交性条件）。

    >>> laguerre_l(2, 0.5)            # 1 − 2x + x²/2 = 0.125
    0.125
    """  # 函数文档字符串
    order = _check_order(n, "n")  # 校验次数
    arr = _as_x(x, "x")  # 校验自变量
    a = float(alpha)  # 转换为浮点参数
    if not np.isfinite(a) or a <= -1.0:  # 校验 α 定义域
        raise ValidationError(f"alpha 必须为有限数且大于 -1，实际为 {alpha!r}")  # 抛出参数异常
    return _out(_sp.eval_genlaguerre(order, a, arr), x)  # 广义 Laguerre 求值


def gamma(x):  # Gamma 函数
    """Gamma 函数 Γ(x)，满足 Γ(n+1) = n!；x 为非正整数（极点）时抛 ``ValidationError``。

    >>> round(gamma(0.5), 6)          # √π
    1.772454
    """  # 函数文档字符串
    arr = _as_x(x, "x")  # 校验自变量
    is_pole = (arr <= 0) & (np.floor(arr) == arr)  # 非正整数为极点
    if np.any(is_pole):  # 命中极点
        raise ValidationError("gamma 在非正整数处有极点（x ≤ 0 且为整数）")  # 抛出定义域异常
    result = _sp.gamma(arr)  # 委托 SciPy 求值
    if not np.all(np.isfinite(result)):  # 溢出拦截（如 Γ(200) 超双精度上限）
        raise ValidationError("gamma 结果溢出双精度范围，请改用对数形式 lgamma")  # 抛出发散异常
    return _out(result, x)  # 还原返回形态


def beta(a: float, b: float) -> float:  # Beta 函数
    """Beta 函数 B(a, b) = Γ(a)Γ(b)/Γ(a+b)，要求 a > 0 且 b > 0。

    >>> round(beta(2.0, 3.0), 6)      # 1!2!/4! = 1/12
    0.083333
    """  # 函数文档字符串
    aa, bb = float(a), float(b)  # 转为浮点标量
    if not (np.isfinite(aa) and np.isfinite(bb)):  # 校验有限性
        raise ValidationError("beta 的 a、b 必须为有限数")  # 抛出参数异常
    if aa <= 0.0 or bb <= 0.0:  # 积分定义要求正参数
        raise ValidationError(f"beta 要求 a > 0 且 b > 0，实际 a={a!r}, b={b!r}")  # 抛出参数异常
    return float(_sp.beta(aa, bb))  # 返回标量结果


def erf(x):  # 误差函数
    """误差函数 erf(x) = (2/√π)∫₀ˣ e^(−t²) dt，值域 [−1, 1]。

    >>> round(erf(0.0), 12)
    0.0
    """  # 函数文档字符串
    arr = _as_x(x, "x")  # 校验自变量
    return _out(_sp.erf(arr), x)  # 委托 SciPy 求值


def erfc(x):  # 互补误差函数
    """互补误差函数 erfc(x) = 1 − erf(x)，大 x 下不会因相减损失精度。

    >>> round(erf(1.0) + erfc(1.0), 12)
    1.0
    """  # 函数文档字符串
    arr = _as_x(x, "x")  # 校验自变量
    return _out(_sp.erfc(arr), x)  # 委托 SciPy 求值
