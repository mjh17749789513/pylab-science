"""反应速率律与 Arrhenius 温度依赖：速率常数、积分式与半衰期。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组与指数运算

from ..core.constants import R  # 导入摩尔气体常数
from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.units import Quantity  # 导入量纲类型
from ..core.validate import as_array, require_nonnegative, require_positive  # 导入校验函数

__all__ = ["arrhenius_rate", "arrhenius_fit", "rate_of_reaction", "integrated_rate_law", "half_life"]  # 公开导出列表


def arrhenius_rate(T, A, Ea):  # 计算 Arrhenius 速率常数
    """按 k = A·exp(-Ea/(RT)) 计算速率常数，支持数组广播。"""  # 函数文档字符串
    t = as_array(T, "T", unit="K")  # 校验并数组化绝对温度
    a = as_array(A, "A")  # 数组化指前因子
    ea = as_array(Ea, "Ea", unit="J/mol")  # 活化能换算为 J/mol
    if np.any(t <= 0) or np.any(a < 0) or np.any(ea < 0):  # 检查物理约束
        raise ValidationError("要求 T > 0、A >= 0 且 Ea >= 0")  # 抛出参数异常
    return a * np.exp(-ea / (R * t))  # 返回速率常数数组或标量


def arrhenius_fit(T, k, *, return_quantity: bool = False):  # 由多点数据拟合 Arrhenius 参数
    """由 (T, k) 数据拟合指前因子 A、活化能 Ea 与 R²。

    遵循 SI 约定：``Ea`` 为**纯数值 J/mol**（与 :func:`arrhenius_rate`
    的 ``Ea`` 默认单位一致；热力学温度 ``T`` 单位为 K）。例如拟合得
    ``Ea = 85227.5`` 表示 85.23 kJ/mol，并非 85227.5 kJ/mol。

    ``return_quantity=True`` 时第二项返回 ``Quantity(Ea, "J/mol")``，
    可用 ``.to("kJ/mol")`` 显式换算，避免量级误读。

    >>> A, Ea, r2 = arrhenius_fit([298.15, 318.15], [0.01, 0.1])  # Ea 单位 J/mol
    """  # 函数文档字符串（明确 SI 单位约定与可选量纲返回）
    t = as_array(T, "T", unit="K")  # 校验温度数组
    kv = as_array(k, "k")  # 校验速率数组
    if t.shape != kv.shape or t.size < 2:  # 检查形状与最少点数
        raise ValidationError("T 与 k 长度须相同且至少包含 2 个点")  # 抛出参数异常
    if np.any(t <= 0) or np.any(kv <= 0):  # 检查正值约束（对数要求）
        raise ValidationError("Arrhenius 拟合要求 T > 0 且 k > 0")  # 抛出范围异常
    inv_t = 1.0 / t  # 计算 1/T
    ln_k = np.log(kv)  # 计算 ln(k)
    slope, intercept = np.polyfit(inv_t, ln_k, 1)  # 线性最小二乘拟合
    pred = slope * inv_t + intercept  # 计算预测值
    ss_res = float(np.sum((ln_k - pred) ** 2))  # 计算残差平方和
    ss_tot = float(np.sum((ln_k - np.mean(ln_k)) ** 2))  # 计算总平方和
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0  # 计算决定系数
    ea = float(-slope * R)  # 活化能（SI 单位 J/mol）
    ea_out = Quantity(ea, "J/mol") if return_quantity else ea  # 按需附加量纲
    return float(np.exp(intercept)), ea_out, r2  # 返回 A、Ea 与 R²


def rate_of_reaction(concentration, k, order: float = 1.0):  # 计算瞬时反应速率
    """按 r = k·c^n 计算消耗速率（正数表示消耗快慢）。"""  # 函数文档字符串
    c = as_array(concentration, "concentration")  # 校验浓度
    kv = require_nonnegative(k, "k")  # 校验速率常数
    n = float(order)  # 转换反应级数
    if np.any(c < 0):  # 检查浓度非负
        raise ValidationError("浓度不能为负")  # 抛出参数异常
    return kv * np.power(c, n)  # 返回速率数组


def integrated_rate_law(c0, k, t, order: float = 1.0):  # 计算积分速率律浓度
    """求 n 级反应在时刻 t 的浓度 c(t)，支持 n=0、1 与一般级数。"""  # 函数文档字符串
    c_init = require_positive(c0, "c0")  # 校验初始浓度
    kv = require_nonnegative(k, "k")  # 校验速率常数
    t_a = as_array(t, "t")  # 校验时间数组
    if np.any(t_a < 0):  # 检查时间非负
        raise ValidationError("时间 t 不能为负")  # 抛出参数异常
    n = float(order)  # 转换级数
    if n == 0:  # 零级反应
        c = c_init - kv * t_a  # 线性衰减
    elif n == 1:  # 一级反应
        c = c_init * np.exp(-kv * t_a)  # 指数衰减
    else:  # 一般级数
        base = c_init ** (1.0 - n) + (n - 1.0) * kv * t_a  # 计算积分式底数
        if np.any(base <= 0):  # 检查反应物已耗尽
            raise ValidationError("反应物在给定时间内已耗尽，浓度无实数解")  # 抛出耗尽异常
        c = np.power(base, 1.0 / (1.0 - n))  # 计算幂律解
    if np.any(c < -1e-12):  # 检查浓度是否跌破零（反应物耗尽）
        raise ValidationError("反应物在给定时间内已耗尽，浓度无物理意义")  # 抛出耗尽异常
    return np.maximum(c, 0.0)  # 返回非负浓度数组


def half_life(c0, k, order: float = 1.0) -> float:  # 计算半衰期
    """返回 0、1、2 级或一般级数反应的半衰期。

    一级反应（order=1）半衰期 t½ = ln2/k 与初始浓度无关，
    此时 ``c0`` 可传 ``None``：``half_life(None, k)``。
    零级与二级及以上反应的半衰期依赖初始浓度，必须给出 ``c0``。

    >>> round(half_life(None, 1.209e-4), 1)    # ¹⁴C 一级衰变，ln2/k ≈ 5733.2 a
    5733.2
    """  # 函数文档字符串
    kv = require_positive(k, "k")  # 校验速率常数
    n = float(order)  # 转换级数
    if n == 1:  # 一级半衰期与初始浓度无关
        return float(np.log(2.0) / kv)  # 返回 ln2/k
    c_init = require_positive(c0, "c0")  # 非一级反应必须提供初始浓度
    if n == 0:  # 零级半衰期
        return c_init / (2.0 * kv)  # 返回 c0/(2k)
    return float((2.0 ** (n - 1.0) - 1.0) / ((n - 1.0) * kv * c_init ** (n - 1.0)))  # 返回一般级数半衰期
