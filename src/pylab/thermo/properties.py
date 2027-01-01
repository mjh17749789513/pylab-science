"""物性估算工具：范德华常数、对比参数与理想气体密度。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 支持数组运算

from ..core.constants import R  # 导入摩尔气体常数
from ..core.exceptions import ValidationError  # 导入校验异常
from ..core.validate import as_array, require_positive  # 导入校验函数

__all__ = ["van_der_waals_constants", "reduced_properties", "ideal_gas_density"]  # 公开导出列表


def van_der_waals_constants(Tc, Pc):  # 由临界参数估算范德华常数
    """按 a=27R²Tc²/(64Pc)、b=RTc/(8Pc) 估算范德华参数。"""  # 函数文档字符串
    tc = require_positive(Tc, "Tc", unit="K")  # 临界温度换算为 K
    pc = require_positive(Pc, "Pc", unit="Pa")  # 临界压强换算为 Pa
    a = 27.0 * R ** 2 * tc ** 2 / (64.0 * pc)  # 计算吸引力参数 a
    b = R * tc / (8.0 * pc)  # 计算排除体积参数 b
    return a, b  # 返回参数元组


def reduced_properties(T, P, Tc, Pc):  # 计算对比温度与对比压强
    """返回无量纲对比温度 Tr = T/Tc 与对比压强 Pr = P/Pc。"""  # 函数文档字符串
    t = require_positive(T, "T", unit="K")  # 温度换算为 K
    p = require_positive(P, "P", unit="Pa")  # 压强换算为 Pa
    tc = require_positive(Tc, "Tc", unit="K")  # 临界温度换算为 K
    pc = require_positive(Pc, "Pc", unit="Pa")  # 临界压强换算为 Pa
    return t / tc, p / pc  # 返回对比参数元组


def ideal_gas_density(P, M, T):  # 计算理想气体密度
    """按 ρ = P·M/(R·T) 计算质量密度，返回 kg/m^3。"""  # 函数文档字符串
    p = as_array(P, "P", unit="Pa")  # 压强换算为 Pa
    m = as_array(M, "M", unit="kg/mol")  # 摩尔质量换算为 kg/mol
    t = as_array(T, "T", unit="K")  # 温度换算为 K
    if np.any(p < 0) or np.any(m <= 0) or np.any(t <= 0):  # 检查物理约束
        raise ValidationError("要求 P >= 0、M > 0 且 T > 0")  # 抛出约束异常
    return p * m / (R * t)  # 返回密度数组或标量
