"""气体状态方程与压缩因子：所有输入统一换算到 SI 单位。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 支持数组广播

from ..core.constants import R  # 导入摩尔气体常数
from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.validate import as_array  # 导入统一数组校验函数

__all__ = [  # 声明公开导出列表
    "ideal_gas_pressure", "ideal_gas_volume", "compressibility_factor",  # 理想气体与压缩因子
    "van_der_waals_pressure", "peng_robinson_pressure",  # 真实气体状态方程
]  # 导出列表结束


def _positive_array(value, name: str, unit: str) -> np.ndarray:  # 校验严格正的数组参数
    """把输入转为 SI 数组并要求全部元素为正值。"""  # 函数文档字符串
    arr = as_array(value, name, unit=unit)  # 转换单位并校验有限性
    if np.any(arr <= 0):  # 若存在非正元素
        raise ValidationError(f"{name} 必须全部为正值")  # 抛出物理约束异常
    return arr  # 返回合法数组


def ideal_gas_pressure(n, V, T):  # 计算理想气体压强
    """按 P = nRT/V 计算压强，返回 Pa，支持数组广播。"""  # 函数文档字符串
    n_a = _positive_array(n, "n", "mol")  # 物质的量换算为 mol
    V_a = _positive_array(V, "V", "m^3")  # 体积换算为 m^3
    T_a = _positive_array(T, "T", "K")  # 温度换算为 K
    return n_a * R * T_a / V_a  # 返回理想气体压强数组或标量


def ideal_gas_volume(n, P, T):  # 计算理想气体体积
    """按 V = nRT/P 计算体积，返回 m^3。"""  # 函数文档字符串
    n_a = _positive_array(n, "n", "mol")  # 物质的量换算为 mol
    P_a = _positive_array(P, "P", "Pa")  # 压强换算为 Pa
    T_a = _positive_array(T, "T", "K")  # 温度换算为 K
    return n_a * R * T_a / P_a  # 返回理想气体体积数组或标量


def compressibility_factor(P, V_m, T):  # 计算压缩因子
    """按 Z = P·V_m/(RT) 计算无量纲压缩因子。"""  # 函数文档字符串
    P_a = _positive_array(P, "P", "Pa")  # 压强换算为 Pa
    V_a = _positive_array(V_m, "V_m", "m^3/mol")  # 摩尔体积换算为 m^3/mol
    T_a = _positive_array(T, "T", "K")  # 温度换算为 K
    return P_a * V_a / (R * T_a)  # 返回压缩因子


def van_der_waals_pressure(n, V, T, a, b):  # 计算范德华方程压强
    """按 P = nRT/(V-nb) - a·n²/V² 计算压强，返回 Pa。"""  # 函数文档字符串
    n_a = _positive_array(n, "n", "mol")  # 物质的量换算为 mol
    V_a = _positive_array(V, "V", "m^3")  # 体积换算为 m^3
    T_a = _positive_array(T, "T", "K")  # 温度换算为 K
    a_a = as_array(a, "a", unit="Pa*m^6/mol^2")  # 吸引力参数换算为 SI
    b_a = as_array(b, "b", unit="m^3/mol")  # 排除体积参数换算为 SI
    if np.any(a_a < 0) or np.any(b_a < 0):  # 检查参数非负性
        raise ValidationError("范德华参数 a 与 b 不能为负")  # 抛出参数异常
    if np.any(V_a <= n_a * b_a):  # 检查体积必须大于排除体积
        raise ValidationError("体积 V 必须大于 n*b")  # 抛出物理约束异常
    return n_a * R * T_a / (V_a - n_a * b_a) - a_a * n_a ** 2 / V_a ** 2  # 返回范德华压强


def peng_robinson_pressure(n, V, T, Tc, Pc, omega=0.0):  # 计算 Peng-Robinson 压强
    """按 Peng-Robinson 立方状态方程计算压强，返回 Pa。"""  # 函数文档字符串
    n_a = _positive_array(n, "n", "mol")  # 物质的量换算为 mol
    V_a = _positive_array(V, "V", "m^3")  # 体积换算为 m^3
    T_a = _positive_array(T, "T", "K")  # 温度换算为 K
    Tc_a = _positive_array(Tc, "Tc", "K")  # 临界温度换算为 K
    Pc_a = _positive_array(Pc, "Pc", "Pa")  # 临界压强换算为 Pa
    w_a = as_array(omega, "omega")  # 偏心因子为无量纲
    if np.any(w_a < -0.5) or np.any(w_a > 1.0):  # 检查偏心因子常规范围
        raise ValidationError("偏心因子 omega 应在 [-0.5, 1.0] 之间")  # 抛出范围异常
    a_c = 0.45724 * R ** 2 * Tc_a ** 2 / Pc_a  # 计算临界吸引力参数
    b = 0.07780 * R * Tc_a / Pc_a  # 计算排除体积参数
    kappa = 0.37464 + 1.54226 * w_a - 0.26992 * w_a ** 2  # 计算偏心修正系数
    alpha = (1.0 + kappa * (1.0 - np.sqrt(T_a / Tc_a))) ** 2  # 计算温度依赖因子
    V_m = V_a / n_a  # 计算摩尔体积
    if np.any(V_m <= b):  # 检查摩尔体积大于 b
        raise ValidationError("摩尔体积必须大于参数 b")  # 抛出物理约束异常
    return R * T_a / (V_m - b) - a_c * alpha / (V_m ** 2 + 2 * b * V_m - b ** 2)  # 返回 PR 方程压强
