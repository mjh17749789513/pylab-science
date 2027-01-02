"""热化学量、反应热力学与克劳修斯-克拉佩龙方程。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器
import numpy as np  # 导入 NumPy 支持数组计算

from ..core.constants import R  # 导入摩尔气体常数
from ..core.exceptions import ConvergenceError, DataNotFoundError, ValidationError  # 导入收敛、数据与校验异常
from ..core.validate import as_array, as_float, require_positive  # 导入校验函数
from ..data.reference import get_thermo  # 导入内置标准热化学数据查询

__all__ = [  # 声明公开导出列表
    "ReactionResult", "gibbs_energy", "enthalpy_change", "reaction_thermochemistry",  # 热化学核心
    "equilibrium_constant_from_gibbs", "clausius_clapeyron", "entropy_change",  # 平衡与相变
]  # 导出列表结束


@dataclass(frozen=True)  # 定义不可变反应结果类
class ReactionResult:  # 反应热力学结果
    """反应焓、熵、吉布斯自由能、平衡常数（线性域与对数域）与自发性判据。

    单位契约（SI，**不是** kJ/mol）：
      * ``delta_H`` 与 ``delta_G`` 单位为 **J/mol**，例如甲烷燃烧为 −802300 J/mol；
      * ``delta_S`` 单位为 J/(mol·K)；
      * ``K`` 无量纲，``log10_K`` 为常用对数，``spontaneous`` 表示 ΔG < 0；
      * 需要 kJ/mol 时使用便捷属性 ``delta_H_kJ`` / ``delta_G_kJ``（或自行除以 1000）。
    """  # 类文档字符串

    delta_H: float  # 反应焓，单位 J/mol（SI）
    delta_S: float  # 反应熵，单位 J/(mol·K)
    delta_G: float  # 反应吉布斯自由能，单位 J/mol（SI）
    K: float  # 标准平衡常数，无量纲；超出线性域时为 inf 或 0.0
    log10_K: float  # 平衡常数的常用对数，任何量级下均精确
    spontaneous: bool  # 标准状态下是否自发

    @property  # 便捷属性：反应焓换算为 kJ/mol
    def delta_H_kJ(self) -> float:  # 返回 kJ/mol 单位的反应焓
        """反应焓，单位 kJ/mol（= delta_H / 1000）。"""  # 属性文档字符串
        return float(self.delta_H) / 1000.0  # 由 J/mol 换算为 kJ/mol

    @property  # 便捷属性：反应吉布斯自由能换算为 kJ/mol
    def delta_G_kJ(self) -> float:  # 返回 kJ/mol 单位的反应吉布斯自由能
        """反应吉布斯自由能，单位 kJ/mol（= delta_G / 1000）。"""  # 属性文档字符串
        return float(self.delta_G) / 1000.0  # 由 J/mol 换算为 kJ/mol


def gibbs_energy(H, S, T):  # 计算吉布斯自由能
    """按 G = H - T·S 计算吉布斯自由能，返回 J/mol。"""  # 函数文档字符串
    H_a = as_array(H, "H", unit="J/mol")  # 焓换算为 J/mol
    S_a = as_array(S, "S", unit="J/(mol*K)")  # 熵换算为 J/(mol·K)
    T_a = as_array(T, "T", unit="K")  # 温度换算为 K
    if np.any(T_a <= 0):  # 检查绝对温度为正
        raise ValidationError("温度 T 必须大于 0 K")  # 抛出温度异常
    return H_a - T_a * S_a  # 返回吉布斯自由能


def enthalpy_change(Cp, T1, T2):  # 计算显焓变化
    """常热容或函数热容下的 ∫Cp dT，返回 J/mol。"""  # 函数文档字符串
    t1 = require_positive(T1, "T1", unit="K")  # 校验起始温度
    t2 = require_positive(T2, "T2", unit="K")  # 校验终止温度
    if callable(Cp):  # 若热容为温度函数
        from scipy.integrate import quad  # 延迟导入数值积分函数
        val, _ = quad(lambda t: float(as_float(Cp(t), "Cp(t)", unit="J/(mol*K)")), t1, t2, limit=200)  # 数值积分热容
        return val  # 返回积分焓变
    cp = as_float(Cp, "Cp", unit="J/(mol*K)")  # 常数热容换算单位
    if cp < 0:  # 检查热容非负
        raise ValidationError("恒压热容 Cp 不能为负")  # 抛出参数异常
    return cp * (t2 - t1)  # 返回常热容显焓变


def entropy_change(Cp, T1, T2):  # 计算变温熵变
    """常热容或函数热容下的 ∫Cp/T dT，返回 J/(mol·K)。"""  # 函数文档字符串
    t1 = require_positive(T1, "T1", unit="K")  # 校验起始温度
    t2 = require_positive(T2, "T2", unit="K")  # 校验终止温度
    if callable(Cp):  # 若热容为温度函数
        from scipy.integrate import quad  # 延迟导入数值积分函数
        val, _ = quad(lambda t: float(as_float(Cp(t), "Cp(t)", unit="J/(mol*K)")) / t, t1, t2, limit=200)  # 数值积分 Cp/T
        return val  # 返回积分熵变
    cp = as_float(Cp, "Cp", unit="J/(mol*K)")  # 常数热容换算单位
    if cp < 0:  # 检查热容非负
        raise ValidationError("恒压热容 Cp 不能为负")  # 抛出参数异常
    return cp * np.log(t2 / t1)  # 返回常热容熵变


def equilibrium_constant_from_gibbs(delta_G, T):  # 由吉布斯自由能求平衡常数
    """按 K = exp(-ΔG/RT) 计算标准平衡常数。"""  # 函数文档字符串
    dg = as_float(delta_G, "delta_G", unit="J/mol")  # 吉布斯自由能换算为 J/mol
    t = require_positive(T, "T", unit="K")  # 校验温度
    exponent = -dg / (R * t)  # 计算指数项
    if exponent > 700:  # 防止浮点溢出
        raise ConvergenceError("平衡常数过大导致数值溢出，请检查 ΔG 与 T")  # 抛出收敛异常
    return float(np.exp(exponent))  # 返回平衡常数


def reaction_thermochemistry(stoich, T=298.15, *, Hf=None, S=None):  # 计算反应热力学量
    """由化学计量字典与热化学表求 ΔH、ΔS、ΔG、K、log10K 与自发性。

    **单位契约**：内置 ``STANDARD_THERMO`` 表以 kJ/mol 存储生成焓，但本函数返回的
    ``delta_H`` 与 ``delta_G`` 一律为 **J/mol**（已乘 1000 换算到 SI），与
    ``gibbs_energy``、``equilibrium_constant_from_gibbs`` 的入参口径一致；
    需要 kJ/mol 时请用 ``result.delta_H_kJ`` / ``result.delta_G_kJ``。

    平衡常数在对数域计算：|ΔG| 超出线性浮点域（燃烧类反应可达 log10K≈10²~10³）时，
    ``K`` 记为 ``inf`` 或 ``0.0``，``log10_K`` 始终给出精确值，ΔH/ΔS/ΔG 不受影响。

    >>> r = reaction_thermochemistry({"CH4(g)": -1, "O2(g)": -2, "CO2(g)": 1, "H2O(g)": 2})
    >>> round(r.delta_H_kJ, 1), round(r.delta_G_kJ, 1)    # 单位 kJ/mol
    (-802.3, -800.8)
    """  # 函数文档字符串
    if not isinstance(stoich, dict) or not stoich:  # 检查计量字典非空
        raise ValidationError("stoich 必须为非空字典")  # 抛出参数异常
    t = require_positive(T, "T", unit="K")  # 校验反应温度
    hf_table = Hf if Hf is not None else {k: get_thermo(k)[0] for k in stoich}  # 获取生成焓表
    s_table = S if S is not None else {k: get_thermo(k)[1] for k in stoich}  # 获取标准熵表
    dh = 0.0  # 初始化反应焓累加器
    ds = 0.0  # 初始化反应熵累加器
    for species, coeff in stoich.items():  # 遍历各物种与计量系数
        nu = float(coeff)  # 转换为浮点计量系数
        if species not in hf_table or species not in s_table:  # 检查热力学数据完整
            raise DataNotFoundError(f"缺少物种 {species!r} 的热化学数据")  # 抛出数据缺失异常
        dh += nu * float(hf_table[species]) * 1000.0  # 累加生成焓贡献(kJ/mol 转 J/mol)
        ds += nu * float(s_table[species])  # 累加标准熵贡献
    dg = dh - t * ds  # 计算反应吉布斯自由能
    exponent = -dg / (R * t)  # 对数域指数 lnK，任何量级下均有限
    log10_k = float(exponent / np.log(10.0))  # 常用对数 log10K 始终精确
    if exponent > 700.0:  # 超出 exp 线性域上限
        k_eq = float("inf")  # 平衡常数记为无穷大
    elif exponent < -745.0:  # 低于下溢阈值
        k_eq = 0.0  # 平衡常数记为零
    else:  # 线性域内直接计算
        k_eq = float(np.exp(exponent))  # 返回常规平衡常数
    return ReactionResult(dh, ds, dg, k_eq, log10_k, dg < 0)  # 返回结果对象


def clausius_clapeyron(P1, P2, T1, T2):  # 由两点蒸气压求相变焓
    """由克劳修斯-克拉佩龙方程求 ΔHvap（当只给两点）或插值序列。"""  # 函数文档字符串
    p1 = require_positive(P1, "P1", unit="Pa")  # 校验第一点压强
    p2 = require_positive(P2, "P2", unit="Pa")  # 校验第二点压强
    t1 = require_positive(T1, "T1", unit="K")  # 校验第一点温度
    t2 = require_positive(T2, "T2", unit="K")  # 校验第二点温度
    if t1 == t2:  # 两点温度不能相同
        raise ValidationError("T1 与 T2 不能相等")  # 抛出参数异常
    delta_h = R * np.log(p2 / p1) / (1.0 / t1 - 1.0 / t2)  # 由斜率求相变焓
    return float(delta_h)  # 返回相变焓(J/mol)
