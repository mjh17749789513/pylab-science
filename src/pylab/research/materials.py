"""面向多物质的通用物理化学估算模型：晶体、溶液、相变与输运性质。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import math  # 导入标准数学库用于晶胞体积三角函数与指数运算

from ..core.constants import N_A, R, e, epsilon_0  # 导入阿伏伽德罗常数、气体常数、基本电荷与真空介电常数
from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据缺失与参数校验异常
from ..core.units import to_si_value  # 导入单位归一化函数
from ..core.validate import as_float, require_nonnegative, require_positive  # 导入标量转换与正性校验函数

__all__ = [  # 声明公开导出列表
    "crystal_density", "born_lande_lattice_energy", "kapustinskii_lattice_energy",  # 晶体与晶格模型
    "rackett_liquid_density", "calibrate_vant_hoff", "vant_hoff_solubility",  # 液体密度与溶解度模型
    "arrhenius_viscosity", "calibrate_arrhenius_viscosity",  # 输运性质模型
    "dulong_petit_heat_capacity", "reaction_enthalpy_entropy",  # 热容与反应热力学模型
    "thermal_decomposition_temperature", "ideal_solution_density", "oxidation_number",  # 分解、溶液与氧化态模型
]  # 导出列表结束


def crystal_density(molar_mass, a=None, c=None, Z=1.0, *, b=None, alpha=90.0, beta=90.0, gamma=90.0, cell_volume=None):  # 由晶胞参数计算晶体 X 射线密度
    """按 ρ = Z·M/(N_A·V_cell) 计算晶体 X 射线密度，SI 单位 kg/m^3。

    晶胞体积可由以下三种方式之一给出（优先级从高到低）：
    - ``cell_volume``：直接给出晶胞体积（m^3，可传 Quantity），此时不得再给 ``a``/``b``/``c``；
    - ``a``、``b``、``c`` 与 ``alpha``、``beta``、``gamma``：任意晶系（三斜/单斜/正交/六方）通用公式
      V = a·b·c·√(1 − cos²α − cos²β − cos²γ + 2·cosα·cosβ·cosγ)，轴长默认按 m、角度按度；
    - 仅 ``a``（立方）或 ``a`` 与 ``c``（四方/六方）：沿用简化公式 V = a³ 或 V = a²·c。
    """
    m = require_positive(molar_mass, "molar_mass", unit="kg/mol")  # 摩尔质量换算为 kg/mol
    z = require_positive(Z, "Z")  # 校验晶胞化学式数 Z 为正
    if cell_volume is not None:  # 优先使用直接给出的晶胞体积
        if a is not None or b is not None or c is not None:  # 体积与轴长互斥
            raise ValidationError("cell_volume 与 a/b/c 不能同时给出")  # 抛出参数异常
        volume = require_positive(cell_volume, "cell_volume", unit="m^3")  # 晶胞体积换算为 m^3
        return z * m / (N_A * volume)  # 返回 SI 密度 kg/m^3
    if a is None:  # 未给体积也未给 a 轴无法计算
        raise ValidationError("必须给出 a 或 cell_volume")  # 抛出参数异常
    a_m = require_positive(a, "a", unit="m")  # 晶胞边 a 换算为米
    if b is None and c is None:  # 若未给出 b、c 轴（立方晶系）
        volume = a_m ** 3  # 立方晶胞体积 V = a^3
    elif b is None:  # 若只给出 a、c（四方/六方晶系）
        volume = a_m ** 2 * require_positive(c, "c", unit="m")  # 四方晶胞体积 V = a^2·c
    else:  # 一般晶系：a、b、c 与三个晶胞角
        if c is None:  # 给出 b 时 c 也必须给出
            raise ValidationError("给出 b 时必须同时给出 c")  # 抛出参数异常
        b_m = require_positive(b, "b", unit="m")  # 晶胞边 b 换算为米
        c_m = require_positive(c, "c", unit="m")  # 晶胞边 c 换算为米
        ca = math.cos(math.radians(_cell_angle(alpha, "alpha")))  # cos α
        cb = math.cos(math.radians(_cell_angle(beta, "beta")))  # cos β
        cg = math.cos(math.radians(_cell_angle(gamma, "gamma")))  # cos γ
        metric = 1.0 - ca ** 2 - cb ** 2 - cg ** 2 + 2.0 * ca * cb * cg  # 三斜晶胞体积因子
        if metric <= 0.0:  # 体积因子必须为正才有物理意义
            raise ValidationError("晶胞角组合不合法：1 − cos²α − cos²β − cos²γ + 2cosαcosβcosγ 必须大于 0")  # 抛出角度异常
        volume = a_m * b_m * c_m * math.sqrt(metric)  # 通用晶胞体积 V = a·b·c·√metric
    return z * m / (N_A * volume)  # 返回 SI 密度 kg/m^3


def _cell_angle(angle, name: str) -> float:  # 校验晶胞角（度）
    """校验晶胞角在 (0, 180) 度范围内并返回浮点值。"""  # 函数文档字符串
    val = as_float(angle, name)  # 转换为有限标量
    if not 0.0 < val < 180.0:  # 晶胞角必须严格位于 0° 与 180° 之间
        raise ValidationError(f"{name} 必须在 (0, 180) 度范围内，实际为 {val}")  # 抛出角度异常
    return val  # 返回合法角度


def born_lande_lattice_energy(z_plus, z_minus, r0, madelung=1.747565, born_exponent=9.0):  # Born-Landé 晶格能
    """按 U = -N_A·M·|z+z-|e²/(4πε₀r₀)·(1-1/n) 估算离子晶格能，SI 单位 J/mol。"""  # 函数文档字符串
    zp = require_positive(z_plus, "z_plus")  # 校验阳离子电荷数绝对值
    zm = require_positive(z_minus, "z_minus")  # 校验阴离子电荷数绝对值
    r_m = require_positive(r0, "r0", unit="m")  # 最近邻离子间距换算为米
    mad = require_positive(madelung, "madelung")  # 校验 Madelung 常数为正
    n = require_positive(born_exponent, "born_exponent")  # 校验 Born 指数为正
    if n <= 1.0:  # Born 指数必须大于 1 才有物理意义
        raise ValidationError("born_exponent 必须大于 1")  # 抛出指数异常
    coulomb = N_A * mad * zp * zm * e ** 2 / (4.0 * 3.141592653589793 * epsilon_0 * r_m)  # 计算库仑项
    return -coulomb * (1.0 - 1.0 / n)  # 返回含排斥修正的负晶格能 J/mol


def kapustinskii_lattice_energy(n_ions, z_plus, z_minus, r_sum, madelung_const=1.202e5):  # Kapustinskii 晶格能
    """按 U = -K·ν·|z+z-|/(r++r-)·(1-d/(r++r-)) 估算晶格能。"""  # 函数文档字符串
    nu = require_positive(n_ions, "n_ions")  # 校验化学式离子总数
    zp = require_positive(z_plus, "z_plus")  # 校验阳离子电荷数
    zm = require_positive(z_minus, "z_minus")  # 校验阴离子电荷数
    r_pm = require_positive(r_sum, "r_sum", unit="pm")  # 离子半径和换算为皮米
    k_const = require_positive(madelung_const, "madelung_const")  # 校验 Kapustinskii 常数
    if r_pm <= 34.5:  # 半径和必须大于排斥常数 34.5 pm
        raise ValidationError("r_sum 必须大于 34.5 pm")  # 抛出半径异常
    return -k_const * nu * zp * zm / r_pm * (1.0 - 34.5 / r_pm) * 1000.0  # 返回 J/mol 单位晶格能


def rackett_liquid_density(T, Tc, Pc, Z_ra, M):  # Rackett 饱和液体摩尔体积与密度
    """按 V_s = (R·Tc/Pc)·Z_RA^(1+(1-Tr)^(2/7)) 估算饱和液体密度 kg/m^3。"""  # 函数文档字符串
    t = require_positive(T, "T", unit="K")  # 温度换算为开尔文
    tc = require_positive(Tc, "Tc", unit="K")  # 临界温度换算为开尔文
    pc = require_positive(Pc, "Pc", unit="Pa")  # 临界压强换算为帕
    z_ra = require_positive(Z_ra, "Z_ra")  # 校验 Rackett 特征参数
    m = require_positive(M, "M", unit="kg/mol")  # 摩尔质量换算为 kg/mol
    if z_ra >= 1.0:  # Rackett 参数应小于 1
        raise ValidationError("Z_ra 必须小于 1")  # 抛出参数异常
    tr = t / tc  # 计算对比温度
    if tr >= 1.0:  # Rackett 方程仅适用于临界温度以下
        raise ValidationError("T 必须低于 Tc")  # 抛出超临界异常
    vm = (R * tc / pc) * z_ra ** (1.0 + (1.0 - tr) ** (2.0 / 7.0))  # 计算饱和液体摩尔体积
    return m / vm  # 返回密度 kg/m^3


def calibrate_vant_hoff(T1, s1, T2, s2):  # 由两个温度点标定溶解焓
    """由 ln(s2/s1) = -ΔH/R·(1/T2-1/T1) 反解表观溶解焓，返回 J/mol。"""  # 函数文档字符串
    t1 = require_positive(T1, "T1", unit="K")  # 第一温度换算为开尔文
    t2 = require_positive(T2, "T2", unit="K")  # 第二温度换算为开尔文
    v1 = require_positive(s1, "s1")  # 校验第一溶解度为正
    v2 = require_positive(s2, "s2")  # 校验第二溶解度为正
    if t1 == t2:  # 两点温度不能相同
        raise ValidationError("T1 与 T2 不能相等")  # 抛出温度异常
    return R * __import__("math").log(v2 / v1) / (1.0 / t1 - 1.0 / t2)  # 返回表观溶解焓 J/mol


def vant_hoff_solubility(T, T_ref, s_ref, delta_H_sol):  # 由参考点与溶解焓外推溶解度
    """按 van't Hoff 方程计算指定温度下的溶解度，单位与 s_ref 一致。"""  # 函数文档字符串
    t = require_positive(T, "T", unit="K")  # 目标温度换算为开尔文
    t_ref = require_positive(T_ref, "T_ref", unit="K")  # 参考温度换算为开尔文
    s_ref = require_positive(s_ref, "s_ref")  # 校验参考溶解度
    dh = float(to_si_value(delta_H_sol, "J/mol"))  # 溶解焓换算为 J/mol
    return s_ref * __import__("math").exp(-dh / R * (1.0 / t - 1.0 / t_ref))  # 返回外推溶解度


def arrhenius_viscosity(T, A, Ea):  # Arrhenius 动力黏度模型
    """按 η = A·exp(Ea/(R·T)) 估算动力黏度，SI 单位 Pa·s。"""  # 函数文档字符串
    t = require_positive(T, "T", unit="K")  # 温度换算为开尔文
    a = require_positive(A, "A", unit="Pa*s")  # 指前因子换算为 Pa·s
    ea = require_nonnegative(Ea, "Ea", unit="J/mol")  # 校验流动活化能非负
    return a * __import__("math").exp(ea / (R * t))  # 返回动力黏度 Pa·s


def calibrate_arrhenius_viscosity(T1, eta1, T2, eta2):  # 由两点黏度标定 Arrhenius 参数
    """由两温度点的黏度反解 (A, Ea)，Ea 单位为 J/mol。"""  # 函数文档字符串
    t1 = require_positive(T1, "T1", unit="K")  # 第一温度换算为开尔文
    t2 = require_positive(T2, "T2", unit="K")  # 第二温度换算为开尔文
    v1 = require_positive(eta1, "eta1", unit="Pa*s")  # 第一黏度换算为 Pa·s
    v2 = require_positive(eta2, "eta2", unit="Pa*s")  # 第二黏度换算为 Pa·s
    if t1 == t2:  # 两点温度不能相同
        raise ValidationError("T1 与 T2 不能相等")  # 抛出温度异常
    ea = R * __import__("math").log(v1 / v2) / (1.0 / t1 - 1.0 / t2)  # 计算流动活化能
    a = v2 * __import__("math").exp(-ea / (R * t2))  # 计算指前因子
    return a, ea  # 返回参数二元组


def dulong_petit_heat_capacity(n_atoms):  # 杜隆-珀替经典摩尔热容
    """按 C_V = 3·n·R 估算高温经典极限晶格热容，返回 J/(mol·K)。

    适用边界：仅当温度远高于德拜温度时才成立，适用于重原子离子晶体（如 KCl、BaCl2）的室温估算。
    含氢化合物与分子固体/液体（如 NaHCO3、乙酸乙酯）的分子内振动模式、以及过渡金属氧化物
    （如 MnO2）在室温下均未充分激发，直接调用会显著高估热容（实测可由 +38% 至 +105%）。
    """  # 函数文档字符串
    n = require_positive(n_atoms, "n_atoms")  # 校验化学式原子总数
    return 3.0 * n * R  # 返回经典热容上限


def reaction_enthalpy_entropy(stoich, Hf_kJ, S):  # 不计算平衡常数的反应焓与反应熵
    """按化学计量求 ΔrH(J/mol) 与 ΔrS(J/(mol·K))，避免极负 ΔG 引起的 K 溢出。"""  # 函数文档字符串
    if not isinstance(stoich, dict) or not stoich:  # 检查计量字典非空
        raise ValidationError("stoich 必须为非空字典")  # 抛出参数异常
    dh = 0.0  # 初始化反应焓累加器
    ds = 0.0  # 初始化反应熵累加器
    for species, coeff in stoich.items():  # 遍历反应物种
        if species not in Hf_kJ or species not in S:  # 检查热力学数据完整性
            raise DataNotFoundError(f"缺少物种 {species!r} 的热化学数据")  # 抛出数据缺失异常
        nu = float(coeff)  # 读取计量系数
        dh += nu * float(Hf_kJ[species]) * 1000.0  # 累加生成焓贡献并换算为 J/mol
        ds += nu * float(S[species])  # 累加标准熵贡献 J/(mol·K)
    return dh, ds  # 返回反应焓与反应熵


def thermal_decomposition_temperature(stoich, Hf_kJ, S):  # 一阶近似热分解平衡温度
    """在 ΔrG = ΔrH - T·ΔrS = 0 假设下求分解平衡温度 T_eq(K)。"""  # 函数文档字符串
    dh, ds = reaction_enthalpy_entropy(stoich, Hf_kJ, S)  # 计算反应焓与反应熵
    if dh <= 0.0:  # 分解反应需吸热才有正的平衡温度
        raise ValidationError("分解反应 ΔrH 必须大于 0")  # 抛出吸热异常
    if ds <= 0.0:  # 分解反应需有正熵增才有有限平衡温度
        raise ValidationError("分解反应 ΔrS 必须大于 0")  # 抛出熵增异常
    return dh / ds  # 返回平衡温度 T_eq


def ideal_solution_density(w_percent, rho_solute, rho_solvent):  # 体积加和理想溶液密度
    """按 1/ρ = w/ρ_s + (1-w)/ρ_w 估算溶液密度 kg/m^3。"""  # 函数文档字符串
    w = require_nonnegative(w_percent, "w_percent")  # 校验溶质质量分数百分数非负
    if w > 100.0:  # 质量分数不能超过 100%
        raise ValidationError("w_percent 不能超过 100")  # 抛出范围异常
    rs = require_positive(rho_solute, "rho_solute", unit="kg/m^3")  # 溶质密度换算为 kg/m^3
    rw = require_positive(rho_solvent, "rho_solvent", unit="kg/m^3")  # 溶剂密度换算为 kg/m^3
    return 100.0 / (w / rs + (100.0 - w) / rw)  # 返回体积加和密度


def oxidation_number(counts, cation, anion=None, anion_ox=-1.0, *, known_ox=None):  # 由电中性求指定元素氧化数
    """按 Σ(n_i·ox_i)=0 求指定元素的平均氧化数。

    两种用法：
    - 二元体系：``oxidation_number({"Mn": 1, "O": 2}, "Mn", "O", anion_ox=-2.0)`` → ``+4.0``；
    - 多元素体系：用 ``known_ox`` 给出其余元素的氧化数，例如
      ``oxidation_number({"Na": 1, "H": 1, "C": 1, "O": 3}, "C", known_ox={"Na": 1, "H": 1, "O": -2})`` → ``+4.0``。
    未给出 ``known_ox`` 时，除待求元素外的全部元素统一按 ``anion_ox`` 计；给出 ``known_ox`` 后其优先级高于
    ``anion_ox``，且待求元素以外的每个元素都必须有对应项，否则抛出 ``DataNotFoundError``。
    """
    if not isinstance(counts, dict) or not counts:  # 检查元素计数字典非空
        raise ValidationError("counts 必须为非空字典")  # 抛出参数异常
    parsed: dict[str, float] = {}  # 规范化后的元素计数表
    for element, amount in counts.items():  # 遍历元素计数
        if not isinstance(element, str) or not element.strip():  # 元素符号必须是非空字符串
            raise ValidationError(f"元素符号必须为非空字符串，实际为 {element!r}")  # 抛出参数异常
        parsed[element] = require_positive(amount, f"counts[{element!r}]")  # 校验计数为正并转为浮点
    if cation not in parsed:  # 待求元素必须存在于计数表中
        raise DataNotFoundError(f"元素计数中缺少 {cation!r}")  # 抛出数据缺失异常
    if anion is not None and anion not in parsed:  # 指定了阴离子时其必须存在
        raise DataNotFoundError(f"元素计数中缺少 {anion!r}")  # 抛出数据缺失异常
    others = [el for el in parsed if el != cation]  # 除待求元素外的全部元素
    if known_ox is None:  # 未给出价态映射时退化为原二元/统一价态模式
        if anion is None:  # 既无 known_ox 又无 anion 无法确定其他元素价态
            raise ValidationError("必须给出 anion 或 known_ox")  # 抛出参数异常
        ox_map = {el: as_float(anion_ox, "anion_ox") for el in others}  # 其他元素统一取 anion_ox
    else:  # 使用显式价态映射，支持 HCO3- 等多元素共存体系
        if not isinstance(known_ox, dict):  # 映射必须是字典
            raise ValidationError("known_ox 必须为 {元素: 氧化数} 形式的字典")  # 抛出参数异常
        if cation in known_ox:  # 待求元素不应出现在已知价态表中
            raise ValidationError(f"known_ox 不应包含待求元素 {cation!r}")  # 抛出参数异常
        missing = [el for el in others if el not in known_ox]  # 找出缺少价态信息的元素
        if missing:  # 存在缺失则无法求电中性
            raise DataNotFoundError(f"known_ox 缺少元素氧化数: {missing}")  # 抛出数据缺失异常
        ox_map = {el: as_float(known_ox[el], f"known_ox[{el!r}]") for el in others}  # 逐元素读取氧化数
    charge_other = sum(parsed[el] * ox_map[el] for el in others)  # 累加其他元素电荷
    return -charge_other / parsed[cation]  # 返回待求元素平均氧化数
