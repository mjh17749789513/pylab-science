"""内置参考数据集：元素周期表、Antoine 系数、标准热化学数据与红外基团频率。"""  # 模块文档字符串

from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据缺失与参数校验异常
from ..core.validate import as_float  # 导入有限数值校验函数

__all__ = ["ELEMENTS", "ANTOINE_COEFFICIENTS", "STANDARD_THERMO", "IR_GROUPS", "get_element", "get_antoine", "get_thermo", "register_species"]  # 公开导出列表

# 元素数据：符号 -> (原子序数, 相对原子质量 u, 电负性 Pauling, 共价半径 Å)
ELEMENTS: dict[str, tuple[int, float, float | None, float | None]] = {  # 元素字典开始
    "H": (1, 1.008, 2.20, 0.31),  # 氢
    "He": (2, 4.002602, None, 0.28),  # 氦
    "Li": (3, 6.94, 0.98, 1.28),  # 锂
    "Be": (4, 9.0121831, 1.57, 0.96),  # 铍
    "B": (5, 10.81, 2.04, 0.84),  # 硼
    "C": (6, 12.011, 2.55, 0.76),  # 碳
    "N": (7, 14.007, 3.04, 0.71),  # 氮
    "O": (8, 15.999, 3.44, 0.66),  # 氧
    "F": (9, 18.998403163, 3.98, 0.57),  # 氟
    "Ne": (10, 20.1797, None, 0.58),  # 氖
    "Na": (11, 22.98976928, 0.93, 1.66),  # 钠
    "Mg": (12, 24.305, 1.31, 1.41),  # 镁
    "Al": (13, 26.9815385, 1.61, 1.21),  # 铝
    "Si": (14, 28.085, 1.90, 1.11),  # 硅
    "P": (15, 30.973761998, 2.19, 1.07),  # 磷
    "S": (16, 32.06, 2.58, 1.05),  # 硫
    "Cl": (17, 35.45, 3.16, 1.02),  # 氯
    "Ar": (18, 39.948, None, 1.06),  # 氩
    "K": (19, 39.0983, 0.82, 2.03),  # 钾
    "Ca": (20, 40.078, 1.00, 1.76),  # 钙
    "Sc": (21, 44.955908, 1.36, 1.70),  # 钪
    "Ti": (22, 47.867, 1.54, 1.60),  # 钛
    "V": (23, 50.9415, 1.63, 1.53),  # 钒
    "Cr": (24, 51.9961, 1.66, 1.39),  # 铬
    "Mn": (25, 54.938044, 1.55, 1.39),  # 锰
    "Fe": (26, 55.845, 1.83, 1.32),  # 铁
    "Co": (27, 58.933194, 1.88, 1.26),  # 钴
    "Ni": (28, 58.6934, 1.91, 1.24),  # 镍
    "Cu": (29, 63.546, 1.90, 1.32),  # 铜
    "Zn": (30, 65.38, 1.65, 1.22),  # 锌
    "Ga": (31, 69.723, 1.81, 1.22),  # 镓
    "Ge": (32, 72.630, 2.01, 1.20),  # 锗
    "As": (33, 74.921595, 2.18, 1.19),  # 砷
    "Se": (34, 78.971, 2.55, 1.20),  # 硒
    "Br": (35, 79.904, 2.96, 1.20),  # 溴
    "Kr": (36, 83.798, 3.00, 1.16),  # 氪
    "Sn": (50, 118.710, 1.96, 1.39),  # 锡
    "I": (53, 126.90447, 2.66, 1.39),  # 碘
    "Ba": (56, 137.327, 0.89, 2.15),  # 钡
    "Pt": (78, 195.084, 2.28, 1.36),  # 铂
    "Au": (79, 196.966569, 2.54, 1.36),  # 金
    "Hg": (80, 200.592, 2.00, 1.32),  # 汞
    "Pb": (82, 207.2, 2.33, 1.46),  # 铅
    "U": (92, 238.02891, 1.38, 1.96),  # 铀
}  # 元素字典结束

# Antoine 系数：log10(P_mmHg) = A - B / (C + T_degC)，附有效温度区间(°C)
ANTOINE_COEFFICIENTS: dict[str, dict[str, object]] = {  # Antoine 系数字典开始
    "water": {"A": 8.07131, "B": 1730.63, "C": 233.426, "Tmin_C": 1.0, "Tmax_C": 100.0, "source": "NIST"},  # 水
    "ethanol": {"A": 8.20417, "B": 1642.89, "C": 230.300, "Tmin_C": 0.0, "Tmax_C": 78.0, "source": "NIST"},  # 乙醇
    "methanol": {"A": 8.08097, "B": 1582.271, "C": 239.726, "Tmin_C": 15.0, "Tmax_C": 84.0, "source": "NIST"},  # 甲醇
    "benzene": {"A": 6.90565, "B": 1211.033, "C": 220.790, "Tmin_C": 10.0, "Tmax_C": 200.0, "source": "NIST"},  # 苯
    "toluene": {"A": 6.95464, "B": 1344.8, "C": 219.482, "Tmin_C": 20.0, "Tmax_C": 200.0, "source": "NIST"},  # 甲苯
    "acetone": {"A": 7.02447, "B": 1161.0, "C": 224.0, "Tmin_C": 0.0, "Tmax_C": 80.0, "source": "NIST"},  # 丙酮
}  # Antoine 系数字典结束

# 标准热化学数据(298.15 K)：物质 -> (标准生成焓 kJ/mol, 标准摩尔熵 J/(mol·K))
STANDARD_THERMO: dict[str, tuple[float, float]] = {  # 热化学字典开始
    "H2(g)": (0.0, 130.68),  # 氢气
    "O2(g)": (0.0, 205.15),  # 氧气
    "N2(g)": (0.0, 191.61),  # 氮气
    "CO2(g)": (-393.51, 213.79),  # 二氧化碳
    "CO(g)": (-110.53, 197.66),  # 一氧化碳
    "H2O(g)": (-241.83, 188.84),  # 水蒸气
    "H2O(l)": (-285.83, 69.91),  # 液态水
    "CH4(g)": (-74.87, 186.25),  # 甲烷
    "C2H4(g)": (52.47, 219.32),  # 乙烯
    "C2H6(g)": (-84.68, 229.60),  # 乙烷
    "NH3(g)": (-45.94, 192.77),  # 氨气
    "HCl(g)": (-92.31, 186.90),  # 氯化氢
    "benzene(l)": (-49.03, 173.26),  # 液态苯（NIST/CRC，298.15 K）
    "toluene(l)": (12.01, 220.96),  # 液态甲苯（NIST/CRC，298.15 K）
    "ethanol(l)": (-277.69, 160.74),  # 液态乙醇（NIST/CRC，298.15 K）
    "methanol(l)": (-238.66, 126.80),  # 液态甲醇（NIST/CRC，298.15 K）
    "acetone(l)": (-248.37, 199.80),  # 液态丙酮（NIST/CRC，298.15 K）
}  # 热化学字典结束

# 红外特征基团频率参考表(cm^-1)
IR_GROUPS: dict[str, tuple[float, str]] = {  # 红外基团字典开始
    "C=O(ketone)": (1715.0, "强吸收，羰基伸缩"),  # 酮羰基
    "O-H(alcohol)": (3350.0, "宽峰，羟基伸缩"),  # 醇羟基
    "C-H(sp3)": (2960.0, "饱和碳氢伸缩"),  # 饱和碳氢
    "C≡N": (2250.0, "中等强度，腈基伸缩"),  # 腈基
    "N-H(amine)": (3300.0, "中等强度，氨基伸缩"),  # 氨基
    "C=C(alkene)": (1640.0, "烯烃双键伸缩"),  # 烯烃双键
    "C=C(aromatic)": (1600.0, "芳环骨架振动"),  # 芳环骨架
    "C-O(ether)": (1100.0, "强吸收，醚键伸缩"),  # 醚键
}  # 红外基团字典结束


def get_element(symbol: str) -> tuple[int, float, float | None, float | None]:  # 查询元素数据
    """按元素符号返回 (原子序数, 相对原子质量, 电负性, 共价半径)。"""  # 函数文档字符串
    key = symbol.strip().capitalize()  # 规范化元素符号大小写
    if key not in ELEMENTS:  # 若元素不在内置表中
        raise DataNotFoundError(f"内置元素表中不存在: {symbol!r}")  # 抛出数据缺失异常
    return ELEMENTS[key]  # 返回元素数据元组


def get_antoine(name: str) -> dict[str, object]:  # 查询 Antoine 系数
    """按物质名称返回 Antoine 系数与适用温度区间。"""  # 函数文档字符串
    key = name.strip().lower()  # 规范化物质名称
    if key not in ANTOINE_COEFFICIENTS:  # 若物质不在内置表中
        raise DataNotFoundError(f"内置 Antoine 表中不存在: {name!r}")  # 抛出数据缺失异常
    return dict(ANTOINE_COEFFICIENTS[key])  # 返回系数字典的副本


def get_thermo(species: str) -> tuple[float, float]:  # 查询标准热化学数据
    """按物种名称返回 (标准生成焓 kJ/mol, 标准摩尔熵 J/(mol·K))。"""  # 函数文档字符串
    if species not in STANDARD_THERMO:  # 若物种不在内置表中
        raise DataNotFoundError(f"内置标准热化学表中不存在: {species!r}")  # 抛出数据缺失异常
    return STANDARD_THERMO[species]  # 返回热化学数据元组


def register_species(name: str, dHf_kJ: float, S_molar: float, *, overwrite: bool = False) -> None:  # 运行时注册热化学数据
    """向内置热化学表注册自定义物种 (298.15 K 标准生成焓与标准摩尔熵)。

    ``name`` 为物种标识（如 ``"my_organic(l)"``）；``dHf_kJ`` 单位 kJ/mol；
    ``S_molar`` 单位 J/(mol·K)。已存在的物种需显式传 ``overwrite=True`` 才允许覆盖，
    以免无意篡改内置数据。注册后 ``get_thermo`` 与 ``reaction_thermochemistry``
    均可按该名称取用。
    """  # 函数文档字符串
    if not isinstance(name, str) or not name.strip():  # 检查名称非空字符串
        raise ValidationError("物种名称必须为非空字符串")  # 抛出参数异常
    d_hf = as_float(dHf_kJ, "dHf_kJ")  # 校验生成焓为有限数值
    s_m = as_float(S_molar, "S_molar")  # 校验熵为有限数值
    if s_m < 0:  # 标准摩尔熵必须非负
        raise ValidationError("标准摩尔熵 S 不能为负")  # 抛出参数异常
    key = name.strip()  # 规范化名称
    if key in STANDARD_THERMO and not overwrite:  # 检查是否覆盖已有条目
        raise ValidationError(f"物种 {key!r} 已存在，覆盖需显式传 overwrite=True")  # 抛出冲突异常
    STANDARD_THERMO[key] = (float(d_hf), float(s_m))  # 写入内置表供后续查询
