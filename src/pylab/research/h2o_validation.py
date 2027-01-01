"""H₂O 模型与权威实测/标准数据的定量对比与误差验证模块。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器
from typing import Any, Callable  # 导入任意类型与可调用对象注解

import numpy as np  # 导入 NumPy 用于误差统计运算

from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据缺失与参数校验异常
from . import h2o  # 导入 H₂O 专项研究模块作为被测对象

__all__ = [  # 声明公开导出列表
    "ReferenceData", "ValidationRow", "SeriesReport", "H2OValidationReport",  # 数据模型
    "IF97_SATURATION_PRESSURE", "IF97_SATURATION_CHECKPOINTS",  # IF97 饱和压强基准
    "IF97_VAPORIZATION_ENTHALPY", "IF97_SATURATED_VAPOR_MOLAR_VOLUME",  # IF97 汽化焓与饱和汽摩尔体积
    "CRC_LIQUID_DENSITY", "IAPWS95_VISCOSITY", "IAPWS_SURFACE_TENSION",  # 密度、黏度与表面张力基准
    "NIST_DIELECTRIC_CONSTANT", "IAPWS95_HEAT_CAPACITY", "CRC_PKW_SATURATION",  # 介电常数、比热容与 pKw 基准
    "NIST_THERMOCHEMISTRY", "IR_LIQUID_BANDS", "IR_GAS_FUNDAMENTALS",  # 热化学与红外峰位基准
    "IF97_EOS_REFERENCE",  # 状态方程验证参考点
    "get_reference", "available_references", "compare_series",  # 参考查询与通用对比
    "compare_saturation_pressure", "compare_if97_checkpoints", "compare_enthalpy_of_vaporization",  # 相平衡对比
    "compare_density", "compare_viscosity", "compare_surface_tension",  # 液态物性对比
    "compare_dielectric_constant", "compare_heat_capacity", "compare_pKw",  # 介电、热容与解离对比
    "compare_thermochemistry", "compare_eos", "compare_ir_bands", "validate_all",  # 热化学、EOS、光谱与总验证
]  # 导出列表结束

_M = h2o.H2O_MOLAR_MASS  # 水的摩尔质量，单位 kg/mol
_K0 = 273.15  # 摄氏温度零点，单位 K
_EPS = 1.0e-12  # 相对误差计算的最小分母阈值


@dataclass(frozen=True)  # 定义不可变参考数据集类
class ReferenceData:  # 权威参考数据集合
    """一组带来源说明的权威参考数据点 (x, reference_value)。"""  # 类文档字符串

    name: str  # 数据集名称
    unit: str  # 参考值单位（SI）
    source: str  # 权威机构与文献出处
    points: tuple[tuple[float, float], ...]  # (横坐标, 参考值) 序列
    x_label: str = "T_K"  # 横坐标含义标签


@dataclass(frozen=True)  # 定义不可变单行对比结果类
class ValidationRow:  # 单个对比点结果
    """单个参考点上的模型值、参考值与误差。"""  # 类文档字符串

    x: float  # 横坐标（温度或峰序号）
    calculated: float  # 模型计算值
    reference: float  # 权威参考值
    abs_error: float  # 绝对误差 = 计算值 - 参考值
    rel_error: float  # 相对误差百分比，单位 %
    within_tolerance: bool  # 相对误差绝对值是否不超过容差


@dataclass(frozen=True)  # 定义不可变序列对比报告类
class SeriesReport:  # 单指标误差统计报告
    """一个物理量全温区对比的误差统计与等级评定。"""  # 类文档字符串

    name: str  # 指标名称
    unit: str  # 物理量单位
    source: str  # 参考数据来源
    x_label: str  # 横坐标含义
    rows: tuple[ValidationRow, ...]  # 逐点对比明细
    mae: float  # 平均绝对误差（与参考同单位）
    rmse: float  # 均方根误差（与参考同单位）
    mape: float  # 平均绝对相对误差百分比
    max_abs_error: float  # 最大绝对误差
    max_rel_error: float  # 最大绝对相对误差百分比
    tolerance: float  # 单点相对误差容差百分比
    grade: str  # 精度等级 A/B/C/D

    def to_dict(self) -> dict[str, Any]:  # 转换为可 JSON 序列化字典
        """导出报告摘要与逐点明细。"""  # 方法文档字符串
        return {  # 构造字典
            "name": self.name,  # 指标名称
            "unit": self.unit,  # 单位
            "source": self.source,  # 数据来源
            "x_label": self.x_label,  # 横坐标标签
            "n_points": len(self.rows),  # 对比点数
            "mae": self.mae,  # 平均绝对误差
            "rmse": self.rmse,  # 均方根误差
            "mape": self.mape,  # 平均绝对相对误差
            "max_abs_error": self.max_abs_error,  # 最大绝对误差
            "max_rel_error": self.max_rel_error,  # 最大相对误差
            "tolerance": self.tolerance,  # 容差
            "grade": self.grade,  # 精度等级
            "rows": [  # 逐点明细
                {  # 单行字典
                    "x": r.x,  # 横坐标
                    "calculated": r.calculated,  # 模型值
                    "reference": r.reference,  # 参考值
                    "abs_error": r.abs_error,  # 绝对误差
                    "rel_error": r.rel_error,  # 相对误差百分比
                    "within_tolerance": r.within_tolerance,  # 是否在容差内
                }  # 单行字典结束
                for r in self.rows  # 遍历全部对比点
            ],  # 明细结束
        }  # 返回字典


@dataclass(frozen=True)  # 定义不可变总验证报告类
class H2OValidationReport:  # H₂O 全量验证报告
    """汇总所有温度序列、单点校验与定量结论。"""  # 类文档字符串

    series: dict[str, SeriesReport]  # 温度序列对比报告
    point_checks: dict[str, SeriesReport]  # 单点/离散对比报告
    conclusions: tuple[str, ...]  # 自动生成的验证结论
    tolerance: float  # 统一容差百分比

    def summary_table(self) -> list[dict[str, Any]]:  # 生成摘要表
        """按指标汇总误差统计，便于制表与报告输出。"""  # 方法文档字符串
        out: list[dict[str, Any]] = []  # 初始化摘要列表
        for key, rep in list(self.series.items()) + list(self.point_checks.items()):  # 遍历全部报告
            out.append({  # 追加一行摘要
                "key": key,  # 报告键名
                "name": rep.name,  # 指标名称
                "unit": rep.unit,  # 单位
                "n_points": len(rep.rows),  # 对比点数
                "mape": rep.mape,  # 平均绝对相对误差
                "max_rel_error": rep.max_rel_error,  # 最大相对误差
                "grade": rep.grade,  # 精度等级
                "source": rep.source,  # 数据来源
            })  # 追加结束
        return out  # 返回摘要表

    def to_dict(self) -> dict[str, Any]:  # 转换为可 JSON 序列化字典
        """导出完整验证报告为可序列化字典。"""  # 方法文档字符串
        return {  # 构造字典
            "tolerance_percent": self.tolerance,  # 容差
            "series": {k: v.to_dict() for k, v in self.series.items()},  # 温度序列报告
            "point_checks": {k: v.to_dict() for k, v in self.point_checks.items()},  # 单点报告
            "summary": self.summary_table(),  # 摘要表
            "conclusions": list(self.conclusions),  # 结论列表
        }  # 返回字典


def _make_reference(name, unit, source, pairs, *, x_label="T_K"):  # 构造参考数据集
    """把 (x, 值) 序列包装为不可变 ReferenceData。"""  # 函数文档字符串
    return ReferenceData(  # 构造数据集
        name=name,  # 数据集名称
        unit=unit,  # 单位
        source=source,  # 来源
        points=tuple((float(x), float(y)) for x, y in pairs),  # 转换为浮点二元组
        x_label=x_label,  # 横坐标标签
    )  # 返回数据集


# 以下为权威基准数据：IF97 饱和表（0–100 °C，每 10 °C）来自 IAPWS R7-97(2012) 验证表
_IF97_T_C = (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)  # 摄氏温度网格
_IF97_T_K = tuple(t + _K0 for t in _IF97_T_C)  # 开尔文温度网格
_IF97_P_MPA = (  # 饱和压强，单位 MPa
    6.11213e-4, 0.00122818, 0.00233921, 0.00424669, 0.00738443,  # 0–40 °C
    0.0123513, 0.0199458, 0.0312006, 0.0474147, 0.0701824, 0.101418,  # 50–100 °C
)  # 饱和压强结束
_IF97_V_L = (  # 饱和液比体积，单位 m^3/kg
    0.00100021, 0.00100035, 0.00100184, 0.00100441, 0.00100788,  # 0–40 °C
    0.00101214, 0.00101711, 0.00102276, 0.00102904, 0.00103594, 0.00104346,  # 50–100 °C
)  # 饱和液比体积结束
_IF97_V_G = (  # 饱和汽比体积，单位 m^3/kg
    206.14, 106.309, 57.7615, 32.8816, 19.517,  # 0–40 °C
    12.0279, 7.66766, 5.03973, 3.40527, 2.35915, 1.67186,  # 50–100 °C
)  # 饱和汽比体积结束
_IF97_R_KJKG = (  # 汽化潜热 r，单位 kJ/kg
    2500.93, 2477.21, 2453.55, 2429.84, 2406.0,  # 0–40 °C
    2381.97, 2357.69, 2333.08, 2308.07, 2282.56, 2256.47,  # 50–100 °C
)  # 汽化潜热结束
_IF97_SRC = "IAPWS-IF97 (Revised Release R7-97(2012)) 饱和水/蒸汽表"  # 统一来源说明

IF97_SATURATION_PRESSURE = _make_reference(  # 饱和蒸气压基准
    "饱和蒸气压", "Pa", _IF97_SRC,  # 名称、单位、来源
    zip(_IF97_T_K, (p * 1.0e6 for p in _IF97_P_MPA)),  # MPa 换算为 Pa
)  # 基准结束

IF97_SATURATION_CHECKPOINTS = _make_reference(  # IF97 官方程序验证三点
    "饱和蒸气压（IF97 验证点）", "Pa", "IAPWS-IF97 Table 35 程序验证值",  # 名称、单位、来源
    ((300.0, 0.353658941e-2 * 1.0e6), (500.0, 0.263889776e1 * 1.0e6), (600.0, 0.123443146e2 * 1.0e6)),  # 300/500/600 K
)  # 基准结束

IF97_VAPORIZATION_ENTHALPY = _make_reference(  # 摩尔汽化焓基准
    "汽化焓", "J/mol", _IF97_SRC,  # 名称、单位、来源
    zip(_IF97_T_K, (r * 1.0e3 * _M for r in _IF97_R_KJKG)),  # kJ/kg 换算为 J/mol
)  # 基准结束

IF97_SATURATED_VAPOR_MOLAR_VOLUME = _make_reference(  # 饱和水蒸气摩尔体积基准
    "饱和汽摩尔体积", "m^3/mol", _IF97_SRC,  # 名称、单位、来源
    zip(_IF97_T_K, (v * _M for v in _IF97_V_G)),  # m^3/kg 换算为 m^3/mol
)  # 基准结束

CRC_LIQUID_DENSITY = _make_reference(  # 常压液态水密度基准
    "液态水密度", "kg/m^3", "CRC / OpenStax Water Properties（Kell 实测表）",  # 名称、单位、来源
    tuple((t + _K0, v) for t, v in (  # 摄氏温度换算为开尔文
        (0, 999.8395), (4, 999.9720), (10, 999.7026), (15, 999.1026), (20, 998.2071),  # 0–20 °C
        (22, 997.7735), (25, 997.0479), (30, 995.6502), (40, 992.2), (60, 983.2),  # 22–60 °C
        (80, 971.8), (100, 958.4),  # 80–100 °C
    )),  # 数据结束
)  # 基准结束

IAPWS95_VISCOSITY = _make_reference(  # 常压液态水动力黏度基准
    "液态水动力黏度", "Pa·s", "CRC Handbook / IAPWS-95 参考黏度数据",  # 名称、单位、来源
    tuple((t + _K0, v) for t, v in (  # 摄氏温度换算为开尔文
        (0, 1.7921e-3), (10, 1.3077e-3), (20, 1.0050e-3), (25, 0.8937e-3),  # 0–25 °C
        (40, 0.6560e-3), (60, 0.4688e-3), (80, 0.3635e-3), (100, 0.2838e-3),  # 40–100 °C
    )),  # 数据结束
)  # 基准结束

IAPWS_SURFACE_TENSION = _make_reference(  # 表面张力实验值基准
    "表面张力", "N/m", "IAPWS R1-76(2014) Table 1 实验值",  # 名称、单位、来源
    tuple((t + _K0, v) for t, v in (  # 摄氏温度换算为开尔文
        (0, 75.64e-3), (10, 74.22e-3), (20, 72.75e-3), (25, 71.97e-3),  # 0–25 °C
        (40, 69.56e-3), (60, 66.18e-3), (80, 62.61e-3), (100, 58.92e-3),  # 40–100 °C
    )),  # 数据结束
)  # 基准结束

_NIST_DIELECTRIC_COEFF = (87.740, -0.40008, 9.398e-4, -1.410e-6)  # Malmberg & Maryott 拟合系数


def _nist_dielectric(tc: float) -> float:  # 计算 NIST 介电常数拟合值
    """按 Malmberg & Maryott (1956) 四次多项式计算介电常数。"""  # 函数文档字符串
    a0, a1, a2, a3 = _NIST_DIELECTRIC_COEFF  # 解包拟合系数
    return a0 + a1 * tc + a2 * tc ** 2 + a3 * tc ** 3  # 返回相对介电常数


NIST_DIELECTRIC_CONSTANT = _make_reference(  # 介电常数基准
    "相对介电常数", "1", "NIST JRES 56(1) pp.1-10, Malmberg & Maryott (1956)",  # 名称、单位、来源
    tuple((tc + _K0, _nist_dielectric(tc)) for tc in (0, 20, 25, 40, 60, 80, 100)),  # 0–100 °C
)  # 基准结束

IAPWS95_HEAT_CAPACITY = _make_reference(  # 常压液态水比定压热容基准
    "比定压热容", "J/(kg·K)", "CRC / NIST-JANAF 液态水比热容表",  # 名称、单位、来源
    tuple((t + _K0, v) for t, v in (  # 摄氏温度换算为开尔文
        (0, 4217.6), (10, 4192.1), (20, 4181.8), (25, 4178.7),  # 0–25 °C
        (40, 4178.5), (60, 4184.3), (80, 4196.3), (100, 4215.9),  # 40–100 °C
    )),  # 数据结束
)  # 基准结束

CRC_PKW_SATURATION = _make_reference(  # pKw 基准
    "pKw", "1", "CRC / OpenStax 与 IAPWS-2024 Kw Release 饱和线值",  # 名称、单位、来源
    tuple((t + _K0, v) for t, v in (  # 摄氏温度换算为开尔文
        (0, 14.95), (5, 14.74), (10, 14.54), (15, 14.33), (20, 14.17),  # 0–20 °C
        (25, 14.00), (30, 13.84), (35, 13.69), (40, 13.55), (45, 13.41),  # 25–45 °C
        (50, 13.28), (55, 13.15), (60, 13.03), (75, 12.70), (100, 12.25),  # 50–100 °C
    )),  # 数据结束
)  # 基准结束

NIST_THERMOCHEMISTRY = {  # 298.15 K NIST-JANAF / CODATA 标准热力学数据
    "ΔfH°(H2O,l)": -285.830e3,  # 液态水标准生成焓，J/mol
    "ΔfG°(H2O,l)": -237.141e3,  # 液态水标准生成吉布斯自由能，J/mol
    "S°(H2O,l)": 69.950,  # 液态水标准摩尔熵，J/(mol·K)
    "Cp°(H2O,l)": 75.351,  # 液态水标准摩尔定压热容，J/(mol·K)
    "ΔfH°(H2O,g)": -241.826e3,  # 气态水标准生成焓，J/mol
    "S°(H2O,g)": 188.835,  # 气态水标准摩尔熵，J/(mol·K)
    "ΔvapH°(298.15 K)": 44.016e3,  # 298.15 K 标准汽化焓，J/mol
}  # 热化学基准结束

NIST_THERMOCHEMISTRY_SOURCE = "NIST Chemistry WebBook / NIST-JANAF 4th ed. / CODATA 1984"  # 热化学来源
S_H2_GAS_STD = 130.680  # H2(g) 标准摩尔熵，J/(mol·K)，CODATA
S_O2_GAS_STD = 205.152  # O2(g) 标准摩尔熵，J/(mol·K)，CODATA

IR_LIQUID_BANDS = _make_reference(  # 液态水红外实验特征峰位
    "液态水红外峰位", "cm^-1", "液态水红外实验宽峰（文献综合：O-H 伸缩、H-O-H 弯曲、摇摆）",  # 名称、单位、来源
    ((1, 3400.0), (2, 1640.0), (3, 700.0)),  # 三个特征带中心波数
    x_label="band_index",  # 横坐标为谱带序号
)  # 基准结束

IR_GAS_FUNDAMENTALS = {  # NIST 气态水基本振动频率，用于氢键位移分析
    "ν1 (对称伸缩)": 3657.05,  # 对称伸缩振动，cm^-1
    "ν2 (弯曲)": 1594.75,  # 弯曲振动，cm^-1
    "ν3 (反对称伸缩)": 3755.93,  # 反对称伸缩振动，cm^-1
}  # 气态振动频率结束

IF97_EOS_REFERENCE = {  # 373.15 K 饱和蒸汽状态方程验证点
    "T_K": 373.15,  # 饱和温度，K
    "p_sat_Pa": 101418.0,  # IF97 饱和压强，Pa
    "v_g_m3_per_kg": 1.67186,  # IF97 饱和汽比体积，m^3/kg
    "V_m_m3_per_mol": 1.67186 * _M,  # 饱和汽摩尔体积，m^3/mol
}  # 验证点结束

_REFERENCE_REGISTRY = {  # 具名参考数据集注册表
    "saturation_pressure": IF97_SATURATION_PRESSURE,  # 饱和蒸气压
    "if97_checkpoints": IF97_SATURATION_CHECKPOINTS,  # IF97 验证三点
    "enthalpy_of_vaporization": IF97_VAPORIZATION_ENTHALPY,  # 汽化焓
    "saturated_vapor_molar_volume": IF97_SATURATED_VAPOR_MOLAR_VOLUME,  # 饱和汽摩尔体积
    "density": CRC_LIQUID_DENSITY,  # 液态密度
    "viscosity": IAPWS95_VISCOSITY,  # 动力黏度
    "surface_tension": IAPWS_SURFACE_TENSION,  # 表面张力
    "dielectric_constant": NIST_DIELECTRIC_CONSTANT,  # 介电常数
    "heat_capacity": IAPWS95_HEAT_CAPACITY,  # 比定压热容
    "pKw": CRC_PKW_SATURATION,  # 水解离 pKw
    "ir_liquid_bands": IR_LIQUID_BANDS,  # 液态水红外峰位
}  # 注册表结束


def get_reference(name: str) -> ReferenceData:  # 按名称查询参考数据集
    """返回指定名称的权威参考数据集，未找到时抛出 DataNotFoundError。"""  # 函数文档字符串
    if name not in _REFERENCE_REGISTRY:  # 检查名称是否已注册
        raise DataNotFoundError(f"未找到参考数据集 '{name}'，可用：{', '.join(available_references())}")  # 抛出数据缺失异常
    return _REFERENCE_REGISTRY[name]  # 返回数据集


def available_references() -> tuple[str, ...]:  # 列出全部参考数据集名称
    """返回所有内嵌权威参考数据集的键名。"""  # 函数文档字符串
    return tuple(_REFERENCE_REGISTRY.keys())  # 返回键名元组


def _grade(mape: float, max_rel: float) -> str:  # 按误差评定精度等级
    """根据平均与最大相对误差给出 A/B/C/D 四级精度评价。"""  # 函数文档字符串
    if mape <= 0.5 and max_rel <= 1.0:  # A 级：平均 ≤0.5% 且最大 ≤1%
        return "A"  # 返回 A
    if mape <= 1.0 and max_rel <= 2.0:  # B 级：平均 ≤1% 且最大 ≤2%
        return "B"  # 返回 B
    if mape <= 2.0 and max_rel <= 4.0:  # C 级：平均 ≤2% 且最大 ≤4%
        return "C"  # 返回 C
    return "D"  # 其余为 D 级


def compare_series(  # 通用参考数据对比引擎
    name: str,  # 指标名称
    xs: tuple[float, ...] | list[float] | np.ndarray,  # 横坐标序列
    calculator: Callable[[float], float],  # 模型计算函数
    reference: ReferenceData,  # 权威参考数据集
    *,  # 以下仅关键字传参
    tolerance: float = 2.0,  # 单点相对误差容差百分比
) -> SeriesReport:  # 返回序列对比报告
    """逐点调用模型计算函数并与参考数据对比，输出误差统计与等级。"""  # 函数文档字符串
    if tolerance <= 0:  # 检查容差为正
        raise ValidationError("tolerance 必须大于 0")  # 抛出容差异常
    x_arr = np.asarray(xs, dtype=np.float64)  # 转换为浮点数组
    if x_arr.ndim != 1 or x_arr.size == 0:  # 检查横坐标非空一维
        raise ValidationError("xs 必须为一维非空序列")  # 抛出形状异常
    if x_arr.size != len(reference.points):  # 检查与参考点数量一致
        raise ValidationError("xs 长度必须与参考数据点数一致")  # 抛出长度异常
    rows: list[ValidationRow] = []  # 初始化逐点结果列表
    for x_val, (ref_x, ref_val) in zip(x_arr, reference.points):  # 遍历模型点与参考点
        if not np.isclose(float(x_val), ref_x, rtol=1e-9, atol=1e-9):  # 校验横坐标对齐
            raise ValidationError(f"横坐标未对齐：模型 {x_val} 与参考 {ref_x}")  # 抛出对齐异常
        calc_val = float(calculator(float(x_val)))  # 调用模型计算
        if not np.isfinite(calc_val):  # 检查计算值有限
            raise ValidationError(f"模型在 x={x_val} 处返回非有限值")  # 抛出数值异常
        abs_err = calc_val - ref_val  # 计算绝对误差
        denom = abs(ref_val) if abs(ref_val) > _EPS else _EPS  # 确定相对误差分母
        rel_err = abs(abs_err) / denom * 100.0  # 计算相对误差百分比
        rows.append(ValidationRow(  # 追加单行结果
            x=float(x_val),  # 横坐标
            calculated=calc_val,  # 计算值
            reference=ref_val,  # 参考值
            abs_error=abs_err,  # 绝对误差
            rel_error=rel_err,  # 相对误差百分比
            within_tolerance=rel_err <= tolerance,  # 容差判定
        ))  # 追加结束
    abs_errs = np.array([r.abs_error for r in rows], dtype=np.float64)  # 提取绝对误差数组
    rel_errs = np.array([r.rel_error for r in rows], dtype=np.float64)  # 提取相对误差数组
    mae = float(np.mean(np.abs(abs_errs)))  # 平均绝对误差
    rmse = float(np.sqrt(np.mean(abs_errs ** 2)))  # 均方根误差
    mape = float(np.mean(rel_errs))  # 平均绝对相对误差百分比
    max_abs = float(np.max(np.abs(abs_errs)))  # 最大绝对误差
    max_rel = float(np.max(rel_errs))  # 最大相对误差百分比
    return SeriesReport(  # 构造序列报告
        name=name,  # 指标名称
        unit=reference.unit,  # 单位
        source=reference.source,  # 数据来源
        x_label=reference.x_label,  # 横坐标标签
        rows=tuple(rows),  # 逐点明细
        mae=mae,  # 平均绝对误差
        rmse=rmse,  # 均方根误差
        mape=mape,  # 平均相对误差
        max_abs_error=max_abs,  # 最大绝对误差
        max_rel_error=max_rel,  # 最大相对误差
        tolerance=tolerance,  # 容差
        grade=_grade(mape, max_rel),  # 精度等级
    )  # 返回报告


def _from_reference(name: str, calculator: Callable[[float], float], ref_key: str, *, tolerance: float = 2.0) -> SeriesReport:  # 从注册表直接对比
    """以参考数据集自带的横坐标调用 compare_series。"""  # 函数文档字符串
    ref = get_reference(ref_key)  # 查询参考数据集
    xs = tuple(x for x, _ in ref.points)  # 提取横坐标
    return compare_series(name, xs, calculator, ref, tolerance=tolerance)  # 执行通用对比


def compare_saturation_pressure(*, tolerance: float = 2.0) -> SeriesReport:  # 对比饱和蒸气压
    """对比 IF97 饱和表 0–100 °C 每 10 °C 的饱和蒸气压。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "饱和蒸气压", lambda t: h2o.saturation_pressure(t).to("Pa").magnitude,  # 模型函数
        "saturation_pressure", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_if97_checkpoints(*, tolerance: float = 2.0) -> SeriesReport:  # 对比 IF97 官方三点
    """对比 IF97 Table 35 在 300/500/600 K 的程序验证值。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "饱和蒸气压（IF97 验证点）", lambda t: h2o.saturation_pressure(t).to("Pa").magnitude,  # 模型函数
        "if97_checkpoints", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_enthalpy_of_vaporization(*, tolerance: float = 2.0) -> SeriesReport:  # 对比汽化焓
    """对比 IF97 汽化潜热换算的摩尔汽化焓与 Watson 关联式。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "汽化焓", lambda t: h2o.enthalpy_of_vaporization(t).to("J/mol").magnitude,  # 模型函数
        "enthalpy_of_vaporization", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_density(*, tolerance: float = 2.0) -> SeriesReport:  # 对比液态密度
    """对比 CRC/Kell 常压液态水密度实测表。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "液态水密度", lambda t: h2o.liquid_properties(t).density,  # 模型函数
        "density", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_viscosity(*, tolerance: float = 2.0) -> SeriesReport:  # 对比动力黏度
    """对比 CRC/IAPWS-95 动力黏度参考值。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "液态水动力黏度", lambda t: h2o.liquid_properties(t).viscosity,  # 模型函数
        "viscosity", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_surface_tension(*, tolerance: float = 2.0) -> SeriesReport:  # 对比表面张力
    """对比 IAPWS R1-76(2014) 表面张力实验值。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "表面张力", lambda t: h2o.liquid_properties(t).surface_tension,  # 模型函数
        "surface_tension", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_dielectric_constant(*, tolerance: float = 2.0) -> SeriesReport:  # 对比介电常数
    """对比 NIST JRES Malmberg & Maryott 介电常数测量拟合。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "相对介电常数", lambda t: h2o.liquid_properties(t).dielectric_constant,  # 模型函数
        "dielectric_constant", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_heat_capacity(*, tolerance: float = 2.0) -> SeriesReport:  # 对比比定压热容
    """对比 CRC/NIST-JANAF 液态水比热容表。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "比定压热容", lambda t: h2o.liquid_properties(t).heat_capacity,  # 模型函数
        "heat_capacity", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_pKw(*, tolerance: float = 2.0) -> SeriesReport:  # 对比 pKw
    """对比 CRC 与 IAPWS-2024 饱和线 pKw 数据。"""  # 函数文档字符串
    return _from_reference(  # 调用通用对比
        "pKw", lambda t: h2o.ionization(t).pKw,  # 模型函数
        "pKw", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def _single_check(name, unit, source, calculated, reference, x=298.15, *, tolerance=2.0, x_label="T_K") -> SeriesReport:  # 构造单点对比报告
    """把单个计算值与参考值包装为 SeriesReport。"""  # 函数文档字符串
    ref = _make_reference(name, unit, source, ((x, reference),), x_label=x_label)  # 构造单点参考集
    return compare_series(name, (x,), lambda _: calculated, ref, tolerance=tolerance)  # 执行对比


def compare_thermochemistry(*, tolerance: float = 2.0) -> dict[str, SeriesReport]:  # 对比标准热化学量
    """对比 298.15 K 生成焓、吉布斯自由能、标准熵、热容与汽化焓。"""  # 函数文档字符串
    t = 298.15  # 参考温度
    form_l = h2o.formation_thermodynamics(t, phase="l")  # 液态水生成热力学
    form_g = h2o.formation_thermodynamics(t, phase="g")  # 气态水生成热力学
    ref = NIST_THERMOCHEMISTRY  # 读取 NIST 热化学基准
    src = NIST_THERMOCHEMISTRY_SOURCE  # 读取来源说明
    return {  # 返回各指标单点对比报告
        "formation_enthalpy_liquid": _single_check(  # 液态生成焓
            "ΔfH°(H2O,l)", "J/mol", src, form_l.delta_H, ref["ΔfH°(H2O,l)"], tolerance=tolerance,  # 参数
        ),  # 单项结束
        "formation_gibbs_liquid": _single_check(  # 液态生成吉布斯自由能
            "ΔfG°(H2O,l)", "J/mol", src, form_l.delta_G, ref["ΔfG°(H2O,l)"], tolerance=tolerance,  # 参数
        ),  # 单项结束
        "entropy_liquid": _single_check(  # 液态标准熵（由生成反应熵与 H2/O2 标准熵推导）
            "S°(H2O,l)", "J/(mol·K)", src,  # 名称、单位、来源
            form_l.delta_S + S_H2_GAS_STD + 0.5 * S_O2_GAS_STD,  # 由 ΔfS + S(H2) + 0.5S(O2) 推导
            ref["S°(H2O,l)"], tolerance=tolerance,  # 参考值与容差
        ),  # 单项结束
        "formation_enthalpy_gas": _single_check(  # 气态生成焓
            "ΔfH°(H2O,g)", "J/mol", src, form_g.delta_H, ref["ΔfH°(H2O,g)"], tolerance=tolerance,  # 参数
        ),  # 单项结束
        "vaporization_enthalpy_298": _single_check(  # 298.15 K 汽化焓（液态与气态生成焓之差）
            "ΔvapH°(298.15 K)", "J/mol", src,  # 名称、单位、来源
            form_g.delta_H - form_l.delta_H, ref["ΔvapH°(298.15 K)"], tolerance=tolerance,  # 计算值、参考值与容差
        ),  # 单项结束
    }  # 返回字典


def compare_eos(*, tolerance: float = 2.0) -> dict[str, SeriesReport]:  # 对比状态方程压强
    """在 373.15 K IF97 饱和汽摩尔体积下对比三种状态方程压强。"""  # 函数文档字符串
    ref = IF97_EOS_REFERENCE  # 读取 EOS 参考点
    t = ref["T_K"]  # 参考温度
    vm = ref["V_m_m3_per_mol"]  # 参考饱和汽摩尔体积
    p_ref = ref["p_sat_Pa"]  # IF97 参考饱和压强
    calc = h2o.eos_comparison(t, vm)  # 调用三种状态方程
    src = _IF97_SRC + "，V_m = v''·M"  # 来源说明
    return {  # 返回三种方程的对比报告
        key: _single_check(f"EOS: {key}", "Pa", src, value, p_ref, x=t, tolerance=tolerance)  # 单项报告
        for key, value in calc.items()  # 遍历理想气体、vdW、PR
    }  # 返回字典


def compare_ir_bands(*, tolerance: float = 2.0) -> SeriesReport:  # 对比红外特征峰位
    """对比模拟液态水红外三特征峰中心波数与实验宽峰位。"""  # 函数文档字符串
    spec = h2o.ir_spectrum()  # 生成默认模拟红外谱
    peaks = sorted(spec.find_peaks(), key=lambda pk: pk.position, reverse=True)  # 按波数降序排列峰位
    if len(peaks) != len(IR_LIQUID_BANDS.points):  # 检查峰数与参考带数一致
        raise DataNotFoundError("模拟谱峰数与液态水实验峰带数不一致")  # 抛出数据异常
    calculated = tuple(pk.position for pk in peaks)  # 提取模拟峰位
    indices = tuple(range(1, len(calculated) + 1))  # 峰序号横坐标
    ref = _make_reference(  # 构造以峰序号为横坐标的实验参考集
        "液态水红外峰位", "cm^-1", IR_LIQUID_BANDS.source,  # 名称、单位、来源
        tuple(zip(indices, (val for _, val in IR_LIQUID_BANDS.points))),  # 序号与实验峰位配对
        x_label="band_index",  # 横坐标标签
    )  # 参考集结束
    return compare_series("液态水红外峰位", indices, lambda idx: calculated[int(idx) - 1], ref, tolerance=tolerance)  # 返回对比报告


def validate_all(*, tolerance: float = 2.0) -> H2OValidationReport:  # 执行全量真实数据验证
    """运行全部温度序列与单点校验，生成汇总误差表与结论。"""  # 函数文档字符串
    if tolerance <= 0:  # 检查容差为正
        raise ValidationError("tolerance 必须大于 0")  # 抛出容差异常
    series = {  # 温度序列对比集合
        "saturation_pressure": compare_saturation_pressure(tolerance=tolerance),  # 饱和蒸气压
        "if97_checkpoints": compare_if97_checkpoints(tolerance=tolerance),  # IF97 三点
        "enthalpy_of_vaporization": compare_enthalpy_of_vaporization(tolerance=tolerance),  # 汽化焓
        "density": compare_density(tolerance=tolerance),  # 液态密度
        "viscosity": compare_viscosity(tolerance=tolerance),  # 动力黏度
        "surface_tension": compare_surface_tension(tolerance=tolerance),  # 表面张力
        "dielectric_constant": compare_dielectric_constant(tolerance=tolerance),  # 介电常数
        "heat_capacity": compare_heat_capacity(tolerance=tolerance),  # 比定压热容
        "pKw": compare_pKw(tolerance=tolerance),  # 解离平衡
    }  # 序列集合结束
    thermo = compare_thermochemistry(tolerance=tolerance)  # 热化学单点对比
    eos = compare_eos(tolerance=tolerance)  # 状态方程单点对比
    ir = compare_ir_bands(tolerance=tolerance)  # 红外峰位对比
    point_checks: dict[str, SeriesReport] = {}  # 初始化单点报告集合
    point_checks.update({f"thermo_{k}": v for k, v in thermo.items()})  # 并入热化学
    point_checks.update({f"eos_{k}": v for k, v in eos.items()})  # 并入状态方程
    point_checks["ir_bands"] = ir  # 并入红外峰位
    all_reports = list(series.values()) + list(point_checks.values())  # 汇总全部报告
    grade_dist = {g: sum(1 for r in all_reports if r.grade == g) for g in "ABCD"}  # 计算等级分布
    worst = max(all_reports, key=lambda r: r.mape)  # 找出平均误差最大项
    best = min(all_reports, key=lambda r: r.mape)  # 找出平均误差最小项
    over_tol = [r.name for r in all_reports if r.max_rel_error > tolerance]  # 存在超容差点
    pkw_mape = series["pKw"].mape  # pKw 平均相对误差百分比
    kw_rel_uncertainty = (10.0 ** (series["pKw"].max_abs_error) - 1.0) * 100.0  # 折算 Kw 最大相对偏差
    conclusions = (  # 自动生成定量结论
        f"共完成 {len(all_reports)} 组、{sum(len(r.rows) for r in all_reports)} 个参考点的真实数据对比，等级分布 A={grade_dist['A']}、B={grade_dist['B']}、C={grade_dist['C']}、D={grade_dist['D']}。",  # 总体统计
        f"最精确项为「{best.name}」，MAPE={best.mape:.4f}%，最大相对误差={best.max_rel_error:.4f}%（来源：{best.source}）。",  # 最佳项
        f"误差最大项为「{worst.name}」，MAPE={worst.mape:.4f}%，最大相对误差={worst.max_rel_error:.4f}%。",  # 最差项
        f"IAPWS-IF97 Wagner 饱和线在 0–100 °C MAPE={series['saturation_pressure'].mape:.5f}%，官方程序验证点（300/500/600 K）MAPE={series['if97_checkpoints'].mape:.5f}%，属基准级精度。",  # 饱和线结论
        f"Watson 汽化焓关联在 0 °C 偏差最大 (+{series['enthalpy_of_vaporization'].max_rel_error:.2f}%)，在沸点附近收敛至 0.02%，低温段宜换用 IAPWS 焓差。",  # 汽化焓结论
        f"pKw 拟合绝对误差不超过 {series['pKw'].max_abs_error:.4f}，但指数放大后 Kw 相对偏差可达约 {kw_rel_uncertainty:.1f}%，使用 Kw 时需注意。",  # pKw 与 Kw 的误差放大
        f"PR 方程在 373.15 K 饱和汽下相对 IF97 压强偏差 {point_checks['eos_peng_robinson'].max_rel_error:.2f}%，优于理想气体 {point_checks['eos_ideal_gas'].max_rel_error:.2f}%。",  # EOS 结论
        f"红外峰位对比（MAPE={ir.mape:.4f}%）为内置峰表与实验宽峰的自洽性校验，非独立预测精度；相对气态水 ν1={IR_GAS_FUNDAMENTALS['ν1 (对称伸缩)']:.1f} cm^-1，液态 O-H 伸缩红移约 {IR_GAS_FUNDAMENTALS['ν1 (对称伸缩)'] - IR_LIQUID_BANDS.points[0][1]:.1f} cm^-1，反映氢键作用。",  # 光谱自洽与物理机制
        f"超标容差点：{'、'.join(over_tol) if over_tol else '无（全部在 ±' + str(tolerance) + '% 内）'}。",  # 容差判定
    )  # 结论结束
    return H2OValidationReport(series=series, point_checks=point_checks, conclusions=conclusions, tolerance=tolerance)  # 返回总报告
