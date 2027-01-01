"""乙醇、氯化钾与二氧化锰模型的权威真实数据对比与误差验证模块。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from typing import Any, Callable  # 导入任意类型与可调用对象注解

import numpy as np  # 导入 NumPy 用于误差统计

from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据缺失与参数校验异常
from ..core.units import Quantity  # 导入带单位量类型
from ..structure import Formula  # 导入分子式解析类
from ..thermo import antoine_vapor_pressure, clausius_clapeyron, reaction_thermochemistry  # 导入热力学计算函数
from . import materials  # 导入通用材料估算模型
from .h2o_validation import ReferenceData, SeriesReport, _grade, compare_series  # 复用参考数据模型与对比引擎

__all__ = [  # 声明公开导出列表
    "SubstanceValidationReport", "SUBSTANCES", "REFERENCE_REGISTRY",  # 报告类与注册表
    "get_reference", "available_references", "calculate", "compare_molar_mass",  # 通用查询与对比接口
    "compare_ethanol_vapor_pressure", "compare_ethanol_vaporization_enthalpy",  # 乙醇蒸气压与汽化焓
    "compare_ethanol_combustion_enthalpy", "compare_ethanol_density", "compare_ethanol_viscosity",  # 乙醇燃烧、密度与黏度
    "compare_kcl_crystal_density", "compare_kcl_lattice_energy", "compare_kcl_solubility",  # KCl 晶体、晶格能与溶解度
    "compare_kcl_solution_density", "compare_kcl_heat_capacity",  # KCl 溶液密度与热容
    "compare_mno2_crystal_density", "compare_mno2_decomposition_temperature",  # MnO2 晶体密度与分解温度
    "compare_mno2_heat_capacity", "compare_mno2_oxidation_state",  # MnO2 热容与氧化态
    "validate_substance", "validate_all",  # 分物质与全量验证入口
]  # 导出列表结束

_K0 = 273.15  # 摄氏温度零点，单位 K
_MMHG_TO_PA = 133.322387415  # 毫米汞柱换算为帕的系数
_SUBSTANCE_FORMULAS = {"ethanol": "C2H6O", "kcl": "KCl", "mno2": "MnO2"}  # 三种物质的分子式
_SUBSTANCE_LABELS = {"ethanol": "乙醇 CH3CH2OH", "kcl": "氯化钾 KCl", "mno2": "二氧化锰 MnO2"}  # 中文显示名
SUBSTANCES = tuple(_SUBSTANCE_FORMULAS.keys())  # 支持的物质键名元组

# 以下为内嵌权威参考数据集，均来自 NIST Chemistry WebBook、NIST-JANAF、CRC、Lange's、Perry 与晶体学文献
MOLAR_MASS_ETHANOL = ReferenceData(  # 乙醇摩尔质量基准
    "乙醇摩尔质量", "kg/mol", "NIST Chemistry WebBook (CAS 64-17-5), MW=46.0684 g/mol",  # 名称、单位、来源
    ((0.0, 46.0684e-3),),  # 单点参考值，横坐标 0 表示标准态
    x_label="state_index",  # 横坐标标签
)  # 基准结束
MOLAR_MASS_KCL = ReferenceData(  # 氯化钾摩尔质量基准
    "氯化钾摩尔质量", "kg/mol", "NIST Chemistry WebBook (CAS 7447-40-7), MW=74.551 g/mol",  # 名称、单位、来源
    ((0.0, 74.551e-3),),  # 单点参考值
    x_label="state_index",  # 横坐标标签
)  # 基准结束
MOLAR_MASS_MNO2 = ReferenceData(  # 二氧化锰摩尔质量基准
    "二氧化锰摩尔质量", "kg/mol", "NIST Chemistry WebBook (CAS 1313-13-9), MW=86.9368 g/mol",  # 名称、单位、来源
    ((0.0, 86.9368e-3),),  # 单点参考值
    x_label="state_index",  # 横坐标标签
)  # 基准结束

CRC_ETHANOL_VAPOR_PRESSURE = ReferenceData(  # 乙醇饱和蒸气压基准
    "乙醇饱和蒸气压", "Pa", "CRC Handbook of Chemistry and Physics 44th ed. 蒸气压表",  # 名称、单位、来源
    tuple((tc + _K0, p_mm * _MMHG_TO_PA) for tc, p_mm in ((19.0, 40.0), (34.9, 100.0), (63.5, 400.0))),  # 19/34.9/63.5 °C
)  # 基准结束

NIST_ETHANOL_VAPORIZATION_ENTHALPY = ReferenceData(  # 乙醇汽化焓基准
    "乙醇标准汽化焓", "J/mol", "NIST Chemistry WebBook / CRC, ΔvapH°(298.15 K)=42.3±0.4 kJ/mol",  # 名称、单位、来源
    ((298.15, 42.3e3),),  # 298.15 K 参考汽化焓
)  # 基准结束

NIST_ETHANOL_COMBUSTION_ENTHALPY = ReferenceData(  # 乙醇燃烧焓基准
    "乙醇标准燃烧焓", "J/mol", "NIST / CRC, ΔcH°(C2H5OH,l, 298.15 K)=-1366.7 kJ/mol",  # 名称、单位、来源
    ((298.15, -1366.7e3),),  # 298.15 K 参考燃烧焓
)  # 基准结束

LANGE_ETHANOL_DENSITY = ReferenceData(  # 乙醇液态密度基准
    "乙醇液态密度", "kg/m^3", "Lange's Handbook of Chemistry 10th ed., 无水乙醇密度表",  # 名称、单位、来源
    tuple((tc + _K0, rho * 1.0e3) for tc, rho in (  # 摄氏温度与 g/cm^3 换算为 SI
        (0, 0.80625), (10, 0.79788), (20, 0.78945), (25, 0.78522), (30, 0.78097), (38, 0.77414),  # 0–38 °C
    )),  # 数据结束
)  # 基准结束

CRC_ETHANOL_VISCOSITY = ReferenceData(  # 乙醇动力黏度基准
    "乙醇动力黏度", "Pa·s", "CRC / Wikipedia Ethanol data page 动力黏度表",  # 名称、单位、来源
    tuple((tc + _K0, eta * 1.0e-3) for tc, eta in (  # 摄氏温度与 mPa·s 换算为 SI
        (0, 1.720), (5, 1.546), (10, 1.394), (15, 1.261), (20, 1.144), (25, 1.040),  # 0–25 °C
        (30, 0.948), (40, 0.794), (50, 0.670), (60, 0.570), (70, 0.487), (75, 0.452),  # 30–75 °C
    )),  # 数据结束
)  # 基准结束

CRC_KCL_CRYSTAL_DENSITY = ReferenceData(  # KCl 晶体密度基准
    "KCl 晶体密度", "kg/m^3", "CRC Handbook / 无机物性手册, ρ(KCl,s,298 K)=1.98 g/cm^3",  # 名称、单位、来源
    ((298.15, 1.98e3),),  # 298.15 K 参考密度
)  # 基准结束

CRC_KCL_LATTICE_ENERGY = ReferenceData(  # KCl 晶格能基准
    "KCl 晶格能", "J/mol", "CRC / 热化学循环 (Born-Haber), U(KCl)=715 kJ/mol",  # 名称、单位、来源
    ((298.15, 715.0e3),),  # 参考晶格能
)  # 基准结束

PERRY_KCL_SOLUBILITY = ReferenceData(  # KCl 水溶液溶解度基准
    "KCl 水中溶解度", "g/100g H2O", "Perry's Chemical Engineers' Handbook Table 6.7 / periodensystem-online",  # 名称、单位、来源
    tuple((tc + _K0, s) for tc, s in (  # 摄氏温度与 g/100g H2O 溶解度
        (0, 27.78), (10, 30.91), (20, 34.03), (25, 35.54), (30, 37.06), (40, 40.04),  # 0–40 °C
        (50, 42.94), (60, 45.77), (70, 48.50), (80, 51.19), (90, 53.82), (100, 56.37),  # 50–100 °C
    )),  # 数据结束
)  # 基准结束

CHEMLIN_KCL_SOLUTION_DENSITY = ReferenceData(  # KCl 水溶液密度基准
    "KCl 溶液密度", "kg/m^3", "ChemLin 20 °C KCl 水溶液浓度-密度表",  # 名称、单位、来源
    tuple((w, rho * 1.0e3) for w, rho in (  # 质量分数百分数与 g/cm^3
        (5.0, 1.0304), (10.0, 1.0633), (15.0, 1.0974), (20.0, 1.1328), (25.0, 1.1701),  # 5%–25%
    )),  # 数据结束
    x_label="mass_percent",  # 横坐标标签为质量分数
)  # 基准结束

JANAF_KCL_HEAT_CAPACITY = ReferenceData(  # KCl 标准摩尔热容基准
    "KCl 标准摩尔热容", "J/(mol·K)", "NIST-JANAF Thermochemical Tables Cl-038 (298.15 K)",  # 名称、单位、来源
    ((298.15, 51.287),),  # 298.15 K 热容参考值
)  # 基准结束

CRC_MNO2_CRYSTAL_DENSITY = ReferenceData(  # β-MnO2 晶体密度基准
    "MnO2 晶体密度", "kg/m^3", "CRC Handbook / β-MnO2 (pyrolusite) ρ=5.026 g/cm^3",  # 名称、单位、来源
    ((298.15, 5.026e3),),  # 298.15 K 参考密度
)  # 基准结束

CRC_MNO2_DECOMPOSITION_TEMPERATURE = ReferenceData(  # MnO2 热分解温度基准
    "MnO2 热分解温度", "K", "CRC / Wikipedia, β-MnO2 在 535 °C (808 K) 分解为 Mn2O3 + O2",  # 名称、单位、来源
    ((0.0, 808.0),),  # 参考分解温度
    x_label="state_index",  # 横坐标标签
)  # 基准结束

CRC_MNO2_HEAT_CAPACITY = ReferenceData(  # MnO2 标准摩尔热容基准
    "MnO2 标准摩尔热容", "J/(mol·K)", "CRC Handbook / Wikipedia MnO2 Cp°(298.15 K)=54.1 J/(mol·K)",  # 名称、单位、来源
    ((298.15, 54.1),),  # 298.15 K 热容参考值
)  # 基准结束

IUPAC_MNO2_OXIDATION_STATE = ReferenceData(  # MnO2 中 Mn 氧化数基准
    "MnO2 中 Mn 氧化数", "1", "IUPAC 命名 manganese(IV) oxide，Mn 形式氧化态 +4",  # 名称、单位、来源
    ((0.0, 4.0),),  # 参考氧化态
    x_label="state_index",  # 横坐标标签
)  # 基准结束

REFERENCE_REGISTRY: dict[str, ReferenceData] = {  # 参考数据集注册表
    "ethanol_molar_mass": MOLAR_MASS_ETHANOL,  # 乙醇摩尔质量
    "kcl_molar_mass": MOLAR_MASS_KCL,  # 氯化钾摩尔质量
    "mno2_molar_mass": MOLAR_MASS_MNO2,  # 二氧化锰摩尔质量
    "ethanol_vapor_pressure": CRC_ETHANOL_VAPOR_PRESSURE,  # 乙醇蒸气压
    "ethanol_vaporization_enthalpy": NIST_ETHANOL_VAPORIZATION_ENTHALPY,  # 乙醇汽化焓
    "ethanol_combustion_enthalpy": NIST_ETHANOL_COMBUSTION_ENTHALPY,  # 乙醇燃烧焓
    "ethanol_density": LANGE_ETHANOL_DENSITY,  # 乙醇液态密度
    "ethanol_viscosity": CRC_ETHANOL_VISCOSITY,  # 乙醇动力黏度
    "kcl_crystal_density": CRC_KCL_CRYSTAL_DENSITY,  # KCl 晶体密度
    "kcl_lattice_energy": CRC_KCL_LATTICE_ENERGY,  # KCl 晶格能
    "kcl_solubility": PERRY_KCL_SOLUBILITY,  # KCl 溶解度
    "kcl_solution_density": CHEMLIN_KCL_SOLUTION_DENSITY,  # KCl 溶液密度
    "kcl_heat_capacity": JANAF_KCL_HEAT_CAPACITY,  # KCl 热容
    "mno2_crystal_density": CRC_MNO2_CRYSTAL_DENSITY,  # MnO2 晶体密度
    "mno2_decomposition_temperature": CRC_MNO2_DECOMPOSITION_TEMPERATURE,  # MnO2 分解温度
    "mno2_heat_capacity": CRC_MNO2_HEAT_CAPACITY,  # MnO2 热容
    "mno2_oxidation_state": IUPAC_MNO2_OXIDATION_STATE,  # MnO2 氧化态
}  # 注册表结束

# 模型输入参数（文献给定常数，不作为拟合目标，便于区分模型预测与权威基准）
_ETHANOL_TC = 514.0  # 乙醇临界温度 K（NIST）
_ETHANOL_PC = 6.324e6  # 乙醇临界压强 Pa（NIST）
_ETHANOL_Z_RA = 0.250  # 乙醇 Rackett 压缩因子（Cheméo RefData）
_ETHANOL_HF = {  # 乙醇燃烧反应标准生成焓表，单位 kJ/mol
    "C2H5OH(l)": -277.38,  # 液态乙醇（NIST）
    "O2(g)": 0.0,  # 氧气参考态
    "CO2(g)": -393.51,  # 二氧化碳（NIST）
    "H2O(l)": -285.83,  # 液态水（NIST）
}  # 生成焓表结束
_ETHANOL_S = {  # 乙醇燃烧反应标准摩尔熵表，单位 J/(mol·K)
    "C2H5OH(l)": 159.9,  # 液态乙醇（NIST）
    "O2(g)": 205.15,  # 氧气
    "CO2(g)": 213.79,  # 二氧化碳
    "H2O(l)": 69.91,  # 液态水
}  # 熵表结束
_ETHANOL_COMBUSTION_STOICH = {"CO2(g)": 2.0, "H2O(l)": 3.0, "C2H5OH(l)": -1.0, "O2(g)": -3.0}  # 燃烧反应计量
_KCL_A_LATTICE = 629.2e-12  # KCl 晶胞边 a = 629.2 pm（NaCl 型面心立方，ChemLin）
_KCL_MADELUNG = 1.747565  # NaCl 型晶格 Madelung 常数
_KCL_BORN_EXPONENT = 9.0  # K+/Cl- 平均 Born 排斥指数
_KCL_SOL_T1, _KCL_SOL_T2 = 293.15, 373.15  # KCl 溶解度标定温度 20 °C 与 100 °C
_KCL_SOL_S1, _KCL_SOL_S2 = 34.03, 56.37  # KCl 溶解度标定点 g/100g H2O
_WATER_DENSITY_20C = 998.2  # 20 °C 纯水密度 kg/m^3（CRC）
_MNO2_A_LATTICE = 4.4008e-10  # β-MnO2 四方晶胞 a = 4.4008 Å
_MNO2_C_LATTICE = 2.8745e-10  # β-MnO2 四方晶胞 c = 2.8745 Å
_MNO2_HF = {"MnO2(s)": -520.0, "Mn2O3(s)": -959.0, "O2(g)": 0.0}  # 分解反应标准生成焓 kJ/mol（CRC）
_MNO2_S = {"MnO2(s)": 53.1, "Mn2O3(s)": 110.5, "O2(g)": 205.15}  # 分解反应标准熵 J/(mol·K)
_MNO2_DECOMP_STOICH = {"Mn2O3(s)": 2.0, "O2(g)": 1.0, "MnO2(s)": -4.0}  # 4MnO2 → 2Mn2O3 + O2


class SubstanceValidationReport:  # 三物质全量验证报告
    """按物质分组汇总所有序列、单点校验与定量结论。"""  # 类文档字符串

    def __init__(self, by_substance, conclusions, tolerance):  # 初始化报告
        """保存分组报告、自动结论与统一容差。"""  # 方法文档字符串
        self.by_substance = dict(by_substance)  # 按物质键保存报告字典
        self.conclusions = tuple(conclusions)  # 自动生成的结论元组
        self.tolerance = float(tolerance)  # 统一容差百分比

    @property  # 展平全部报告
    def all_reports(self) -> list[SeriesReport]:  # 返回全部 SeriesReport 列表
        """按物质顺序展平全部单指标对比报告。"""  # 属性文档字符串
        out: list[SeriesReport] = []  # 初始化结果列表
        for reports in self.by_substance.values():  # 遍历各物质
            out.extend(reports.values())  # 追加该物质全部指标报告
        return out  # 返回展平列表

    def summary_table(self) -> list[dict[str, Any]]:  # 生成含物质列的摘要表
        """按物质与指标汇总 MAPE、最大误差与精度等级。"""  # 方法文档字符串
        out: list[dict[str, Any]] = []  # 初始化摘要列表
        for substance, reports in self.by_substance.items():  # 遍历物质
            for key, rep in reports.items():  # 遍历指标
                out.append({  # 追加一行摘要
                    "substance": substance,  # 物质键
                    "label": _SUBSTANCE_LABELS[substance],  # 中文显示名
                    "key": key,  # 指标键
                    "name": rep.name,  # 指标名称
                    "unit": rep.unit,  # 单位
                    "n_points": len(rep.rows),  # 参考点数
                    "mape": rep.mape,  # 平均绝对相对误差
                    "max_rel_error": rep.max_rel_error,  # 最大相对误差
                    "grade": rep.grade,  # 精度等级
                    "source": rep.source,  # 数据来源
                })  # 追加结束
        return out  # 返回摘要表

    def to_dict(self) -> dict[str, Any]:  # 转换为可 JSON 序列化字典
        """导出包含逐点明细的完整验证结果。"""  # 方法文档字符串
        return {  # 构造字典
            "tolerance_percent": self.tolerance,  # 容差
            "substances": {k: {rk: rv.to_dict() for rk, rv in v.items()} for k, v in self.by_substance.items()},  # 分组报告
            "summary": self.summary_table(),  # 摘要表
            "conclusions": list(self.conclusions),  # 结论列表
        }  # 返回字典


def get_reference(key: str) -> ReferenceData:  # 查询参考数据集
    """按注册表键名返回权威参考数据集。"""  # 函数文档字符串
    if key not in REFERENCE_REGISTRY:  # 检查键是否存在
        raise DataNotFoundError(f"参考数据集中不存在: {key!r}")  # 抛出数据缺失异常
    return REFERENCE_REGISTRY[key]  # 返回参考集


def available_references() -> tuple[str, ...]:  # 列出全部参考集键名
    """返回全部内嵌权威参考数据集键名。"""  # 函数文档字符串
    return tuple(REFERENCE_REGISTRY.keys())  # 返回键名元组


def _from_reference(name, calculator: Callable[[float], float] | str, ref_key: str, *, tolerance: float = 2.0) -> SeriesReport:  # 通用对比封装
    """以参考数据集自身横坐标调用 compare_series，calculator 可为模型指标键。"""  # 函数文档字符串
    ref = get_reference(ref_key)  # 查询参考数据
    xs = tuple(x for x, _ in ref.points)  # 提取横坐标序列
    func = (lambda x: calculate(calculator, x)) if isinstance(calculator, str) else calculator  # 解析模型函数
    return compare_series(name, xs, func, ref, tolerance=tolerance)  # 返回对比报告


def _molar_mass_kg(substance: str) -> float:  # 由分子式解析得到 SI 摩尔质量
    """将 Formula 的 g/mol 摩尔质量换算为 kg/mol。"""  # 函数文档字符串
    return Formula(_SUBSTANCE_FORMULAS[substance]).molar_mass / 1000.0  # g/mol 除以 1000 得 kg/mol


def calculate(key: str, x: float) -> float:  # 按指标键计算模型预测值
    """对指定指标键与自变量返回模型计算值（SI 单位）。"""  # 函数文档字符串
    calculators: dict[str, Callable[[float], float]] = {  # 指标计算函数分发表
        "ethanol_molar_mass": lambda _: _molar_mass_kg("ethanol"),  # 乙醇摩尔质量
        "kcl_molar_mass": lambda _: _molar_mass_kg("kcl"),  # KCl 摩尔质量
        "mno2_molar_mass": lambda _: _molar_mass_kg("mno2"),  # MnO2 摩尔质量
        "ethanol_vapor_pressure": lambda t: antoine_vapor_pressure("ethanol", t).to("Pa").magnitude,  # 乙醇蒸气压
        "ethanol_vaporization_enthalpy": lambda _: clausius_clapeyron(  # 乙醇汽化焓（两点-Clapeyron）
            antoine_vapor_pressure("ethanol", 293.15).to("Pa").magnitude,  # 20 °C 饱和压强
            antoine_vapor_pressure("ethanol", 333.15).to("Pa").magnitude,  # 60 °C 饱和压强
            293.15, 333.15,  # 对应温度
        ),  # Clausius-Clapeyron 结束
        "ethanol_combustion_enthalpy": lambda _: materials.reaction_enthalpy_entropy(  # 乙醇燃烧焓
            _ETHANOL_COMBUSTION_STOICH, _ETHANOL_HF, _ETHANOL_S  # 计量与热化学表
        )[0],  # 只取反应焓 J/mol
        "ethanol_density": lambda t: materials.rackett_liquid_density(  # 乙醇 Rackett 密度
            t, _ETHANOL_TC, _ETHANOL_PC, _ETHANOL_Z_RA, _molar_mass_kg("ethanol")  # 参数与摩尔质量
        ),  # Rackett 调用结束
        "ethanol_viscosity": lambda t: _ethanol_viscosity_at(t),  # 乙醇 Arrhenius 黏度
        "kcl_crystal_density": lambda _: materials.crystal_density(  # KCl 晶体密度
            _molar_mass_kg("kcl"), _KCL_A_LATTICE, Z=4.0  # NaCl 型 Z=4
        ),  # 晶胞密度结束
        "kcl_lattice_energy": lambda _: abs(materials.born_lande_lattice_energy(  # KCl 晶格能绝对值
            1.0, 1.0, _KCL_A_LATTICE / 2.0, _KCL_MADELUNG, _KCL_BORN_EXPONENT  # 电荷、间距与 Madelung 常数
        )),  # 取晶格能绝对值
        "kcl_solubility": lambda t: materials.vant_hoff_solubility(  # KCl 溶解度外推
            t, _KCL_SOL_T1, _KCL_SOL_S1,  # 目标温度与 20 °C 参考点
            materials.calibrate_vant_hoff(_KCL_SOL_T1, _KCL_SOL_S1, _KCL_SOL_T2, _KCL_SOL_S2),  # 两点标定溶解焓
        ),  # van't Hoff 调用结束
        "kcl_solution_density": lambda w: materials.ideal_solution_density(  # KCl 溶液密度
            w, materials.crystal_density(_molar_mass_kg("kcl"), _KCL_A_LATTICE, Z=4.0), _WATER_DENSITY_20C  # 参数
        ),  # 体积加和结束
        "kcl_heat_capacity": lambda _: materials.dulong_petit_heat_capacity(2),  # KCl 杜隆-珀替热容
        "mno2_crystal_density": lambda _: materials.crystal_density(  # MnO2 晶体密度
            _molar_mass_kg("mno2"), _MNO2_A_LATTICE, c=_MNO2_C_LATTICE, Z=2.0  # 金红石型 Z=2
        ),  # 晶胞密度结束
        "mno2_decomposition_temperature": lambda _: materials.thermal_decomposition_temperature(  # MnO2 分解温度
            _MNO2_DECOMP_STOICH, _MNO2_HF, _MNO2_S  # 分解反应计量与热化学表
        ),  # 分解温度结束
        "mno2_heat_capacity": lambda _: materials.dulong_petit_heat_capacity(3),  # MnO2 杜隆-珀替热容
        "mno2_oxidation_state": lambda _: materials.oxidation_number(  # MnO2 中 Mn 氧化数
            Formula("MnO2").counts, "Mn", "O", anion_ox=-2.0  # 元素计数与氧 -2 价
        ),  # 氧化态结束
    }  # 分发表结束
    if key not in calculators:  # 检查指标键是否支持
        raise DataNotFoundError(f"不支持的模型指标键: {key!r}")  # 抛出数据缺失异常
    return float(calculators[key](float(x)))  # 返回模型预测值


def _ethanol_viscosity_at(T: float) -> float:  # 两点标定的乙醇 Arrhenius 黏度
    """用 0 °C 与 75 °C CRC 实测黏度标定 Arrhenius 参数后计算任意温度黏度。"""  # 函数文档字符串
    a, ea = materials.calibrate_arrhenius_viscosity(  # 两点标定流动活化能与指前因子
        273.15, 1.720e-3, 348.15, 0.452e-3  # 0 °C 与 75 °C 实测黏度 Pa·s
    )  # 标定结束
    return materials.arrhenius_viscosity(T, a, ea)  # 返回目标温度的动力黏度


def compare_molar_mass(substance: str, *, tolerance: float = 2.0) -> SeriesReport:  # 对比摩尔质量
    """对比指定物质的分子式摩尔质量计算值与 NIST 标准摩尔质量。"""  # 函数文档字符串
    key = substance.strip().lower()  # 规范化物质名称
    if key not in _SUBSTANCE_FORMULAS:  # 检查物质是否受支持
        raise DataNotFoundError(f"不支持的物质: {substance!r}")  # 抛出数据缺失异常
    return _from_reference(  # 调用通用对比
        f"{_SUBSTANCE_LABELS[key]} 摩尔质量", lambda _: calculate(f"{key}_molar_mass", 0.0),  # 模型函数
        f"{key}_molar_mass", tolerance=tolerance,  # 参考键与容差
    )  # 返回结果


def compare_ethanol_vapor_pressure(*, tolerance: float = 2.0) -> SeriesReport:  # 乙醇蒸气压对比
    """对比内置 Antoine 方程与 CRC 实测蒸气压表。"""  # 函数文档字符串
    return _from_reference("乙醇饱和蒸气压", "ethanol_vapor_pressure", "ethanol_vapor_pressure", tolerance=tolerance)  # 返回结果


def compare_ethanol_vaporization_enthalpy(*, tolerance: float = 2.0) -> SeriesReport:  # 乙醇汽化焓对比
    """对比 Clausius-Clapeyron 两点反推汽化焓与 NIST 标准汽化焓。"""  # 函数文档字符串
    return _from_reference("乙醇标准汽化焓", "ethanol_vaporization_enthalpy", "ethanol_vaporization_enthalpy", tolerance=tolerance)  # 返回结果


def compare_ethanol_combustion_enthalpy(*, tolerance: float = 2.0) -> SeriesReport:  # 乙醇燃烧焓对比
    """对比标准生成焓加和燃烧焓与 NIST/CRC 燃烧焓基准。"""  # 函数文档字符串
    return _from_reference("乙醇标准燃烧焓", "ethanol_combustion_enthalpy", "ethanol_combustion_enthalpy", tolerance=tolerance)  # 返回结果


def compare_ethanol_density(*, tolerance: float = 2.0) -> SeriesReport:  # 乙醇密度对比
    """对比 Rackett 饱和液体密度与 Lange's 手册实测密度表。"""  # 函数文档字符串
    return _from_reference("乙醇液态密度", "ethanol_density", "ethanol_density", tolerance=tolerance)  # 返回结果


def compare_ethanol_viscosity(*, tolerance: float = 2.0) -> SeriesReport:  # 乙醇黏度对比
    """对比两点标定 Arrhenius 黏度与 CRC 实测黏度表。"""  # 函数文档字符串
    return _from_reference("乙醇动力黏度", "ethanol_viscosity", "ethanol_viscosity", tolerance=tolerance)  # 返回结果


def compare_kcl_crystal_density(*, tolerance: float = 2.0) -> SeriesReport:  # KCl 晶体密度对比
    """对比 NaCl 型晶胞计算密度与 CRC 实测密度。"""  # 函数文档字符串
    return _from_reference("KCl 晶体密度", "kcl_crystal_density", "kcl_crystal_density", tolerance=tolerance)  # 返回结果


def compare_kcl_lattice_energy(*, tolerance: float = 2.0) -> SeriesReport:  # KCl 晶格能对比
    """对比 Born-Landé 晶格能与 Born-Haber 热化学循环晶格能。"""  # 函数文档字符串
    return _from_reference("KCl 晶格能", "kcl_lattice_energy", "kcl_lattice_energy", tolerance=tolerance)  # 返回结果


def compare_kcl_solubility(*, tolerance: float = 2.0) -> SeriesReport:  # KCl 溶解度对比
    """对比两点标定 van't Hoff 溶解度曲线与 Perry 手册实测表。"""  # 函数文档字符串
    return _from_reference("KCl 水中溶解度", "kcl_solubility", "kcl_solubility", tolerance=tolerance)  # 返回结果


def compare_kcl_solution_density(*, tolerance: float = 2.0) -> SeriesReport:  # KCl 溶液密度对比
    """对比体积加和理想溶液密度与 ChemLin 实测浓度-密度表。"""  # 函数文档字符串
    return _from_reference("KCl 溶液密度", "kcl_solution_density", "kcl_solution_density", tolerance=tolerance)  # 返回结果


def compare_kcl_heat_capacity(*, tolerance: float = 2.0) -> SeriesReport:  # KCl 热容对比
    """对比 Dulong-Petit 经典热容与 NIST-JANAF 298.15 K 实测热容。"""  # 函数文档字符串
    return _from_reference("KCl 标准摩尔热容", "kcl_heat_capacity", "kcl_heat_capacity", tolerance=tolerance)  # 返回结果


def compare_mno2_crystal_density(*, tolerance: float = 2.0) -> SeriesReport:  # MnO2 晶体密度对比
    """对比 β-MnO2 金红石型晶胞 X 射线密度与 CRC 实测密度。"""  # 函数文档字符串
    return _from_reference("MnO2 晶体密度", "mno2_crystal_density", "mno2_crystal_density", tolerance=tolerance)  # 返回结果


def compare_mno2_decomposition_temperature(*, tolerance: float = 2.0) -> SeriesReport:  # MnO2 分解温度对比
    """对比一阶 ΔrH/ΔrS 分解平衡温度与 CRC 实测分解温度。"""  # 函数文档字符串
    return _from_reference("MnO2 热分解温度", "mno2_decomposition_temperature", "mno2_decomposition_temperature", tolerance=tolerance)  # 返回结果


def compare_mno2_heat_capacity(*, tolerance: float = 2.0) -> SeriesReport:  # MnO2 热容对比
    """对比 Dulong-Petit 经典热容与 CRC 实测热容。"""  # 函数文档字符串
    return _from_reference("MnO2 标准摩尔热容", "mno2_heat_capacity", "mno2_heat_capacity", tolerance=tolerance)  # 返回结果


def compare_mno2_oxidation_state(*, tolerance: float = 2.0) -> SeriesReport:  # MnO2 氧化态对比
    """对比电中性氧化数计算与 IUPAC 命名中的 Mn(IV) 氧化态。"""  # 函数文档字符串
    return _from_reference("MnO2 中 Mn 氧化数", "mno2_oxidation_state", "mno2_oxidation_state", tolerance=tolerance)  # 返回结果


_SUBSTANCE_CHECK_MAP = {  # 物质到对比函数映射
    "ethanol": (  # 乙醇指标集合
        ("molar_mass", compare_molar_mass, ("ethanol",)),  # 摩尔质量
        ("vapor_pressure", compare_ethanol_vapor_pressure, ()),  # 蒸气压
        ("vaporization_enthalpy", compare_ethanol_vaporization_enthalpy, ()),  # 汽化焓
        ("combustion_enthalpy", compare_ethanol_combustion_enthalpy, ()),  # 燃烧焓
        ("density", compare_ethanol_density, ()),  # 液态密度
        ("viscosity", compare_ethanol_viscosity, ()),  # 动力黏度
    ),  # 乙醇结束
    "kcl": (  # 氯化钾指标集合
        ("molar_mass", compare_molar_mass, ("kcl",)),  # 摩尔质量
        ("crystal_density", compare_kcl_crystal_density, ()),  # 晶体密度
        ("lattice_energy", compare_kcl_lattice_energy, ()),  # 晶格能
        ("solubility", compare_kcl_solubility, ()),  # 溶解度
        ("solution_density", compare_kcl_solution_density, ()),  # 溶液密度
        ("heat_capacity", compare_kcl_heat_capacity, ()),  # 热容
    ),  # KCl 结束
    "mno2": (  # 二氧化锰指标集合
        ("molar_mass", compare_molar_mass, ("mno2",)),  # 摩尔质量
        ("crystal_density", compare_mno2_crystal_density, ()),  # 晶体密度
        ("decomposition_temperature", compare_mno2_decomposition_temperature, ()),  # 分解温度
        ("heat_capacity", compare_mno2_heat_capacity, ()),  # 热容
        ("oxidation_state", compare_mno2_oxidation_state, ()),  # 氧化态
    ),  # MnO2 结束
}  # 映射结束


def validate_substance(substance: str, *, tolerance: float = 2.0) -> dict[str, SeriesReport]:  # 验证单一物质
    """运行指定物质的全部真实数据对比并返回按指标键索引的报告字典。"""  # 函数文档字符串
    key = substance.strip().lower()  # 规范化物质名称
    if key not in _SUBSTANCE_CHECK_MAP:  # 检查物质受支持
        raise DataNotFoundError(f"不支持验证的物质: {substance!r}")  # 抛出数据缺失异常
    if tolerance <= 0:  # 检查容差为正
        raise ValidationError("tolerance 必须大于 0")  # 抛出容差异常
    return {  # 构造报告字典
        name: func(*args, tolerance=tolerance)  # 调用对应对比函数
        for name, func, args in _SUBSTANCE_CHECK_MAP[key]  # 遍历指标定义
    }  # 返回字典


def validate_all(*, tolerance: float = 2.0) -> SubstanceValidationReport:  # 三物质全量验证
    """对乙醇、KCl、MnO2 全部指标执行真实数据对比并生成定量结论。"""  # 函数文档字符串
    if tolerance <= 0:  # 检查容差为正
        raise ValidationError("tolerance 必须大于 0")  # 抛出容差异常
    by_substance = {k: validate_substance(k, tolerance=tolerance) for k in SUBSTANCES}  # 逐物质验证
    all_reports = [r for reports in by_substance.values() for r in reports.values()]  # 展平全部报告
    grades = {g: sum(1 for r in all_reports if r.grade == g) for g in "ABCD"}  # 统计等级分布
    best = min(all_reports, key=lambda r: r.mape)  # 平均误差最小项
    worst = max(all_reports, key=lambda r: r.mape)  # 平均误差最大项
    over_tol = [r.name for r in all_reports if r.max_rel_error > tolerance]  # 超出容差的指标
    ethanol = by_substance["ethanol"]  # 乙醇报告集合
    kcl = by_substance["kcl"]  # KCl 报告集合
    mno2 = by_substance["mno2"]  # MnO2 报告集合
    conclusions = (  # 自动生成定量结论
        f"共完成 3 种物质（乙醇、KCl、MnO2）、{len(all_reports)} 组指标、{sum(len(r.rows) for r in all_reports)} 个权威参考点的对比，等级分布 A={grades['A']}、B={grades['B']}、C={grades['C']}、D={grades['D']}。",  # 总体统计
        f"最精确项为「{best.name}」，MAPE={best.mape:.4f}%；偏差最大项为「{worst.name}」，MAPE={worst.mape:.4f}%。",  # 极值项
        f"乙醇内置 Antoine 方程对 CRC 蒸气压表 MAPE={ethanol['vapor_pressure'].mape:.3f}%，最大相对误差 {ethanol['vapor_pressure'].max_rel_error:.3f}%，而 Clausius-Clapeyron 汽化焓仅偏差 {ethanol['vaporization_enthalpy'].max_rel_error:.3f}%。",  # 乙醇结论
        f"乙醇 Rackett 方程（Z_RA={_ETHANOL_Z_RA}）密度 MAPE={ethanol['density'].mape:.3f}%，若将 Z_RA 标定至约 0.254 可显著降低系统偏差；两点标定 Arrhenius 黏度 MAPE={ethanol['viscosity'].mape:.3f}%。",  # 乙醇物性结论
        f"KCl NaCl 型晶胞密度偏差 {kcl['crystal_density'].max_rel_error:.3f}%（{kcl['crystal_density'].grade} 级），Born-Landé(n={_KCL_BORN_EXPONENT:g}) 晶格能偏低 {kcl['lattice_energy'].max_rel_error:.3f}%，增大 Born 指数至约 12 可收敛至约 1%。",  # KCl 晶体结论
        f"KCl van't Hoff 溶解度两点外推 MAPE={kcl['solubility'].mape:.3f}%，表观溶解焓仅 {materials.calibrate_vant_hoff(_KCL_SOL_T1, _KCL_SOL_S1, _KCL_SOL_T2, _KCL_SOL_S2) / 1000.0:.2f} kJ/mol，说明离子活度系数随浓度变化显著。",  # KCl 溶解度结论
        f"MnO2 金红石型晶胞 X 射线密度高于实测体积密度 {mno2['crystal_density'].max_rel_error:.3f}%，反映氧缺位与多晶孔隙；Dulong-Petit 高估热容 {mno2['heat_capacity'].max_rel_error:.2f}%，经典晶格极限不适用于过渡金属氧化物。",  # MnO2 结构与热容结论
        f"MnO2 分解反应 4MnO2→2Mn2O3+O2 的一阶热力学平衡温度 {calculate('mno2_decomposition_temperature', 0.0):.1f} K 相对实测 808 K 偏差 {mno2['decomposition_temperature'].max_rel_error:.2f}%，需计入 ΔCp 与氧分压修正。",  # MnO2 分解结论
        f"超出 ±{tolerance:g}% 容差的指标：{'、'.join(over_tol) if over_tol else '无'}。",  # 容差判定
    )  # 结论结束
    return SubstanceValidationReport(by_substance=by_substance, conclusions=conclusions, tolerance=tolerance)  # 返回总报告
