"""H₂O 专项研究模块：水的相平衡、液态物性、热化学、解离平衡与光谱。"""  # 模块文档字符串

from dataclasses import dataclass, field  # 导入数据类装饰器与字段工厂
from typing import Any  # 导入任意类型注解

import numpy as np  # 导入 NumPy 用于数组计算

from ..core.constants import R  # 导入摩尔气体常数
from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.units import Quantity, to_si_value  # 导入带单位物理量与 SI 换算工具
from ..core.validate import require_positive  # 导入正数校验函数
from ..spectroscopy.simulate import simulate_spectrum  # 导入谱图模拟函数
from ..spectroscopy.spectrum import Spectrum  # 导入谱图数据结构
from ..thermo.gas import (  # 导入状态方程函数
    ideal_gas_pressure, peng_robinson_pressure, van_der_waals_pressure,  # 理想气体、PR 与 vdW 方程
)  # 导入结束
from ..thermo.properties import van_der_waals_constants  # 导入范德华参数估算函数
from ..thermo.thermochemistry import ReactionResult, reaction_thermochemistry  # 导入反应热力学结果类型与函数

__all__ = [  # 声明公开导出列表
    "H2O_MOLAR_MASS", "H2O_TRIPLE_POINT", "H2O_CRITICAL_POINT",  # 基本常数
    "H2O_NORMAL_BOILING_POINT", "H2O_MELTING_POINT", "H2O_DENSITY_MAX_T",  # 特征温度
    "H2O_IR_PEAKS", "WaterProperties", "WaterIonization", "H2OStudyResult",  # 数据模型与红外峰表
    "validate_temperature", "saturation_pressure", "enthalpy_of_vaporization",  # 相平衡函数
    "saturation_curve", "liquid_properties", "ionization", "formation_thermodynamics",  # 物性与热化学函数
    "eos_comparison", "ir_spectrum", "study",  # 对比、光谱与一站式研究入口
]  # 导出列表结束

H2O_MOLAR_MASS = 18.01528e-3  # 水的摩尔质量，单位 kg/mol
H2O_TRIPLE_POINT = (273.16, 611.657)  # 三相点 (T/K, P/Pa)，IAPWS 参考值
H2O_CRITICAL_POINT = (647.096, 22.064e6)  # 临界点 (T/K, P/Pa)，IAPWS-IF97 参考值
H2O_NORMAL_BOILING_POINT = 373.124  # 标准大气压下沸点，单位 K
H2O_MELTING_POINT = 273.15  # 常压冰点，单位 K
H2O_DENSITY_MAX_T = 277.13  # 液态水密度最大温度，单位 K（约 3.98 °C）
H2O_IR_PEAKS = (  # 液态水红外特征峰 (中心波数 cm^-1, 相对强度, 归属说明)
    (3400.0, 1.00, "O-H 伸缩振动（氢键导致宽峰）"),  # 羟基伸缩带
    (1640.0, 0.42, "H-O-H 弯曲振动"),  # 弯曲振动带
    (700.0, 0.18, "分子间摇摆/振动弛豫"),  # 低频带
)  # 红外特征峰表结束

_WAGNER_COEFF = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)  # IAPWS-IF97 饱和线系数
_LIQUID_T_MIN = 273.15  # 液态物性经验式下限，单位 K
_LIQUID_T_MAX = 373.15  # 液态物性经验式上限，单位 K
_WATSON_REF_HVAP = 2257.0e3  # 373.15 K 处汽化焓参考值，单位 J/kg（Watson 关联式基准）


@dataclass(frozen=True)  # 定义不可变液态水物性结果类
class WaterProperties:  # 液态水常压物性快照
    """给定温度下的液态水常压物性（SI 单位）。"""  # 类文档字符串

    T: float  # 热力学温度，K
    density: float  # 质量密度，kg/m^3
    viscosity: float  # 动力黏度，Pa·s
    surface_tension: float  # 表面张力，N/m
    dielectric_constant: float  # 相对介电常数，无量纲
    heat_capacity: float  # 比定压热容，J/(kg·K)
    molar_volume: float  # 摩尔体积，m^3/mol
    source: str = "经验关联式（0–100 °C，常压）"  # 数据来源与适用范围说明


@dataclass(frozen=True)  # 定义不可变水解离结果类
class WaterIonization:  # 水自偶电离结果
    """水的离子积 Kw、pKw 与中性 pH。"""  # 类文档字符串

    T: float  # 热力学温度，K
    pKw: float  # 离子积负对数，无量纲
    Kw: float  # 离子积 (mol/L)^2
    pH_neutral: float  # 中性溶液 pH = pKw / 2
    source: str = "pKw 三次经验拟合（0–100 °C）"  # 数据来源说明


@dataclass(frozen=True)  # 定义不可变综合研究结果类
class H2OStudyResult:  # H2O 综合研究结果
    """汇集 H₂O 研究全部计算结果与结论的结构化快照。"""  # 类文档字符串

    T: float  # 研究参考温度，K
    properties: WaterProperties  # 液态水物性
    formation: ReactionResult  # 生成反应热化学
    ionization: WaterIonization  # 自偶电离平衡
    saturation: dict[str, np.ndarray]  # 饱和曲线数组（T/P/dHvap）
    eos: dict[str, float]  # 水蒸气状态方程对比压强
    spectrum: Spectrum  # 红外模拟谱图
    conclusions: tuple[str, ...] = field(default_factory=tuple)  # 关键研究结论列表

    def to_dict(self) -> dict[str, Any]:  # 转换为可 JSON 序列化的字典
        """把关键数值与结论导出为可序列化字典。"""  # 方法文档字符串
        return {  # 构造导出字典
            "T_K": self.T,  # 参考温度
            "properties": {k: v for k, v in vars(self.properties).items()},  # 液态物性字段
            "formation": {  # 生成反应热化学字段
                "delta_H_J_per_mol": self.formation.delta_H,  # 反应焓
                "delta_S_J_per_mol_K": self.formation.delta_S,  # 反应熵
                "delta_G_J_per_mol": self.formation.delta_G,  # 反应吉布斯自由能
                "K": self.formation.K,  # 平衡常数
                "spontaneous": self.formation.spontaneous,  # 自发性
            },  # 热化学字段结束
            "ionization": {k: v for k, v in vars(self.ionization).items()},  # 解离平衡字段
            "saturation_points": len(self.saturation["T"]),  # 饱和曲线采样点数
            "eos": dict(self.eos),  # 状态方程对比结果
            "conclusions": list(self.conclusions),  # 结论列表
        }  # 返回字典


def validate_temperature(T, *, lo: float = 273.15, hi: float = 647.096, name: str = "T") -> float:  # 校验并换算温度
    """接受 Quantity、数值或带单位字符串，返回指定区间内的开尔文温度。"""  # 函数文档字符串
    if isinstance(T, str):  # 若输入为带单位字符串
        T = Quantity.from_string(T)  # 解析为 Quantity 并交由后续换算
    value = require_positive(T, name, unit="K")  # 校验温度为正并换算至 K
    if isinstance(value, np.ndarray):  # 若输入为数组
        raise ValidationError(f"{name} 必须为标量温度")  # 拒绝非标量输入
    if value < lo or value > hi:  # 检查是否超出适用范围
        raise ValidationError(f"{name} 必须在 [{lo}, {hi}] K 内，当前为 {value} K")  # 抛出范围异常
    return float(value)  # 返回转换后的标量温度


def saturation_pressure(T) -> Quantity:  # 计算水的饱和蒸气压
    """用 IAPWS-IF97 Wagner 饱和线方程计算 273.15–647.096 K 的饱和压强。"""  # 函数文档字符串
    t = validate_temperature(T, lo=273.15, hi=H2O_CRITICAL_POINT[0])  # 校验冰点至临界点（IF97 允许外推至 273.15 K）
    tc, pc = H2O_CRITICAL_POINT  # 读取临界温度与临界压强
    tau = 1.0 - t / tc  # 计算对比温差
    a1, a2, a3, a4, a5, a6 = _WAGNER_COEFF  # 解包 IF97 系数
    exponent = (tc / t) * (  # 计算 ln(P/Pc) 的指数项
        a1 * tau + a2 * tau ** 1.5 + a3 * tau ** 3 + a4 * tau ** 3.5 + a5 * tau ** 4 + a6 * tau ** 7.5  # 多项式求和
    )  # 指数项结束
    p_pa = pc * np.exp(exponent)  # 由临界压强还原饱和压强
    result = Quantity(float(p_pa), "Pa")  # 包装为带单位量
    result.metadata = {"model": "IAPWS-IF97 Wagner saturation line", "species": "H2O"}  # 附加模型元数据
    return result  # 返回饱和蒸气压


def enthalpy_of_vaporization(T) -> Quantity:  # 估算水的汽化焓
    """基于 Watson 关联式估算冰点至临界点之间的汽化焓，临界点处归零。"""  # 函数文档字符串
    t = validate_temperature(T, lo=273.15, hi=H2O_CRITICAL_POINT[0])  # 校验适用温区
    tc = H2O_CRITICAL_POINT[0]  # 读取临界温度
    ratio = (tc - t) / (tc - H2O_NORMAL_BOILING_POINT)  # 计算对比温差比
    hvap_per_kg = _WATSON_REF_HVAP * ratio ** 0.38  # 按 Watson 指数 0.38 外推单位质量汽化焓
    result = Quantity(float(hvap_per_kg * H2O_MOLAR_MASS), "J/mol")  # 换算为摩尔汽化焓并包装
    result.metadata = {"model": "Watson correlation", "reference_T_K": H2O_NORMAL_BOILING_POINT}  # 附加元数据
    return result  # 返回汽化焓


def saturation_curve(T_range=None, *, n_points: int = 60) -> dict[str, np.ndarray]:  # 生成饱和曲线数据
    """采样水的饱和蒸气压与汽化焓曲线，默认从三相点到临界点。"""  # 函数文档字符串
    if T_range is None:  # 若未指定温度网格
        temps = np.linspace(H2O_TRIPLE_POINT[0] + 0.01, H2O_CRITICAL_POINT[0] - 0.01, n_points)  # 避开端点奇异点
    else:  # 若用户给定网格
        temps = to_si_value(T_range, "K")  # 转换为开尔文数组
    temps = np.asarray(temps, dtype=np.float64)  # 保证为浮点数组
    if temps.ndim != 1 or temps.size < 2:  # 检查一维且至少两个点
        raise ValidationError("T_range 必须包含至少 2 个温度点")  # 抛出形状异常
    pressures = np.array([saturation_pressure(t).magnitude for t in temps], dtype=np.float64)  # 逐点计算饱和压强
    hvap = np.array([enthalpy_of_vaporization(t).magnitude for t in temps], dtype=np.float64)  # 逐点计算汽化焓
    return {"T": temps, "P": pressures, "dHvap": hvap}  # 返回饱和曲线字典


def liquid_properties(T) -> WaterProperties:  # 计算液态水常压物性
    """计算 0–100 °C 常压液态水的密度、黏度、表面张力、介电常数与比热容。"""  # 函数文档字符串
    t = validate_temperature(T, lo=_LIQUID_T_MIN, hi=_LIQUID_T_MAX)  # 校验液态适用温区
    tc = t - 273.15  # 转换为摄氏温度供经验式使用
    density = 1000.0 * (1.0 - (tc + 288.9414) / (508929.2 * (tc + 68.12963)) * (tc - 3.9863) ** 2)  # Kell 密度公式
    viscosity = 2.414e-5 * 10.0 ** (247.8 / (t - 140.0))  # Vogel 动力黏度公式
    theta = 1.0 - t / H2O_CRITICAL_POINT[0]  # 计算对比温差用于表面张力
    surface_tension = 0.2358 * theta ** 1.256 * (1.0 - 0.625 * theta)  # IAPWS 表面张力经验式
    dielectric = 78.35 * np.exp(-0.00446 * (tc - 25.0))  # 相对介电常数指数经验式
    heat_capacity = 4204.5 - 1.081 * tc + 0.0116 * tc ** 2  # 比定压热容二次经验式
    return WaterProperties(  # 构造物性快照
        T=t, density=float(density), viscosity=float(viscosity),  # 填入温度、密度与黏度
        surface_tension=float(surface_tension), dielectric_constant=float(dielectric),  # 填入表面张力与介电常数
        heat_capacity=float(heat_capacity), molar_volume=float(H2O_MOLAR_MASS / density),  # 填入比热容与摩尔体积
    )  # 返回结果对象


def ionization(T) -> WaterIonization:  # 计算水的自偶电离平衡
    """由 pKw 三次经验拟合计算 0–100 °C 水的离子积与中性 pH。"""  # 函数文档字符串
    t = validate_temperature(T, lo=_LIQUID_T_MIN, hi=_LIQUID_T_MAX)  # 校验液态适用温区
    tc = t - 273.15  # 转换为摄氏温度
    pkw = 14.9432 - 0.04244 * tc + 1.976e-4 * tc ** 2 - 4.16e-7 * tc ** 3  # pKw 三次经验拟合式
    return WaterIonization(T=t, pKw=float(pkw), Kw=float(10.0 ** (-pkw)), pH_neutral=float(pkw / 2.0))  # 返回解离结果


def formation_thermodynamics(T=298.15, *, phase: str = "l") -> ReactionResult:  # 计算水的生成反应热力学
    """计算 H2(g) + 1/2 O2(g) → H2O(phase) 在给定温度下的标准反应热力学。"""  # 函数文档字符串
    t = validate_temperature(T, lo=273.15, hi=1000.0)  # 校验反应温度范围
    if phase not in ("l", "g"):  # 检查相态标识
        raise ValidationError("phase 仅支持 'l'（液态）或 'g'（气态）")  # 抛出相态异常
    stoich = {f"H2O({phase})": 1.0, "H2(g)": -1.0, "O2(g)": -0.5}  # 构造生成反应计量字典
    return reaction_thermochemistry(stoich, t)  # 调用热化学层计算并返回结果


def eos_comparison(T, V_m) -> dict[str, float]:  # 对比水蒸气状态方程
    """在给定温度与摩尔体积下比较理想气体、vdW 与 Peng-Robinson 方程的压强。"""  # 函数文档字符串
    t = validate_temperature(T, lo=H2O_TRIPLE_POINT[0], hi=H2O_CRITICAL_POINT[0])  # 校验温度处于饱和线区间
    vm = require_positive(V_m, "V_m", unit="m^3/mol")  # 校验摩尔体积为正
    tc, pc = H2O_CRITICAL_POINT  # 读取临界参数
    a_vdw, b_vdw = van_der_waals_constants(tc, pc)  # 由临界参数估算 vdW 常数
    p_ig = float(ideal_gas_pressure(1.0, vm, t))  # 理想气体压强
    p_vdw = float(van_der_waals_pressure(1.0, vm, t, a_vdw, b_vdw))  # van der Waals 压强
    p_pr = float(peng_robinson_pressure(1.0, vm, t, tc, pc, 0.344))  # Peng-Robinson 压强（水偏心因子 0.344）
    return {"ideal_gas": p_ig, "van_der_waals": p_vdw, "peng_robinson": p_pr}  # 返回各模型压强字典


def ir_spectrum(x=None, *, fwhm: float = 180.0) -> Spectrum:  # 模拟液态水红外吸收谱
    """按水的三个特征振动带叠加 Voigt/高斯线型，生成模拟红外谱图。"""  # 函数文档字符串
    if fwhm <= 0:  # 检查峰宽正性
        raise ValidationError("fwhm 必须大于 0")  # 抛出峰宽异常
    if x is None:  # 若未提供横轴
        grid = (500.0, 4000.0, 1400)  # 默认中红外区间与采样点数
    else:  # 若用户提供横轴
        grid = np.asarray(to_si_value(x, "cm^-1"), dtype=np.float64)  # 先按波数换算再数组化
    peaks = [(pos, amp) for pos, amp, _ in H2O_IR_PEAKS]  # 提取峰位与相对强度
    spec = simulate_spectrum(peaks, grid, shape="voigt", fwhm=fwhm, x_unit="cm^-1")  # 叠加线型生成谱图
    spec.metadata = {"species": "H2O", "phase": "liquid", "bands": [desc for _, _, desc in H2O_IR_PEAKS]}  # 附加谱带归属
    return spec  # 返回模拟谱图


def study(T=298.15, *, n_points: int = 60) -> H2OStudyResult:  # 一站式 H2O 研究
    """汇总 H₂O 的物性、相平衡、生成热化学、解离、状态方程与红外光谱结果。"""  # 函数文档字符串
    t = validate_temperature(T, lo=_LIQUID_T_MIN, hi=_LIQUID_T_MAX)  # 校验液态参考温度
    props = liquid_properties(t)  # 计算液态物性
    form = formation_thermodynamics(t)  # 计算生成反应热力学
    ion = ionization(t)  # 计算水解离平衡
    curve = saturation_curve(n_points=n_points)  # 计算全温区饱和曲线
    sat_p = saturation_pressure(t)  # 计算参考温度饱和压强
    vm_vapor = 0.985 * float(R * t / sat_p.magnitude)  # 按 Z≈0.985 估算饱和水蒸气摩尔体积
    eos = eos_comparison(t, vm_vapor)  # 对比三种状态方程
    spec = ir_spectrum()  # 模拟红外吸收谱
    conclusions = (  # 组装关键研究结论
        f"在 {t:.2f} K 时液态水密度为 {props.density:.2f} kg/m^3，摩尔体积 {props.molar_volume * 1e6:.2f} cm^3/mol。",  # 密度结论
        f"液态水在 {H2O_DENSITY_MAX_T:.2f} K 附近密度达到最大，体现出氢键导致的反常膨胀。",  # 反常膨胀结论
        f"常压沸点为 {H2O_NORMAL_BOILING_POINT:.2f} K，三相点 {H2O_TRIPLE_POINT[0]:.2f} K / {H2O_TRIPLE_POINT[1]:.1f} Pa，临界点 {H2O_CRITICAL_POINT[0]:.3f} K / {H2O_CRITICAL_POINT[1] / 1e6:.3f} MPa。",  # 相图特征点
        f"标准生成焓 ΔH = {form.delta_H / 1000.0:.2f} kJ/mol，ΔG = {form.delta_G / 1000.0:.2f} kJ/mol，K = {form.K:.3e}。",  # 热化学结论
        f"参考温度下 pKw = {ion.pKw:.3f}，中性 pH = {ion.pH_neutral:.3f}；升温使 Kw 增大、中性 pH 下降。",  # 解离结论
        f"饱和蒸气压在 {t:.2f} K 为 {sat_p.to('kPa').magnitude:.3f} kPa，汽化焓约 {enthalpy_of_vaporization(t).to('kJ/mol').magnitude:.2f} kJ/mol。",  # 相平衡结论
        f"饱和水蒸气（Z≈0.985）下理想气体/vdW/PR 压强分别为 {eos['ideal_gas'] / 1000:.2f}/{eos['van_der_waals'] / 1000:.2f}/{eos['peng_robinson'] / 1000:.2f} kPa，PR 相对理想气体偏差 {(eos['peng_robinson'] / eos['ideal_gas'] - 1.0) * 100:.2f}%。",  # 状态方程结论
        f"红外谱包含 O-H 伸缩 3400 cm^-1、H-O-H 弯曲 1640 cm^-1 与低频摇摆 700 cm^-1 三个特征带。",  # 光谱结论
    )  # 结论列表结束
    return H2OStudyResult(  # 构造综合研究结果
        T=t, properties=props, formation=form, ionization=ion,  # 填入基础结果
        saturation=curve, eos=eos, spectrum=spec, conclusions=conclusions,  # 填入曲线、方程、谱图与结论
    )  # 返回结果
