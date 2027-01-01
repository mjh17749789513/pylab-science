"""H₂O 专项研究模块全功能测试：正常路径、边界与异常抛出。"""  # 模块文档字符串

import json  # 导入 JSON 用于验证结果序列化

import numpy as np  # 导入 NumPy 构造数组
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 导入被测包
from pylab.research import h2o  # 导入 H₂O 研究模块

__all__ = []  # 测试文件无公开导出


def test_constants():  # 测试 H₂O 特征常数
    """验证摩尔质量、三相点、临界点与密度极大点数值。"""  # 函数文档字符串
    assert h2o.H2O_MOLAR_MASS == pytest.approx(18.01528e-3, rel=1e-6)  # 摩尔质量
    assert h2o.H2O_TRIPLE_POINT == (273.16, 611.657)  # 三相点
    assert h2o.H2O_CRITICAL_POINT == (647.096, 22.064e6)  # 临界点
    assert h2o.H2O_DENSITY_MAX_T == pytest.approx(277.13, abs=0.02)  # 密度极大温度
    assert len(h2o.H2O_IR_PEAKS) == 3  # 红外特征峰数量


def test_validate_temperature():  # 测试温度校验与单位换算
    """验证 Quantity 换算、标量要求与范围异常。"""  # 函数文档字符串
    assert h2o.validate_temperature(pl.Quantity(25.0, "degC")) == pytest.approx(298.15)  # 摄氏度换算
    assert h2o.validate_temperature("300 K") == pytest.approx(300.0)  # 带单位字符串解析
    with pytest.raises(pl.ValidationError):  # 期望数组异常
        h2o.validate_temperature([300.0, 310.0])  # 非标量输入
    with pytest.raises(pl.ValidationError):  # 期望下界异常
        h2o.validate_temperature(200.0)  # 低于 273.15 K
    with pytest.raises(pl.ValidationError):  # 期望上界异常
        h2o.validate_temperature(700.0)  # 高于临界点
    with pytest.raises(pl.ValidationError):  # 期望正温度异常
        h2o.validate_temperature(-1.0)  # 负温度


def test_saturation_pressure():  # 测试饱和蒸气压
    """验证 IAPWS-IF97 Wagner 饱和线精度与元数据。"""  # 函数文档字符串
    p_triple = h2o.saturation_pressure(273.16)  # 三相点压强
    assert p_triple.magnitude == pytest.approx(611.657, rel=1e-4)  # 三相点参考值
    assert p_triple.metadata["species"] == "H2O"  # 元数据物种
    p_boil = h2o.saturation_pressure(373.124)  # 常压沸点压强
    assert p_boil.to("kPa").magnitude == pytest.approx(101.325, rel=2e-4)  # 标准大气压
    assert h2o.saturation_pressure(647.096).to("MPa").magnitude == pytest.approx(22.064, rel=1e-4)  # 临界压强
    with pytest.raises(pl.ValidationError):  # 期望越界异常
        h2o.saturation_pressure(650.0)  # 超临界温度
    with pytest.raises(pl.ValidationError):  # 期望下界异常
        h2o.saturation_pressure(270.0)  # 低于三相点


def test_enthalpy_of_vaporization():  # 测试汽化焓
    """验证 Watson 关联式在沸点与临界点的表现。"""  # 函数文档字符串
    hvap = h2o.enthalpy_of_vaporization(373.15)  # 沸点汽化焓
    assert hvap.to("kJ/mol").magnitude == pytest.approx(40.659, rel=2e-3)  # 参考汽化焓
    assert hvap.metadata["model"] == "Watson correlation"  # 元数据模型
    assert h2o.enthalpy_of_vaporization(647.096).magnitude == pytest.approx(0.0, abs=1e-9)  # 临界点归零
    with pytest.raises(pl.ValidationError):  # 期望越界异常
        h2o.enthalpy_of_vaporization(700.0)  # 超临界


def test_saturation_curve():  # 测试饱和曲线采样
    """验证默认网格、自定义网格与异常输入。"""  # 函数文档字符串
    curve = h2o.saturation_curve(n_points=40)  # 默认三相点至临界点
    assert curve["T"].size == 40  # 采样点数
    assert np.all(np.diff(curve["P"]) > 0)  # 压强随温度单调递增
    assert curve["dHvap"][-1] < curve["dHvap"][0]  # 汽化焓随温度下降
    custom = h2o.saturation_curve([300.0, 320.0, 340.0])  # 自定义网格
    assert custom["P"].size == 3  # 自定义点数
    with pytest.raises(pl.ValidationError):  # 期望点数异常
        h2o.saturation_curve([300.0])  # 仅一个温度点
    with pytest.raises(pl.ValidationError):  # 期望越界异常
        h2o.saturation_curve([300.0, 700.0])  # 含超临界温度


def test_liquid_properties():  # 测试液态水物性
    """验证密度、黏度、表面张力、介电常数与比热容。"""  # 函数文档字符串
    p = h2o.liquid_properties(pl.Quantity(25.0, "degC"))  # 25 摄氏度物性
    assert isinstance(p, h2o.WaterProperties)  # 返回类型
    assert p.density == pytest.approx(997.075, abs=0.1)  # 密度参考值
    assert p.viscosity == pytest.approx(0.000890, rel=2e-3)  # 黏度参考值
    assert p.surface_tension == pytest.approx(0.07197, rel=2e-3)  # 表面张力参考值
    assert p.dielectric_constant == pytest.approx(78.35, rel=1e-3)  # 介电常数参考值
    assert p.heat_capacity == pytest.approx(4184.7, abs=2.0)  # 比热容参考值
    assert p.molar_volume == pytest.approx(h2o.H2O_MOLAR_MASS / p.density)  # 摩尔体积一致性
    assert "0–100" in p.source  # 适用范围说明
    assert h2o.liquid_properties(277.13).density > h2o.liquid_properties(298.15).density  # 密度反常
    assert h2o.liquid_properties(273.15).density < 1000.0  # 冰点密度
    with pytest.raises(pl.ValidationError):  # 期望上界异常
        h2o.liquid_properties(380.0)  # 超常压沸点
    with pytest.raises(pl.ValidationError):  # 期望下界异常
        h2o.liquid_properties(270.0)  # 低于冰点


def test_ionization():  # 测试水解离平衡
    """验证 pKw、Kw 与中性 pH 及温度趋势。"""  # 函数文档字符串
    ion = h2o.ionization(298.15)  # 25 摄氏度解离平衡
    assert isinstance(ion, h2o.WaterIonization)  # 返回类型
    assert ion.pKw == pytest.approx(14.0, abs=0.01)  # pKw 参考值
    assert ion.Kw == pytest.approx(1.0e-14, rel=2e-2)  # Kw 参考值
    assert ion.pH_neutral == pytest.approx(7.0, abs=0.01)  # 中性 pH
    hot = h2o.ionization(373.15)  # 100 摄氏度解离平衡
    assert hot.pKw < ion.pKw  # 升温 pKw 下降
    assert hot.Kw > ion.Kw  # 升温 Kw 增大
    assert "三次" in hot.source  # 拟合说明
    with pytest.raises(pl.ValidationError):  # 期望越界异常
        h2o.ionization(400.0)  # 超液态温区


def test_formation_thermodynamics():  # 测试生成反应热化学
    """验证液态与气态水生成反应的焓、熵、吉布斯自由能与平衡常数。"""  # 函数文档字符串
    form_l = h2o.formation_thermodynamics()  # 液态水生成
    assert isinstance(form_l, pl.thermo.ReactionResult)  # 返回类型
    assert form_l.delta_H == pytest.approx(-285830.0, abs=1.0)  # 标准生成焓
    assert form_l.delta_G == pytest.approx(-237129.0, abs=5.0)  # 标准生成吉布斯自由能
    assert form_l.K > 1.0  # 平衡常数远大于 1
    assert form_l.spontaneous is True  # 标准状态下自发
    form_g = h2o.formation_thermodynamics(298.15, phase="g")  # 气态水生成
    assert form_g.delta_H == pytest.approx(-241830.0, abs=1.0)  # 气态生成焓
    assert form_g.delta_H > form_l.delta_H  # 气态生成焓绝对值较小
    with pytest.raises(pl.ValidationError):  # 期望相态异常
        h2o.formation_thermodynamics(phase="s")  # 不支持固相
    with pytest.raises(pl.ValidationError):  # 期望温度异常
        h2o.formation_thermodynamics(200.0)  # 超温区


def test_eos_comparison():  # 测试状态方程对比
    """验证三种状态方程返回压强与非理想偏差。"""  # 函数文档字符串
    res = h2o.eos_comparison(373.15, 0.03019)  # 沸点饱和蒸汽摩尔体积
    assert set(res) == {"ideal_gas", "van_der_waals", "peng_robinson"}  # 模型集合
    assert all(v > 0 for v in res.values())  # 压强均为正
    assert res["peng_robinson"] != res["ideal_gas"]  # 存在非理想偏差
    with pytest.raises(pl.ValidationError):  # 期望摩尔体积异常
        h2o.eos_comparison(373.15, 0.0)  # 零体积
    with pytest.raises(pl.ValidationError):  # 期望温度异常
        h2o.eos_comparison(700.0, 0.03)  # 超临界


def test_ir_spectrum():  # 测试水红外光谱模拟
    """验证默认谱图、自定义横轴与异常参数。"""  # 函数文档字符串
    spec = h2o.ir_spectrum()  # 默认中红外谱
    assert isinstance(spec, pl.spectroscopy.Spectrum)  # 返回类型
    assert len(spec.find_peaks()) == 3  # 三个特征带
    assert spec.metadata["species"] == "H2O"  # 元数据物种
    assert len(spec.metadata["bands"]) == 3  # 谱带归属数量
    custom = h2o.ir_spectrum(np.linspace(1000.0, 3800.0, 500), fwhm=100.0)  # 自定义网格
    assert custom.x.size == 500  # 自定义点数
    with pytest.raises(pl.ValidationError):  # 期望峰宽异常
        h2o.ir_spectrum(fwhm=0.0)  # 非正峰宽
    with pytest.raises(pl.DimensionalityError):  # 期望量纲异常
        h2o.ir_spectrum(pl.Quantity(1000.0, "K"))  # 非波数单位


def test_study_and_serialization():  # 测试一站式研究与序列化
    """验证综合研究结果结构、结论数量与 JSON 导出。"""  # 函数文档字符串
    result = h2o.study(298.15, n_points=30)  # 执行一站式研究
    assert isinstance(result, h2o.H2OStudyResult)  # 返回类型
    assert result.T == pytest.approx(298.15)  # 参考温度
    assert len(result.conclusions) == 8  # 结论条数
    assert result.saturation["T"].size == 30  # 饱和曲线点数
    assert set(result.eos) == {"ideal_gas", "van_der_waals", "peng_robinson"}  # 方程对比
    payload = result.to_dict()  # 序列化为字典
    assert json.dumps(payload, ensure_ascii=False)  # 可被 JSON 编码
    assert payload["T_K"] == pytest.approx(298.15)  # 字典温度
    assert payload["saturation_points"] == 30  # 字典曲线点数
    with pytest.raises(pl.ValidationError):  # 期望温度异常
        h2o.study(400.0)  # 超液态温区
