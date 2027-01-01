"""0.6.3 回归测试：缺陷报告 Issue 1-5 对应的修复验证与防退化断言。"""  # 模块文档字符串

import math  # 导入数学模块用于 inf 判断

import numpy as np  # 导入 NumPy 用于数值断言
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入校验异常类
from pylab.thermo import antoine_vapor_pressure, boiling_point_antoine, reaction_thermochemistry, register_species  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def test_antoine_benzene_boiling_point_regression():  # Issue 1 回归：mmHg→Pa 换算正确性
    """苯在正常沸点 80.1 °C 的 Antoine 蒸气压必须等于 1 atm（101325 Pa）。"""  # 函数文档字符串
    p = antoine_vapor_pressure("benzene", pl.Quantity(80.1, "degC"))  # 按沸点温度计算饱和蒸气压
    assert float(p.magnitude) == pytest.approx(101325.0, abs=100.0)  # 偏差应小于 100 Pa（换算系数 133.322 防退化）
    assert p.unit == "Pa"  # 返回单位必须是 Pa


def test_boiling_point_numeric_and_string_consistency():  # Issue 2 回归：数值入参 SI 契约
    """数值压强按 Pa 解释，与带单位字符串入参结果完全一致。"""  # 函数文档字符串
    t_numeric = boiling_point_antoine("benzene", 101325)  # 纯数值入参（SI: Pa）
    t_string = boiling_point_antoine("benzene", "101325 Pa")  # 带单位字符串入参
    assert float(t_numeric.magnitude) == pytest.approx(float(t_string.magnitude), rel=1e-12)  # 两种入参一致
    assert float(t_numeric.magnitude) == pytest.approx(353.25, abs=0.5)  # 苯的正常沸点 80.1 °C


def test_antoine_string_temperature():  # 附带修复：温度支持带单位字符串
    """字符串温度输入应与 Quantity 输入结果一致。"""  # 函数文档字符串
    p_str = antoine_vapor_pressure("benzene", "80.1 degC")  # 带单位字符串温度
    p_qty = antoine_vapor_pressure("benzene", pl.Quantity(80.1, "degC"))  # Quantity 温度
    assert float(p_str.magnitude) == pytest.approx(float(p_qty.magnitude), rel=1e-12)  # 两种入参一致


def test_combustion_scale_gibbs_no_overflow():  # Issue 3 回归：强放热反应不崩溃
    """|ΔG| 超出 exp 线性域时 K 记为 inf/0，log10_K 精确，ΔH/ΔS/ΔG 完整返回。"""  # 函数文档字符串
    hf = {"A(g)": 0.0, "B(g)": -3000.0}  # 人为构造燃烧量级的生成焓差
    s = {"A(g)": 0.0, "B(g)": 0.0}  # 熵差为零使 ΔG≈ΔH
    r_fwd = reaction_thermochemistry({"A(g)": -1, "B(g)": 1}, T=298.15, Hf=hf, S=s)  # 强自发方向
    assert r_fwd.delta_H == pytest.approx(-3000.0e3, rel=1e-9)  # ΔH 正确返回
    assert r_fwd.delta_G == pytest.approx(-3000.0e3, rel=1e-9)  # ΔG 正确返回
    assert math.isinf(r_fwd.K) and r_fwd.K > 0  # 线性域 K 记为 +inf
    expected_log10 = -r_fwd.delta_G / (8.31446261815324 * 298.15) / math.log(10.0)  # 由 lnK 换算期望值
    assert r_fwd.log10_K == pytest.approx(expected_log10, rel=1e-9)  # log10K 精确且有限
    assert r_fwd.spontaneous is True  # ΔG<0 自发
    r_rev = reaction_thermochemistry({"A(g)": 1, "B(g)": -1}, T=298.15, Hf=hf, S=s)  # 逆反应：下溢方向
    assert r_rev.delta_G == pytest.approx(3000.0e3, rel=1e-9)  # 逆反应 ΔG 为正
    assert r_rev.K == 0.0  # 低于下溢阈值记为零
    assert r_rev.log10_K == pytest.approx(-expected_log10, rel=1e-9)  # 对数值符号相反且精确
    assert r_rev.spontaneous is False  # ΔG>0 不自发


def test_combustion_log10_k_sign_convention():  # 对数域符号约定验证
    """强自发反应（ΔG<0）log10K 为大正值，K 为 inf。"""  # 函数文档字符串
    hf = {"fuel(l)": 0.0, "ash(g)": -2500.0}  # 构造燃烧量级生成焓差（产物远低于反应物）
    s = {"fuel(l)": 0.0, "ash(g)": 0.0}  # 熵差为零
    r = reaction_thermochemistry({"fuel(l)": -1, "ash(g)": 1}, T=298.15, Hf=hf, S=s)  # 强自发方向
    assert r.spontaneous is True  # ΔG<0 自发
    assert r.log10_K > 400.0  # 燃烧量级 log10K 远超线性浮点域（本例约 438）
    assert math.isinf(r.K)  # 线性域记为 +inf


def test_moderate_reaction_k_unchanged():  # 常规反应向后兼容
    """线性域内的常规反应，K 与 log10_K 应相互一致。"""  # 函数文档字符串
    r = reaction_thermochemistry({"CO2(g)": 1, "H2O(g)": 2, "CH4(g)": -1, "O2(g)": -2})  # 甲烷燃烧（表内数据）
    assert r.delta_H < 0  # 燃烧放热
    assert r.log10_K == pytest.approx(math.log10(r.K), rel=1e-9)  # K 有限时对数值自洽


def test_register_species_and_organics():  # Issue 4 回归：有机物数据与注册接口
    """内置表新增有机物可查询，register_species 支持运行时注册与覆盖保护。"""  # 函数文档字符串
    from pylab.data.reference import get_thermo  # 导入数据查询函数
    d_hf, s_m = get_thermo("benzene(l)")  # 查询液态苯
    assert d_hf == pytest.approx(-49.03, abs=0.05)  # 生成焓为 NIST 值
    assert s_m == pytest.approx(173.26, abs=0.5)  # 熵为 CRC 值
    assert get_thermo("ethanol(l)")[0] == pytest.approx(-277.69, abs=0.05)  # 乙醇也可查
    register_species("my_test_species(l)", -100.0, 150.0)  # 注册自定义物种
    assert get_thermo("my_test_species(l)") == (-100.0, 150.0)  # 注册后可查询
    with pytest.raises(ValidationError):  # 期望冲突异常
        register_species("my_test_species(l)", -200.0, 150.0)  # 重复注册未加 overwrite
    register_species("my_test_species(l)", -200.0, 160.0, overwrite=True)  # 显式覆盖
    assert get_thermo("my_test_species(l)") == (-200.0, 160.0)  # 覆盖生效
    with pytest.raises(ValidationError):  # 期望参数异常
        register_species("", 0.0, 0.0)  # 空名称
    with pytest.raises(ValidationError):  # 期望参数异常
        register_species("bad_species(l)", 0.0, -1.0)  # 负熵


def test_registered_species_in_reaction():  # 注册物种可参与反应计算
    """register_species 注册的物种应能直接用于 reaction_thermochemistry。"""  # 函数文档字符串
    register_species("test_fuel(l)", -250.0, 200.0, overwrite=True)  # 注册测试燃料
    r = reaction_thermochemistry({"CO2(g)": 1, "H2O(g)": 1, "test_fuel(l)": -1, "O2(g)": -1.5}, Hf=None, S=None)  # 直接引用注册物种
    assert r.delta_H < 0  # 该构造反应放热
