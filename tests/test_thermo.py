"""热力学子包全功能测试：状态方程、热化学、相平衡与物性估算。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import BackendNotFoundError, DataNotFoundError, ValidationError  # 导入异常类
from pylab.thermo import gas, phase, properties, thermochemistry  # 导入热力学子模块

__all__ = []  # 测试模块无公开导出


def test_ideal_gas():  # 测试理想气体方程
    """验证压强、体积与压缩因子在 SI 与带单位输入下的一致性。"""  # 函数文档字符串
    p = gas.ideal_gas_pressure(1.0, 0.0244654, 298.15)  # 1 mol 在 298.15 K 下的压强
    assert p == pytest.approx(101325.0, rel=1e-4)  # 应接近 1 atm
    v = gas.ideal_gas_volume(1.0, 101325.0, 298.15)  # 反算体积
    assert v == pytest.approx(0.0244654, rel=1e-4)  # 体积一致
    assert gas.compressibility_factor(101325.0, v, 298.15) == pytest.approx(1.0, rel=1e-4)  # 理想气体 Z=1
    assert gas.ideal_gas_pressure(pl.Quantity(1, "mol"), pl.Quantity(24.4654, "L"), pl.Quantity(25, "degC")) == pytest.approx(101325.0, rel=1e-4)  # 带单位输入
    with pytest.raises(ValidationError):  # 期望校验异常
        gas.ideal_gas_pressure(-1.0, 1.0, 300.0)  # 负物质的量
    with pytest.raises(ValidationError):  # 期望校验异常
        gas.ideal_gas_pressure(1.0, 0.0, 300.0)  # 零体积


def test_van_der_waals():  # 测试范德华方程
    """验证范德华压强计算及排除体积约束异常。"""  # 函数文档字符串
    a, b = properties.van_der_waals_constants(304.2, 7.38e6)  # 由 CO2 临界参数估算常数
    p = gas.van_der_waals_pressure(1.0, 0.024, 300.0, a, b)  # 计算压强
    assert p > 0  # 压强为正
    assert a > 0 and b > 0  # 常数为正
    with pytest.raises(ValidationError):  # 期望约束异常
        gas.van_der_waals_pressure(1.0, b * 0.5, 300.0, a, b)  # 体积小于 nb
    with pytest.raises(ValidationError):  # 期望参数异常
        gas.van_der_waals_pressure(1.0, 0.024, 300.0, -a, b)  # 负 a


def test_peng_robinson():  # 测试 Peng-Robinson 方程
    """验证 PR 方程压强与偏心因子、体积约束异常。"""  # 函数文档字符串
    p = gas.peng_robinson_pressure(1.0, 0.024, 300.0, 304.2, 7.38e6, 0.225)  # CO2 参数
    assert p > 0  # 压强为正
    with pytest.raises(ValidationError):  # 期望范围异常
        gas.peng_robinson_pressure(1.0, 0.024, 300.0, 304.2, 7.38e6, 1.5)  # 偏心因子越界
    with pytest.raises(ValidationError):  # 期望约束异常
        gas.peng_robinson_pressure(1.0, 1e-6, 300.0, 304.2, 7.38e6)  # 摩尔体积过小


def test_gibbs_and_integrals():  # 测试热化学基本量
    """验证吉布斯自由能、显焓与变温熵计算。"""  # 函数文档字符串
    assert thermochemistry.gibbs_energy(0.0, 100.0, 300.0) == pytest.approx(-30000.0)  # G = -TS
    assert thermochemistry.enthalpy_change(29.1, 298.15, 398.15) == pytest.approx(2910.0)  # 常热容显焓
    assert thermochemistry.entropy_change(29.1, 298.15, 596.3) == pytest.approx(29.1 * np.log(2), rel=1e-4)  # 常热容熵变
    assert thermochemistry.enthalpy_change(lambda t: 30.0, 300.0, 400.0) == pytest.approx(3000.0)  # 函数热容积分
    assert thermochemistry.entropy_change(lambda t: 30.0, 300.0, 400.0) == pytest.approx(30.0 * np.log(400.0 / 300.0))  # 函数热容熵变
    with pytest.raises(ValidationError):  # 期望热容异常
        thermochemistry.enthalpy_change(-1.0, 300.0, 400.0)  # 负热容
    with pytest.raises(ValidationError):  # 期望温度异常
        thermochemistry.gibbs_energy(0.0, 100.0, -10.0)  # 负温度


def test_reaction_thermochemistry():  # 测试反应热力学
    """验证水煤气变换反应的 ΔH、ΔG、K 与自发性判断。"""  # 函数文档字符串
    stoich = {"CO(g)": -1, "H2O(g)": -1, "CO2(g)": 1, "H2(g)": 1}  # 反应计量
    res = thermochemistry.reaction_thermochemistry(stoich, 298.15)  # 计算反应热力学
    assert res.delta_H == pytest.approx(-41160.0, abs=10.0)  # 反应焓约 -41.16 kJ/mol
    assert res.delta_G < 0  # 标准状态下自发
    assert res.K > 1  # 平衡常数大于 1
    assert res.spontaneous is True  # 自发性标志
    assert thermochemistry.equilibrium_constant_from_gibbs(-10000.0, 298.15) > 1  # 负 ΔG 对应大 K
    with pytest.raises(ValidationError):  # 期望计量异常
        thermochemistry.reaction_thermochemistry({})  # 空计量字典
    with pytest.raises(DataNotFoundError):  # 期望数据异常
        thermochemistry.reaction_thermochemistry({"Unknown(g)": -1})  # 未知物种


def test_clausius_clapeyron():  # 测试克劳修斯-克拉佩龙方程
    """验证由两点蒸气压推算相变焓与异常输入。"""  # 函数文档字符串
    dh = thermochemistry.clausius_clapeyron(1000.0, 10000.0, 300.0, 350.0)  # 计算相变焓
    assert dh > 0  # 升温升压对应正相变焓
    with pytest.raises(ValidationError):  # 期望温度异常
        thermochemistry.clausius_clapeyron(1000.0, 2000.0, 300.0, 300.0)  # 两点温度相同


def test_phase_equilibrium():  # 测试相平衡与蒸气压
    """验证 Antoine 蒸气压、沸点反解、元数据及外推异常。"""  # 函数文档字符串
    p = phase.antoine_vapor_pressure("water", 298.15)  # 25 摄氏度水的蒸气压
    assert p.magnitude == pytest.approx(3167.0, rel=1e-2)  # 约 3.17 kPa
    assert p.metadata["model"] == "Antoine"  # 元数据含模型名
    tb = phase.boiling_point_antoine("water", 101325.0)  # 1 atm 下沸点
    assert tb.magnitude == pytest.approx(373.15, abs=0.2)  # 接近 100 摄氏度
    assert phase.vapor_pressure("water", 298.15).magnitude == pytest.approx(3167.0, rel=1e-2)  # 通用入口
    assert "A" in phase.antoine_metadata("benzene")  # 元数据查询
    with pytest.raises(ValidationError):  # 期望外推异常
        phase.antoine_vapor_pressure("water", 500.0)  # 超出 Antoine 标定区间
    with pytest.raises(DataNotFoundError):  # 期望数据异常
        phase.antoine_vapor_pressure("unobtainium", 300.0)  # 未知物质
    with pytest.raises(BackendNotFoundError):  # 期望后端异常
        phase.vapor_pressure("water", 300.0, backend="unknown")  # 不支持的后端


def test_properties():  # 测试物性估算
    """验证范德华常数、对比参数与理想气体密度。"""  # 函数文档字符串
    tr, pr = properties.reduced_properties(304.2, 7.38e6, 304.2, 7.38e6)  # 临界点对比参数
    assert tr == pytest.approx(1.0) and pr == pytest.approx(1.0)  # 均为 1
    rho = properties.ideal_gas_density(101325.0, 0.02897, 298.15)  # 空气密度估算
    assert rho == pytest.approx(1.184, rel=1e-2)  # 约 1.18 kg/m^3
    with pytest.raises(ValidationError):  # 期望参数异常
        properties.ideal_gas_density(-1.0, 0.029, 298.15)  # 负压强
