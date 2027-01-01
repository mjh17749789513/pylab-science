"""乙醇、KCl、MnO2 多物质真实数据验证模块全功能测试。"""  # 模块文档字符串

import json  # 导入 JSON 验证报告序列化

import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 导入被测包
from pylab.research import substance_validation as v  # 导入多物质验证模块

__all__ = []  # 测试文件无公开导出


def test_reference_registry():  # 测试参考数据集注册表
    """验证 17 组内嵌权威数据集与未注册名称异常。"""  # 函数文档字符串
    names = v.available_references()  # 列出全部参考键
    assert len(names) == 17  # 参考集数量
    assert v.SUBSTANCES == ("ethanol", "kcl", "mno2")  # 支持三种物质
    ref = v.get_reference("kcl_solubility")  # 查询 KCl 溶解度基准
    assert isinstance(ref, v.ReferenceData)  # 返回类型
    assert len(ref.points) == 12  # 12 个温度点
    assert ref.unit == "g/100g H2O"  # 单位
    with pytest.raises(pl.DataNotFoundError):  # 期望数据缺失异常
        v.get_reference("unknown_reference")  # 未注册键


def test_calculate_all_keys():  # 测试全部模型指标键
    """验证 17 个模型指标键均可计算并返回有限数值。"""  # 函数文档字符串
    for key in v.available_references():  # 遍历全部指标键
        x = 293.15 if key.endswith(("density", "viscosity", "solubility", "vapor_pressure", "heat_capacity", "enthalpy")) else 0.0  # 选择合法横坐标
        if key == "kcl_solution_density":  # KCl 溶液密度横坐标为质量分数
            x = 10.0  # 取 10%
        value = v.calculate(key, x)  # 计算模型值
        assert isinstance(value, float)  # 返回浮点数
        assert abs(value) > 0.0  # 非零有效值
    with pytest.raises(pl.DataNotFoundError):  # 期望指标键异常
        v.calculate("not_a_model", 0.0)  # 非法键


def test_compare_molar_mass():  # 测试三物质摩尔质量对比
    """验证 Formula 计算摩尔质量与 NIST 基准一致。"""  # 函数文档字符串
    for substance, ref_mass in (("ethanol", 46.0684e-3), ("kcl", 74.551e-3), ("mno2", 86.9368e-3)):  # 三物质
        rep = v.compare_molar_mass(substance)  # 执行对比
        assert rep.grade == "A"  # 均达 A 级
        assert rep.rows[0].reference == pytest.approx(ref_mass)  # 参考值正确
        assert rep.max_rel_error < 0.01  # 误差小于 0.01%
    with pytest.raises(pl.DataNotFoundError):  # 期望物质异常
        v.compare_molar_mass("NaCl")  # 不支持的物质


def test_ethanol_comparisons():  # 测试乙醇全部对比函数
    """验证乙醇蒸气压、汽化焓、燃烧焓、密度与黏度的误差区间。"""  # 函数文档字符串
    p = v.compare_ethanol_vapor_pressure()  # 蒸气压
    assert len(p.rows) == 3  # CRC 三点
    assert 2.0 < p.mape < 3.0  # 内置 Antoine 偏差约 2.46%
    hvap = v.compare_ethanol_vaporization_enthalpy()  # 汽化焓
    assert hvap.grade == "A"  # 与 NIST 高度吻合
    comb = v.compare_ethanol_combustion_enthalpy()  # 燃烧焓
    assert comb.grade == "A"  # 热化学一致性
    rho = v.compare_ethanol_density()  # 液态密度
    assert len(rho.rows) == 6  # Lange 六点
    assert 2.0 < rho.mape < 3.2  # Rackett Z=0.250 系统偏高
    eta = v.compare_ethanol_viscosity()  # 动力黏度
    assert len(eta.rows) == 12  # CRC 12 点
    assert eta.mape < 1.5  # 两点标定 Arrhenius 表现良好


def test_kcl_comparisons():  # 测试 KCl 全部对比函数
    """验证 KCl 晶体密度、晶格能、溶解度、溶液密度与热容。"""  # 函数文档字符串
    rho = v.compare_kcl_crystal_density()  # 晶体密度
    assert rho.grade == "A"  # 晶胞计算精确
    u = v.compare_kcl_lattice_energy()  # 晶格能
    assert 3.5 < u.max_rel_error < 4.5  # Born-Landé(n=9) 偏低约 4%
    sol = v.compare_kcl_solubility()  # 溶解度
    assert len(sol.rows) == 12  # Perry 12 点
    assert sol.mape < 1.5  # van't Hoff 两点外推良好
    dens = v.compare_kcl_solution_density()  # 溶液密度
    assert len(dens.rows) == 5  # ChemLin 5 个浓度点
    assert all(r.abs_error < 0 for r in dens.rows)  # 体积加和忽略收缩而系统偏低
    cp = v.compare_kcl_heat_capacity()  # 热容
    assert cp.max_rel_error == pytest.approx(2.7302, abs=0.01)  # Dulong-Petit 偏低 2.73%


def test_mno2_comparisons():  # 测试 MnO2 全部对比函数
    """验证 MnO2 晶体密度、分解温度、热容与氧化态。"""  # 函数文档字符串
    rho = v.compare_mno2_crystal_density()  # 晶体密度
    assert 3.0 < rho.max_rel_error < 3.5  # X 射线密度高于体积密度约 3.19%
    td = v.compare_mno2_decomposition_temperature()  # 分解温度
    assert td.rows[0].calculated == pytest.approx(757.895, rel=1e-3)  # 一阶热力学估算
    assert 6.0 < td.max_rel_error < 6.5  # 相对 808 K 偏低约 6.2%
    cp = v.compare_mno2_heat_capacity()  # 热容
    assert cp.max_rel_error > 35.0  # 经典晶格极限严重高估
    ox = v.compare_mno2_oxidation_state()  # 氧化态
    assert ox.rows[0].calculated == pytest.approx(4.0)  # Mn(IV)


def test_validate_substance_and_all():  # 测试分物质与全量验证报告
    """验证报告结构、摘要表、结论、JSON 序列化与异常分支。"""  # 函数文档字符串
    ethanol = v.validate_substance("ethanol")  # 单物质报告
    assert len(ethanol) == 6  # 乙醇 6 组指标
    with pytest.raises(pl.DataNotFoundError):  # 期望物质异常
        v.validate_substance("Fe2O3")  # 未支持物质
    with pytest.raises(pl.ValidationError):  # 期望容差异常
        v.validate_substance("ethanol", tolerance=-1.0)  # 负容差
    report = v.validate_all(tolerance=2.0)  # 全量验证
    assert isinstance(report, v.SubstanceValidationReport)  # 返回类型
    assert len(report.all_reports) == 17  # 17 组指标
    assert sum(len(r.rows) for r in report.all_reports) == 50  # 50 个参考点
    summary = report.summary_table()  # 摘要表
    assert len(summary) == 17  # 摘要行数
    assert all("substance" in row and "grade" in row for row in summary)  # 字段齐全
    assert len(report.conclusions) == 9  # 9 条自动结论
    payload = report.to_dict()  # JSON 序列化
    assert json.dumps(payload, ensure_ascii=False)  # 可编码
    assert set(payload["substances"]) == set(v.SUBSTANCES)  # 三物质齐全
    with pytest.raises(pl.ValidationError):  # 期望容差异常
        v.validate_all(tolerance=0.0)  # 零容差
