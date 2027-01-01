"""H₂O 真实数据对比模块全功能测试：正常路径、误差统计与异常抛出。"""  # 模块文档字符串

import json  # 导入 JSON 用于验证报告序列化

import numpy as np  # 导入 NumPy 构造测试数组
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 导入被测包
from pylab.research import h2o_validation as v  # 导入 H₂O 验证模块

__all__ = []  # 测试文件无公开导出


def test_reference_registry():  # 测试参考数据集查询
    """验证 11 组内嵌参考数据集与未注册名称异常。"""  # 函数文档字符串
    names = v.available_references()  # 列出全部参考键
    assert len(names) == 11  # 参考集数量
    ref = v.get_reference("density")  # 查询密度基准
    assert isinstance(ref, v.ReferenceData)  # 返回类型
    assert ref.unit == "kg/m^3"  # 单位
    assert ref.x_label == "T_K"  # 横坐标标签
    assert len(ref.points) == 12  # 密度参考点数
    assert all(x >= 273.15 for x, _ in ref.points)  # 温度均为开尔文
    with pytest.raises(pl.DataNotFoundError):  # 期望数据缺失异常
        v.get_reference("not_a_reference")  # 未注册名称


def test_compare_series_normal_and_errors():  # 测试通用对比引擎
    """验证误差统计、容差判定以及全部输入异常分支。"""  # 函数文档字符串
    ref = v._make_reference("测试量", "1", "合成数据", ((1.0, 10.0), (2.0, 20.0)))  # 构造合成参考
    report = v.compare_series("测试量", (1.0, 2.0), lambda x: 10.0 * x * 1.02, ref, tolerance=3.0)  # 执行对比
    assert isinstance(report, v.SeriesReport)  # 返回类型
    assert len(report.rows) == 2  # 对比点数
    assert report.mape == pytest.approx(2.0, abs=1e-9)  # 平均相对误差
    assert report.max_rel_error == pytest.approx(2.0, abs=1e-9)  # 最大相对误差
    assert report.mae == pytest.approx(0.3, abs=1e-9)  # 平均绝对误差
    assert report.rmse == pytest.approx(np.sqrt((0.2 ** 2 + 0.4 ** 2) / 2.0))  # 均方根误差
    assert all(r.within_tolerance for r in report.rows)  # 全部在容差内
    assert report.grade == "C"  # 精度等级
    payload = report.to_dict()  # 序列化报告
    assert json.dumps(payload, ensure_ascii=False)  # 可 JSON 编码
    assert payload["n_points"] == 2  # 字典点数
    with pytest.raises(pl.ValidationError):  # 期望容差异常
        v.compare_series("测试量", (1.0, 2.0), lambda x: x, ref, tolerance=0.0)  # 零容差
    with pytest.raises(pl.ValidationError):  # 期望空序列异常
        v.compare_series("测试量", (), lambda x: x, ref)  # 空横坐标
    with pytest.raises(pl.ValidationError):  # 期望长度异常
        v.compare_series("测试量", (1.0,), lambda x: x, ref)  # 长度不匹配
    with pytest.raises(pl.ValidationError):  # 期望对齐异常
        v.compare_series("测试量", (1.0, 3.0), lambda x: x, ref)  # 横坐标未对齐
    with pytest.raises(pl.ValidationError):  # 期望数值异常
        v.compare_series("测试量", (1.0, 2.0), lambda x: float("nan"), ref)  # 非有限值


def test_grade_boundaries():  # 测试精度等级边界
    """验证 A/B/C/D 四级误差评定阈值。"""  # 函数文档字符串
    assert v._grade(0.4, 0.9) == "A"  # A 级
    assert v._grade(0.9, 1.9) == "B"  # B 级
    assert v._grade(1.9, 3.9) == "C"  # C 级
    assert v._grade(2.5, 5.0) == "D"  # D 级


def test_saturation_comparisons():  # 测试饱和蒸气压与验证点对比
    """验证 IF97 饱和线在两个数据集上的基准级精度。"""  # 函数文档字符串
    rep = v.compare_saturation_pressure()  # 0–100 °C 饱和表
    assert rep.mape < 0.01  # 平均误差低于 0.01%
    assert rep.grade == "A"  # A 级
    assert rep.max_rel_error < 0.02  # 最大误差低于 0.02%
    chk = v.compare_if97_checkpoints()  # IF97 官方三点
    assert len(chk.rows) == 3  # 验证点数量
    assert chk.mape < 0.02  # 平均误差低于 0.02%
    assert chk.grade == "A"  # A 级


def test_enthalpy_comparison():  # 测试汽化焓对比
    """验证 Watson 关联与 IF97 汽化潜热的偏差范围。"""  # 函数文档字符串
    rep = v.compare_enthalpy_of_vaporization()  # 汽化焓对比
    assert rep.mape < 1.5  # 平均误差低于 1.5%
    assert rep.rows[0].rel_error > rep.rows[-1].rel_error  # 低温端误差大于沸点端
    assert rep.grade in ("A", "B")  # A 或 B 级


def test_liquid_property_comparisons():  # 测试五项液态物性对比
    """验证密度、黏度、表面张力、介电常数与比热容的真实数据误差。"""  # 函数文档字符串
    d = v.compare_density()  # 密度
    assert d.mape < 0.01  # 密度极精确
    assert d.grade == "A"  # A 级
    mu = v.compare_viscosity()  # 黏度
    assert mu.mape < 2.0  # 黏度误差低于 2%
    assert mu.grade in ("B", "C")  # B 或 C 级
    sigma = v.compare_surface_tension()  # 表面张力
    assert sigma.mape < 0.1  # IAPWS 标准式与实验高度一致
    assert sigma.grade == "A"  # A 级
    eps = v.compare_dielectric_constant()  # 介电常数
    assert eps.mape < 0.5  # 介电常数误差低于 0.5%
    assert eps.grade == "A"  # A 级
    cp = v.compare_heat_capacity()  # 比热容
    assert cp.mape < 0.3  # 比热容误差低于 0.3%
    assert cp.grade == "A"  # A 级


def test_pkw_comparison():  # 测试 pKw 对比
    """验证水解离 pKw 拟合与 CRC/IAPWS-2024 数据的一致性。"""  # 函数文档字符串
    rep = v.compare_pKw()  # pKw 对比
    assert len(rep.rows) == 15  # 15 个温度点
    assert rep.max_abs_error < 0.03  # pKw 绝对误差小于 0.03
    assert rep.mape < 0.2  # 平均相对误差低于 0.2%
    assert rep.grade == "A"  # A 级


def test_thermochemistry_comparison():  # 测试标准热化学对比
    """验证生成焓、吉布斯自由能、标准熵与汽化焓的 NIST 基准偏差。"""  # 函数文档字符串
    res = v.compare_thermochemistry()  # 热化学对比集合
    assert len(res) == 5  # 五项指标
    assert res["formation_enthalpy_liquid"].max_abs_error < 1.0  # 生成焓误差 <1 J/mol
    assert res["formation_gibbs_liquid"].mape < 0.02  # 生成吉布斯自由能误差 <0.02%
    assert res["entropy_liquid"].mape < 0.2  # 标准熵误差 <0.2%
    assert res["vaporization_enthalpy_298"].mape < 0.1  # 298 K 汽化焓误差 <0.1%


def test_eos_comparison():  # 测试状态方程对比
    """验证 PR 方程相对理想气体更接近 IF97 饱和压强。"""  # 函数文档字符串
    res = v.compare_eos()  # EOS 对比集合
    assert set(res) == {"ideal_gas", "van_der_waals", "peng_robinson"}  # 三个方程
    assert res["peng_robinson"].mape < res["ideal_gas"].mape  # PR 优于理想气体
    assert res["peng_robinson"].mape < 1.0  # PR 误差低于 1%


def test_ir_bands_comparison():  # 测试红外峰位自洽校验
    """验证三个模拟特征峰与液态水实验宽峰位对齐。"""  # 函数文档字符串
    rep = v.compare_ir_bands()  # 红外峰位对比
    assert len(rep.rows) == 3  # 三个谱带
    assert rep.mape < 0.1  # 自洽性误差低于 0.1%
    assert rep.x_label == "band_index"  # 横坐标为峰序号
    assert v.IR_GAS_FUNDAMENTALS["ν1 (对称伸缩)"] > v.IR_LIQUID_BANDS.points[0][1]  # 气态伸缩峰高于液态（红移）


def test_validate_all_and_serialization():  # 测试全量验证与序列化
    """验证总报告完整性、摘要表、结论与 JSON 输出。"""  # 函数文档字符串
    rep = v.validate_all(tolerance=2.0)  # 执行全量验证
    assert len(rep.series) == 9  # 温度序列报告数量
    assert len(rep.point_checks) == 9  # 单点报告数量（5 热化学 + 3 EOS + 1 红外）
    table = rep.summary_table()  # 摘要表
    assert len(table) == 18  # 总指标数
    assert all("grade" in row and "source" in row for row in table)  # 摘要字段完整
    assert len(rep.conclusions) == 9  # 结论条数
    assert rep.tolerance == 2.0  # 容差记录
    assert json.dumps(rep.to_dict(), ensure_ascii=False)  # 可 JSON 编码
    with pytest.raises(pl.ValidationError):  # 期望容差异常
        v.validate_all(tolerance=-1.0)  # 负容差
