"""系统生物学子包测试（0.8.0）：代谢模型、FBA、敲除与通量变异性分析。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常
from pylab.sysbio import FBAResult, MetabolicModel, fba, flux_variability, knockout  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def _toy_model():  # 构造示例代谢网络
    """底物 A 经中间体 B 生成生物质 X 的三级网络。"""  # 辅助函数文档
    return MetabolicModel(  # 模型
        ["A", "B", "X"],  # 代谢物
        {  # 反应表
            "EX_A": {"stoich": {"A": -1}, "lb": -10, "ub": 0},  # 底物摄取（负通量）
            "v1": {"stoich": {"A": -1, "B": 1}},  # A → B
            "BIOMASS": {"stoich": {"B": -1, "X": 1}},  # B → 生物质 X
            "EX_X": {"stoich": {"X": -1}, "lb": 0},  # 产物分泌
            "EX_B": {"stoich": {"B": -1}, "lb": 0},  # 中间体旁路分泌
        },  # 反应表结束
    )  # 构造模型


def test_model_builds_stoichiometric_matrix():  # S 矩阵构建
    m = _toy_model()  # 构造模型
    assert m.shape == (3, 5)  # 3 代谢物 × 5 反应
    j = m.reaction_index("v1")  # v1 列索引
    np.testing.assert_allclose(m.S[:, j], [-1.0, 1.0, 0.0])  # A:-1, B:+1
    assert m.metabolites == ("A", "B", "X")  # 代谢物名
    assert "BIOMASS" in m.reactions  # 反应名存在


def test_model_validation_errors():  # 模型构造校验
    with pytest.raises(ValidationError):  # 引用未声明代谢物
        MetabolicModel(["A"], {"r1": {"stoich": {"B": 1}}})  # B 未声明
    with pytest.raises(ValidationError):  # 零系数
        MetabolicModel(["A"], {"r1": {"stoich": {"A": 0}}})  # 0 系数非法
    with pytest.raises(ValidationError):  # 界序颠倒
        MetabolicModel(["A"], {"r1": {"stoich": {"A": -1}, "lb": 5, "ub": 1}})  # lb > ub
    with pytest.raises(ValidationError):  # 反应名重复引用（同名键不可能，改为空 stoich）
        MetabolicModel(["A"], {"r1": {"stoich": {}}})  # 空 stoich 应抛异常


def test_fba_max_growth():  # FBA 最大生长
    m = _toy_model()  # 构造模型
    r = fba(m, "BIOMASS")  # 最大化生物质
    assert isinstance(r, FBAResult)  # 返回类型
    assert r.success  # 求解成功
    assert r.objective_value == pytest.approx(10.0, rel=1e-6)  # 受 EX_A 下界 10 限制
    assert r.flux("v1") == pytest.approx(10.0, rel=1e-6)  # v1 通量与生长一致
    assert r.flux("EX_A") == pytest.approx(-10.0, rel=1e-6)  # 摄取为负
    assert set(r.active_reactions) == {"EX_A", "v1", "BIOMASS", "EX_X"}  # 全部活性
    table = r.flux_table()  # 通量表
    assert table["BIOMASS"] == pytest.approx(10.0, rel=1e-6)  # 表值正确
    with pytest.raises(ValidationError):  # 未知目标反应
        fba(m, "NOPE")  # 应抛异常
    with pytest.raises(ValidationError):  # 非法方向
        fba(m, "BIOMASS", direction="up")  # 应抛异常


def test_fba_min_direction():  # 最小化方向
    m = _toy_model()  # 构造模型
    r = fba(m, "EX_A", direction="min")  # 最小化摄取
    assert r.direction == "min"  # 方向标注
    assert r.objective_value == pytest.approx(-10.0, rel=1e-6)  # 最小摄取 = 下界


def test_knockout_kills_growth():  # 敲除致死表型
    m = _toy_model()  # 构造模型
    wild = fba(m, "BIOMASS")  # 野生型
    assert wild.objective_value == pytest.approx(10.0, rel=1e-6)  # 野生生长 10
    ko = knockout(m, "v1", "BIOMASS")  # 敲除 v1
    assert ko.objective_value == pytest.approx(0.0, abs=1e-9)  # 敲除后生长为零
    assert ko.flux("v1") == pytest.approx(0.0, abs=1e-12)  # v1 通量被锁定为零
    assert wild.objective_value == pytest.approx(10.0, rel=1e-6)  # 原模型未被修改


def test_knockout_nonlethal_reaction():  # 敲除非关键反应不影响旁路
    m = _toy_model()  # 构造模型
    ko = knockout(m, "EX_X", "BIOMASS")  # 敲除分泌反应
    assert ko.objective_value == pytest.approx(0.0, abs=1e-9)  # X 无出口 → 生物质积也不平衡 → 生长为零
    ko2 = knockout(m, "EX_X", "v1")  # 以 v1 为目标时
    assert ko2.objective_value == pytest.approx(10.0, rel=1e-6)  # B 可经 EX_B 旁路排出，v1 仍满流


def test_flux_variability_ranges():  # 通量变异性范围
    m = _toy_model()  # 构造模型
    fv = flux_variability(m, "BIOMASS", fraction=0.9)  # 90% 最优生长约束
    assert set(fv) == set(m.reactions)  # 覆盖全部反应
    lo, hi = fv["BIOMASS"]  # 生物质反应范围
    assert lo == pytest.approx(9.0, rel=1e-6)  # 下限 = 0.9 × 10
    assert hi == pytest.approx(10.0, rel=1e-6)  # 上限 = 最优值
    v1_lo, v1_hi = fv["v1"]  # v1 范围
    assert v1_lo == pytest.approx(9.0, rel=1e-6)  # 至少支撑 9 的生长
    assert v1_hi == pytest.approx(10.0, rel=1e-6)  # 最多 10
    with pytest.raises(ValidationError):  # fraction 越界
        flux_variability(m, "BIOMASS", fraction=1.5)  # 应抛异常


def test_fba_infeasible_raises():  # 不可行模型抛收敛异常
    m = MetabolicModel(  # 构造强制失衡模型
        ["A", "B"],  # 代谢物
        {  # 反应表
            "r1": {"stoich": {"A": -1, "B": 1}, "lb": 5, "ub": 10},  # 必须产 B
            "r2": {"stoich": {"B": -1}, "lb": 0, "ub": 1},  # 只能消耗 ≤ 1 → 稳态不可行
        },  # 反应表结束
    )  # 构造模型
    with pytest.raises(ConvergenceError):  # LP 不可行
        fba(m, "r1")  # 应抛收敛异常


def test_with_bounds_derives_new_model():  # 派生界修改模型
    m = _toy_model()  # 构造模型
    m2 = m.with_bounds("v1", lb=1.0, ub=2.0)  # 收紧 v1
    assert m2.lower_bounds[1] == 1.0 and m2.upper_bounds[1] == 2.0  # 新界生效
    assert m.lower_bounds[1] == 0.0  # 原模型不变
    with pytest.raises(ValidationError):  # 界序非法
        m.with_bounds("v1", lb=5.0, ub=1.0)  # lb > ub 应抛异常
