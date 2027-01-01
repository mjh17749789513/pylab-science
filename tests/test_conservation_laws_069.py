"""0.6.9 守恒量回归：总摩尔守恒充要判据、空守恒集诊断与 Robertson 计量口径辨析。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造随机计量矩阵
import pytest  # 导入 pytest 测试框架

from pylab.kinetics.reactor import Reaction, _conservation_laws, solve_reactor  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def _stoich_matrix(species: list[str], reactions: list[Reaction]) -> np.ndarray:
    """按 solve_reactor 相同口径组装化学计量矩阵 N[i, j] = ν_i,j。"""  # 函数文档字符串
    mat = np.zeros((len(species), len(reactions)), dtype=np.float64)  # 初始化矩阵
    for j, rxn in enumerate(reactions):  # 逐反应填充
        for sp, nu in rxn.stoichiometry.items():  # 逐物种填充
            mat[species.index(sp), j] = nu  # 写入计量系数
    return mat  # 返回矩阵


CLASSIC_ROBERTSON = [  # 经典 Robertson：Σν=0 的守恒体系（C 在 r2 中为催化剂）
    Reaction("r1", {"A": -1, "B": 1}, 0.04),  # A → B
    Reaction("r2", {"B": -1, "A": 1}, 1e4, {"B": 1, "C": 1}),  # B + C → A + C
    Reaction("r3", {"B": -1, "C": 1}, 3e7, {"B": 2}),  # B → C（r = k·B²）
]
STRICT_ROBERTSON_DEMO = [  # 用户 demo 中的严格计量写法：两列 Σν=-1
    Reaction("r1", {"B": -2, "C": 1}, 3e7, {"B": 2}),  # 2B → C
    Reaction("r2", {"B": -1, "A": 1, "C": -1}, 1e4, {"B": 1, "C": 1}),  # B + C → A
    Reaction("r3", {"A": -1, "B": 1}, 0.04),  # A → B
]


def test_classic_robertson_has_total_mole_conservation():
    """Σν 列和全零时，精确消元必须给出 A+B+C 且数值漂移极小。"""
    species = ["A", "B", "C"]  # 物种顺序
    mat = _stoich_matrix(species, CLASSIC_ROBERTSON)  # 计量矩阵
    assert np.allclose(mat.sum(axis=0), 0.0)  # 每列系数和为零
    laws = _conservation_laws(species, mat)  # 推导守恒量
    assert laws == [{"A": 1.0, "B": 1.0, "C": 1.0}]  # 恰好一条总摩尔守恒量
    res = solve_reactor(species, CLASSIC_ROBERTSON, {"A": 1.0, "B": 0.0, "C": 0.0},
                        (0, 40), method="BDF", n_points=200)  # 积分
    assert res.success  # 积分成功
    assert res.conserved_quantities == laws  # 结果携带守恒量
    assert res.invariant_drift < 1e-12  # 漂移数值级
    assert "A + B + C" in res.message  # 消息明示守恒关系


def test_strict_demo_stoichiometry_has_no_linear_invariant():
    """严格计量 2B→C 与 B+C→A 不守恒总摩尔，空守恒集须显式告知而非空转。"""
    species = ["A", "B", "C"]  # 物种顺序
    mat = _stoich_matrix(species, STRICT_ROBERTSON_DEMO)  # 计量矩阵
    assert not np.allclose(mat.sum(axis=0), 0.0)  # 列和存在非零项
    assert _conservation_laws(species, mat) == []  # 无线性守恒量（满秩 3×3）
    res = solve_reactor(species, STRICT_ROBERTSON_DEMO, {"A": 1.0, "B": 0.0, "C": 0.0},
                        (0, 40), method="BDF", n_points=200)  # 积分
    assert res.success  # 积分成功
    assert res.conserved_quantities == []  # 守恒量列表为空
    assert res.invariant_drift == 0.0  # 无守恒量时漂移为 0
    assert "无计量线性守恒量" in res.message  # 显式提示检查不适用，杜绝误读
    total_end = sum(res.concentrations[k][-1] for k in species)  # 终点总摩尔
    assert total_end < 0.5  # 总摩尔确实下降，A+B+C 非守恒量


def test_column_sum_zero_implies_total_mole_invariant_randomized():
    """500 例随机列和为零矩阵：必能推导出张成全 1 向量的总摩尔守恒量。"""
    rng = np.random.default_rng(20270102)  # 固定种子
    for _ in range(500):  # 500 例随机体系
        n_sp = int(rng.integers(2, 8))  # 物种数
        n_rx = int(rng.integers(1, 8))  # 反应数
        mat = rng.integers(-4, 5, size=(n_sp, n_rx)).astype(float)  # 随机计量矩阵
        mat[-1, :] = -mat[:-1, :].sum(axis=0)  # 强制每列系数和为零
        laws = _conservation_laws([f"S{i}" for i in range(n_sp)], mat)  # 推导守恒量
        assert laws, f"列和为零却漏检：{mat.tolist()}"  # 不得为空
        basis = np.array([[law.get(f"S{i}", 0.0) for i in range(n_sp)] for law in laws])  # 基向量矩阵
        coef, *_ = np.linalg.lstsq(basis.T, np.ones(n_sp), rcond=None)  # 用守恒基表示全 1 向量
        assert np.linalg.norm(basis.T @ coef - np.ones(n_sp)) < 1e-9, f"未张成总摩尔守恒：{mat.tolist()}"


@pytest.mark.parametrize("stoich, expected", [
    ({"B": -2, "C": 1}, {"B": 1.0, "C": 2.0}),  # 2B→C：B+2C
    ({"A": -1, "B": 1}, {"A": 1.0, "B": 1.0}),  # A→B：A+B
])
def test_single_reaction_conservation(stoich, expected):
    """单反应守恒基保持精确整数系数。"""
    species = ["A", "B", "C"]  # 物种顺序
    mat = _stoich_matrix(species, [Reaction("r", stoich, 1.0)])  # 单列矩阵
    laws = _conservation_laws(species, mat)  # 3 物种 1 反应 → 2 条独立守恒量
    assert len(laws) == 2 and expected in laws  # 包含目标守恒基且完整
