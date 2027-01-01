"""0.6.8 多反应守恒量完整性回归测试（修复 0.6.7 SVD 组合搜索漏检）。"""
import numpy as np
import pytest

from pylab.kinetics import Reaction, solve_reactor
from pylab.kinetics.reactor import _conservation_laws


def _law_matrix(laws, species):
    """守恒量字典列表 → (n_laws, n_species) 系数矩阵。"""
    return np.array([[law.get(s, 0.0) for s in species] for law in laws], dtype=np.float64)


def _assert_complete_and_exact(species, stoich_int):
    """验证返回守恒基：数量完整、逐条满足 s^T·N=0、系数为整数。"""
    mat = np.asarray(stoich_int, dtype=np.float64)
    laws = _conservation_laws(species, mat)
    expected_dim = len(species) - np.linalg.matrix_rank(mat, tol=1e-9)
    assert len(laws) == expected_dim  # 独立守恒量数量完整，无漏检
    if expected_dim == 0:
        return laws
    coeffs = _law_matrix(laws, species)
    assert np.linalg.matrix_rank(coeffs, tol=1e-9) == expected_dim  # 彼此线性无关
    assert np.allclose(coeffs @ mat, 0.0, atol=1e-9)  # s^T·N = 0（精确守恒）
    for law in laws:  # 所有系数必须是整洁整数（非浮点近似）
        for c in law.values():
            assert abs(c - round(c)) < 1e-9, f"非整数守恒系数: {law}"
    return laws


def test_coupled_multi_reaction_integer_laws():
    """A+B→C, C→A+B, A→D, D→A：0.6.7 返回浮点系数，现应给出两个整数守恒基。"""
    species = ["A", "B", "C", "D"]
    mat = np.array([[-1, 1, -1, 1], [-1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, -1]], dtype=int)
    laws = _assert_complete_and_exact(species, mat)
    assert len(laws) == 2
    # 精确零空间由 {B+C, A+D+C} 张成；等价整数基 {B+C, A-B+D} 也应被接受
    assert {"B": 1.0, "C": 1.0} in laws
    assert {"A": 1.0, "B": -1.0, "D": 1.0} in laws


@pytest.mark.parametrize("species,mat", [
    (["S0", "S1", "S2", "S3", "S4"], [[2, 2], [-1, 1], [-2, 1], [1, -1], [-2, 2]]),
    (["S0", "S1", "S2", "S3", "S4"], [[-1, 2], [2, 0], [0, -1], [1, 0], [-1, -2]]),
    (["S0", "S1", "S2", "S3", "S4"], [[0, -2], [0, 2], [-2, -1], [2, -1], [-2, 0]]),
    (["S0", "S1", "S2", "S3", "S4"], [[0, 1], [0, 1], [-1, 1], [1, 1], [-1, -1]]),
    (["A", "B", "C"], [[-1, 0, 1], [1, -2, -1], [0, 1, 0]]),
    (["A", "B", "C"], [[-1, 0, 1], [1, -1, -1], [0, 1, 0]]),
])
def test_previously_missed_multi_reaction_cases(species, mat):
    """0.6.7 随机扫描中漏检的典型多反应计量矩阵（100% 修复）。"""
    _assert_complete_and_exact(species, mat)


def test_randomized_multi_reaction_completeness():
    """固定种子随机多反应矩阵 300 例：守恒基完整性、正交性、整数性全过。"""
    rng = np.random.default_rng(42)
    checked = 0
    for _ in range(300):
        n_sp = int(rng.integers(2, 6))
        n_rx = int(rng.integers(2, 7))
        mat = rng.integers(-2, 3, size=(n_sp, n_rx))
        if np.all(mat == 0):
            continue
        _assert_complete_and_exact([f"S{i}" for i in range(n_sp)], mat)
        checked += 1
    assert checked > 250


def test_solve_reactor_multi_reaction_conservation_report():
    """多反应体系 solve_reactor 应完整报告两条守恒量且漂移处于机器精度。"""
    species = ["A", "B", "C", "D"]
    reactions = [
        Reaction("r1", {"A": -1, "B": -1, "C": 1}, 1.0),
        Reaction("r2", {"C": -1, "A": 1, "B": 1}, 0.5),
        Reaction("r3", {"A": -1, "D": 1}, 0.2),
        Reaction("r4", {"D": -1, "A": 1}, 0.1),
    ]
    res = solve_reactor(species, reactions, {"A": 2.0, "B": 1.0, "C": 0.0, "D": 0.0},
                        (0.0, 20.0), method="BDF", n_points=20)
    assert res.success
    assert len(res.conserved_quantities) == 2  # n_sp=4, rank=2 → 2 条独立守恒量
    assert res.invariant_drift < 1e-8
    assert "漂移" not in res.message
    assert "计量守恒量" in res.message
    mat = np.array([[-1, 1, -1, 1], [-1, 1, 0, 0], [1, -1, 0, 0], [0, 0, 1, -1]], dtype=float)
    assert np.allclose(_law_matrix(res.conserved_quantities, species) @ mat, 0.0, atol=1e-9)
