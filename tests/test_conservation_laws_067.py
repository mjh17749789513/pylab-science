"""0.6.7 化学计量守恒量自动推导、2B→C 解析解与积分保真回归测试。"""
import numpy as np
import pytest
from scipy.integrate import solve_ivp

from pylab.kinetics import Reaction, solve_reactor
from pylab.kinetics.reactor import _conservation_laws


def _robertson_reactions(nu_b: int):
    """构造 Robertson 体系：r2 计量 ν_B 取 -2（严格二聚）或 -1（文献有效速率律）。"""
    return [
        Reaction("r1", {"A": -1, "B": 1}, 0.04),
        Reaction("r2", {"B": nu_b, "C": 1}, 3e7, order={"B": 2}),
        Reaction("r3", {"B": -1, "A": 1}, 1e4, order={"B": 1, "C": 1}),
    ]


def test_2B_to_C_analytic_and_atom_conservation():
    """2B→C (ν_B=-2, ν_C=1)：B+2C 守恒，摩尔总浓度 B+C 减半属化学计量而非积分失真。"""
    k = 3e7
    rxn = Reaction("2B->C", {"B": -2, "C": 1}, k)
    res = solve_reactor(["B", "C"], [rxn], {"B": 1.0, "C": 0.0}, (0.0, 40.0),
                        method="BDF", rtol=1e-9, atol=1e-16, n_points=10)
    b, c = res.concentrations["B"][-1], res.concentrations["C"][-1]
    b_exact = 1.0 / (1.0 + 2.0 * k * 40.0)  # 解析解 B(t)=1/(1+2kt)
    c_exact = (1.0 - b_exact) / 2.0  # 解析解 C(t)=(1-B)/2
    assert b == pytest.approx(b_exact, rel=1e-4)
    assert c == pytest.approx(c_exact, rel=1e-8)
    assert b + 2 * c == pytest.approx(1.0, rel=1e-8)  # 真正的守恒量（B 原子数）
    assert b + c == pytest.approx(0.5, rel=1e-8)  # 摩尔总浓度因 2→1 而减半
    assert res.conserved_quantities == [{"B": 1.0, "C": 2.0}]
    assert res.invariant_drift < 1e-8
    assert "B + 2·C" in res.message
    assert "漂移" not in res.message
    assert "截断" not in res.message
    assert res.success


def test_2B_to_C_explicit_order_is_equivalent():
    """显式传 order={'B':2} 与缺省级数推断结果逐位一致，证明级数推断不是成因。"""
    rxn_inferred = Reaction("2B->C", {"B": -2, "C": 1}, 3e7)
    rxn_explicit = Reaction("2B->C", {"B": -2, "C": 1}, 3e7, order={"B": 2})
    a = solve_reactor(["B", "C"], [rxn_inferred], {"B": 1.0, "C": 0.0}, (0.0, 40.0),
                      method="BDF", n_points=10)
    b = solve_reactor(["B", "C"], [rxn_explicit], {"B": 1.0, "C": 0.0}, (0.0, 40.0),
                      method="BDF", n_points=10)
    for sp in ("B", "C"):
        assert a.concentrations[sp][-1] == pytest.approx(b.concentrations[sp][-1], rel=1e-12)
    assert a.conserved_quantities == b.conserved_quantities


def test_2B_to_C_molar_conserved_representation():
    """若希望摩尔总浓度 B+C 恒定，应采用 ν_B=-1, ν_C=+1 配 order={'B':2}。"""
    rxn = Reaction("2B->C", {"B": -1, "C": 1}, 3e7, order={"B": 2})
    res = solve_reactor(["B", "C"], [rxn], {"B": 1.0, "C": 0.0}, (0.0, 40.0),
                        method="BDF", n_points=10)
    assert res.concentrations["C"][-1] == pytest.approx(1.0, rel=1e-8)
    assert res.concentrations["B"][-1] + res.concentrations["C"][-1] == pytest.approx(1.0, rel=1e-8)
    assert res.conserved_quantities == [{"B": 1.0, "C": 1.0}]
    assert res.invariant_drift < 1e-8


def test_robertson_atom_balance_and_scipy_equivalence():
    """严格二聚 Robertson 的守恒量是 A+B+2C=1，且与同方程 scipy 直调逐位一致。"""
    rxns = _robertson_reactions(-2)
    res = solve_reactor(["A", "B", "C"], rxns, {"A": 1.0, "B": 0.0, "C": 0.0},
                        (0.0, 40.0), method="BDF", n_points=10)
    assert res.conserved_quantities == [{"A": 1.0, "B": 1.0, "C": 2.0}]
    assert res.invariant_drift < 1e-8
    assert "A + B + 2·C" in res.message
    a, b, c = (res.concentrations[s][-1] for s in ("A", "B", "C"))
    assert a + b + 2 * c == pytest.approx(1.0, rel=1e-8)
    assert a + b + c == pytest.approx(0.778897128, rel=1e-5)  # 摩尔总浓度非守恒量

    # 同方程 scipy 直调对照（证明无单步进度钳制等数值改写）
    def rhs(_t, y):
        A, B, C = np.maximum(y, 0.0)
        return [-0.04 * A + 1e4 * B * C,
                0.04 * A - 6e7 * B * B - 1e4 * B * C,
                3e7 * B * B]
    ref = solve_ivp(rhs, (0.0, 40.0), [1.0, 0.0, 0.0], method="BDF", rtol=1e-6, atol=1e-9)
    for i, sp in enumerate(("A", "B", "C")):
        assert res.concentrations[sp][-1] == pytest.approx(ref.y[i, -1], rel=1e-9)


def test_robertson_molar_conserved_representation():
    """文献有效速率律形式（ν_B=-1 + order B:2）导出 A+B+C=1。"""
    rxns = _robertson_reactions(-1)
    res = solve_reactor(["A", "B", "C"], rxns, {"A": 1.0, "B": 0.0, "C": 0.0},
                        (0.0, 40.0), method="BDF", n_points=10)
    assert res.conserved_quantities == [{"A": 1.0, "B": 1.0, "C": 1.0}]
    assert res.invariant_drift < 1e-8
    assert res.concentrations["A"][-1] == pytest.approx(0.715827752, rel=1e-6)


def test_zero_order_generation_has_no_conservation_law():
    """纯生成零级反应不存在线性守恒量，返回空列表且漂移为 0。"""
    rxn = Reaction("gen", {"X": 1}, 1.5, order={})
    res = solve_reactor(["X"], [rxn], {"X": 0.0}, (0.0, 2.0), n_points=5)
    assert res.concentrations["X"][-1] == pytest.approx(3.0, rel=1e-9)
    assert res.conserved_quantities == []
    assert res.invariant_drift == 0.0
    assert "计量守恒量" not in res.message


@pytest.mark.parametrize("method", ["BDF", "Radau", "LSODA"])
@pytest.mark.parametrize("rtol", [1e-6, 1e-9])
def test_invariant_stability_across_solvers(method, rtol):
    """刚性体系在不同求解器与容差下守恒量漂移均处于机器精度量级。"""
    rxn = Reaction("2B->C", {"B": -2, "C": 1}, 3e7)
    res = solve_reactor(["B", "C"], [rxn], {"B": 1.0, "C": 0.0}, (0.0, 40.0),
                        method=method, rtol=rtol, atol=1e-16, n_points=10)
    assert res.success
    assert res.invariant_drift < 1e-6
    assert "漂移" not in res.message


def test_conservation_law_helper_edge_cases():
    """守恒量推导辅助函数对满秩/多守恒量体系的正确性。"""
    # 两个独立反应 A→B、A→C：A+B+C 守恒，另加无反应物种 D 自身守恒
    laws = _conservation_laws(["A", "B", "C", "D"],
                              np.array([[-1, -1], [1, 0], [0, 1], [0, 0]], dtype=float))
    assert {"A": 1.0, "B": 1.0, "C": 1.0} in laws
    assert {"D": 1.0} in laws
    assert len(laws) == 2
