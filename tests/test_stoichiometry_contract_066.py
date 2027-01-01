"""0.6.6 计量契约与数值正确性回归：拦截产物计量误传 order、支持 products 关键字、平线告警与解析解断言。"""

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

from pylab.core.exceptions import ValidationError  # 导入校验异常
from pylab.kinetics import Reaction, solve_reactor  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def test_product_dict_as_order_rejected_with_diagnostic():  # 产物计量误传第 4 参被拒绝
    """把产物计量写到第 4 个位置参数 order 时，构造期即抛 ValidationError 并给出正确写法。"""
    with pytest.raises(ValidationError, match="order.*产物"):  # 期望带原因的诊断
        Reaction("A->B", {"A": -1}, 1.0, {"B": 1})  # 误用：第 4 参传产物计量
    with pytest.raises(ValidationError, match="products"):  # 提示 products 关键字
        Reaction("f", {"A": -1}, 2.0, {"B": 1})  # 正反应误用


def test_products_keyword_safe_ergonomics():  # products 关键字安全写法
    """products 关键字合并进 stoichiometry，数值与单字典写法完全一致。"""
    r_split = Reaction("A->B", {"A": -1}, 1.0, products={"B": 1})  # 分栏写法
    r_joined = Reaction("A->B", {"A": -1, "B": 1}, 1.0)  # 传统单字典写法
    assert r_split.stoichiometry == r_joined.stoichiometry  # 合并结果一致
    s1 = solve_reactor(["A", "B"], [r_split], {"A": 1.0, "B": 0.0}, (0.0, 10.0), n_points=11)  # 积分
    s2 = solve_reactor(["A", "B"], [r_joined], {"A": 1.0, "B": 0.0}, (0.0, 10.0), n_points=11)  # 积分
    np.testing.assert_allclose(s1.concentrations["A"], s2.concentrations["A"], rtol=1e-10)  # 轨迹一致
    with pytest.raises(ValidationError):  # 产物计量须为正
        Reaction("bad", {"A": -1}, 1.0, products={"B": -1})  # 非法负产物计量


def test_linear_ab_analytic_solution():  # 线性 A→B 解析解（P0 数值正确性）
    """A→B (k=1, t=10) 必须满足 A=e^-10=4.54e-5、B=1-e^-10，且不是恒初值平线。"""
    rxn = Reaction("A->B", {"A": -1, "B": 1}, 1.0)  # 正确写法：产物在 stoichiometry
    res = solve_reactor(["A", "B"], [rxn], {"A": 1.0, "B": 0.0}, (0.0, 10.0), n_points=21)  # 积分
    assert res.success  # 求解成功
    assert res.concentrations["A"][-1] == pytest.approx(np.exp(-10.0), rel=1e-5)  # 解析解 4.54e-5
    assert res.concentrations["B"][-1] == pytest.approx(1.0 - np.exp(-10.0), rel=1e-6)  # 质量守恒
    assert res.concentrations["A"][0] != res.concentrations["A"][-1]  # 非平线
    assert "恒等于初值" not in res.message  # 正常体系无平线告警


def test_reversible_equilibrium_numerical():  # 可逆 A⇌B 平衡数值
    """A⇌B (k1=2, k2=0.5) 平衡时 A=0.2、B=0.8，总量守恒。"""
    rxns = [  # 正逆反应
        Reaction("f", {"A": -1, "B": 1}, 2.0),  # A→B
        Reaction("r", {"B": -1, "A": 1}, 0.5),  # B→A
    ]  # 反应列表
    res = solve_reactor(["A", "B"], rxns, {"A": 1.0, "B": 0.0}, (0.0, 20.0), method="BDF", n_points=50)  # 积分
    assert res.concentrations["A"][-1] == pytest.approx(0.2, rel=1e-4)  # 平衡 A
    assert res.concentrations["B"][-1] == pytest.approx(0.8, rel=1e-4)  # 平衡 B
    assert res.concentrations["A"][-1] + res.concentrations["B"][-1] == pytest.approx(1.0, rel=1e-6)  # 守恒


def test_flat_trajectory_warning_when_initial_rate_nonzero():  # 平线静默错误告警
    """初速非零但浓度全程不变时，message 必须给出计量/级数误设诊断。"""
    rxns = [  # 正逆速率相等、初值 A=B=1 → 净变化为零但单步初速非零
        Reaction("f", {"A": -1, "B": 1}, 1.0),  # A→B
        Reaction("r", {"B": -1, "A": 1}, 1.0),  # B→A
    ]  # 反应列表
    res = solve_reactor(["A", "B"], rxns, {"A": 1.0, "B": 1.0}, (0.0, 10.0), n_points=11)  # 积分
    assert res.success  # 求解器报告成功
    assert "恒等于初值" in res.message  # 平线诊断必须出现
    assert "stoichiometry" in res.message  # 给出可执行的检查方向
