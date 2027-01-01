"""化学动力学子包全功能测试：速率律、反应器、平衡与滴定。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入异常类
from pylab.kinetics import equilibrium, rate, reactor  # 导入动力学子模块

__all__ = []  # 测试模块无公开导出

R = 8.31446261815324  # 摩尔气体常数常量


def test_arrhenius():  # 测试 Arrhenius 速率常数与拟合
    """验证速率常数计算与由数据反推 A、Ea。"""  # 函数文档字符串
    k = rate.arrhenius_rate(300.0, 1.0e10, 50000.0)  # 计算速率常数
    assert k > 0  # 速率常数为正
    temps = np.array([280.0, 300.0, 320.0, 340.0])  # 温度序列
    ks = rate.arrhenius_rate(temps, 2.0e9, 45000.0)  # 对应速率常数
    A, Ea, r2 = rate.arrhenius_fit(temps, ks)  # 拟合参数
    assert A == pytest.approx(2.0e9, rel=1e-5)  # 指前因子恢复
    assert Ea == pytest.approx(45000.0, rel=1e-5)  # 活化能恢复
    assert r2 == pytest.approx(1.0, abs=1e-8)  # 完美线性拟合
    with pytest.raises(ValidationError):  # 期望温度异常
        rate.arrhenius_rate(0.0, 1.0, 1000.0)  # 零温度
    with pytest.raises(ValidationError):  # 期望数据异常
        rate.arrhenius_fit([300.0], [1.0])  # 单点无法拟合
    with pytest.raises(ValidationError):  # 期望速率异常
        rate.arrhenius_fit([300.0, 310.0], [0.0, 1.0])  # 零速率不可取对数


def test_rate_laws():  # 测试积分速率律与半衰期
    """验证零级、一级、二级速率律及半衰期公式。"""  # 函数文档字符串
    assert rate.rate_of_reaction(2.0, 0.5, 1) == pytest.approx(1.0)  # 瞬时速率
    assert rate.integrated_rate_law(1.0, 0.1, 10.0, 0) == pytest.approx(0.0)  # 零级耗尽
    assert rate.integrated_rate_law(1.0, np.log(2), 1.0, 1) == pytest.approx(0.5)  # 一级半衰期
    assert rate.integrated_rate_law(1.0, 0.1, 10.0, 2) == pytest.approx(1.0 / 2.0)  # 二级积分式
    assert rate.half_life(1.0, 0.1, 1) == pytest.approx(np.log(2) / 0.1)  # 一级半衰期
    assert rate.half_life(1.0, 0.1, 0) == pytest.approx(5.0)  # 零级半衰期
    with pytest.raises(ValidationError):  # 期望耗尽异常
        rate.integrated_rate_law(1.0, 0.1, 20.0, 0)  # 零级浓度变负
    with pytest.raises(ValidationError):  # 期望浓度异常
        rate.rate_of_reaction(-1.0, 0.1, 1)  # 负浓度


def test_reactor():  # 测试反应器 ODE 求解
    """验证一级连串反应解析解与多反应积分及异常。"""  # 函数文档字符串
    r1 = reactor.Reaction("A->B", {"A": -1.0, "B": 1.0}, 0.2)  # 一级反应
    sol = reactor.solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 10), n_points=21)  # 积分
    assert sol.success  # 求解成功
    assert sol.concentrations["A"][-1] == pytest.approx(np.exp(-2.0), rel=1e-4)  # 解析解吻合
    assert sol.concentrations["A"][0] + sol.concentrations["B"][0] == pytest.approx(1.0)  # 质量守恒
    assert r1.rate({"A": 2.0, "B": 0.0}) == pytest.approx(0.4)  # 反应速率
    r2 = reactor.Reaction("2A->C", {"A": -2.0, "C": 1.0}, 0.05, order={"A": 2.0})  # 二级反应
    sol2 = reactor.solve_reactor(["A", "C"], [r2], {"A": 1.0, "C": 0.0}, (0, 5))  # 积分二级反应
    assert np.all(sol2.concentrations["A"] >= 0)  # 浓度非负
    with pytest.raises(ValidationError):  # 期望物种异常
        reactor.solve_reactor(["A"], [r1], {"A": 1.0}, (0, 1))  # 初值缺少物种 B
    with pytest.raises(ValidationError):  # 期望初值异常
        reactor.solve_reactor(["A", "B"], [r1], {"A": -1.0, "B": 0.0}, (0, 1))  # 负初值
    with pytest.raises(ValidationError):  # 期望时间异常
        reactor.solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (5, 1))  # 时间倒序


def test_equilibrium():  # 测试化学平衡求解
    """验证反应商、平衡反应进度与不收敛异常。"""  # 函数文档字符串
    stoich = {"A": -1.0, "B": 1.0}  # 简单异构化反应
    assert equilibrium.reaction_quotient({"A": 2.0, "B": 4.0}, stoich) == pytest.approx(2.0)  # Q = B/A
    res = equilibrium.solve_equilibrium(4.0, stoich, {"A": 1.0, "B": 0.0})  # K=4 求平衡
    assert res.Q == pytest.approx(4.0, rel=1e-6)  # 平衡商等于 K
    assert res.xi == pytest.approx(0.8, rel=1e-5)  # ξ=0.8
    assert res.concentrations["B"] == pytest.approx(0.8, rel=1e-5)  # 生成物浓度
    with pytest.raises(ValidationError):  # 期望反应商异常
        equilibrium.reaction_quotient({"A": 0.0, "B": 1.0}, stoich)  # 反应物为零
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        equilibrium.solve_equilibrium(1e20, stoich, {"A": 1.0, "B": 0.0})  # 可行区间内无解


def test_titration():  # 测试酸碱滴定曲线
    """验证弱酸滴定 pH 单调性、等当点体积与异常。"""  # 函数文档字符串
    res = equilibrium.titration_curve(1.8e-5, 0.1, 0.05, 0.1, n_points=101)  # 醋酸滴定
    assert res.equivalence_volume == pytest.approx(0.05)  # 等当点体积 50 mL
    assert res.pH[0] < res.pH[-1]  # pH 随碱加入上升
    assert np.all(np.diff(res.pH) > -1e-6)  # pH 基本单调不减
    assert 8.0 < res.pH[50] < 10.0  # 等当点为弱碱性
    with pytest.raises(ValidationError):  # 期望采样点异常
        equilibrium.titration_curve(1.8e-5, 0.1, 0.05, 0.1, n_points=2)  # 点数不足
    with pytest.raises(ValidationError):  # 期望 Ka 异常
        equilibrium.titration_curve(0.0, 0.1, 0.05, 0.1)  # 零 Ka
