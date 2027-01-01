"""0.6.5 形状防御与 examples 级冒烟回归：覆盖 1/2/3 反应形状、0 维输入加固、苯环键角用法与演示算例。"""

import math  # 导入数学库用于构造正六边形坐标
import os  # 导入环境变量模块
import subprocess  # 导入子进程模块执行 examples 级冒烟
import sys  # 导入系统路径与解释器信息
from pathlib import Path  # 导入路径类
from types import SimpleNamespace  # 导入轻量对象用于模拟求解器返回值

import numpy as np  # 导入 NumPy 用于数组形状断言
import pytest  # 导入 pytest 测试框架

from pylab import kinetics as _kin  # 导入反应器模块用于 monkeypatch
from pylab.core.exceptions import ValidationError  # 导入校验异常
from pylab.core.units import Quantity  # 导入量纲类型
from pylab.kinetics import (  # 导入被测动力学接口
    Reaction,  # 反应定义
    arrhenius_fit,  # Arrhenius 拟合
    solve_equilibrium,  # 化学平衡求解
    solve_reactor,  # 反应器积分
    titration_curve,  # 滴定曲线
)
from pylab.structure.geometry import angle  # 导入键角函数

__all__ = []  # 测试模块无公开导出

_ROOT = Path(__file__).resolve().parent.parent  # 项目根目录
_SRC = _ROOT / "src"  # 源码目录


# ---- 形状回归（1 反应 / 2 反应可逆 / 3 反应刚性）----

def test_shape_single_reaction():  # 单反应形状与解析解
    """1 条反应、2 物种：结果时间轴与浓度数组均为 1 维，A(10)=exp(-2)。"""
    rxn = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应
    res = solve_reactor(["A", "B"], [rxn], {"A": 1.0, "B": 0.0}, (0.0, 10.0), n_points=50)  # 积分
    assert res.success  # 求解成功
    assert res.t.ndim == 1 and res.t.shape == (50,)  # 时间轴 1 维且长度匹配
    for name, arr in res.concentrations.items():  # 逐物种检查形状
        assert arr.ndim == 1 and arr.shape == (50,), f"{name} 形状异常: {arr.shape}"  # 浓度数组 1 维
    assert res.concentrations["A"][-1] == pytest.approx(np.exp(-2.0), rel=1e-5)  # 解析解


def test_shape_reversible_two_reactions():  # 两反应可逆形状与平衡值
    """2 条可逆反应：所有物种浓度数组形状一致，平衡比 cB/cA = k1/k2 = 2。"""
    rxns = [  # 正逆反应
        Reaction("forward", {"A": -1, "B": 1}, 1.0),  # A→B
        Reaction("reverse", {"B": -1, "A": 1}, 0.5),  # B→A
    ]  # 反应列表
    res = solve_reactor(["A", "B"], rxns, {"A": 1.0, "B": 0.0}, (0.0, 20.0), method="BDF", n_points=50)  # 积分
    assert res.success  # 求解成功
    assert all(v.shape == res.t.shape for v in res.concentrations.values())  # 形状一致
    assert res.concentrations["B"][-1] / res.concentrations["A"][-1] == pytest.approx(2.0, rel=1e-4)  # 平衡常数
    assert res.concentrations["A"][-1] + res.concentrations["B"][-1] == pytest.approx(1.0, rel=1e-6)  # 守恒


def test_shape_stiff_three_reactions():  # 三反应刚性形状与守恒
    """3 条 Robertson 反应：BDF 秒级完成，形状一致，A(1e5)≈0.017866 且总量守恒。"""
    rxns = [  # 经典 Robertson
        Reaction("r1", {"A": -1, "B": 1}, 0.04),  # 一级
        Reaction("r2", {"B": -1, "C": 1}, 3e7, order={"B": 2}),  # 二级速率、单 B 计量
        Reaction("r3", {"B": -1, "A": 1}, 1e4, order={"B": 1, "C": 1}),  # B+C→A+C
    ]  # 反应列表
    res = solve_reactor(["A", "B", "C"], rxns, {"A": 1.0, "B": 0.0, "C": 0.0}, (0.0, 1e5), method="BDF", n_points=10)  # 积分
    assert res.success  # 求解成功
    assert all(v.shape == res.t.shape for v in res.concentrations.values())  # 形状一致
    a, b, c = (res.concentrations[s][-1] for s in ("A", "B", "C"))  # 末端浓度
    assert a == pytest.approx(0.017866, rel=1e-4)  # 权威参考值
    assert a + b + c == pytest.approx(1.0, rel=1e-6)  # 闭系总量守恒


def test_single_species_shape():  # 单物种零级反应形状
    """仅 1 个物种时结果仍保持 1 维形状，不出现 0 维数组索引。"""
    rxn = Reaction("zero", {"X": 1}, 1.5, order={})  # 显式零级
    res = solve_reactor(["X"], [rxn], {"X": 0.0}, (0.0, 2.0), n_points=3)  # 积分
    assert res.concentrations["X"].shape == (3,)  # 1 维浓度数组
    assert res.concentrations["X"][-1] == pytest.approx(3.0)  # 解析值


def test_rhs_zero_dim_input_hardened(monkeypatch):  # 0 维右端输入防御测试
    """模拟求解器传入 0 维状态 y，右端应通过 np.atleast_1d 升维而不抛 IndexError。"""
    captured = []  # 记录右端输出

    def fake_solve_ivp(func, t_span, y0, **kwargs):  # 模拟 solve_ivp
        out = func(0.0, np.array(1.0))  # 故意传入 0 维数组（复现报告所述 IndexError 场景）
        captured.append(out)  # 记录导数
        t = np.linspace(t_span[0], t_span[1], 3)  # 输出时间网格
        return SimpleNamespace(success=True, message="ok", t=t, y=np.array([[1.0, 0.8, 0.6]]), nfev=1)  # 模拟结果

    monkeypatch.setattr(_kin.reactor, "solve_ivp", fake_solve_ivp)  # 注入模拟求解器
    rxn = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应
    res = solve_reactor(["A", "B"], [rxn], {"A": 1.0, "B": 0.0}, (0.0, 1.0), n_points=3)  # 不应崩溃
    assert captured[0].shape == (2,)  # 右端返回 1 维导数向量
    assert captured[0][0] == pytest.approx(-0.2)  # dA/dt = -0.2
    assert res.concentrations["A"].shape == (3,)  # 结果形状正确


def test_y0_scalar_rejected():  # 初值标量误传校验
    """y0 中若误传非标量浓度，应给出 ValidationError 而非静默构造 0 维数组。"""
    rxn = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应
    with pytest.raises(ValidationError):  # 期望校验异常
        solve_reactor(["A", "B"], [rxn], {"A": [1.0, 2.0], "B": 0.0}, (0.0, 1.0))  # 多元素初值


# ---- 苯环键角语义回归（#A 补充）----

def test_angle_benzene_bond_angle_120_vs_center_60():  # 苯环化学键角 120° 与中心角 60° 辨析
    """苯环三连续碳的键角为 120°；以环心为顶点得到中心角 60°（等边三角形）。"""
    radius = 1.4  # 苯环 C-C 键长近似（Å）
    ring = [(radius * math.cos(k * math.pi / 3), radius * math.sin(k * math.pi / 3), 0.0) for k in range(6)]  # 正六边形顶点
    c6, c1, c2, c3 = ring[5], ring[0], ring[1], ring[2]  # 连续碳骨架
    assert angle(c6, c1, c2) == pytest.approx(120.0, abs=1e-9)  # 化学键角 ∠C6-C1-C2
    assert angle(c1, c2, c3) == pytest.approx(120.0, abs=1e-9)  # 化学键角 ∠C1-C2-C3
    assert angle(c1, (0.0, 0.0, 0.0), c2) == pytest.approx(60.0, abs=1e-9)  # 中心角 ∠C1-O-C2


# ---- Arrhenius 单位语义与其余动力学 API 冒烟 ----

def test_arrhenius_fit_si_unit_and_quantity_option():  # Arrhenius 拟合单位契约
    """Ea 默认返回 SI 单位 J/mol 纯数值；return_quantity=True 返回 Quantity 可换算 kJ/mol。"""
    temps = np.array([298.15, 308.15, 318.15, 328.15])  # 温度序列 K
    ea_true = 85_227.5  # 真实活化能 J/mol
    ln_a = np.log(0.0068) + ea_true / (8.314462618 * 298.15)  # 由首点构造指前因子
    ks = np.exp(ln_a - ea_true / (8.314462618 * temps))  # 合成速率常数
    _, ea, r2 = arrhenius_fit(temps, ks)  # 默认纯数值（J/mol）
    assert ea == pytest.approx(ea_true, rel=1e-8)  # 与真值一致（SI 单位）
    assert r2 == pytest.approx(1.0, abs=1e-9)  # 拟合质量
    _, ea_q, _ = arrhenius_fit(temps, ks, return_quantity=True)  # 量纲返回
    assert isinstance(ea_q, Quantity) and ea_q.unit == "J/mol"  # 单位标记正确
    assert ea_q.to("kJ/mol").magnitude == pytest.approx(85.2275, rel=1e-8)  # 显式换算 kJ/mol


def test_equilibrium_titration_and_h2o_study_smoke():  # 平衡、滴定与水研究模块冒烟
    """solve_equilibrium / titration_curve / research.h2o.study 均可正常出数。"""
    eq = solve_equilibrium(4.0, {"A": -1, "B": 1}, {"A": 1.0, "B": 0.0})  # A⇌B，K=4
    assert eq.concentrations["B"] / eq.concentrations["A"] == pytest.approx(4.0, rel=1e-6)  # 平衡常数自洽
    assert eq.concentrations["A"] + eq.concentrations["B"] == pytest.approx(1.0, rel=1e-6)  # 守恒
    tit = titration_curve(1.8e-5, 0.1, 0.05, 0.1, n_points=101)  # 醋酸滴定
    assert tit.equivalence_volume == pytest.approx(0.05, rel=1e-9)  # 等当点体积
    assert tit.pH[0] < tit.pH[-1]  # pH 随加碱上升
    import pylab.research.h2o as h2o  # 导入水研究模块
    study = h2o.study()  # 一站式 H2O 研究
    assert study is not None  # 返回结构化结果
    assert hasattr(study, "__dict__") and len(vars(study)) > 0  # 结果含字段


# ---- examples 级冒烟测试 ----

def test_examples_demo_smoke_produces_kinetics_number():  # 演示算例冒烟（动力学算例出数）
    """运行 examples/demo.py，要求成功退出并输出动力学算例数值 10 s 后 A 浓度 0.1353。"""
    env = os.environ.copy()  # 复制环境
    env["PYTHONPATH"] = str(_SRC) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")  # 注入源码路径
    proc = subprocess.run(  # 子进程运行示例
        [sys.executable, str(_ROOT / "examples" / "demo.py")],  # 命令与脚本路径
        capture_output=True, text=True, env=env, timeout=120,  # 捕获输出与超时限制
    )  # 执行
    assert proc.returncode == 0, f"demo.py 退出码 {proc.returncode}: {proc.stderr[-800:]}"  # 正常退出
    assert "10 s 后 A 浓度: 0.1353" in proc.stdout  # 动力学算例产出预期数值
    assert "演示完成" in proc.stdout  # 全流程完成
