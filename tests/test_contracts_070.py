"""单位与形状契约回归（0.7.0）：热化学 J/mol 契约、ODE 返回形状说明。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy
import pytest  # 导入 pytest 框架

import pylab_science as pl  # 通过规范入口导入被测包

__all__ = []  # 测试模块无公开导出


def test_reaction_thermochemistry_returns_si_joules_per_mol():  # 单位契约：J/mol
    """甲烷燃烧 ΔH/ΔG 必须以 J/mol 返回（−802300 / −800785），并给出 kJ 便捷属性。"""  # 函数文档字符串
    r = pl.thermo.reaction_thermochemistry({"CH4(g)": -1, "O2(g)": -2, "CO2(g)": 1, "H2O(g)": 2}, 298.15)  # 标准状态
    assert r.delta_H == pytest.approx(-802300.0, rel=1e-6)  # 单位为 J/mol，不是 kJ/mol
    assert r.delta_H_kJ == pytest.approx(-802.3, rel=1e-6)  # 便捷属性换算为 kJ/mol
    assert r.delta_G == pytest.approx(r.delta_H - 298.15 * r.delta_S, rel=1e-12)  # ΔG = ΔH − TΔS 自洽
    assert r.delta_G_kJ == pytest.approx(r.delta_G / 1000.0, rel=1e-14)  # kJ 属性与 J/mol 精确对应
    assert r.delta_S == pytest.approx(-5.08, abs=1e-2)  # 熵变单位 J/(mol·K)
    log10_k_from_g = -r.delta_G / (pl.core.R * 298.15) / np.log(10.0)  # 由 ΔG 反推 log10K
    assert r.log10_K == pytest.approx(log10_k_from_g, rel=1e-12)  # 平衡常数自洽
    assert r.spontaneous is True  # ΔG < 0 自发


def test_reaction_thermochemistry_unit_consistency_with_gibbs_helper():  # 与 equilibrium_constant_from_gibbs 同口径
    """reaction_thermochemistry 的 delta_G（J/mol）可直接喂给 equilibrium_constant_from_gibbs。"""  # 函数文档字符串
    r = pl.thermo.reaction_thermochemistry({"H2(g)": -1, "O2(g)": -0.5, "H2O(g)": 1}, 298.15)  # 氢氧化合
    k_direct = pl.thermo.equilibrium_constant_from_gibbs(r.delta_G, 298.15)  # 直接传 J/mol
    assert k_direct == pytest.approx(r.K, rel=1e-9)  # 与内置 K 一致（线性域内）
    assert r.delta_H_kJ == pytest.approx(-241.8, abs=1.0)  # 生成焓量级正确（kJ/mol）


def test_ode_result_shape_matches_scipy_solve_ivp():  # ODE 形状契约
    """ode.solve 的 y 形状应为 (n_states, n_points)，与 scipy.solve_ivp 相同而非 odeint 的转置。"""  # 函数文档字符串
    from scipy.integrate import solve_ivp  # 局部导入作对照

    def rhs(t, y):  # 两状态线性衰减系统
        return [-0.5 * y[0], -2.0 * y[1]]  # 对角线性

    t_eval = np.linspace(0.0, 1.0, 11)  # 输出网格
    res = pl.ode.solve(rhs, (0.0, 1.0), [1.0, 2.0], t_eval=t_eval, rtol=1e-8, atol=1e-10)  # 调用 pylab 求解器
    ref = solve_ivp(rhs, (0.0, 1.0), [1.0, 2.0], t_eval=t_eval, rtol=1e-8, atol=1e-10)  # SciPy 同容差对照
    assert res.y.shape == (2, 11)  # (n_states, n_points)
    assert res.y.shape == ref.y.shape  # 与 solve_ivp 一致
    assert np.allclose(res.y, ref.y, rtol=1e-6, atol=1e-9)  # 数值一致
    assert res.y[0, -1] == pytest.approx(np.exp(-0.5), rel=1e-5)  # 取第一个状态终值：y[状态, 时间]
    assert res.y[:, 0] == pytest.approx(np.array([1.0, 2.0]))  # 初值位于第 0 列
    assert res.y[:, -1] == pytest.approx(np.array([np.exp(-0.5), 2.0 * np.exp(-2.0)]), rel=1e-5)  # 终值取列
    assert res.y[:, -1].shape == (2,) and res.y[-1, :].shape == (11,)  # 按 odeint 习惯写 y[-1, :] 取到的是最后一个状态的时间序列，不报错但语义完全不同


def test_top_level_exports_new_subpackages():  # 顶层导出契约
    """新增子包与不确定度类型应从 pylab_science 顶层可见。"""  # 函数文档字符串
    for name in ("special", "optimize", "pde"):  # 新增三个子包
        assert hasattr(pl, name)  # 顶层可见
    assert hasattr(pl, "Uncertainty") and hasattr(pl.core, "Uncertainty")  # 不确定度类型
    assert pl.__version__ == "0.8.0"  # 版本号（0.8.0 起同步维护）
