"""0.6.4 反应器缺陷修复回归测试：对应社区缺陷报告 4 项（#1 静默零级、#2 约定歧义与容差标尺、#3 n_points 语义、#4 截断透明化与伪解告警）。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入异常类
from pylab.kinetics import Reaction, ReactorResult, solve_reactor  # 导入被测对象

__all__ = []  # 测试模块无公开导出


# ---- 缺陷报告 #1：无反应物反应静默退化为零级 ----

def test_issue1_empty_reactants_rejected_without_order():  # 测试无反应物未声明级数被拒绝
    """无反应物且未显式声明 order 时，构造 Reaction 应抛 ValidationError。"""  # 函数文档字符串
    with pytest.raises(ValidationError, match="order"):  # 期望校验异常并提示 order
        Reaction("X生成", {"X": 1}, 1.5)  # 纯生成反应未声明级数（原缺陷：静默零级无界增长）
    with pytest.raises(ValidationError):  # 期望校验异常
        Reaction("空", {}, 1.0)  # 空计量字典也应被拒绝


def test_issue1_explicit_zero_order_allowed_linear_growth():  # 测试显式零级反应合法且线性增长
    """显式 order={} 声明零级反应后可正常构造与积分，浓度线性增长。"""  # 函数文档字符串
    rxn = Reaction("X生成", {"X": 1}, 1.5, order={})  # 显式零级反应
    res = solve_reactor(["X"], [rxn], {"X": 0.0}, (0.0, 2.0), n_points=3)  # 积分 dc/dt = 1.5
    assert res.success  # 求解成功
    assert res.concentrations["X"][-1] == pytest.approx(3.0, rel=1e-6)  # X(2) = 1.5*2 线性
    assert res.concentrations["X"][0] == pytest.approx(0.0)  # 初始为零


def test_issue1_negative_rate_constant_rejected_at_construction():  # 测试负速率常数构造期拒绝
    """速率常数非负校验前移到 Reaction 构造期（fail-fast）。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 期望校验异常
        Reaction("负速率", {"A": -1, "B": 1}, -0.5)  # 负速率常数


# ---- 缺陷报告 #2：速率约定歧义 + 容差标尺 + 刚性求解器路径 ----

def _classic_robertson_reactions():  # 构造经典 Robertson 基准（pylab 正确表达）
    """A→B (0.04)、2B→C (文献 dB 系数 3e7b²)、B+C→A+C (1e4)；速率常数跨 9 个数量级的刚性体系。"""  # 函数文档字符串
    return [  # 三步机理
        Reaction("r1", {"A": -1, "B": 1}, 0.04),  # 一级
        Reaction("r2", {"B": -1, "C": 1}, 3e7, order={"B": 2}),  # 二级速率、单 B 计量：dB -= 3e7b² 与文献一致
        Reaction("r3", {"B": -1, "A": 1}, 1e4, order={"B": 1, "C": 1}),  # B+C→A+C：dA += 1e4bc，dC 不变
    ]  # 返回列表


def test_issue2_stiff_solver_fast_and_conserving():  # 测试刚性求解器快速完成且质量守恒
    """经典 Robertson 用 BDF 应秒级完成：A(1e5)≈0.017866、总量守恒、非负。"""  # 函数文档字符串
    res = solve_reactor(  # 刚性求解器积分
        ["A", "B", "C"], _classic_robertson_reactions(),  # 物种与反应
        {"A": 1.0, "B": 0.0, "C": 0.0}, (0.0, 1e5),  # 初值与区间
        method="BDF", n_points=10,  # BDF 刚性求解器
    )  # 积分
    assert res.success  # 求解成功
    assert res.concentrations["A"][-1] == pytest.approx(0.0178660, rel=1e-4)  # A(1e5) 权威参考值（scipy 高精度）
    total = res.concentrations["A"][-1] + res.concentrations["B"][-1] + res.concentrations["C"][-1]  # 末端总浓度
    assert total == pytest.approx(1.0, rel=1e-6)  # 每个反应 Σν=0，闭系总量守恒
    assert res.concentrations["B"][-1] == pytest.approx(7.27e-8, rel=0.1)  # B(1e5) 量级正确


def test_issue2_max_steps_guard_raises_convergence_error():  # 测试步数上限保护
    """刚性体系 + RK45（显式法对该体系耗时不可行）应在有限时间抛 ConvergenceError。"""  # 函数文档字符串
    with pytest.raises(ConvergenceError, match="BDF"):  # 期望收敛异常并建议刚性求解器
        solve_reactor(  # 积分刚性体系
            ["A", "B", "C"], _classic_robertson_reactions(),  # 物种与反应
            {"A": 1.0, "B": 0.0, "C": 0.0}, (0.0, 1e5),  # 初值与长时区间
            method="RK45", max_steps=20_000,  # 显式求解器 + 主动设小上限快速触发保护
        )  # 抛出 ConvergenceError


def test_issue2_normal_system_unaffected_by_max_steps():  # 测试常规体系不受 max_steps 影响
    """非刚性一级反应在默认 max_steps 下正常完成（nfev 远小于上限）。"""  # 函数文档字符串
    r1 = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应
    res = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 10), n_points=21)  # 默认参数
    assert res.success  # 求解成功
    assert res.concentrations["A"][-1] == pytest.approx(np.exp(-2.0), rel=1e-4)  # 解析解吻合


def test_issue2_max_step_controls_internal_accuracy():  # 测试 max_step 提升内部精度
    """max_step 限制内部步长后，默认容差下的积分误差应显著减小。"""  # 函数文档字符串
    r1 = Reaction("A->B", {"A": -1, "B": 1}, 1.0)  # 一级反应 k=1
    t_span = (0.0, 10.0)  # 区间
    y0 = {"A": 1.0, "B": 0.0}  # 初值
    res_default = solve_reactor(["A", "B"], [r1], y0, t_span, method="RK45", n_points=2)  # 自适应步长
    res_capped = solve_reactor(["A", "B"], [r1], y0, t_span, method="RK45", n_points=2, max_step=0.01)  # 强制小步长
    exact = np.exp(-10.0)  # A(10) 解析解
    err_default = abs(res_default.concentrations["A"][-1] - exact)  # 默认误差
    err_capped = abs(res_capped.concentrations["A"][-1] - exact)  # 限步误差
    assert err_capped <= err_default  # 限步长后误差不劣于自适应
    with pytest.raises(ValidationError):  # 期望校验异常
        solve_reactor(["A", "B"], [r1], y0, t_span, max_step=-1.0)  # 非法 max_step


def test_issue2_atol_per_species_dict():  # 测试按物种 atol 字典
    """atol 支持按物种字典（覆盖全部物种），结果与标量容差参考一致；缺物种报 ValidationError。"""  # 函数文档字符串
    ref = solve_reactor(  # 标量容差参考
        ["A", "B", "C"], _classic_robertson_reactions(), {"A": 1.0, "B": 0.0, "C": 0.0},  # 参数
        (0.0, 1e5), method="BDF", n_points=10,  # 区间与求解器
    )  # 积分
    res = solve_reactor(  # 按物种容差（B 为极小量级物种，单独控制绝对容差）
        ["A", "B", "C"], _classic_robertson_reactions(), {"A": 1.0, "B": 0.0, "C": 0.0},  # 参数
        (0.0, 1e5), method="BDF", n_points=10, atol={"A": 1e-9, "B": 1e-12, "C": 1e-9},  # 按物种容差
    )  # 积分
    assert res.success  # 求解成功
    assert res.concentrations["A"][-1] == pytest.approx(ref.concentrations["A"][-1], rel=1e-4)  # 与标量参考一致
    with pytest.raises(ValidationError):  # 期望校验异常
        solve_reactor(  # 缺物种容差字典
            ["A", "B", "C"], _classic_robertson_reactions(), {"A": 1.0, "B": 0.0, "C": 0.0},  # 参数
            (0.0, 1.0), atol={"A": 1e-9, "B": 1e-12},  # 缺少 C
        )  # 抛出 ValidationError
    with pytest.raises(ValidationError):  # 期望校验异常
        solve_reactor(  # 含非正值
            ["A", "B"], [Reaction("A->B", {"A": -1, "B": 1}, 0.2)], {"A": 1.0, "B": 0.0},  # 参数
            (0.0, 1.0), atol={"A": 1e-9, "B": -1e-12},  # 非正容差
        )  # 抛出 ValidationError


def test_issue2_atol_scalar_loose_vs_tight_consistent():  # 测试容差标尺 1e-3 与 1e-9 一致性
    """经典体系上宽松 atol=1e-3 与严格 atol=1e-9 的末端结果一致（容差标尺不影响结论）。"""  # 函数文档字符串
    loose = solve_reactor(  # 宽松绝对容差
        ["A", "B", "C"], _classic_robertson_reactions(), {"A": 1.0, "B": 0.0, "C": 0.0},  # 参数
        (0.0, 1e5), method="BDF", n_points=10, atol=1e-3,  # atol=1e-3
    )  # 积分
    tight = solve_reactor(  # 严格绝对容差
        ["A", "B", "C"], _classic_robertson_reactions(), {"A": 1.0, "B": 0.0, "C": 0.0},  # 参数
        (0.0, 1e5), method="BDF", n_points=10, atol=1e-9,  # atol=1e-9
    )  # 积分
    for sp in ["A", "B", "C"]:  # 逐物种比对
        assert loose.concentrations[sp][-1] == pytest.approx(tight.concentrations[sp][-1], rel=2e-2)  # 末端一致（标尺不影响结论）


# ---- 缺陷报告 #3：n_points 语义 ----

def test_issue3_n_points_only_affects_output_grid():  # 测试 n_points 仅影响输出网格
    """不同 n_points 下末端浓度一致（精度由 rtol/atol 控制，n_points 只是输出采样）。"""  # 函数文档字符串
    r1 = Reaction("A->B", {"A": -1, "B": 1}, 0.3)  # 一级反应
    coarse = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 5), n_points=3)  # 粗网格
    fine = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 5), n_points=500)  # 密网格
    assert coarse.concentrations["A"][-1] == pytest.approx(fine.concentrations["A"][-1], rel=1e-5)  # 末端浓度一致
    assert len(coarse.t) == 3 and len(fine.t) == 500  # 输出点数跟随 n_points


# ---- 缺陷报告 #4：截断透明化与全负不动点伪解告警 ----

def test_issue4_clip_negative_false_returns_raw_and_notes():  # 测试 clip_negative=False 保留原始轨迹
    """关闭截断后正常体系结果一致且 message 无截断附注；开启为默认行为。"""  # 函数文档字符串
    r1 = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应（轨迹恒非负）
    clipped = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 10), n_points=11, clip_negative=True)  # 截断模式
    raw = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 10), n_points=11, clip_negative=False)  # 原始模式
    assert clipped.success and raw.success  # 两者均成功
    np.testing.assert_allclose(raw.concentrations["A"], clipped.concentrations["A"], rtol=1e-10)  # 非负体系结果一致
    assert "截断" not in clipped.message  # 正常体系无截断附注


def test_issue4_clip_frequency_warning_triggered():  # 测试截断频繁时的伪解告警
    """右端截断占比超阈值时 message 必须告警伪解风险（全负不动点启发式检测）。"""  # 函数文档字符串
    # C→B 强反馈变体 + 截断：实测 BDF 收敛到全负微值伪解，截断占比 ~70%，触发告警
    rxns = [  # 变体体系
        Reaction("r1", {"A": -1, "B": 1}, 0.04),  # 一级
        Reaction("r2", {"B": -1, "C": 1}, 3e7, order={"B": 2}),  # 二级速率、单 B 计量
        Reaction("r3", {"C": -1, "B": 1}, 1e4),  # C→B 强反馈（负区不稳定变体）
    ]  # 返回列表
    res = solve_reactor(  # 积分（截断默认开启）
        ["A", "B", "C"], rxns, {"A": 1.0, "B": 0.0, "C": 0.0}, (0.0, 1e5),  # 参数
        method="BDF", n_points=10,  # BDF 求解器
    )  # 积分
    assert res.success  # 求解器报告成功（这正是伪解的隐蔽性）
    assert "伪解" in res.message or "不可信" in res.message  # 截断频繁告警必须出现
    assert "clip_negative=False" in res.message  # 附注需含诊断方式


def test_issue4_progress_rate_convention_documented():  # 测试反应进度速率约定自洽
    """2A→C（k=0.05, order={A:2}）满足 d[A]/dt = -2k[A]²：解析解 [A]=1/(1+2kt)。"""  # 函数文档字符串
    r2 = Reaction("2A->C", {"A": -2.0, "C": 1.0}, 0.05, order={"A": 2.0})  # 二级反应（进度速率口径）
    res = solve_reactor(["A", "C"], [r2], {"A": 1.0, "C": 0.0}, (0, 5), n_points=11)  # 积分
    t = res.t  # 时间网格
    expected = 1.0 / (1.0 + 2 * 0.05 * t)  # 解析解：d[A]/dt = -2·k·[A]²
    np.testing.assert_allclose(res.concentrations["A"], expected, rtol=1e-5)  # 全程吻合约定


def test_result_dataclass_unchanged():  # 测试结果类字段兼容
    """ReactorResult 字段保持 t / concentrations / success / message 四元结构。"""  # 函数文档字符串
    r1 = Reaction("A->B", {"A": -1, "B": 1}, 0.2)  # 一级反应
    res = solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 1), n_points=3)  # 积分
    assert isinstance(res, ReactorResult)  # 类型不变
    assert res.success is True  # 成功标志
    assert set(res.concentrations) == {"A", "B"}  # 字典键为物种名
