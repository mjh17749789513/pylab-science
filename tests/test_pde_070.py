"""PDE 有限差分子包测试（0.7.0）：热传导方程与波动方程（显式 + Crank-Nicolson）。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy
import pytest  # 导入 pytest 框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入参数校验异常

__all__ = []  # 测试模块无公开导出


def test_heat_crank_nicolson_matches_analytic_sine():  # 正弦模态 CN 解
    """u_t = u_xx 的解析解 e^{−π²t}sin(πx)，CN 格式应达二阶精度。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 201)  # 空间网格
    u0 = np.sin(np.pi * x)  # 初值
    res = pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=200)  # 默认 CN
    assert isinstance(res, pl.pde.PDEResult)  # 结果类型
    assert res.method == "crank-nicolson"  # 默认格式
    assert res.u.shape == (201, 201)  # (n_t+1, n_x)
    exact = np.exp(-np.pi ** 2 * 0.1) * u0  # 解析解
    assert np.max(np.abs(res.u[-1] - exact)) < 1e-4  # 末时刻误差
    assert abs(res.u[0, 0]) < 1e-14 and abs(res.u[0, -1]) < 1e-14  # 零 Dirichlet 边界
    assert "边界" in res.message  # 诊断消息


def test_heat_explicit_matches_analytic_and_stability_guard():  # 显式格式与稳定性
    """r ≤ 0.5 时显式格式可用且与解析解一致；r > 0.5 时直接报错。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 41)  # 较粗网格
    u0 = np.sin(np.pi * x)  # 初值
    res = pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=400, method="explicit")  # r = 0.4
    exact = np.exp(-np.pi ** 2 * 0.1) * u0  # 解析解
    assert np.max(np.abs(res.u[-1] - exact)) < 1e-3  # 显式一阶时间精度
    with pytest.raises(ValidationError):  # r 过大
        pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=200, method="explicit")  # r = 0.8 > 0.5
    with pytest.raises(ValidationError):  # 未知格式
        pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, method="fd" )  # 不在白名单
    res_cn = pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=200, method="cn")  # 简写 cn
    assert res_cn.method == "crank-nicolson"  # 简写被规范化


def test_heat_neumann_matches_cosine_mode():  # Neumann 边界
    """u0 = cos(πx)、两端零通量时解析解为 e^{−π²t}cos(πx)。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 201)  # 空间网格
    u0 = np.cos(np.pi * x)  # 初值
    res = pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=200, bc_left=("neumann", 0.0), bc_right=("neumann", 0.0))  # 两端 Neumann
    exact = np.exp(-np.pi ** 2 * 0.1) * u0  # 解析解
    assert np.max(np.abs(res.u[-1] - exact)) < 1e-4  # 精度达标
    assert res.u[-1, 0] == pytest.approx(np.exp(-np.pi ** 2 * 0.1), rel=1e-4)  # 边界值随解析解衰减


def test_heat_nonhomogeneous_dirichlet_reaches_steady_state():  # 非齐次 Dirichlet 稳态
    """左 0 右 1 的 Dirichlet 边界、零初值，长时间后趋近稳态 u = x。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 101)  # 空间网格
    res = pl.pde.heat_equation(np.zeros_like(x), x, (0.0, 1.0), 1.0, n_t=500, bc_left=0.0, bc_right=1.0)  # 常数边界
    assert np.max(np.abs(res.u[-1] - x)) < 1e-3  # 进入稳态 x
    res_cb = pl.pde.heat_equation(np.zeros_like(x), x, (0.0, 1.0), 1.0, n_t=500,  # 回调形式边界
                                  bc_left=lambda t: 0.0, bc_right=lambda t: 1.0)  # 常数回调
    assert np.max(np.abs(res_cb.u[-1] - x)) < 1e-3  # 与常数边界一致
    with pytest.raises(ValidationError):  # 边界回调返回非有限值
        pl.pde.heat_equation(np.zeros_like(x), x, (0.0, 0.1), 1.0, n_t=10, bc_left=lambda t: float("nan"))  # 非有限边界
    with pytest.raises(ValidationError):  # 非法边界描述
        pl.pde.heat_equation(np.zeros_like(x), x, (0.0, 0.1), 1.0, n_t=10, bc_left=("robin", 1.0))  # 不支持的类型


def test_wave_explicit_and_crank_nicolson_match_analytic():  # 波动方程两种格式
    """u_tt = u_xx、u0 = sin(πx)、v0 = 0，解析解 sin(πx)cos(πt)。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 101)  # 空间网格
    u0 = np.sin(np.pi * x)  # 初位移
    v0 = np.zeros_like(x)  # 初速度
    exact = np.sin(np.pi * x) * np.cos(np.pi * 0.3)  # t=0.3 解析解
    for method in ("explicit", "crank-nicolson"):  # 遍历两种格式
        res = pl.pde.wave_equation(u0, v0, x, (0.0, 0.3), 1.0, n_t=120, method=method)  # 求解
        assert res.u.shape == (121, 101)  # 形状 (n_t+1, n_x)
        assert np.max(np.abs(res.u[-1] - exact)) < 2e-3  # 误差达标
    with pytest.raises(ValidationError):  # 显式格式违反 CFL
        pl.pde.wave_equation(u0, v0, x, (0.0, 0.3), 1.0, n_t=10, method="explicit")  # Courant = 3 > 1
    res_cn = pl.pde.wave_equation(u0, v0, x, (0.0, 0.3), 1.0, n_t=10, method="crank-nicolson")  # CN 无条件稳定
    assert np.all(np.isfinite(res_cn.u))  # 粗时间步下仍有限


def test_wave_neumann_and_nonhomogeneous_dirichlet():  # 波动方程边界
    """验证 Neumann 边界、移动 Dirichlet 边界的解析解 u = x·t。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 101)  # 空间网格
    u0n = np.cos(np.pi * x)  # Neumann 模态
    exact_n = np.cos(np.pi * x) * np.cos(np.pi * 0.25)  # 解析解
    for method in ("explicit", "crank-nicolson"):  # 两种格式
        res = pl.pde.wave_equation(u0n, np.zeros_like(x), x, (0.0, 0.25), 1.0, n_t=100,  # 两端 Neumann
                                   bc_left=("neumann", 0.0), bc_right=("neumann", 0.0), method=method)  # 零通量
        assert np.max(np.abs(res.u[-1] - exact_n)) < 2e-3  # 误差达标
    u0m = np.zeros_like(x)  # 初位移为零
    v0m = x.copy()  # 初速度 v = x，解析解 u = x·t
    for method in ("explicit", "crank-nicolson"):  # 两种格式
        res = pl.pde.wave_equation(u0m, v0m, x, (0.0, 0.5), 1.0, n_t=100,  # 左 Dirichlet 0、右 Dirichlet t
                                   bc_left=0.0, bc_right=lambda t: t, method=method)  # 混合边界
        assert np.max(np.abs(res.u[-1] - x * 0.5)) < 1e-6  # 线性解被精确再现


def test_pde_input_validation():  # 输入校验
    """非均匀网格、非法时间区间、初值形状不符等均应抛 ValidationError。"""  # 函数文档字符串
    x = np.linspace(0.0, 1.0, 21)  # 合法网格
    u0 = np.sin(np.pi * x)  # 合法初值
    bad_grid = x.copy()  # 复制网格
    bad_grid[5] += 0.01  # 制造非均匀
    bad_grid = np.sort(bad_grid)  # 保持递增
    with pytest.raises(ValidationError):  # 非均匀网格
        pl.pde.heat_equation(u0, bad_grid, (0.0, 0.1), 1.0, n_t=10)  # 间距不一致
    with pytest.raises(ValidationError):  # 非递增网格
        pl.pde.heat_equation(u0, x[::-1], (0.0, 0.1), 1.0, n_t=10)  # 递减
    with pytest.raises(ValidationError):  # 初值长度不一致
        pl.pde.heat_equation(u0[:-1], x, (0.0, 0.1), 1.0, n_t=10)  # 长度不符
    with pytest.raises(ValidationError):  # 时间区间反向
        pl.pde.heat_equation(u0, x, (0.1, 0.0), 1.0, n_t=10)  # t1 < t0
    with pytest.raises(ValidationError):  # 非正扩散系数
        pl.pde.heat_equation(u0, x, (0.0, 0.1), 0.0, n_t=10)  # alpha = 0
    with pytest.raises(ValidationError):  # 步数非正整数
        pl.pde.heat_equation(u0, x, (0.0, 0.1), 1.0, n_t=0)  # n_t = 0
    with pytest.raises(ValidationError):  # 网格过小
        pl.pde.heat_equation(np.sin(np.pi * x[:2]), x[:2], (0.0, 0.1), 1.0, n_t=10)  # 仅 2 个节点
    with pytest.raises(ValidationError):  # 波速非法
        pl.pde.wave_equation(u0, u0, x, (0.0, 0.1), -1.0, n_t=10)  # c < 0
