"""最优化子包测试（0.7.0）：minimize / curve_fit / leastsq。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常

__all__ = []  # 测试模块无公开导出


def test_minimize_bfgs_and_nelder_mead():  # 两种方法求解二次函数
    """验证 BFGS 与 Nelder-Mead 收敛到解析极小点，且结果字段完整。"""  # 函数文档字符串
    f = lambda v: (v[0] - 1.0) ** 2 + (v[1] + 2.0) ** 2  # 二次目标，极小点 (1, −2)
    for method in ("bfgs", "nelder-mead"):  # 遍历两种方法
        res = pl.optimize.minimize(f, [0.0, 0.0], method=method)  # 求解
        assert isinstance(res, pl.optimize.OptimizeResult)  # 返回结果类型
        assert np.allclose(res.x, [1.0, -2.0], atol=1e-5)  # 最优解
        assert res.fun == pytest.approx(0.0, abs=1e-10)  # 最优值
        assert res.success is True  # 成功标志
        assert res.nit > 0 and res.nfev > 0  # 迭代与函数调用计数
    res_simplex = pl.optimize.minimize(f, [0.0, 0.0], method="simplex")  # 别名 simplex
    assert np.allclose(res_simplex.x, [1.0, -2.0], atol=1e-5)  # 与 nelder-mead 等价


def test_minimize_rosenbrock_and_gradient_supplied():  # Rosenbrock 与显式梯度
    """验证 Rosenbrock 函数可收敛，且显式梯度可传入。"""  # 函数文档字符串

    def rosen(v):  # Rosenbrock 目标
        return (1.0 - v[0]) ** 2 + 100.0 * (v[1] - v[0] ** 2) ** 2  # 标准形式

    def grad(v):  # 解析梯度
        return np.array([-2.0 * (1.0 - v[0]) - 400.0 * v[0] * (v[1] - v[0] ** 2), 200.0 * (v[1] - v[0] ** 2)])  # 偏导

    res = pl.optimize.minimize(rosen, [-1.2, 1.0], jac=grad, tol=1e-9)  # 带梯度求解
    assert np.allclose(res.x, [1.0, 1.0], atol=1e-4)  # 收敛到 (1, 1)
    assert res.fun < 1e-8  # 目标值极小


def test_minimize_rejects_invalid_inputs_and_reports_nonconvergence():  # 异常分支
    """方法名/起点/容差非法抛 ValidationError，迭代不足抛 ConvergenceError。"""  # 函数文档字符串
    f = lambda v: (v[0] - 1.0) ** 2  # 简单目标
    with pytest.raises(ValidationError):  # 未知方法
        pl.optimize.minimize(f, [0.0], method="newton")  # 不在白名单
    with pytest.raises(ValidationError):  # 非可调用目标
        pl.optimize.minimize(3.0, [0.0])  # 传入数字
    with pytest.raises(ValidationError):  # 空起点
        pl.optimize.minimize(f, [])  # 空数组
    with pytest.raises(ValidationError):  # 非正容差
        pl.optimize.minimize(f, [0.0], tol=0.0)  # tol 必须为正
    with pytest.raises(ConvergenceError):  # 迭代次数不足
        pl.optimize.minimize(lambda v: (1 - v[0]) ** 2 + 100 * (v[1] - v[0] ** 2) ** 2, [-1.2, 1.0], maxiter=1)  # 未收敛即抛错


def test_curve_fit_recovers_exponential_parameters():  # 指数模型拟合
    """验证无噪数据精确还原参数，结果支持解包且 r2=1。"""  # 函数文档字符串
    x = np.linspace(0.0, 2.0, 21)  # 自变量
    y = 2.0 * np.exp(-1.5 * x)  # 无噪观测
    fit = pl.optimize.curve_fit(lambda t, a, b: a * np.exp(-b * t), x, y, p0=[1.0, 1.0])  # 拟合
    assert isinstance(fit, pl.optimize.CurveFitResult)  # 结果类型
    assert np.allclose(fit.params, [2.0, 1.5], atol=1e-8)  # 参数还原
    assert fit.r2 == pytest.approx(1.0, abs=1e-12)  # 决定系数
    assert fit.residuals.shape == x.shape  # 残差长度
    assert np.all(fit.stderr < 1e-6)  # 无噪数据标准误趋零
    params, cov = fit  # 序列解包
    assert params.shape == (2,) and cov.shape == (2, 2)  # 解包形状
    fit_auto = pl.optimize.curve_fit(lambda t, a, b: a * np.exp(-b * t), x, y)  # 省略 p0 自动推断
    assert np.allclose(fit_auto.params, [2.0, 1.5], atol=1e-6)  # 默认初值同样收敛


def test_curve_fit_noisy_linear_and_sigma():  # 含噪线性拟合与 sigma
    """验证参数接近真值、标准误有限，sigma 权重不改变无偏性。"""  # 函数文档字符串
    rng = np.random.default_rng(7)  # 固定随机种子
    x = np.linspace(0.0, 1.0, 41)  # 自变量
    y = 3.0 * x + 1.0 + 0.05 * rng.standard_normal(x.size)  # 线性含噪数据
    fit = pl.optimize.curve_fit(lambda t, a, b: a * t + b, x, y, p0=[1.0, 0.0])  # 拟合
    assert np.allclose(fit.params, [3.0, 1.0], atol=0.1)  # 参数接近真值
    assert fit.r2 > 0.98  # 拟合优度
    assert np.all(np.isfinite(fit.stderr)) and np.all(fit.stderr > 0)  # 标准误为正有限数
    weighted = pl.optimize.curve_fit(lambda t, a, b: a * t + b, x, y, p0=[1.0, 0.0], sigma=np.full_like(x, 0.05))  # 加权拟合
    assert np.allclose(weighted.params, fit.params, rtol=1e-6)  # 等权 sigma 与普通拟合一致


def test_curve_fit_error_paths():  # 拟合异常分支
    """数据形状不匹配、欠定、参数不可辨识均按契约报错。"""  # 函数文档字符串
    f = lambda t, a, b: a * t + b  # 线性模型
    with pytest.raises(ValidationError):  # x/y 长度不一致
        pl.optimize.curve_fit(f, [0.0, 1.0], [1.0, 2.0, 3.0], p0=[1.0, 0.0])  # 长度不匹配
    with pytest.raises(ValidationError):  # 参数个数超数据点
        pl.optimize.curve_fit(f, [0.0], [1.0], p0=[1.0, 0.0])  # 欠定
    with pytest.raises(ConvergenceError):  # 协方差奇异
        pl.optimize.curve_fit(f, [1.0, 1.0], [1.0, 2.0], p0=[1.0, 0.0])  # 重复 x 导致参数不可辨识
    with pytest.raises(ValidationError):  # 非正 sigma
        pl.optimize.curve_fit(f, [0.0, 1.0, 2.0], [1.0, 2.0, 3.0], p0=[1.0, 0.0], sigma=[1.0, 0.0, 1.0])  # sigma 含 0
    with pytest.raises(ValidationError):  # NaN 观测
        pl.optimize.curve_fit(f, [0.0, 1.0], [1.0, np.nan], p0=[1.0, 0.0])  # 非有限数据
    with pytest.raises(ValidationError):  # maxfev 非法
        pl.optimize.curve_fit(f, [0.0, 1.0], [1.0, 2.0], p0=[1.0, 0.0], maxfev=0)  # 非正整数


def test_leastsq_solves_overdetermined_system():  # 非线性最小二乘
    """验证残差向量最小二乘得到最小范数解，并返回残差与目标值。"""  # 函数文档字符串
    res = pl.optimize.leastsq(lambda v: np.array([v[0] - 3.0, v[1] + 1.0, 0.0]), [0.0, 0.0])  # 解析解 (3, −1)
    assert isinstance(res, pl.optimize.OptimizeResult)  # 结果类型
    assert np.allclose(res.x, [3.0, -1.0], atol=1e-8)  # 最优解
    assert res.fun == pytest.approx(0.0, abs=1e-14)  # 0.5·Σr² = 0
    assert np.linalg.norm(res.residual) < 1e-8  # 残差范数
    assert res.residual is not None and res.residual.shape == (3,)  # 残差向量
    with pytest.raises(ValidationError):  # 残差返回二维
        pl.optimize.leastsq(lambda v: np.zeros((2, 2)), [0.0, 0.0])  # 必须是一维
    with pytest.raises(ConvergenceError):  # 残差含 NaN
        pl.optimize.leastsq(lambda v: np.array([np.nan, 1.0]), [0.0, 0.0])  # 非有限残差
    with pytest.raises(ValidationError):  # 非正容差
        pl.optimize.leastsq(lambda v: np.array([v[0]]), [0.0], tol=-1.0)  # tol 非法
