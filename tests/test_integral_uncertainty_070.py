"""多维积分子包与不确定度传播测试（0.7.0）。"""  # 模块文档字符串

import math  # 导入标准数学库用于手算对照

import numpy as np  # 导入 NumPy
import pytest  # 导入 pytest 框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, DimensionalityError, ValidationError  # 导入库内异常

__all__ = []  # 测试模块无公开导出


def test_dblquad_and_tplquad_match_analytic():  # 二重/三重积分
    """验证 dblquad 与 tplquad 对可解析积分给出正确值，并支持常数积分限。"""  # 函数文档字符串
    val = pl.calculus.dblquad(lambda y, x: x * y, 0.0, 1.0, 0.0, lambda x: x)  # ∫₀¹∫₀ˣ x·y dy dx = 1/8
    assert val == pytest.approx(0.125, rel=1e-9)  # 解析值
    val_const = pl.calculus.dblquad(lambda y, x: 1.0, 0.0, 2.0, 0.0, 3.0)  # 矩形面积 6（常数积分限）
    assert val_const == pytest.approx(6.0, rel=1e-9)  # 常数限可用
    vol = pl.calculus.tplquad(lambda z, y, x: 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0)  # 单位立方体体积
    assert vol == pytest.approx(1.0, rel=1e-9)  # 体积
    dep = pl.calculus.tplquad(lambda z, y, x: x * y * z, 0.0, 1.0, 0.0, lambda x: x, 0.0, lambda x, y: x + y)  # 变限三重积分
    assert dep == pytest.approx(17.0 / 144.0, rel=1e-8)  # 解析值 17/144
    with pytest.raises(ValidationError):  # 非可调用被积函数
        pl.calculus.dblquad(3.0, 0.0, 1.0, 0.0, 1.0)  # 非法参数
    with pytest.raises(ValidationError):  # 非正容差
        pl.calculus.tplquad(lambda z, y, x: 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, epsabs=0.0)  # epsabs 非法
    with pytest.raises(ValidationError):  # 非法积分限描述
        pl.calculus.dblquad(lambda y, x: 1.0, 0.0, 1.0, "a", 1.0)  # gfun 非法


def test_monte_carlo_integrate_accuracy_and_reproducibility():  # 蒙特卡罗积分
    """验证 1D/2D 积分的统计精度、固定种子复现与标量回退路径。"""  # 函数文档字符串
    r1 = pl.calculus.monte_carlo_integrate(lambda p: p[:, 0] ** 2, [(0.0, 1.0)], n=100_000, seed=1)  # ∫x²dx = 1/3
    assert isinstance(r1, pl.calculus.MonteCarloResult)  # 结果类型
    assert abs(r1.value - 1.0 / 3.0) < 5.0 * r1.error  # 在 5 倍标准误内命中
    assert r1.dim == 1 and r1.n == 100_000  # 维数与样本数
    assert 0.0 < r1.error < 0.01  # 标准误量级合理
    r2 = pl.calculus.monte_carlo_integrate(lambda p: p[:, 0] * p[:, 1], [(0.0, 1.0), (0.0, 1.0)], n=100_000, seed=2)  # ∫∫xy = 1/4
    assert abs(r2.value - 0.25) < 5.0 * r2.error  # 在 5 倍标准误内命中
    assert r2.dim == 2  # 二维
    again = pl.calculus.monte_carlo_integrate(lambda p: p[:, 0] ** 2, [(0.0, 1.0)], n=100_000, seed=1)  # 同种子复算
    assert again.value == r1.value and again.error == r1.error  # 完全可复现
    fallback = pl.calculus.monte_carlo_integrate(lambda p: p[0] ** 2, (0.0, 1.0), n=20_000, seed=3)  # 逐点回退 + 一维简写
    assert abs(fallback.value - 1.0 / 3.0) < 5.0 * fallback.error  # 回退路径同样正确


def test_monte_carlo_validation_and_divergence():  # 蒙特卡罗异常分支
    """非法区间、样本数不足、非有限函数值均按契约报错。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 空区间列表
        pl.calculus.monte_carlo_integrate(lambda p: p[:, 0], [], n=100)  # 无维度
    with pytest.raises(ValidationError):  # 反向区间
        pl.calculus.monte_carlo_integrate(lambda p: p[:, 0], [(1.0, 0.0)], n=100)  # lo > hi
    with pytest.raises(ValidationError):  # 样本数过小
        pl.calculus.monte_carlo_integrate(lambda p: p[:, 0], [(0.0, 1.0)], n=1)  # n < 2
    with pytest.raises(ValidationError):  # 返回形状不匹配
        pl.calculus.monte_carlo_integrate(lambda p: np.zeros((1, 2)), [(0.0, 1.0)], n=10)  # 无法广播为 (k,)
    with pytest.raises(ConvergenceError):  # 非有限函数值
        pl.calculus.monte_carlo_integrate(lambda p: np.full(p.shape[0], np.nan), [(0.0, 1.0)], n=10)  # NaN


def test_uncertainty_unit_conversion_and_formatting():  # 不确定度单位换算
    """验证长度/温度换算的线性比例、格式化输出与相对不确定度。"""  # 函数文档字符串
    u = pl.Uncertainty(10.0, 0.3, "cm").to("m")  # cm → m
    assert u.value == pytest.approx(0.1, rel=1e-14)  # 中心值缩放
    assert u.sigma == pytest.approx(0.003, rel=1e-14)  # 不确定度按比例缩放
    assert u.unit == "m"  # 单位更新
    temp = pl.Uncertainty(25.0, 0.5, "degC").to("K")  # 摄氏 → 开尔文（含偏移）
    assert temp.value == pytest.approx(298.15, rel=1e-14)  # 中心值含偏移换算
    assert temp.sigma == pytest.approx(0.5, rel=1e-14)  # 不确定度只按比例 1:1 缩放，不加偏移
    assert pl.Uncertainty(1.0, 0.1).relative == pytest.approx(0.1)  # 相对不确定度
    assert pl.Uncertainty(0.0, 0.0).relative == 0.0  # 精确零
    assert pl.Uncertainty(0.0, 0.1).relative == float("inf")  # 零中心值无穷相对误差
    assert str(pl.Uncertainty(9.8, 0.1, "m/s^2")) == "9.8 ± 0.1 m/s^2"  # 字符串输出
    assert repr(pl.Uncertainty(1.0, 0.1, "m")).startswith("Uncertainty(")  # repr
    with pytest.raises(DimensionalityError):  # 量纲不兼容
        u.to("s")  # m → s


def test_uncertainty_propagation_formulas():  # 误差传播公式
    """逐项核对加减乘除、幂、开方与 exp/log 的一阶传播结果。"""  # 函数文档字符串
    a = pl.Uncertainty(2.0, 0.1, "m")  # 带单位量 a
    b = pl.Uncertainty(3.0, 0.2, "s")  # 带单位量 b
    prod = a * b  # 乘法
    assert prod.value == pytest.approx(6.0)  # 中心值
    assert prod.sigma == pytest.approx(math.hypot(3.0 * 0.1, 2.0 * 0.2))  # sqrt((σ_a·b)²+(a·σ_b)²)
    assert prod.unit == "m*s"  # 单位组合
    ratio = a / b  # 除法
    assert ratio.value == pytest.approx(2.0 / 3.0)  # 中心值
    assert ratio.sigma == pytest.approx(math.hypot(0.1 / 3.0, 2.0 * 0.2 / 9.0))  # 一阶传播
    assert ratio.unit == "m/s"  # 单位组合
    total = pl.Uncertainty(1.0, 0.3, "m") + pl.Uncertainty(50.0, 40.0, "cm")  # 不同单位相加
    assert total.value == pytest.approx(1.5)  # 换算后中心值
    assert total.sigma == pytest.approx(math.hypot(0.3, 0.4))  # 绝对不确定度平方和开方
    with pytest.raises(DimensionalityError):  # 量纲不一致相加
        pl.Uncertainty(1.0, 0.1, "m") + 1.0  # 无量纲 1 与 m 不兼容
    zero_safe = pl.Uncertainty(0.0, 0.1, "m") * pl.Uncertainty(2.0, 0.0, "s")  # 中心值为零时传播仍稳健
    assert zero_safe.sigma == pytest.approx(0.2)  # |σ_a·b| = 0.1×2
    squared = pl.Uncertainty(2.0, 0.05, "m") ** 2  # 平方
    assert squared.value == pytest.approx(4.0)  # 中心值
    assert squared.sigma == pytest.approx(2 * 2.0 * 0.05)  # |2v|·σ
    root = pl.Uncertainty(4.0, 0.08).sqrt()  # 开方
    assert root.value == pytest.approx(2.0) and root.sigma == pytest.approx(0.02)  # σ/(2√v)
    ex = pl.exp_uncertainty(pl.Uncertainty(1.0, 0.01))  # 指数
    assert ex.value == pytest.approx(math.e) and ex.sigma == pytest.approx(math.e * 0.01)  # e^u·σ
    lg = pl.log_uncertainty(pl.Uncertainty(10.0, 0.5))  # 对数
    assert lg.value == pytest.approx(math.log(10.0)) and lg.sigma == pytest.approx(0.05)  # σ/u
    assert (pl.Uncertainty(1.0, 0.1, "m") - pl.Uncertainty(0.2, 0.1, "m")).sigma == pytest.approx(math.hypot(0.1, 0.1))  # 减法同加法
    assert (-a).value == -2.0 and (-a).sigma == 0.1  # 取负不改不确定度
    assert abs(pl.Uncertainty(-2.0, 0.1, "m")).value == 2.0  # 绝对值


def test_uncertainty_with_quantity_and_error_paths():  # 与 Quantity 互操作 + 异常分支
    """验证标量 Quantity 可与 Uncertainty 运算，非法输入按契约报错。"""  # 函数文档字符串
    q = pl.Quantity(2.0, "m")  # 精确带单位量
    mixed = pl.Uncertainty(1.0, 0.1, "m") + q  # 与 Quantity 相加
    assert mixed.value == pytest.approx(3.0) and mixed.sigma == pytest.approx(0.1)  # 精确量不贡献不确定度
    scalar = pl.Uncertainty(1.0, 0.1) + pl.Quantity(2.0, "1")  # 无量纲 Quantity
    assert scalar.value == pytest.approx(3.0)  # 数值相加
    with pytest.raises(ValidationError):  # 负不确定度
        pl.Uncertainty(1.0, -0.1)  # sigma < 0
    with pytest.raises(ValidationError):  # 非有限中心值
        pl.Uncertainty(float("nan"), 0.1)  # NaN
    with pytest.raises(DimensionalityError):  # 未知单位（单位系统抛量纲异常）
        pl.Uncertainty(1.0, 0.1, "furlong")  # 单位表无此单位
    with pytest.raises(ValidationError):  # 除以零
        pl.Uncertainty(1.0, 0.1) / 0.0  # 除数为 0
    with pytest.raises(ValidationError):  # 非整数幂
        pl.Uncertainty(2.0, 0.1) ** 0.5  # 仅支持整数次幂
    with pytest.raises(ValidationError):  # 非正数开方
        pl.Uncertainty(0.0, 0.1).sqrt()  # 线性传播失效
    with pytest.raises(DimensionalityError):  # 带单位开方
        pl.Uncertainty(4.0, 0.1, "m").sqrt()  # 仅无量纲
    with pytest.raises(ValidationError):  # 对数非正
        pl.log_uncertainty(pl.Uncertainty(-1.0, 0.1))  # 定义域外
    with pytest.raises(DimensionalityError):  # 带单位取指数
        pl.exp_uncertainty(pl.Uncertainty(1.0, 0.1, "m"))  # 指数自变量须无量纲
    with pytest.raises(ValidationError):  # 非 Uncertainty 入参
        pl.exp_uncertainty(1.0)  # 类型不符
