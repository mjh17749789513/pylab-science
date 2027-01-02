"""特殊函数子包测试（0.7.0）：Bessel / Legendre / Hermite / Laguerre / Gamma / Beta / erf。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于构造数组与数值积分
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入参数校验异常

__all__ = []  # 测试模块无公开导出


def test_bessel_j_basic_values_and_recurrence():  # Bessel J 基本值与递推关系
    """验证 J_0(0)=1、J_n 递推关系与数组广播形态。"""  # 函数文档字符串
    sp = pl.special  # 便捷别名
    assert sp.bessel_j(0, 0.0) == pytest.approx(1.0)  # J_0(0) = 1
    x = 1.7  # 测试点
    assert sp.bessel_j(0, x) + sp.bessel_j(2, x) == pytest.approx(2.0 / x * sp.bessel_j(1, x), rel=1e-12)  # 三项递推
    assert sp.bessel_j(3, x) == pytest.approx(sp.bessel_j(3, np.array([x]))[0], rel=1e-14)  # 标量/数组一致
    arr = sp.bessel_j(1, np.array([0.5, 1.0, 2.0]))  # 数组输入
    assert isinstance(arr, np.ndarray) and arr.shape == (3,)  # 返回数组
    assert isinstance(sp.bessel_j(1, 1.0), float)  # 标量输入返回 float
    assert sp.bessel_j(1, -x) == pytest.approx(-sp.bessel_j(1, x), rel=1e-12)  # 整数阶奇偶性 J_1(−x)=−J_1(x)


def test_bessel_y_wronskian_and_domain():  # Bessel Y 与 Wronskian
    """验证 J_0·Y_1 − J_1·Y_0 = −2/(πx)，以及 x ≤ 0 被显式拦截。"""  # 函数文档字符串
    sp = pl.special  # 便捷别名
    x = 2.3  # 测试点
    wronskian = sp.bessel_j(0, x) * sp.bessel_y(1, x) - sp.bessel_j(1, x) * sp.bessel_y(0, x)  # Wronskian 组合
    assert wronskian == pytest.approx(-2.0 / (np.pi * x), rel=1e-12)  # 理论值
    assert sp.bessel_y(0, np.array([1.0, 2.0])).shape == (2,)  # 数组输入
    with pytest.raises(ValidationError):  # 非正自变量无定义
        sp.bessel_y(0, 0.0)  # x = 0
    with pytest.raises(ValidationError):  # 负自变量
        sp.bessel_y(1, -1.0)  # x < 0
    with pytest.raises(ValidationError):  # 负阶数
        sp.bessel_j(-1, 1.0)  # n < 0
    with pytest.raises(ValidationError):  # 浮点阶数
        sp.bessel_j(1.5, 1.0)  # n 非整数


def test_legendre_values_orthogonality_and_associated():  # Legendre 多项式
    """验证端点值、P_2(0.5)、正交性与连带函数 Condon–Shortley 相位。"""  # 函数文档字符串
    sp = pl.special  # 便捷别名
    assert sp.legendre_p(3, 1.0) == pytest.approx(1.0)  # P_n(1) = 1
    assert sp.legendre_p(3, -1.0) == pytest.approx(-1.0)  # P_n(−1) = (−1)^n
    assert sp.legendre_p(2, 0.5) == pytest.approx(-0.125, rel=1e-12)  # (3x²−1)/2
    assert sp.legendre_p(1, 0.5, 1) == pytest.approx(-np.sqrt(0.75), rel=1e-12)  # P_1^1(x) = −√(1−x²)
    x = np.linspace(-1.0, 1.0, 401)  # 积分网格
    inner = pl.calculus.integrate_values(sp.legendre_p(2, x) * sp.legendre_p(3, x), x)  # ∫P_2 P_3 dx
    assert abs(inner) < 1e-10  # 不同阶正交
    norm = pl.calculus.integrate_values(sp.legendre_p(2, x) ** 2, x)  # ∫P_2² dx = 2/5
    assert norm == pytest.approx(0.4, rel=1e-8)  # 归一化常数 2/(2n+1)
    with pytest.raises(ValidationError):  # m > n 非法
        sp.legendre_p(1, 0.5, 2)  # 伴随阶超过次数
    with pytest.raises(ValidationError):  # m > 0 时 |x| ≤ 1
        sp.legendre_p(1, 1.5, 1)  # 越出定义域


def test_hermite_and_laguerre_polynomials():  # Hermite 与 Laguerre
    """验证已知低阶多项式值、带权正交性与广义 Laguerre。"""  # 函数文档字符串
    sp = pl.special  # 便捷别名
    assert sp.hermite_h(0, 2.0) == pytest.approx(1.0)  # H_0 = 1
    assert sp.hermite_h(1, 2.0) == pytest.approx(4.0)  # H_1 = 2x
    assert sp.hermite_h(2, 2.0) == pytest.approx(14.0)  # H_2 = 4x²−2
    assert sp.hermite_h(3, 1.0) == pytest.approx(-4.0, rel=1e-12)  # H_3 = 8x³−12x
    assert sp.laguerre_l(2, 0.5) == pytest.approx(0.125, rel=1e-12)  # L_2(0.5)
    assert sp.laguerre_l(1, 0.5, 1.0) == pytest.approx(1.5, rel=1e-12)  # L_1^{(1)}(0.5) = 2 − x
    xg = np.linspace(-3.0, 3.0, 601)  # Hermite 积分网格
    orth = pl.calculus.integrate_values(sp.hermite_h(2, xg) * sp.hermite_h(3, xg) * np.exp(-xg * xg), xg)  # ∫H_2H_3e^{−x²}dx
    assert abs(orth) < 1e-8  # 带权正交
    xl = np.linspace(0.0, 40.0, 4001)  # Laguerre 积分网格（覆盖 e^{−x} 尾部）
    orth_l = pl.calculus.integrate_values(sp.laguerre_l(2, xl) * sp.laguerre_l(3, xl) * np.exp(-xl), xl)  # ∫L_2L_3 e^{−x}dx
    assert abs(orth_l) < 1e-6  # 带权正交
    with pytest.raises(ValidationError):  # α ≤ −1 非法
        sp.laguerre_l(1, 1.0, -1.0)  # 超出广义 Laguerre 定义域


def test_gamma_beta_erf_values_and_guards():  # Gamma / Beta / erf
    """验证 Γ(n+1)=n!、Γ(1/2)=√π、B(2,3)=1/12、erf+erfc=1 及极点拦截。"""  # 函数文档字符串
    sp = pl.special  # 便捷别名
    assert sp.gamma(6.0) == pytest.approx(120.0, rel=1e-13)  # Γ(6) = 5! = 120
    assert sp.gamma(0.5) == pytest.approx(np.sqrt(np.pi), rel=1e-14)  # Γ(1/2) = √π
    assert sp.beta(2.0, 3.0) == pytest.approx(1.0 / 12.0, rel=1e-14)  # B(2,3) = 1!2!/4!
    assert sp.beta(3.0, 2.0) == pytest.approx(sp.beta(2.0, 3.0), rel=1e-14)  # 对称性
    for xv in (-40.0, -10.0, 0.0, 1.0, 40.0):  # 扫描若干点
        assert sp.erf(xv) + sp.erfc(xv) == pytest.approx(1.0, abs=1e-15)  # 互补关系
    assert sp.erf(-1.0) == pytest.approx(-sp.erf(1.0), rel=1e-14)  # 奇函数
    assert np.allclose(sp.erfc(np.array([1.0, 2.0, 3.0])), 1.0 - sp.erf(np.array([1.0, 2.0, 3.0])))  # 数组形态
    with pytest.raises(ValidationError):  # 非正整数为 Gamma 极点
        sp.gamma(0.0)  # x = 0
    with pytest.raises(ValidationError):  # 负整数极点
        sp.gamma(-3.0)  # x = −3
    with pytest.raises(ValidationError):  # β 参数必须为正
        sp.beta(0.0, 2.0)  # a = 0
    with pytest.raises(ValidationError):  # 非有限输入
        sp.erf(float("nan"))  # NaN 输入
    with pytest.raises(ValidationError):  # 溢出拦截
        sp.gamma(200.0)  # Γ(200) 超出双精度上限
