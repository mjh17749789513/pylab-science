# -*- coding: utf-8 -*-
"""0.6.3 新模块测试：pylab.ode / pylab.calculus / pylab.signal.denoise / linalg 扩充。"""

import math

import numpy as np
import pytest

from pylab.calculus import (derivative, find_root, gradient, integrate,
                            integrate_values, interpolate, newton_root,
                            second_derivative)
from pylab.core.exceptions import ValidationError
from pylab.linalg import cross, kron, matrix_power, trace
from pylab.ode import euler, rk4, solve
from pylab.signal import lowpass_filter, median_filter, moving_average, savgol_denoise


# ---------- pylab.ode ----------

def test_ode_solve_exponential_decay():  # 自适应 RK45 解析解对照
    """dy/dt = -y, y(0)=1 → y(t)=exp(-t)。"""  # 函数文档字符串
    r = solve(lambda t, y: -y, (0.0, 2.0), 1.0, t_eval=[0.5, 1.0, 2.0])  # 求解
    assert r.success and r.t.shape == (3,)  # 成功且网格正确
    assert r.y[0, 0] == pytest.approx(math.exp(-0.5), rel=1e-6)  # t=0.5
    assert r.y[0, 2] == pytest.approx(math.exp(-2.0), rel=1e-6)  # t=2.0


def test_ode_solve_system_van_der_pol_stiff():  # 刚性系统 bdf 路径
    """范德波尔方程（μ=5 刚性）用 bdf 求解不发散。"""  # 函数文档字符串
    mu = 5.0  # 刚度参数

    def vdp(t, y):  # 右端函数
        return [y[1], mu * (1.0 - y[0] ** 2) * y[1] - y[0]]  # 二维系统

    r = solve(vdp, (0.0, 20.0), [2.0, 0.0], method="bdf", t_eval=list(np.linspace(0, 20, 41)))  # 刚性求解
    assert r.success  # 求解成功
    assert np.all(np.isfinite(r.y))  # 全程有限


def test_ode_euler_and_rk4_convergence():  # 固定步长方法收敛阶
    """同一步数下 RK4 误差远小于欧拉法；RK4 误差 O(h⁴)。"""  # 函数文档字符串
    f = lambda t, y: y  # dy/dt = y, 解析解 exp(t)
    r_e = euler(f, (0.0, 1.0), 1.0, 100)  # 欧拉
    r_r = rk4(f, (0.0, 1.0), 1.0, 100)  # RK4
    err_e = abs(float(r_e.y[0, -1]) - math.e)  # 欧拉误差
    err_r = abs(float(r_r.y[0, -1]) - math.e)  # RK4 误差
    assert 0.005 < err_e < 0.05  # 欧拉误差为 O(h) 量级
    assert err_r < 1e-6  # RK4 高精度
    assert err_r < err_e / 1000  # 精度相差三个量级以上


def test_ode_vector_system():  # 二维线性系统
    """二元系统 dy1/dt = y2, dy2/dt = -y1（谐振子）能量守恒。"""  # 函数文档字符串
    r = solve(lambda t, y: [y[1], -y[0]], (0.0, math.pi), [1.0, 0.0], method="dop853")  # 求解
    expected = [math.cos(math.pi), -math.sin(math.pi)]  # 解析解 y1=cos(t), y2=-sin(t)
    assert r.y[0, -1] == pytest.approx(expected[0], rel=1e-5)  # y1(π) = cos(π)
    assert r.y[1, -1] == pytest.approx(expected[1], abs=1e-5)  # y2(π) = -sin(π)≈0


def test_ode_input_validation():  # 入参校验
    """非法方法名、非升序 t_eval 与错误维数右端均报 ValidationError。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 方法名校验
        solve(lambda t, y: -y, (0.0, 1.0), 1.0, method="magic")  # 未知方法
    with pytest.raises(ValidationError):  # 网格校验
        solve(lambda t, y: -y, (0.0, 1.0), 1.0, t_eval=[0.5, 0.2])  # 乱序网格
    with pytest.raises(ValidationError):  # 维数校验
        rk4(lambda t, y: [1.0, 2.0], (0.0, 1.0), 1.0, 10)  # 标量初值配二维右端


# ---------- pylab.calculus：求导 ----------

def test_derivative_and_second_derivative():  # 差分公式解析对照
    """一阶与二阶中心差分与解析值一致。"""  # 函数文档字符串
    assert derivative(lambda x: x ** 2, 3.0) == pytest.approx(6.0, abs=1e-7)  # 2x
    assert derivative(lambda x: math.sin(x), math.pi / 3) == pytest.approx(0.5, abs=1e-7)  # cos(π/3)
    assert second_derivative(lambda x: x ** 3, 2.0) == pytest.approx(12.0, abs=1e-5)  # 6x
    assert second_derivative(lambda x: math.exp(x), 1.0) == pytest.approx(math.e, abs=1e-5)  # exp 自身


def test_gradient_array():  # 数组梯度
    """np.gradient 包装：抛物线采样梯度 = 2x。"""  # 函数文档字符串
    x = np.linspace(0.0, 2.0, 21)  # 坐标
    g = gradient(x ** 2, x)  # 梯度
    assert np.allclose(g, 2.0 * x, atol=1e-8)  # 全程二阶精度（含端点）一致


# ---------- pylab.calculus：积分 ----------

def test_integrate_function():  # 函数积分
    """Simpson 与 trapz 与解析值一致。"""  # 函数文档字符串
    assert integrate(lambda x: x ** 2, 0.0, 1.0) == pytest.approx(1.0 / 3.0, rel=1e-10)  # Simpson
    assert integrate(lambda x: x ** 2, 0.0, 1.0, method="trapz", n=100000) == pytest.approx(1.0 / 3.0, rel=1e-4)  # trapz
    assert integrate(lambda x: x ** 2, 1.0, 0.0) == pytest.approx(-1.0 / 3.0, rel=1e-10)  # 反向区间为负


def test_integrate_values_array():  # 数组积分
    """离散采样积分与解析值一致。"""  # 函数文档字符串
    x = np.linspace(0.0, math.pi, 1001)  # 坐标
    assert integrate_values(np.sin(x), x) == pytest.approx(2.0, rel=1e-8)  # ∫sin = 2
    assert integrate_values(np.ones(101), dx=0.1) == pytest.approx(10.0, rel=1e-6)  # 常函数面积


# ---------- pylab.calculus：求根与插值 ----------

def test_find_root_brentq():  # Brentq 求根
    """√2 与 cos 方程求根；不变号区间必须报错。"""  # 函数文档字符串
    assert find_root(lambda x: x ** 2 - 2.0, 0.0, 2.0) == pytest.approx(math.sqrt(2.0), abs=1e-10)  # √2
    assert find_root(math.cos, 0.0, 2.0) == pytest.approx(math.pi / 2.0, abs=1e-10)  # cos 根
    with pytest.raises(ValidationError):  # 变号检查
        find_root(lambda x: x ** 2 + 1.0, 0.0, 2.0)  # 同号无根


def test_newton_root_and_interpolate():  # 牛顿法与插值
    """牛顿法收敛到解析根；三次样条过节点且平滑。"""  # 函数文档字符串
    assert newton_root(lambda x: x ** 3 - 8.0, 1.0, lambda x: 3.0 * x ** 2) == pytest.approx(2.0, abs=1e-8)  # 立方根
    xs = np.linspace(0.0, 1.0, 41)  # 节点
    ys = np.sin(2.0 * math.pi * xs)  # 平滑函数
    xm = np.linspace(0.0, 1.0, 101)  # 密集目标
    ym = interpolate(xs, ys, xm, method="cubic")  # 样条插值
    assert np.allclose(ym, np.sin(2.0 * math.pi * xm), atol=1e-3)  # 与解析值一致
    assert interpolate(xs, ys, [xs[3]], method="linear")[0] == pytest.approx(ys[3], abs=1e-12)  # 节点处严格过点


# ---------- pylab.signal.denoise ----------

def _noisy_signal():  # 构造含噪合成信号
    rng = np.random.default_rng(42)  # 固定随机种子
    t = np.linspace(0.0, 1.0, 1000)  # 时间轴
    clean = np.sin(2.0 * math.pi * 5.0 * t)  # 5 Hz 干净信号
    noisy = clean + 0.25 * rng.standard_normal(t.size)  # 加高斯噪声
    return t, clean, noisy  # 返回三组数组


def test_moving_average_and_savgol():  # 滑动平均与 SG 滤波
    """两种方法降噪后与干净信号的相关系数显著提高。"""  # 函数文档字符串
    _, clean, noisy = _noisy_signal()  # 合成信号
    assert abs(np.corrcoef(noisy, clean)[0, 1]) < 0.96  # 噪声信号相关性较低
    ma = moving_average(noisy, 25)  # 滑动平均
    sg = savgol_denoise(noisy, 31, 3)  # SG 滤波
    assert np.corrcoef(ma, clean)[0, 1] > 0.97  # 滑动平均显著降噪
    assert np.corrcoef(sg, clean)[0, 1] > 0.98  # SG 保形更优
    assert ma.shape == clean.shape == sg.shape  # 输出等长


def test_median_filter_removes_spikes():  # 中值滤波去尖峰
    """单个尖峰被完全滤除，其余点保持不变。"""  # 函数文档字符串
    y = np.ones(101)  # 平直信号
    y[50] = 100.0  # 注入尖峰
    out = median_filter(y, 3)  # 中值滤波
    assert abs(out[50] - 1.0) < 1e-12  # 尖峰被清除
    assert np.all(out[np.arange(101) != 50] == 1.0)  # 其余点不变


def test_lowpass_filter_frequency_separation():  # 巴特沃斯低通频域分离
    """10 Hz 信号 + 100 Hz 高频干扰，截止 30 Hz 低通后高频被压制。"""  # 函数文档字符串
    fs = 1000.0  # 采样率
    t = np.arange(0.0, 1.0, 1.0 / fs)  # 时间轴
    mixed = np.sin(2 * math.pi * 10 * t) + 0.8 * np.sin(2 * math.pi * 100 * t)  # 双频混合
    out = lowpass_filter(mixed, fs, 30.0, order=4)  # 零相位低通
    spec = np.abs(np.fft.rfft(out))  # 频谱
    freqs = np.fft.rfftfreq(t.size, 1.0 / fs)  # 频率轴
    amp10 = spec[np.argmin(np.abs(freqs - 10))]  # 10 Hz 幅值
    amp100 = spec[np.argmin(np.abs(freqs - 100))]  # 100 Hz 幅值
    assert amp100 / amp10 < 0.05  # 高频残余不足 5%


def test_denoise_validation():  # 降噪入参校验
    """非法窗口/截止频率均报 ValidationError。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 偶数窗口
        savgol_denoise(np.ones(10), 4)  # 非奇数窗口
    with pytest.raises(ValidationError):  # 窗口超长
        moving_average(np.ones(5), 10)  # 窗口大于信号
    with pytest.raises(ValidationError):  # 奈奎斯特
        lowpass_filter(np.ones(100), 100.0, 80.0)  # 截止超奈奎斯特


# ---------- linalg 扩充 ----------

def test_linalg_trace_power_kron_cross():  # 新增矩阵运算
    """trace / matrix_power / kron / cross 与解析值一致。"""  # 函数文档字符串
    a = np.array([[1.0, 2.0], [3.0, 4.0]])  # 测试矩阵
    assert trace(a) == pytest.approx(5.0)  # 迹 1+4
    assert np.allclose(matrix_power(a, 2), a @ a)  # 平方一致
    assert np.allclose(matrix_power(a, 0), np.eye(2))  # 零次幂为单位阵
    k = kron(np.eye(2), np.full((2, 2), 1.0))  # 克罗内克积
    assert k.shape == (4, 4) and k.sum() == 8.0  # 形状与总和
    assert np.allclose(cross([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), [0.0, 0.0, 1.0])  # 叉积右手系
    with pytest.raises(ValidationError):  # 维度检查
        cross([1.0, 0.0], [0.0, 1.0])  # 二维向量
