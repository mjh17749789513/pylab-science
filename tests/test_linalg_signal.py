"""通用线性代数与 FFT 频域分析子包测试。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于构造测试矩阵与解析对照
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常

__all__ = []  # 测试模块无公开导出


# ======================================================================
# pylab.linalg
# ======================================================================
def test_linalg_solve_and_residual():  # 测试线性方程组求解
    """验证单右端项、多右端项、解的唯一性与奇异矩阵异常。"""
    A = [[4.0, 1.0], [1.0, 3.0]]  # 对称正定矩阵
    b = [1.0, 2.0]  # 单个右端项
    x = pl.linalg.solve(A, b)  # 求解
    assert x == pytest.approx([1.0 / 11.0, 7.0 / 11.0])  # 解析解
    assert np.max(np.abs(np.asarray(A) @ x - np.asarray(b))) < 1e-12  # 残差近零
    B = [[1.0, 0.0], [0.0, 1.0]]  # 两个右端项
    X = pl.linalg.solve(A, B)  # 求解矩阵右端项
    assert X.shape == (2, 2)  # 解的形状
    assert X == pytest.approx(pl.linalg.inv(A))  # 解矩阵等于逆矩阵
    A3 = [[2.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 4.0]]  # 三对角 3×3
    b3 = [3.0, 5.0, 5.0]  # 已知解为全 1
    assert pl.linalg.solve(A3, b3) == pytest.approx([1.0, 1.0, 1.0])  # 解析解
    with pytest.raises(ConvergenceError):  # 奇异矩阵应抛收敛异常
        pl.linalg.solve([[1.0, 2.0], [2.0, 4.0]], [1.0, 2.0])  # 第二行线性相关
    with pytest.raises(ValidationError):  # 非方阵
        pl.linalg.solve([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], [1.0, 2.0])  # 2×3
    with pytest.raises(ValidationError):  # 右端项行数不匹配
        pl.linalg.solve(A, [1.0, 2.0, 3.0])  # 维度错误
    with pytest.raises(ValidationError):  # 非有限输入
        pl.linalg.solve([[np.nan, 0.0], [0.0, 1.0]], [1.0, 1.0])  # NaN
    with pytest.raises(ValidationError):  # 一维输入不是矩阵
        pl.linalg.solve([1.0, 2.0], [1.0, 2.0])  # 非法维度


def test_linalg_inv_det_norm_rank_cond():  # 测试逆、行列式、范数、秩与条件数
    """验证基本矩阵性质与参数异常。"""
    A = [[4.0, 1.0], [1.0, 3.0]]  # 对称正定
    assert pl.linalg.det(A) == pytest.approx(11.0)  # 行列式
    inv = pl.linalg.inv(A)  # 逆矩阵
    assert inv @ np.asarray(A) == pytest.approx(np.eye(2), abs=1e-12)  # 逆矩阵定义
    with pytest.raises(ConvergenceError):  # 奇异矩阵不可逆
        pl.linalg.inv([[1.0, 2.0], [2.0, 4.0]])  # 行列式为零
    assert pl.linalg.norm([3.0, 4.0]) == pytest.approx(5.0)  # 2-范数
    assert pl.linalg.norm([1.0, -2.0, 3.0], ord=1) == pytest.approx(6.0)  # 1-范数
    assert pl.linalg.norm(np.eye(3), ord="fro") == pytest.approx(np.sqrt(3.0))  # Frobenius 范数
    assert pl.linalg.norm([[1.0, 2.0], [3.0, 4.0]], ord=1, axis=0) == pytest.approx([4.0, 6.0])  # 按列求和
    assert pl.linalg.rank([[1.0, 2.0], [2.0, 4.0]]) == 1  # 秩亏矩阵
    assert pl.linalg.rank(np.eye(4)) == 4  # 单位矩阵满秩
    assert pl.linalg.cond(np.eye(3)) == pytest.approx(1.0)  # 单位矩阵条件数为 1
    assert pl.linalg.cond([[1.0, 0.0], [0.0, 10.0]]) == pytest.approx(10.0)  # 对角矩阵条件数
    with pytest.raises(ValidationError):  # 负容差
        pl.linalg.rank(A, tol=-1.0)  # 非法 tol
    with pytest.raises(ValidationError):  # 非矩阵
        pl.linalg.det([1.0, 2.0])  # 一维输入
    with pytest.raises(ValidationError):  # 非法范数参数
        pl.linalg.norm([[1.0, 2.0], [3.0, 4.0]], ord="bad")  # 未知 ord


def test_linalg_eig_eigh():  # 测试特征值分解
    """验证一般矩阵复特征值、对称矩阵实特征值与重构精度。"""
    A = [[1.0, 2.0], [2.0, 1.0]]  # 对称矩阵，特征值 3 和 -1
    sym = pl.linalg.eigh(A)  # 对称分解
    assert sym.is_hermitian is True  # 标记为 Hermitian 路径
    assert sym.eigenvalues == pytest.approx([-1.0, 3.0])  # 升序实特征值
    recon = sym.eigenvectors @ np.diag(sym.eigenvalues) @ sym.eigenvectors.T  # 谱重构
    assert recon == pytest.approx(np.asarray(A), abs=1e-12)  # 重构误差
    assert sym.eigenvectors.T @ sym.eigenvectors == pytest.approx(np.eye(2), abs=1e-12)  # 正交性
    rot = [[0.0, -1.0], [1.0, 0.0]]  # 90° 旋转，特征值 ±i
    gen = pl.linalg.eig(rot)  # 一般分解
    assert gen.is_hermitian is False  # 非对称路径
    assert sorted(gen.eigenvalues.real) == pytest.approx([0.0, 0.0], abs=1e-12)  # 实部为零
    assert sorted(gen.eigenvalues.imag) == pytest.approx([-1.0, 1.0])  # 虚部为 ±1
    with pytest.raises(ValidationError):  # 非对称矩阵不得走 eigh
        pl.linalg.eigh([[1.0, 2.0], [0.0, 1.0]])  # 非对称
    with pytest.raises(ValidationError):  # 非方阵
        pl.linalg.eig([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])  # 2×3


def test_linalg_svd_qr_cholesky_lstsq_matmul():  # 测试矩阵分解与最小二乘
    """验证 SVD、QR、Cholesky 重构，最小二乘解与矩阵乘法。"""
    A = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])  # 3×2 满列秩矩阵
    svd = pl.linalg.svd(A)  # 全 SVD
    assert svd.s.shape == (2,)  # 两个奇异值
    recon = svd.U[:, :2] @ np.diag(svd.s) @ svd.Vh  # 瘦重构
    assert recon == pytest.approx(A, abs=1e-12)  # 重构误差
    qr = pl.linalg.qr(A, mode="reduced")  # 瘦 QR
    assert qr.Q.shape == (3, 2) and qr.R.shape == (2, 2)  # 形状
    assert qr.Q @ qr.R == pytest.approx(A, abs=1e-12)  # 重构
    assert qr.Q.T @ qr.Q == pytest.approx(np.eye(2), abs=1e-12)  # 列正交
    with pytest.raises(ValidationError):  # 非法 mode
        pl.linalg.qr(A, mode="bad")  # 未知模式
    spd = [[4.0, 12.0, -16.0], [12.0, 37.0, -43.0], [-16.0, -43.0, 98.0]]  # 正定矩阵
    L = pl.linalg.cholesky(spd)  # Cholesky 因子
    assert L @ L.T == pytest.approx(np.asarray(spd), abs=1e-10)  # 重构
    assert np.allclose(np.triu(L, 1), 0.0)  # 下三角
    with pytest.raises(ConvergenceError):  # 非正定
        pl.linalg.cholesky([[1.0, 2.0], [2.0, 1.0]])  # 特征值一正一负
    with pytest.raises(ValidationError):  # 非对称
        pl.linalg.cholesky([[1.0, 2.0], [0.0, 1.0]])  # 不对称

    x_true = np.array([2.0, -1.0])  # 真实系数
    b = A @ x_true  # 无噪声右端项
    res = pl.linalg.lstsq(A, b)  # 最小二乘
    assert res.solution == pytest.approx(x_true, abs=1e-10)  # 精确复原
    assert res.rank == 2  # 满列秩
    assert res.singular_values.shape == (2,)  # 奇异值
    noise_b = b + np.array([0.1, -0.1, 0.1])  # 含噪声
    res2 = pl.linalg.lstsq(A, noise_b)  # 超定拟合
    assert res2.residuals.shape == (1,) and res2.residuals[0] > 0  # 残差平方和为正
    assert np.max(np.abs(A @ res2.solution - noise_b)) < 0.2  # 近似拟合
    with pytest.raises(ValidationError):  # 行数不匹配
        pl.linalg.lstsq(A, [1.0, 2.0])  # 长度 2 而 A 有 3 行
    with pytest.raises(ValidationError):  # 负 rcond
        pl.linalg.lstsq(A, b, rcond=-0.1)  # 非法截断
    assert np.asarray(pl.linalg.matmul([[1.0, 2.0]], [[3.0], [4.0]])) == pytest.approx(np.array([[11.0]]))  # 1×2 @ 2×1
    assert pl.linalg.matmul([1.0, 2.0], [3.0, 4.0]) == pytest.approx(11.0)  # 向量内积
    with pytest.raises(ValidationError):  # 形状不匹配
        pl.linalg.matmul([[1.0, 2.0]], [[1.0, 2.0]])  # 1×2 @ 1×2
    with pytest.raises(ValidationError):  # 三维输入
        pl.linalg.matmul(np.ones((2, 2, 2)), np.ones((2, 2)))  # 不支持批量矩阵


# ======================================================================
# pylab.signal
# ======================================================================
def test_signal_fft_roundtrip_and_parseval():  # 测试 FFT/IFFT 往返与 Parseval 定理
    """验证实数/复数序列往返精度、能量守恒与输入校验。"""
    n = 1024  # 采样点数
    t = np.arange(n) / 1000.0  # 1 kHz 采样
    x = 0.8 * np.cos(2.0 * np.pi * 5.0 * t) + 0.3 * np.sin(2.0 * np.pi * 40.0 * t) + 0.1  # 两个单音加直流
    X = pl.signal.fft(x)  # FFT
    assert X.shape == (n,) and np.iscomplexobj(X)  # 复数输出
    back = pl.signal.ifft(X)  # 逆变换
    assert np.max(np.abs(back.real - x)) < 1e-12  # 实部复原
    assert np.max(np.abs(back.imag)) < 1e-12  # 虚部为零
    energy_time = float(np.sum(x * x))  # 时域能量
    energy_freq = float(np.sum(np.abs(X) ** 2) / n)  # 频域能量
    assert energy_freq == pytest.approx(energy_time, rel=1e-12)  # Parseval 定理
    r = pl.signal.rfft(x)  # 实序列 FFT
    assert r.shape == (n // 2 + 1,)  # 长度 n/2+1
    assert pl.signal.irfft(r, n=n) == pytest.approx(x, abs=1e-12)  # 实序列往返
    assert pl.signal.irfft(r) == pytest.approx(x, abs=1e-12)  # 自动推断偶数长度
    z = x + 1j * 0.5 * x  # 复数序列
    assert pl.signal.ifft(pl.signal.fft(z)) == pytest.approx(z, abs=1e-12)  # 复数往返
    with pytest.raises(ValidationError):  # 实序列接口拒绝非零虚部
        pl.signal.rfft([1.0 + 1j, 2.0])  # 复数输入
    with pytest.raises(ValidationError):  # 空序列
        pl.signal.fft([])  # 空输入
    with pytest.raises(ValidationError):  # 非正长度
        pl.signal.fft(x, n=0)  # 非法 n
    with pytest.raises(ValidationError):  # 非法归一化模式
        pl.signal.fft(x, norm="bad")  # 未知 norm
    with pytest.raises(ValidationError):  # 非有限输入
        pl.signal.fft([1.0, np.inf])  # Inf


def test_signal_frequency_axis_and_shift():  # 测试频率轴与频谱移位
    """验证 fftfreq/rfftfreq 数值、Quantity 单位与 fftshift 逆操作。"""
    f = pl.signal.fftfreq(8, d=0.25)  # 采样间隔 0.25 → fs=4
    assert f == pytest.approx([0.0, 0.5, 1.0, 1.5, -2.0, -1.5, -1.0, -0.5])  # 双边频率轴（fs=4 Hz，分辨率 0.5 Hz）
    rf = pl.signal.rfftfreq(8, d=0.25)  # 单边频率轴
    assert rf == pytest.approx([0.0, 0.5, 1.0, 1.5, 2.0])  # 含 Nyquist（2 Hz）
    assert pl.signal.rfftfreq(1000, d=pl.Quantity(1.0, "ms")) == pytest.approx(pl.signal.rfftfreq(1000, d=0.001))  # 带单位采样间隔
    x = np.arange(6.0)  # 简单序列
    shifted = pl.signal.fftshift(x)  # 零频居中
    assert shifted == pytest.approx([3.0, 4.0, 5.0, 0.0, 1.0, 2.0])  # 移位结果
    assert pl.signal.ifftshift(shifted) == pytest.approx(x)  # 逆移位
    with pytest.raises(ValidationError):  # 负采样间隔
        pl.signal.fftfreq(8, d=-1.0)  # 非法 d
    with pytest.raises(ValidationError):  # 非正长度
        pl.signal.rfftfreq(0)  # n=0
    assert pl.signal.next_fast_len(1009) == 1024  # 1009 之后最小平滑数为 1024
    assert pl.signal.next_fast_len(1000) == 1000  # 1000 已是 2^3·5^3
    with pytest.raises(ValidationError):  # 非正目标
        pl.signal.next_fast_len(0)  # 非法目标


def test_signal_power_spectrum():  # 测试单边功率谱与谱振幅
    """验证频率识别、幅度还原、Parseval 均方积分与参数异常。"""
    fs = 1000.0  # 采样频率 Hz
    n = 2000  # 2 秒数据，频率分辨率 0.5 Hz
    t = np.arange(n) / fs  # 时间轴
    x = 1.2 * np.cos(2.0 * np.pi * 50.0 * t) + 0.4 * np.cos(2.0 * np.pi * 120.0 * t)  # 两个单音
    ps = pl.signal.power_spectrum(x, fs=fs, window="hann", scaling="density")  # 默认密度标度
    assert ps.frequencies.shape == (n // 2 + 1,)  # 单边长度
    assert ps.sampling_rate == fs and ps.n_samples == n  # 元数据
    assert ps.scaling == "density" and ps.window == "hann"  # 标度与窗名
    i_50 = int(np.argmax(ps.amplitude))  # 全局最强峰
    mask = ps.frequencies > 80.0  # 只在高频段寻找第二个峰，避开 Hann 窗主瓣旁瓣
    i_120 = int(np.argmax(np.where(mask, ps.amplitude, 0.0)))  # 120 Hz 峰
    assert ps.frequencies[i_50] == pytest.approx(50.0, abs=0.5)  # 第一峰 50 Hz
    assert ps.frequencies[i_120] == pytest.approx(120.0, abs=0.5)  # 第二峰 120 Hz
    assert ps.amplitude[i_50] == pytest.approx(1.2, rel=2e-2)  # 幅度 1.2
    assert ps.amplitude[i_120] == pytest.approx(0.4, rel=3e-2)  # 幅度 0.4
    df = fs / n  # 频率分辨率
    mean_square = float(np.sum(ps.power) * df)  # 密度积分应等于均方值
    assert mean_square == pytest.approx(0.5 * (1.2 ** 2 + 0.4 ** 2), rel=2e-2)  # A²/2 之和
    spec = pl.signal.power_spectrum(x, fs=fs, window="boxcar", scaling="spectrum")  # 能量标度 + 矩形窗
    assert float(np.sum(spec.power)) == pytest.approx(np.mean(x * x), rel=1e-10)  # 频点功率求和 = 均方值
    assert spec.amplitude[i_50] == pytest.approx(1.2, rel=1e-2)  # 矩形窗幅度还原
    det = pl.signal.power_spectrum(x + 5.0, fs=fs, window="hamming", detrend=True)  # 去均值
    assert float(np.sum(det.power) * df) == pytest.approx(mean_square, rel=2e-2)  # 直流被移除
    assert pl.signal.power_spectrum(x, fs=pl.Quantity(1.0, "kHz")).frequencies[-1] == pytest.approx(500.0)  # Quantity 采样率
    with pytest.raises(ValidationError):  # 非法窗函数
        pl.signal.power_spectrum(x, fs=fs, window="triangle")  # 不支持
    with pytest.raises(ValidationError):  # 非法标度
        pl.signal.power_spectrum(x, fs=fs, scaling="energy")  # 不支持
    with pytest.raises(ValidationError):  # 非一维输入
        pl.signal.power_spectrum(np.ones((4, 4)), fs=fs)  # 二维
    with pytest.raises(ValidationError):  # 非正采样率
        pl.signal.power_spectrum(x, fs=0.0)  # 非法 fs
    with pytest.raises(ValidationError):  # 复数输入
        pl.signal.power_spectrum(np.exp(1j * t), fs=fs)  # 非实序列


def test_signal_fft2():  # 测试二维 FFT
    """验证二维正逆变换、移位与参数异常。"""
    rng = np.random.default_rng(7)  # 固定随机种子保证可重复
    a = rng.normal(size=(8, 6))  # 二维实数组
    F = pl.signal.fft2(a)  # 二维 FFT
    assert F.shape == (8, 6)  # 形状不变
    assert pl.signal.ifft2(F) == pytest.approx(a, abs=1e-12)  # 往返复原
    assert pl.signal.fftshift(F) == pytest.approx(np.fft.fftshift(F))  # 与 NumPy 移位一致
    with pytest.raises(ValidationError):  # 一维输入
        pl.signal.fft2([1.0, 2.0, 3.0])  # 不足二维
    with pytest.raises(ValidationError):  # 非法 s
        pl.signal.fft2(a, s=(0, 8))  # 零长度
    with pytest.raises(ValidationError):  # 非法 axes
        pl.signal.fft2(a, axes=(0, 9))  # 轴越界由 NumPy 抛出并转换
