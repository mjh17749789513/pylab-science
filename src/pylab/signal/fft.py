"""频域分析：FFT/IFFT、实序列变换、频率轴、功率谱与单边谱振幅。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 用于 FFT 内核
from scipy.fft import next_fast_len as _next_fast_len  # 导入快速卷积长度选择函数

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.units import Quantity, to_si_value  # 导入带单位量与 SI 归一化函数
from ..core.validate import as_array, require_positive  # 导入数组转换与正数校验函数

__all__ = [  # 声明公开导出列表
    "PowerSpectrum",  # 功率谱结果数据类
    "fft", "ifft", "rfft", "irfft", "fft2", "ifft2",  # 正逆变换
    "fftfreq", "rfftfreq", "fftshift", "ifftshift",  # 频率轴与移位
    "power_spectrum", "next_fast_len",  # 功率谱与快速长度
]  # 导出列表结束

_WINDOWS = ("hann", "hamming", "blackman", "boxcar", "none")  # 支持的窗函数名称
_NORMS = (None, "backward", "ortho", "forward")  # FFT 归一化模式


@dataclass(frozen=True)  # 定义不可变功率谱结果
class PowerSpectrum:  # 单边功率谱/幅度谱结果
    """单边频谱结果：频率轴、功率/功率谱密度、谱振幅与元数据。"""  # 类文档字符串

    frequencies: np.ndarray  # 频率轴（Hz 或 1/d）
    power: np.ndarray  # 功率谱（scaling="spectrum"）或功率谱密度（scaling="density"）
    amplitude: np.ndarray  # 单边谱振幅（正弦分量峰值，与窗函数相干增益归一）
    sampling_rate: float  # 采样频率 fs（Hz 或 1/d）
    n_samples: int  # 输入序列长度
    scaling: str  # 标度方式："density" 或 "spectrum"
    window: str  # 使用的窗函数名称


def _as_samples(x, name: str = "x", *, real_only: bool = False) -> np.ndarray:  # 校验序列输入
    """把输入转为有限 float64 或 complex128 数组，并可按需拒绝非零虚部。"""  # 函数文档字符串
    try:  # 先判断是否为复数数组
        probe = np.asarray(x)  # 轻量转换以识别 dtype
    except Exception as exc:  # 无法数组化
        raise ValidationError(f"{name} 无法转换为数值序列: {exc}") from exc  # 抛出参数异常
    if probe.size == 0:  # 空序列没有频谱意义
        raise ValidationError(f"{name} 不能为空")  # 抛出参数异常
    if np.iscomplexobj(probe):  # 复数输入路径
        arr = probe.astype(np.complex128)  # 统一为复数 128 位
        if not np.all(np.isfinite(arr)):  # 实部与虚部均须有限
            raise ValidationError(f"{name} 包含 NaN 或无穷大")  # 抛出参数异常
        if real_only:  # 要求实序列时拒绝非零虚部
            if np.any(arr.imag != 0.0):  # 存在非零虚部
                raise ValidationError(f"{name} 必须为实数序列")  # 抛出参数异常
            arr = arr.real.astype(np.float64)  # 转为实浮点数组
        return arr  # 返回复数或实数数组
    return as_array(x, name)  # 实数路径复用统一校验


def _check_n(n):  # 校验 FFT 长度参数
    """校验可选的变换长度 n 为正整数或 None。"""  # 函数文档字符串
    if n is None:  # 未指定时保持 None
        return None  # 交由 NumPy 使用输入长度
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)):  # 拒绝布尔值与非整数
        raise ValidationError(f"n 必须为正整数或 None，实际为 {n!r}")  # 抛出参数异常
    if int(n) < 1:  # 长度至少为 1
        raise ValidationError(f"n 必须为正整数，实际为 {n}")  # 抛出参数异常
    return int(n)  # 返回整数长度


def _check_axis(axis):  # 校验变换轴
    """校验 axis 为整数。"""  # 函数文档字符串
    if isinstance(axis, bool) or not isinstance(axis, (int, np.integer)):  # 拒绝布尔值与非整数
        raise ValidationError(f"axis 必须为整数，实际为 {axis!r}")  # 抛出参数异常
    return int(axis)  # 返回整数轴号


def _check_norm(norm):  # 校验归一化模式
    """校验 norm 属于 None/backward/ortho/forward。"""  # 函数文档字符串
    if norm not in _NORMS:  # 仅允许 NumPy 支持的四种模式
        raise ValidationError(f"norm 必须为 {_NORMS} 之一，实际为 {norm!r}")  # 抛出参数异常
    return norm  # 返回合法模式


def _apply_fft(func, x, n, axis, norm, *, name: str, real_only: bool = False):  # 统一 FFT 调用封装
    """校验参数并调用 NumPy 变换函数，把底层异常转换为 ValidationError。"""  # 函数文档字符串
    arr = _as_samples(x, name, real_only=real_only)  # 校验输入序列
    nn, ax, nm = _check_n(n), _check_axis(axis), _check_norm(norm)  # 校验三个可选参数
    try:  # 调用底层变换
        return func(arr, n=nn, axis=ax, norm=nm)  # 返回变换结果
    except (ValueError, IndexError, TypeError) as exc:  # 轴越界或长度不合法
        raise ValidationError(f"{name} 的 FFT 参数非法: {exc}") from exc  # 抛出参数异常


def fft(x, *, n=None, axis: int = -1, norm=None) -> np.ndarray:  # 离散傅里叶变换
    """返回沿指定轴的复合离散傅里叶变换（复数数组）。"""  # 函数文档字符串
    return _apply_fft(np.fft.fft, x, n, axis, norm, name="x")  # 委托统一封装


def ifft(x, *, n=None, axis: int = -1, norm=None) -> np.ndarray:  # 逆离散傅里叶变换
    """返回 fft 的逆变换（复数数组）。"""  # 函数文档字符串
    return _apply_fft(np.fft.ifft, x, n, axis, norm, name="x")  # 委托统一封装


def rfft(x, *, n=None, axis: int = -1, norm=None) -> np.ndarray:  # 实序列 FFT
    """对实数序列做 FFT，仅返回非负频率部分（长度 n//2 + 1）。"""  # 函数文档字符串
    return _apply_fft(np.fft.rfft, x, n, axis, norm, name="x", real_only=True)  # 仅接受实序列


def irfft(x, *, n=None, axis: int = -1, norm=None) -> np.ndarray:  # 实序列逆 FFT
    """由非负频率复数谱重建实数序列；未给 n 时输出长度 2·(m − 1)。"""  # 函数文档字符串
    return _apply_fft(np.fft.irfft, x, n, axis, norm, name="x")  # 委托统一封装


def fft2(a, *, s=None, axes=(-2, -1), norm=None) -> np.ndarray:  # 二维离散傅里叶变换
    """返回二维（或更高维）阵列的 FFT；``s`` 指定各轴零填充后的长度。"""  # 函数文档字符串
    arr = _as_samples(a, "a")  # 校验输入数组
    if arr.ndim < 2:  # 二维变换至少需要两维输入
        raise ValidationError(f"a 至少为二维数组，实际为 {arr.ndim} 维")  # 抛出参数异常
    if s is not None:  # 校验形状参数
        if not isinstance(s, (tuple, list)) or not s:  # 必须为非空序列
            raise ValidationError("s 必须为非空整数序列")  # 抛出参数异常
        s = tuple(_check_n(v) for v in s)  # 逐项校验为正整数
    if not isinstance(axes, (tuple, list)):  # 轴参数必须为序列
        raise ValidationError("axes 必须为整数序列")  # 抛出参数异常
    axes = tuple(_check_axis(ax) for ax in axes)  # 逐项校验轴号
    nm = _check_norm(norm)  # 校验归一化模式
    try:  # 调用二维变换
        return np.fft.fft2(arr, s=s, axes=axes, norm=nm)  # 返回二维复数谱
    except (ValueError, IndexError, TypeError) as exc:  # 形状或轴非法
        raise ValidationError(f"fft2 参数非法: {exc}") from exc  # 抛出参数异常


def ifft2(a, *, s=None, axes=(-2, -1), norm=None) -> np.ndarray:  # 二维逆离散傅里叶变换
    """返回 fft2 的逆变换。"""  # 函数文档字符串
    arr = _as_samples(a, "a")  # 校验输入数组
    if arr.ndim < 2:  # 至少需要两维
        raise ValidationError(f"a 至少为二维数组，实际为 {arr.ndim} 维")  # 抛出参数异常
    if s is not None:  # 校验形状参数
        if not isinstance(s, (tuple, list)) or not s:  # 必须为非空序列
            raise ValidationError("s 必须为非空整数序列")  # 抛出参数异常
        s = tuple(_check_n(v) for v in s)  # 逐项校验
    if not isinstance(axes, (tuple, list)):  # 轴参数必须为序列
        raise ValidationError("axes 必须为整数序列")  # 抛出参数异常
    axes = tuple(_check_axis(ax) for ax in axes)  # 逐项校验轴号
    nm = _check_norm(norm)  # 校验归一化模式
    try:  # 调用二维逆变换
        return np.fft.ifft2(arr, s=s, axes=axes, norm=nm)  # 返回重建数组
    except (ValueError, IndexError, TypeError) as exc:  # 参数非法
        raise ValidationError(f"ifft2 参数非法: {exc}") from exc  # 抛出参数异常


def _period(d) -> float:  # 校验采样间隔或采样频率的倒数
    """把采样间隔 d 归一化为正值（Quantity 按秒换算）。"""  # 函数文档字符串
    value = to_si_value(d, "s") if isinstance(d, Quantity) else d  # Quantity 统一换算到秒
    return require_positive(value, "d")  # 返回正采样间隔


def _sampling_rate(fs) -> float:  # 校验采样频率
    """把采样频率 fs 归一化为正值（Quantity 按 Hz 换算）。"""  # 函数文档字符串
    value = fs.to("Hz").magnitude if isinstance(fs, Quantity) else fs  # Quantity 统一换算到 Hz
    return require_positive(value, "fs")  # 返回正采样频率


def fftfreq(n, d=1.0) -> np.ndarray:  # 双边频率轴
    """返回长度 n 的双边 DFT 采样频率（单位 1/d；d 为采样间隔，默认 1）。"""  # 函数文档字符串
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)):  # n 必须为正整数
        raise ValidationError(f"n 必须为正整数，实际为 {n!r}")  # 抛出参数异常
    if int(n) < 1:  # 长度至少为 1
        raise ValidationError(f"n 必须为正整数，实际为 {n}")  # 抛出参数异常
    return np.fft.fftfreq(int(n), d=_period(d))  # 返回频率轴


def rfftfreq(n, d=1.0) -> np.ndarray:  # 单边频率轴
    """返回长度 n 的实序列 FFT 非负频率轴（长度 n//2 + 1）。"""  # 函数文档字符串
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)):  # n 必须为正整数
        raise ValidationError(f"n 必须为正整数，实际为 {n!r}")  # 抛出参数异常
    if int(n) < 1:  # 长度至少为 1
        raise ValidationError(f"n 必须为正整数，实际为 {n}")  # 抛出参数异常
    return np.fft.rfftfreq(int(n), d=_period(d))  # 返回单边频率轴


def fftshift(x, axes=None) -> np.ndarray:  # 零频移到中心
    """把零频分量移动到频谱中心（默认对全部轴）。"""  # 函数文档字符串
    arr = _as_samples(x, "x")  # 校验数组
    try:  # 调用移位
        return np.fft.fftshift(arr, axes=axes)  # 返回移位后数组
    except (ValueError, IndexError, TypeError) as exc:  # 轴非法
        raise ValidationError(f"fftshift 参数非法: {exc}") from exc  # 抛出参数异常


def ifftshift(x, axes=None) -> np.ndarray:  # 中心频移回零频
    """fftshift 的逆操作。"""  # 函数文档字符串
    arr = _as_samples(x, "x")  # 校验数组
    try:  # 调用逆移位
        return np.fft.ifftshift(arr, axes=axes)  # 返回移位后数组
    except (ValueError, IndexError, TypeError) as exc:  # 轴非法
        raise ValidationError(f"ifftshift 参数非法: {exc}") from exc  # 抛出参数异常


def next_fast_len(target) -> int:  # 快速 FFT 长度
    """返回不小于 target 的最小的 2/3/5 平滑长度，用于加速零填充 FFT。"""  # 函数文档字符串
    if isinstance(target, bool) or not isinstance(target, (int, np.integer)):  # 必须为整数
        raise ValidationError(f"target 必须为正整数，实际为 {target!r}")  # 抛出参数异常
    if int(target) < 1:  # 必须为正
        raise ValidationError(f"target 必须为正整数，实际为 {target}")  # 抛出参数异常
    return int(_next_fast_len(int(target)))  # 返回快速长度


def _window_array(window, n: int) -> np.ndarray:  # 构造窗函数数组
    """按名称生成窗函数数组；"none"/"boxcar" 返回全 1。"""  # 函数文档字符串
    key = str(window).strip().lower()  # 规范化窗函数名
    if key not in _WINDOWS:  # 仅支持常见窗
        raise ValidationError(f"window 必须为 {_WINDOWS} 之一，实际为 {window!r}")  # 抛出参数异常
    if key in ("none", "boxcar"):  # 矩形窗
        return np.ones(n, dtype=np.float64)  # 全 1 权重
    if key == "hann":  # Hann 窗
        return np.hanning(n).astype(np.float64)  # 升余弦窗
    if key == "hamming":  # Hamming 窗
        return np.hamming(n).astype(np.float64)  # 改进升余弦窗
    return np.blackman(n).astype(np.float64)  # Blackman 窗


def power_spectrum(x, *, fs=1.0, window: str = "hann", detrend: bool = False, scaling: str = "density") -> PowerSpectrum:  # 单边功率谱
    """计算一维实序列的单边功率谱/功率谱密度与谱振幅。

    参数
    ----
    x : 一维实数序列
    fs : 采样频率（Hz，可传 ``Quantity``，默认 1.0）
    window : 窗函数，支持 ``"hann"``（默认）、``"hamming"``、``"blackman"``、``"boxcar"``/``"none"``
    detrend : 为 True 时在加窗前减去均值
    scaling : ``"density"`` 返回功率谱密度（积分即均方值），``"spectrum"`` 返回按频点分布的功率（求和即均方值）

    返回
    ----
    PowerSpectrum
        含 ``frequencies``（Hz）、``power``、``amplitude``（正弦分量峰值）、采样与窗函数元数据。
    """  # 函数文档字符串
    sig = _as_samples(x, "x", real_only=True)  # 仅接受一维实数序列
    if sig.ndim != 1:  # 功率谱只对一维时间序列定义
        raise ValidationError(f"x 必须为一维序列，实际为 {sig.ndim} 维")  # 抛出参数异常
    fs_val = _sampling_rate(fs)  # 校验采样频率
    if detrend:  # 可选的去均值
        sig = sig - float(np.mean(sig))  # 减去直流分量
    n = int(sig.size)  # 序列长度
    w = _window_array(window, n)  # 生成窗函数
    scale_key = str(scaling).strip().lower()  # 规范化标度名
    if scale_key not in ("density", "spectrum"):  # 仅支持两种标度
        raise ValidationError("scaling 必须为 'density' 或 'spectrum'")  # 抛出参数异常
    spectrum = np.fft.rfft(sig * w)  # 加窗后的单边复谱
    freqs = np.fft.rfftfreq(n, d=1.0 / fs_val)  # 单边频率轴（Hz）
    s1 = float(np.sum(w))  # 窗函数相干增益（幅度归一用）
    s2 = float(np.sum(w * w))  # 窗函数能量（功率归一用）
    mag2 = spectrum.real ** 2 + spectrum.imag ** 2  # 幅值平方
    mult = np.full(freqs.shape, 2.0, dtype=np.float64)  # 单边谱把负频率能量折叠到正频率
    mult[0] = 1.0  # 直流分量不折叠
    if n % 2 == 0:  # 偶数长度时 Nyquist 频点不折叠
        mult[-1] = 1.0  # Nyquist 权重为 1
    if scale_key == "density":  # 功率谱密度：单位 Hz 的功率
        power = mag2 / (fs_val * s2) * mult if s2 > 0 else np.zeros_like(mag2)  # 除以 fs 与窗能量
    else:  # 频点功率：求和等于均方值
        power = mag2 / (s1 * s1) * mult if s1 > 0 else np.zeros_like(mag2)  # 除以窗相干增益平方
    amplitude = np.abs(spectrum) / s1 * mult if s1 > 0 else np.zeros_like(mag2)  # 单边峰值幅度
    win_name = str(window).strip().lower()  # 记录规范化窗名
    return PowerSpectrum(freqs, power.astype(np.float64), amplitude.astype(np.float64), fs_val, n, scale_key, win_name)  # 返回结果数据类
