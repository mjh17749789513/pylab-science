"""谱线型与卷积展宽：高斯、洛伦兹、Voigt 与仪器响应卷积。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组运算
from scipy.optimize import brentq  # 导入二分求根用于精确标定 Voigt 半高全宽
from scipy.special import wofz  # 导入 Faddeeva 函数用于 Voigt 线型
from scipy.signal import fftconvolve  # 导入快速傅里叶卷积

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.validate import as_array, require_positive  # 导入校验函数

__all__ = ["gaussian", "lorentzian", "voigt", "convolve_spectrum"]  # 公开导出列表


def gaussian(x, center: float, fwhm: float) -> np.ndarray:  # 计算高斯线型
    """返回峰高归一化(峰值为1)的高斯线型数组。"""  # 函数文档字符串
    x_a = as_array(x, "x")  # 校验横轴
    w = require_positive(fwhm, "fwhm")  # 校验半高全宽
    sigma = w / (2.0 * np.sqrt(2.0 * np.log(2.0)))  # 由 FWHM 换算标准差
    return np.exp(-0.5 * ((x_a - center) / sigma) ** 2)  # 返回高斯函数值


def lorentzian(x, center: float, fwhm: float) -> np.ndarray:  # 计算洛伦兹线型
    """返回峰高归一化(峰值为1)的洛伦兹线型数组。"""  # 函数文档字符串
    x_a = as_array(x, "x")  # 校验横轴
    w = require_positive(fwhm, "fwhm")  # 校验半高全宽
    gamma = w / 2.0  # 由 FWHM 换算半宽
    return (gamma ** 2) / ((x_a - center) ** 2 + gamma ** 2)  # 返回洛伦兹函数值


def voigt(x, center: float, fwhm: float, *, gaussian_fraction: float = 0.5) -> np.ndarray:  # 计算 Voigt 线型
    """用 Faddeeva 函数计算高斯-洛伦兹卷积 Voigt 线型并归一化峰值。"""  # 函数文档字符串
    x_a = as_array(x, "x")  # 校验横轴
    w = require_positive(fwhm, "fwhm")  # 校验总半高全宽
    if not 0.0 < gaussian_fraction < 1.0:  # 检查高斯权重范围
        raise ValidationError("gaussian_fraction 必须在 (0, 1) 内")  # 抛出权重异常
    gf = gaussian_fraction  # 简写高斯权重
    lf = 1.0 - gf  # 计算洛伦兹权重
    k = 0.5346 * lf + np.sqrt(0.2166 * lf ** 2 + gf ** 2)  # 用 Olivero-Longbothum 近似给出初始线宽系数
    sigma = gf * w / k / (2.0 * np.sqrt(2.0 * np.log(2.0)))  # 初始化高斯分量标准差
    gamma = lf * w / k / 2.0  # 初始化洛伦兹分量半宽

    def _value(dx):  # 定义以峰中心为原点的 Voigt 分布值
        """计算偏移 dx 处的未归一化 Voigt 强度。"""  # 内部函数文档字符串
        z0 = (dx + 1j * gamma) / (sigma * np.sqrt(2.0))  # 构造 Faddeeva 复数参数
        return float(np.real(wofz(z0)) / (sigma * np.sqrt(2.0 * np.pi)))  # 返回分布密度值

    peak = _value(0.0)  # 计算峰中心强度
    span = 10.0 * (sigma + gamma)  # 确定求根上界
    half_dx = brentq(lambda d: _value(d) - peak / 2.0, 0.0, span)  # 精确求半高点半宽
    scale = w / (2.0 * half_dx)  # 计算使 FWHM 精确等于 w 的缩放因子
    sigma *= scale  # 缩放高斯分量宽度
    gamma *= scale  # 缩放洛伦兹分量宽度
    z = ((x_a - center) + 1j * gamma) / (sigma * np.sqrt(2.0))  # 构造复数参数
    profile = np.real(wofz(z)) / (sigma * np.sqrt(2.0 * np.pi))  # 计算 Voigt 分布
    return profile / np.max(profile)  # 归一化峰值为 1


def convolve_spectrum(x, y, kernel_fwhm: float, *, shape: str = "gaussian") -> np.ndarray:  # 卷积展宽谱图
    """用指定线型核对方波或离散谱线做仪器展宽卷积。"""  # 函数文档字符串
    x_a, y_a = as_array(x, "x"), as_array(y, "y")  # 校验横轴与纵轴
    if x_a.shape != y_a.shape:  # 检查形状一致
        raise ValidationError("x 与 y 长度必须相同")  # 抛出形状异常
    dx = float(np.min(np.diff(x_a)))  # 计算最小采样间隔
    if dx <= 0:  # 检查采样递增
        raise ValidationError("x 必须严格递增")  # 抛出单调性异常
    half = int(np.ceil(4.0 * kernel_fwhm / dx))  # 取Four倍半宽作为核半长
    if half < 1:  # 保证核至少有一个采样点
        half = 1  # 修正核半长
    grid = np.arange(-half, half + 1) * dx  # 构造卷积核横轴
    shapes = {"gaussian": gaussian, "lorentzian": lorentzian, "voigt": voigt}  # 线型函数映射表
    if shape not in shapes:  # 检查线型名称
        raise ValidationError(f"不支持的展宽线型: {shape!r}")  # 抛出线型异常
    kernel = shapes[shape](grid, 0.0, kernel_fwhm)  # 生成卷积核
    kernel = kernel / np.sum(kernel)  # 归一化卷积核面积
    return fftconvolve(y_a, kernel, mode="same")  # 返回卷积展宽后的谱图数组
