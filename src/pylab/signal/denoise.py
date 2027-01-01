"""信号降噪：滑动平均、Savitzky-Golay、中值滤波与巴特沃斯低通。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 数值内核
from scipy.signal import butter, filtfilt, medfilt, savgol_filter  # 导入 SciPy 滤波器

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.validate import as_array  # 导入有限数组转换函数

__all__ = ["moving_average", "savgol_denoise", "median_filter", "lowpass_filter"]  # 公开导出列表


def _check_signal(y):  # 统一信号校验
    """校验输入为一维有限数组并返回副本。"""  # 函数文档字符串
    arr = as_array(y, "y")  # 校验有限性
    if arr.ndim != 1 or arr.size < 1:  # 校验形状
        raise ValidationError("y 必须为非空一维数组")  # 抛出形状异常
    return arr  # 返回合法数组


def moving_average(y, window: int) -> np.ndarray:  # 滑动平均降噪
    """滑动平均滤波（窗口内取均值），输出与输入等长。

    窗口两端按 "shrinks" 策略缩小窗口，首尾各保留约 window//2 个
    原始点权重的平滑值。window 必须为不小于 2 的整数。
    """  # 函数文档字符串
    arr = _check_signal(y)  # 校验信号
    if not isinstance(window, int) or window < 2:  # 校验窗口
        raise ValidationError("window 必须为不小于 2 的整数")  # 抛出窗口异常
    if window > arr.size:  # 窗口超长检查
        raise ValidationError(f"window({window}) 不能大于信号长度({arr.size})")  # 抛出窗口异常
    kernel = np.ones(window, dtype=np.float64) / window  # 均值核
    smoothed = np.convolve(arr, kernel, mode="valid")  # 有效区卷积
    half = window // 2  # 边缘半宽
    result = np.empty_like(arr)  # 输出数组
    result[half:half + smoothed.size] = smoothed  # 写入主体
    for i in range(half):  # 首端缩小窗口
        w = min(window, 2 * i + 1)  # 实际窗口宽
        result[i] = arr[max(0, i - half):i + half + 1].mean()  # 局部均值
    for i in range(arr.size - half, arr.size):  # 尾端缩小窗口
        result[i] = arr[i - half:i + 1].mean()  # 局部均值
    return result  # 返回等长平滑结果


def savgol_denoise(y, window_length: int, polyorder: int = 2) -> np.ndarray:  # Savitzky-Golay 降噪
    """Savitzky-Golay 卷积平滑：在保形（峰形、峰高）方面优于滑动平均。

    window_length 必须为正奇数且大于 polyorder。
    """  # 函数文档字符串
    arr = _check_signal(y)  # 校验信号
    if not isinstance(window_length, int) or window_length < 3 or window_length % 2 == 0:  # 校验窗口
        raise ValidationError("window_length 必须为不小于 3 的奇数")  # 抛出窗口异常
    if not isinstance(polyorder, int) or polyorder < 0 or polyorder >= window_length:  # 校验阶数
        raise ValidationError("polyorder 必须为小于 window_length 的非负整数")  # 抛出阶数异常
    if window_length > arr.size:  # 窗口超长检查
        raise ValidationError(f"window_length({window_length}) 不能大于信号长度({arr.size})")  # 抛出窗口异常
    return savgol_filter(arr, window_length, polyorder)  # 返回平滑结果


def median_filter(y, kernel_size: int = 3) -> np.ndarray:  # 中值滤波降噪
    """中值滤波：对脉冲型（尖峰）噪声最有效，能完全滤除窄于核宽的尖峰。"""  # 函数文档字符串
    arr = _check_signal(y)  # 校验信号
    if not isinstance(kernel_size, int) or kernel_size < 1:  # 校验核宽
        raise ValidationError("kernel_size 必须为正整数")  # 抛出核宽异常
    return medfilt(arr, kernel_size=kernel_size)  # 返回中值滤波结果


def lowpass_filter(y, fs: float, cutoff: float, order: int = 4) -> np.ndarray:  # 巴特沃斯低通降噪
    """零相位巴特沃斯低通滤波（filtfilt 双向滤波，无相位延迟）。

    fs 为采样频率，cutoff 为截止频率（Hz）；要求 cutoff < fs/2。
    """  # 函数文档字符串
    arr = _check_signal(y)  # 校验信号
    if fs <= 0 or cutoff <= 0:  # 校验频率
        raise ValidationError("fs 与 cutoff 必须为正")  # 抛出频率异常
    if cutoff >= fs / 2.0:  # 奈奎斯特检查
        raise ValidationError(f"cutoff({cutoff}) 必须小于奈奎斯特频率({fs / 2.0})")  # 抛出频率异常
    if not isinstance(order, int) or order < 1:  # 校验阶数
        raise ValidationError("order 必须为正整数")  # 抛出阶数异常
    wn = 2.0 * cutoff / fs  # 归一化截止频率
    b, a = butter(order, wn, btype="low")  # 设计巴特沃斯系数
    return filtfilt(b, a, arr)  # 零相位双向滤波
