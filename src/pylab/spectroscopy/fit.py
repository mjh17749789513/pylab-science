"""谱峰非线性拟合：基于 scipy.optimize.curve_fit 的多峰分解。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 用于数组计算
from scipy.optimize import curve_fit  # 导入非线性最小二乘拟合函数

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常
from .shapes import gaussian, lorentzian, voigt  # 导入谱线型函数
from .spectrum import Spectrum  # 导入谱图类

__all__ = ["FitResult", "fit_peaks"]  # 公开导出列表

_SHAPES = {"gaussian": gaussian, "lorentzian": lorentzian, "voigt": voigt}  # 支持的线型映射


@dataclass(frozen=True)  # 定义不可变拟合结果类
class FitResult:  # 多峰拟合结果
    """拟合得到的峰参数、重建谱图与决定系数 R²。"""  # 类文档字符串

    params: list[tuple[float, float, float]]  # 每个峰的 (中心, 强度, FWHM)
    fitted: Spectrum  # 拟合重建的谱图
    r2: float  # 决定系数


def fit_peaks(spectrum: Spectrum, n_peaks: int, *, shape: str = "gaussian", fwhm_guess: float = 10.0) -> FitResult:  # 拟合多个谱峰
    """用非线性最小二乘拟合 n_peaks 个峰的中心、强度与半高全宽。"""  # 函数文档字符串
    if not isinstance(spectrum, Spectrum):  # 检查输入类型
        raise ValidationError("spectrum 必须为 Spectrum 实例")  # 抛出类型异常
    if n_peaks < 1 or n_peaks > 10:  # 检查峰数范围
        raise ValidationError("n_peaks 须在 [1, 10] 内")  # 抛出峰数异常
    if shape not in _SHAPES:  # 检查线型
        raise ValidationError(f"不支持的拟合线型: {shape!r}")  # 抛出线型异常
    if fwhm_guess <= 0:  # 检查初始宽度
        raise ValidationError("fwhm_guess 必须大于 0")  # 抛出宽度异常
    line = _SHAPES[shape]  # 选取线型函数
    x, y = spectrum.x, spectrum.y  # 提取横纵坐标

    def model(xs, *args):  # 定义多峰叠加模型
        """把扁平参数按每峰三个参数拆分为多峰叠加曲线。"""  # 内部函数文档字符串
        total = np.zeros_like(xs)  # 初始化总强度
        for i in range(0, len(args), 3):  # 按三参数一组遍历
            total += args[i + 1] * line(xs, args[i], abs(args[i + 2]))  # 叠加单峰并强制宽度为正
        return total  # 返回模型曲线

    detected = spectrum.find_peaks()  # 自动检测初始峰位
    p0: list[float] = []  # 初始化参数猜测列表
    span = float(x[-1] - x[0])  # 计算横轴跨度
    for i in range(n_peaks):  # 逐峰构造初始猜测
        if i < len(detected):  # 若检测峰足够
            center, amp = detected[i].position, detected[i].intensity  # 使用检测峰位与强度
        else:  # 否则等距布置初始峰
            center = x[0] + span * (i + 1) / (n_peaks + 1)  # 等距初始中心
            amp = float(np.max(y)) / n_peaks  # 均匀分配初始强度
        p0.extend([center, amp, fwhm_guess])  # 追加该峰三个初始参数
    lower = [x[0], -np.inf, 1e-6] * n_peaks  # 构造参数下界
    upper = [x[-1], np.inf, span * 2.0] * n_peaks  # 构造参数上界
    try:  # 尝试非线性拟合
        popt, _ = curve_fit(model, x, y, p0=p0, bounds=(lower, upper), maxfev=20000)  # 执行拟合
    except (RuntimeError, ValueError) as exc:  # 捕获拟合失败
        raise ConvergenceError(f"谱峰拟合未收敛: {exc}") from exc  # 抛出收敛异常
    y_hat = model(x, *popt)  # 计算拟合曲线
    ss_res = float(np.sum((y - y_hat) ** 2))  # 计算残差平方和
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))  # 计算总平方和
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0  # 计算决定系数
    params = [(float(popt[i]), float(popt[i + 1]), float(abs(popt[i + 2]))) for i in range(0, len(popt), 3)]  # 组装峰参数列表
    return FitResult(params, Spectrum(x.copy(), y_hat, spectrum.x_unit, spectrum.y_unit), r2)  # 返回拟合结果
