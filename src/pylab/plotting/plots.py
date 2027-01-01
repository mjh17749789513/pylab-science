"""领域专用绘图函数：谱图、动力学、滴定、相曲线与反应能量图。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数值网格
import matplotlib.pyplot as plt  # 导入 Matplotlib pyplot

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..kinetics.equilibrium import TitrationResult  # 导入滴定结果类
from ..kinetics.reactor import ReactorResult  # 导入反应器结果类
from ..spectroscopy.spectrum import Spectrum  # 导入谱图类
from ..thermo.phase import vapor_pressure  # 导入蒸气压计算函数
from ..thermo.thermochemistry import ReactionResult  # 导入反应热力学结果类

__all__ = ["plot_spectrum", "plot_kinetics", "plot_titration", "plot_phase_curve", "plot_reaction_energy"]  # 公开导出列表


def _get_ax(ax):  # 解析可选坐标轴参数
    """若未提供 ax 则新建 Figure 与 Axes。"""  # 函数文档字符串
    return ax if ax is not None else plt.subplots()[1]  # 返回已有或新建坐标轴


def plot_spectrum(spectrum: Spectrum, ax=None, *, label: str | None = None, color: str | None = None, peak_labels: bool = False):  # 绘制谱图
    """绘制 Spectrum 曲线，可选标注检测到的峰位。"""  # 函数文档字符串
    if not isinstance(spectrum, Spectrum):  # 检查输入类型
        raise ValidationError("plot_spectrum 需要 Spectrum 实例")  # 抛出类型异常
    axes = _get_ax(ax)  # 获取坐标轴
    axes.plot(spectrum.x, spectrum.y, label=label, color=color)  # 绘制曲线
    if peak_labels:  # 若要求标注峰位
        for peak in spectrum.find_peaks():  # 遍历检测峰
            axes.annotate(f"{peak.position:.1f}", xy=(peak.position, peak.intensity), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8)  # 标注峰位坐标
    axes.set_xlabel(f"x ({spectrum.x_unit})")  # 设置横轴标签
    axes.set_ylabel(f"y ({spectrum.y_unit})")  # 设置纵轴标签
    if label:  # 若提供图例标签
        axes.legend()  # 显示图例
    return axes  # 返回坐标轴


def plot_kinetics(result: ReactorResult, species=None, ax=None):  # 绘制浓度-时间曲线
    """绘制反应器结果中指定物种的浓度随时间变化曲线。"""  # 函数文档字符串
    if not isinstance(result, ReactorResult):  # 检查输入类型
        raise ValidationError("plot_kinetics 需要 ReactorResult 实例")  # 抛出类型异常
    names = list(result.concentrations) if species is None else list(species)  # 确定待绘制物种
    for name in names:  # 遍历物种
        if name not in result.concentrations:  # 检查物种存在
            raise ValidationError(f"结果中不含物种: {name!r}")  # 抛出物种异常
    axes = _get_ax(ax)  # 获取坐标轴
    for name in names:  # 逐物种绘制
        axes.plot(result.t, result.concentrations[name], label=name)  # 绘制浓度曲线
    axes.set_xlabel("Time (s)")  # 设置横轴标签
    axes.set_ylabel("Concentration (mol/L)")  # 设置纵轴标签
    axes.legend()  # 显示图例
    return axes  # 返回坐标轴


def plot_titration(result: TitrationResult, ax=None):  # 绘制滴定曲线
    """绘制强碱滴定弱酸的 pH 曲线并标出等当点。"""  # 函数文档字符串
    if not isinstance(result, TitrationResult):  # 检查输入类型
        raise ValidationError("plot_titration 需要 TitrationResult 实例")  # 抛出类型异常
    axes = _get_ax(ax)  # 获取坐标轴
    axes.plot(result.V_added, result.pH, label="pH")  # 绘制 pH 曲线
    axes.axvline(result.equivalence_volume, linestyle="--", color="crimson", label="Equivalence point")  # 标注等当点竖线
    axes.set_xlabel("Base volume (L)")  # 设置横轴标签
    axes.set_ylabel("pH")  # 设置纵轴标签
    axes.legend()  # 显示图例
    return axes  # 返回坐标轴


def plot_phase_curve(name: str, T_range, ax=None, *, backend: str | None = None):  # 绘制蒸气压曲线
    """绘制指定物质在温度区间内的饱和蒸气压曲线（对数纵轴）。"""  # 函数文档字符串
    temps = np.asarray(T_range, dtype=np.float64)  # 转换温度数组
    if temps.ndim != 1 or temps.size < 2:  # 检查温度数组形状
        raise ValidationError("T_range 需要至少 2 个温度点")  # 抛出参数异常
    pressures = [float(vapor_pressure(name, t, backend=backend).magnitude) for t in temps]  # 逐点计算蒸气压
    axes = _get_ax(ax)  # 获取坐标轴
    axes.plot(temps, pressures, label=name)  # 绘制蒸气压曲线
    axes.set_yscale("log")  # 设置对数纵轴
    axes.set_xlabel("Temperature (K)")  # 设置横轴标签
    axes.set_ylabel("Vapor pressure (Pa)")  # 设置纵轴标签
    axes.legend()  # 显示图例
    return axes  # 返回坐标轴


def plot_reaction_energy(result: ReactionResult, ax=None):  # 绘制反应热力学柱状图
    """以柱状图对比反应焓、温度乘熵项与吉布斯自由能。"""  # 函数文档字符串
    if not isinstance(result, ReactionResult):  # 检查输入类型
        raise ValidationError("plot_reaction_energy 需要 ReactionResult 实例")  # 抛出类型异常
    axes = _get_ax(ax)  # 获取坐标轴
    labels = ["ΔH", "-TΔS", "ΔG"]  # 柱标签
    values = [result.delta_H / 1000.0, (result.delta_G - result.delta_H) / 1000.0, result.delta_G / 1000.0]  # 换算为 kJ/mol
    axes.bar(labels, values, color=["#2B6CB0", "#2C7A7B", "#C05621"])  # 绘制柱状图
    axes.set_ylabel("Energy (kJ/mol)")  # 设置纵轴标签
    axes.axhline(0, color="black", linewidth=0.8)  # 绘制零参考线
    return axes  # 返回坐标轴
