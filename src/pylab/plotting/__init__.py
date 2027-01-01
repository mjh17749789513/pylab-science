"""可视化与出版级绘图子包。"""  # 模块文档字符串

from .export import save_figure  # 导入导出函数
from .plots import plot_kinetics, plot_phase_curve, plot_reaction_energy, plot_spectrum, plot_titration  # 导入领域绘图函数
from .style import STYLES, get_style, set_style  # 导入样式管理

__all__ = [  # 声明公开导出列表
    "STYLES", "set_style", "get_style", "save_figure",  # 样式与导出
    "plot_spectrum", "plot_kinetics", "plot_titration", "plot_phase_curve", "plot_reaction_energy",  # 绘图函数
]  # 导出列表结束
