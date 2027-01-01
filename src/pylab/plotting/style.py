"""出版级绘图样式预设：通过 Matplotlib rcParams 统一字体、线宽与配色。"""  # 模块文档字符串

import matplotlib.pyplot as plt  # 导入 Matplotlib pyplot 接口

from ..core.exceptions import ValidationError  # 导入参数校验异常

__all__ = ["STYLES", "get_style", "set_style"]  # 公开导出列表

STYLES: dict[str, dict[str, object]] = {  # 预定义样式字典
    "publication": {"font.size": 9, "axes.labelsize": 10, "axes.titlesize": 11, "legend.fontsize": 8, "lines.linewidth": 1.5, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150},  # 双栏论文样式
    "presentation": {"font.size": 13, "axes.labelsize": 15, "axes.titlesize": 17, "legend.fontsize": 12, "lines.linewidth": 2.4, "axes.grid": True, "grid.alpha": 0.35, "figure.dpi": 120},  # 演示文稿样式
    "dark": {"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 12, "legend.fontsize": 9, "lines.linewidth": 1.6, "axes.grid": True, "grid.alpha": 0.25, "figure.facecolor": "#1A202C", "axes.facecolor": "#2D3748", "text.color": "#F7FAFC", "axes.labelcolor": "#F7FAFC", "xtick.color": "#E2E8F0", "ytick.color": "#E2E8F0"},  # 深色背景样式
    "default": {"font.size": 10, "axes.labelsize": 10, "axes.titlesize": 12, "legend.fontsize": 9, "lines.linewidth": 1.5, "axes.grid": False, "figure.dpi": 100},  # 标准默认样式
}  # 样式字典结束


def set_style(name: str) -> None:  # 应用绘图样式
    """应用指定样式预设到 Matplotlib 全局配置。"""  # 函数文档字符串
    if name not in STYLES:  # 检查样式名是否存在
        raise ValidationError(f"未知绘图样式: {name!r}，可选 {list(STYLES)}")  # 抛出样式异常
    plt.rcParams.update(STYLES[name])  # 批量更新 rcParams


def get_style() -> dict[str, object]:  # 返回样式预设表副本
    """返回全部可用样式预设的字典副本。"""  # 函数文档字符串
    return {k: dict(v) for k, v in STYLES.items()}  # 返回深一层副本
