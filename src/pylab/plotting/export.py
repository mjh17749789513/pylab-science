"""图形导出：统一高分辨率位图与矢量图保存。"""  # 模块文档字符串

from pathlib import Path  # 导入路径类

from matplotlib.figure import Figure  # 导入 Figure 类型
import matplotlib.pyplot as plt  # 导入 pyplot 用于从 Axes 获取 Figure

from ..core.exceptions import ValidationError  # 导入参数校验异常

__all__ = ["save_figure"]  # 公开导出列表


def save_figure(fig_or_ax, path: str | Path, *, dpi: int = 300, transparent: bool = False, bbox_inches: str = "tight") -> Path:  # 保存图形文件
    """接受 Figure 或 Axes，按指定 DPI 导出为 PNG/PDF/SVG 等格式，并自动创建父目录。"""  # 函数文档字符串
    if dpi <= 0:  # 检查分辨率
        raise ValidationError("dpi 必须为正整数")  # 抛出参数异常
    if isinstance(fig_or_ax, Figure):  # 若传入 Figure
        fig = fig_or_ax  # 直接使用
    elif hasattr(fig_or_ax, "figure"):  # 若传入 Axes
        fig = fig_or_ax.figure  # 提取所属 Figure
    else:  # 其他类型非法
        raise ValidationError("save_figure 需要 Figure 或 Axes 对象")  # 抛出类型异常
    target = Path(path)  # 转换为路径对象
    target.parent.mkdir(parents=True, exist_ok=True)  # 自动创建缺失的父目录
    fig.savefig(target, dpi=dpi, transparent=transparent, bbox_inches=bbox_inches)  # 保存图形
    plt.close(fig)  # 关闭图形释放内存
    return target  # 返回输出路径
