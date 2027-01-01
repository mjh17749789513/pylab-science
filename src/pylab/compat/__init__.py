"""兼容层：为 matplotlib.pylab 迁移提供显式入口。"""  # 模块文档字符串

from .mpl_pylab import get_matplotlib_pylab  # 导入兼容入口函数

__all__ = ["get_matplotlib_pylab"]  # 公开导出列表
