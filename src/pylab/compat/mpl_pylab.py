"""matplotlib.pylab 兼容入口：显式隔离并提示迁移到 pyplot。"""  # 模块文档字符串

import warnings  # 导入警告模块

__all__ = ["get_matplotlib_pylab"]  # 公开导出列表


def get_matplotlib_pylab():  # 获取旧式 matplotlib.pylab 模块
    """返回 matplotlib.pylab 并发出弃用警告，用于迁移期过渡。"""  # 函数文档字符串
    warnings.warn("matplotlib.pylab 为旧式全局状态接口，建议改用 matplotlib.pyplot 与 pylab.plotting", DeprecationWarning, stacklevel=2)  # 发出弃用警告
    import matplotlib.pylab as mpl_pylab  # 延迟导入旧式绘图模块
    return mpl_pylab  # 返回模块供过渡期代码使用
