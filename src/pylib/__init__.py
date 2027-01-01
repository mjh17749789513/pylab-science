"""pylib：pylab-science 的兼容导入别名，统一暴露 CSV、JSON、Matplotlib 产物集成能力。"""  # 模块文档字符串

import pylab_science as _impl  # 导入规范实现包以复用全部公共 API

__version__ = _impl.__version__  # 转发版本号
cli_main = _impl.cli_main  # 转发命令行入口函数
artifacts = _impl.io.artifacts  # 暴露产物集成子模块为顶层便捷入口

for _name in _impl.__all__:  # 遍历规范入口公开导出列表
    globals()[_name] = getattr(_impl, _name)  # 将符号转发到 pylib 命名空间

__all__ = list(_impl.__all__) + ["artifacts"]  # 转发公开导出列表并追加产物子模块
