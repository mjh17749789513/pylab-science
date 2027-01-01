"""规范导入入口：规避环境中旧版 pylab.py 对同名包的遮蔽。"""  # 模块文档字符串

import sys as _sys  # 导入系统路径模块
from pathlib import Path as _Path  # 导入路径类

_SRC = str(_Path(__file__).resolve().parent.parent)  # 定位源码根目录 src
if _SRC in _sys.path:  # 若 src 已在搜索路径中但位置靠后
    _sys.path.remove(_SRC)  # 先移除旧位置
_sys.path.insert(0, _SRC)  # 始终将 src 置于最前以优先于旧版 pylab.py

def _from_this_distribution(mod):  # 判断导入的 pylab 是否来自本发行版
    """校验模块真实路径位于本发行版的 src 目录内，防止被同名旧包遮蔽。"""
    file = getattr(mod, "__file__", None)  # 取模块文件路径
    return bool(file) and _Path(file).resolve().is_relative_to(_Path(_SRC).resolve())  # 路径归属判定


import pylab as _impl  # 导入真正的 pylab 实现包
if not hasattr(_impl, "thermo") or not _from_this_distribution(_impl):  # 命中旧版兼容文件或外部同名 pylab 包
    _sys.modules.pop("pylab", None)  # 清除旧模块缓存
    import pylab as _impl  # 重新导入正确的 pylab 包
if not _from_this_distribution(_impl):  # 仍非本发行版实现（环境严重污染）
    raise ImportError(  # 给出可诊断的遮蔽提示，避免静默运行旧版实现
        f"pylab_science 无法加载自带的 pylab 实现包：当前命中 {getattr(_impl, '__file__', None)!r}，"
        f"期望位于 {_SRC!r} 下；请检查 site-packages 中是否存在旧版 pylab 残留"
    )

__version__ = _impl.__version__  # 转发版本号
cli_main = _impl.cli.main  # 转发命令行入口函数

for _name in _impl.__all__:  # 遍历实现包公开导出列表
    globals()[_name] = getattr(_impl, _name)  # 将符号转发到规范命名空间

__all__ = list(_impl.__all__)  # 转发公开导出列表
