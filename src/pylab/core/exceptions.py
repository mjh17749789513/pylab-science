"""pylab 分级异常体系：所有公开异常均继承自 PylabError。"""  # 模块文档字符串


class PylabError(Exception):  # 定义 pylab 所有异常的公共基类
    """pylab 基础异常，便于上层统一捕获。"""  # 类文档字符串


class ValidationError(PylabError, ValueError):  # 定义输入参数不合法异常
    """参数非法、越界、空数组或含非有限值。"""  # 类文档字符串


class DimensionalityError(PylabError, ValueError):  # 定义量纲不匹配异常
    """单位未知或量纲不兼容，无法换算。"""  # 类文档字符串


class BackendNotFoundError(PylabError, ImportError):  # 定义可选后端缺失异常
    """请求的可选物理化学后端未安装或不可用。"""  # 类文档字符串


class ConvergenceError(PylabError, RuntimeError):  # 定义数值求解未收敛异常
    """迭代求解、拟合或相平衡计算未达到收敛判据。"""  # 类文档字符串


class DataNotFoundError(PylabError, KeyError):  # 定义内置数据缺失异常
    """内置参考数据集或外部数据文件中不存在目标条目。"""  # 类文档字符串
