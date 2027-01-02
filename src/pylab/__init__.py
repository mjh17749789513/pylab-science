"""pylab：集成 NumPy、SciPy、Matplotlib 与物理化学生态的第三方科学计算库。"""  # 模块文档字符串

__version__ = "0.8.0"  # 包版本号（置顶以避免 cli 子模块导入时发生循环引用）

from . import adapters, calculus, cli, compat, core, data, echem, econometrics, io, kinetics, linalg, materials, ode, optimize, pde, plotting, research, signal, special, spectroscopy, structbio, structure, sysbio, thermo  # 导入全部子包命名空间
from .core import (  # 导入核心层受控符号
    BackendNotFoundError, ConvergenceError, DataNotFoundError, DimensionalityError,  # 异常类
    PylabError, Quantity, Uncertainty, ValidationError, exp_uncertainty, log_uncertainty,  # 基础类型与配置
    option_context, set_option,  # 全局配置接口
)  # 核心层导入结束

__all__ = [  # 声明顶层受控导出列表，不批量导出 matplotlib 绘图函数
    "__version__", "adapters", "calculus", "cli", "compat", "core", "data", "echem", "econometrics",  # 版本与子包
    "io", "kinetics", "linalg", "materials", "ode", "optimize", "pde", "plotting",  # 领域与数值子包
    "research", "signal", "special", "spectroscopy", "structbio", "structure", "sysbio", "thermo",  # 其余子包
    "PylabError", "ValidationError", "DimensionalityError", "BackendNotFoundError",  # 异常
    "ConvergenceError", "DataNotFoundError", "Quantity", "Uncertainty", "set_option", "option_context",  # 核心工具
    "exp_uncertainty", "log_uncertainty",  # 不确定度传播函数
]  # 导出列表结束
