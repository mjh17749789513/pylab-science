"""核心层公开接口：常数、单位、校验、配置、后端注册与异常。"""  # 模块文档字符串

from .config import PylabConfig, get_config, option_context, register_option, reset_config, set_option  # 导入配置接口
from .constants import CAL_TO_J, CM1_TO_J, EV_TO_J, R, N_A, k_B, h, c, e, F, u, atm, bar  # 导入物理常数与能量换算系数
from .exceptions import (  # 导入分级异常类
    BackendNotFoundError, ConvergenceError, DataNotFoundError,  # 后端、收敛与数据异常
    DimensionalityError, PylabError, ValidationError,  # 量纲、基础与校验异常
)  # 导入结束
from .registry import available_backends, get_backend, is_available, register_backend, require_backend  # 导入后端注册表接口
from .units import Quantity, convert, dimensionality, to_si_value, unit_registry, use_pint  # 导入单位系统接口
from .uncertainty import Uncertainty, exp_uncertainty, log_uncertainty  # 导入不确定度传播接口
from .validate import as_array, as_float, require_nonnegative, require_positive, require_temperature  # 导入输入校验接口

__all__ = [  # 声明核心层公开导出列表
    "PylabConfig", "get_config", "set_option", "reset_config", "option_context", "register_option",  # 配置类与函数
    "R", "N_A", "k_B", "h", "c", "e", "F", "u", "atm", "bar", "CAL_TO_J", "CM1_TO_J", "EV_TO_J",  # 物理常数
    "PylabError", "ValidationError", "DimensionalityError", "BackendNotFoundError",  # 异常类
    "ConvergenceError", "DataNotFoundError",  # 收敛与数据异常
    "Quantity", "convert", "dimensionality", "to_si_value", "unit_registry", "use_pint",  # 单位系统
    "Uncertainty", "exp_uncertainty", "log_uncertainty",  # 不确定度传播
    "as_array", "as_float", "require_positive", "require_nonnegative", "require_temperature",  # 校验函数
    "available_backends", "is_available", "get_backend", "require_backend", "register_backend",  # 后端注册
]  # 导出列表结束
