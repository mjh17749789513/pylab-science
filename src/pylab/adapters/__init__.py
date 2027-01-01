"""可选后端适配器层：封装第三方物理化学库与优雅降级。"""  # 模块文档字符串

from .base import AdapterResult, BaseAdapter, find_backend_for_capability  # 导入适配器基类与能力发现
from .chemistry import ChempyAdapter, PeriodicTableAdapter, SmilesAdapter, ThermoPropertyAdapter  # 导入化学信息适配器
from .process import CanteraAdapter  # 导入反应机理适配器
from .quantum import ASEAdapter, PymatgenAdapter  # 导入原子结构与晶体适配器

__all__ = [  # 声明公开导出列表
    "AdapterResult", "BaseAdapter", "find_backend_for_capability",  # 基础协议
    "ChempyAdapter", "PeriodicTableAdapter", "ThermoPropertyAdapter", "SmilesAdapter",  # 化学与物性
    "ASEAdapter", "PymatgenAdapter", "CanteraAdapter",  # 结构与反应工程
]  # 导出列表结束
