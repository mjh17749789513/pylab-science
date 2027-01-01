"""内置参考数据集与查询接口。"""  # 模块文档字符串

from .reference import ANTOINE_COEFFICIENTS, ELEMENTS, IR_GROUPS, STANDARD_THERMO, get_antoine, get_element, get_thermo, register_species  # 导入数据与查询函数

__all__ = ["ELEMENTS", "ANTOINE_COEFFICIENTS", "STANDARD_THERMO", "IR_GROUPS", "get_element", "get_antoine", "get_thermo", "register_species"]  # 公开导出列表
