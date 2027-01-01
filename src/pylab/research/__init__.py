"""领域研究子包：提供面向具体物质（如 H₂O）的专项研究能力。"""  # 模块文档字符串

from . import h2o, h2o_validation, materials, substance_validation  # 导入专项研究、通用材料模型与多物质验证模块
from .h2o import (  # 导入 H₂O 模块公开符号
    H2O_CRITICAL_POINT, H2O_DENSITY_MAX_T, H2O_IR_PEAKS, H2O_MELTING_POINT,  # 特征常数
    H2O_MOLAR_MASS, H2O_NORMAL_BOILING_POINT, H2O_TRIPLE_POINT,  # 特征常数
    H2OStudyResult, WaterIonization, WaterProperties,  # 结果数据类
    eos_comparison, enthalpy_of_vaporization, formation_thermodynamics,  # 计算函数
    ionization, ir_spectrum, liquid_properties, saturation_curve,  # 计算函数
    saturation_pressure, study, validate_temperature,  # 计算函数
)  # 导入结束

__all__ = [  # 声明公开导出列表
    "h2o", "h2o_validation", "materials", "substance_validation",  # 研究子模块
    "H2O_MOLAR_MASS", "H2O_TRIPLE_POINT", "H2O_CRITICAL_POINT",  # 模块与常数
    "H2O_NORMAL_BOILING_POINT", "H2O_MELTING_POINT", "H2O_DENSITY_MAX_T", "H2O_IR_PEAKS",  # 常数与峰表
    "WaterProperties", "WaterIonization", "H2OStudyResult",  # 结果类型
    "validate_temperature", "saturation_pressure", "enthalpy_of_vaporization",  # 函数
    "saturation_curve", "liquid_properties", "ionization", "formation_thermodynamics",  # 函数
    "eos_comparison", "ir_spectrum", "study",  # 函数
]  # 导出列表结束
