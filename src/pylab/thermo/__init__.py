"""热力学与物性子包：状态方程、热化学、相平衡与物性估算。"""  # 模块文档字符串

from ..data.reference import register_species  # 导入自定义物种注册接口
from .gas import compressibility_factor, ideal_gas_pressure, ideal_gas_volume, peng_robinson_pressure, van_der_waals_pressure  # 导入气体状态方程
from .phase import antoine_metadata, antoine_vapor_pressure, boiling_point_antoine, clausius_clapeyron, vapor_pressure  # 导入相平衡函数
from .properties import ideal_gas_density, reduced_properties, van_der_waals_constants  # 导入物性估算函数
from .thermochemistry import ReactionResult, enthalpy_change, entropy_change, equilibrium_constant_from_gibbs, gibbs_energy, reaction_thermochemistry  # 导入热化学函数

__all__ = [  # 声明公开导出列表
    "ideal_gas_pressure", "ideal_gas_volume", "compressibility_factor",  # 理想气体
    "van_der_waals_pressure", "peng_robinson_pressure",  # 真实气体
    "gibbs_energy", "enthalpy_change", "entropy_change", "ReactionResult",  # 热化学量
    "reaction_thermochemistry", "equilibrium_constant_from_gibbs", "clausius_clapeyron",  # 反应与相变
    "antoine_vapor_pressure", "vapor_pressure", "boiling_point_antoine", "antoine_metadata",  # 蒸气压
    "van_der_waals_constants", "reduced_properties", "ideal_gas_density",  # 物性估算
    "register_species",  # 自定义物种注册
]  # 导出列表结束
