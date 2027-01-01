"""化学动力学与反应子包：速率律、反应器 ODE、平衡与滴定。"""  # 模块文档字符串

from .equilibrium import EquilibriumResult, TitrationResult, reaction_quotient, solve_equilibrium, titration_curve  # 导入平衡与滴定接口
from .rate import arrhenius_fit, arrhenius_rate, half_life, integrated_rate_law, rate_of_reaction  # 导入速率律接口
from .reactor import Reaction, ReactorResult, solve_reactor  # 导入反应器接口

__all__ = [  # 声明公开导出列表
    "arrhenius_rate", "arrhenius_fit", "rate_of_reaction", "integrated_rate_law", "half_life",  # 速率
    "Reaction", "ReactorResult", "solve_reactor",  # 反应器
    "EquilibriumResult", "TitrationResult", "reaction_quotient", "solve_equilibrium", "titration_curve",  # 平衡与滴定
]  # 导出列表结束
