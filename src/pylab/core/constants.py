"""CODATA 2018 基本物理常数（SI 单位），直接取自 scipy.constants 保证一致。"""  # 模块文档字符串

from scipy import constants as _sp  # 导入 SciPy 常数模块以保证权威数值来源

__all__ = [  # 声明公开导出符号列表
    "R", "N_A", "k_B", "h", "hbar", "c", "e", "F", "u", "g0",  # 基本物理常数
    "epsilon_0", "mu_0", "sigma", "atm", "bar", "mmHg", "torr",  # 电磁与压力常数
    "CAL_TO_J", "KCAL_TO_J", "EV_TO_J", "CM1_TO_J", "AMU_TO_KG",  # 能量换算系数
]  # 导出列表结束

R = _sp.R  # 摩尔气体常数，单位 J/(mol·K)
N_A = _sp.N_A  # 阿伏伽德罗常数，单位 1/mol
k_B = _sp.k  # 玻尔兹曼常数，单位 J/K
h = _sp.h  # 普朗克常数，单位 J·s
hbar = _sp.hbar  # 约化普朗克常数，单位 J·s
c = _sp.c  # 真空光速，单位 m/s
e = _sp.e  # 基本电荷，单位 C
F = N_A * e  # 法拉第常数，由精确定义的 N_A 与 e 相乘得到，单位 C/mol
u = _sp.u  # 原子质量单位，单位 kg
g0 = _sp.g  # 标准重力加速度，单位 m/s^2
epsilon_0 = _sp.epsilon_0  # 真空介电常数，单位 F/m
mu_0 = _sp.mu_0  # 真空磁导率，单位 H/m
sigma = _sp.Stefan_Boltzmann  # 斯特藩-玻尔兹曼常数，单位 W/(m^2·K^4)
atm = _sp.atm  # 标准大气压，单位 Pa
bar = 1.0e5  # 巴，单位 Pa
mmHg = _sp.mmHg  # 毫米汞柱，单位 Pa
torr = _sp.torr  # 托，单位 Pa
CAL_TO_J = _sp.calorie  # 热化学卡换算为焦耳的系数
KCAL_TO_J = CAL_TO_J * 1000.0  # 千卡换算为焦耳的系数
EV_TO_J = _sp.electron_volt  # 电子伏换算为焦耳的系数
CM1_TO_J = h * c * 100.0  # 波数(cm^-1)换算为焦耳的系数（cm 转 m 需乘 100）
AMU_TO_KG = u  # 原子质量单位换算为千克的系数
