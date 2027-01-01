"""化学平衡与酸碱滴定：反应进度求解与 pH 曲线计算。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 用于数组运算
from scipy.optimize import brentq  # 导入区间二分求根函数

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常
from ..core.validate import require_nonnegative, require_positive  # 导入校验函数

__all__ = ["EquilibriumResult", "TitrationResult", "reaction_quotient", "solve_equilibrium", "titration_curve"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变平衡结果类
class EquilibriumResult:  # 化学平衡求解结果
    """平衡反应进度、平衡浓度与反应商。"""  # 类文档字符串

    xi: float  # 平衡反应进度(mol/L)
    concentrations: dict[str, float]  # 各物种平衡浓度
    Q: float  # 平衡时反应商


@dataclass(frozen=True)  # 定义不可变滴定结果类
class TitrationResult:  # 滴定曲线结果
    """滴定剂加入体积、pH 序列与等当点体积。"""  # 类文档字符串

    V_added: np.ndarray  # 滴定剂体积数组(L)
    pH: np.ndarray  # 对应 pH 数组
    equivalence_volume: float  # 等当点体积(L)


def reaction_quotient(concentrations: dict[str, float], stoichiometry: dict[str, float]) -> float:  # 计算反应商
    """按 Q = ∏ c_i^{ν_i} 计算反应商（生成物 ν>0，反应物 ν<0）。"""  # 函数文档字符串
    if not stoichiometry:  # 检查计量字典非空
        raise ValidationError("stoichiometry 不能为空")  # 抛出参数异常
    q = 1.0  # 初始化反应商
    for species, nu in stoichiometry.items():  # 遍历物种
        if species not in concentrations:  # 检查浓度已提供
            raise ValidationError(f"缺少物种 {species!r} 的浓度")  # 抛出缺失异常
        c = require_nonnegative(concentrations[species], f"concentrations[{species!r}]")  # 校验浓度非负
        if c == 0 and nu < 0:  # 反应物浓度为零且为分母
            raise ValidationError(f"反应物 {species!r} 浓度为零，反应商未定义")  # 抛出退化异常
        q *= c ** nu  # 累乘浓度幂次
    return float(q)  # 返回反应商


def solve_equilibrium(K: float, stoichiometry: dict[str, float], c0: dict[str, float]) -> EquilibriumResult:  # 求解化学平衡
    """由平衡常数 K、计量系数与初始浓度求平衡反应进度与浓度。"""  # 函数文档字符串
    k = require_positive(K, "K")  # 校验平衡常数
    if not stoichiometry or not set(c0).issuperset(stoichiometry):  # 检查计量与初值完整
        raise ValidationError("c0 必须覆盖 stoichiometry 中的全部物种")  # 抛出参数异常
    lo, hi = -np.inf, np.inf  # 初始化可行反应进度区间
    for species, nu in stoichiometry.items():  # 逐物种推导非负浓度约束
        init = require_nonnegative(c0[species], f"c0[{species!r}]")  # 校验初始浓度
        if nu > 0:  # 生成物约束给出下界
            lo = max(lo, -init / nu)  # 更新下界
        elif nu < 0:  # 反应物约束给出上界
            hi = min(hi, init / (-nu))  # 更新上界
    if lo >= hi:  # 检查可行区间非空
        raise ValidationError("反应进度可行区间为空")  # 抛出无解异常
    margin = 1e-12 * max(1.0, abs(lo), abs(hi))  # 计算端点内缩量避免零浓度
    a, b = lo + margin, hi - margin  # 得到开区间端点

    def f(xi):  # 定义平衡方程残差
        """返回 Q(xi) - K 的残差。"""  # 内部函数文档字符串
        conc = {s: c0[s] + nu * xi for s, nu in stoichiometry.items()}  # 计算当前反应进度下的浓度
        return reaction_quotient(conc, stoichiometry) - k  # 返回反应商与 K 的差

    fa, fb = f(a), f(b)  # 计算两端残差
    if fa * fb > 0:  # 若两端同号则区间内无根
        raise ConvergenceError("平衡方程在可行区间内无解，请检查 K 与初始浓度")  # 抛出收敛异常
    xi = float(brentq(f, a, b, xtol=1e-12))  # 用二分法求平衡反应进度
    conc = {s: max(c0[s] + nu * xi, 0.0) for s, nu in stoichiometry.items()}  # 计算平衡浓度
    return EquilibriumResult(xi, conc, reaction_quotient(conc, stoichiometry))  # 返回结果对象


def titration_curve(Ka, C_acid, V_acid, C_base, *, V_max=None, n_points: int = 100) -> TitrationResult:  # 计算弱酸滴定曲线
    """计算强碱滴定一元弱酸的 pH 随滴定剂体积变化曲线。"""  # 函数文档字符串
    ka = require_positive(Ka, "Ka")  # 校验酸解离常数
    ca = require_positive(C_acid, "C_acid", unit="mol/L")  # 校验酸浓度
    va = require_positive(V_acid, "V_acid", unit="L")  # 校验酸体积
    cb = require_positive(C_base, "C_base", unit="mol/L")  # 校验碱浓度
    if n_points < 3:  # 检查采样点数
        raise ValidationError("n_points 至少为 3")  # 抛出点数异常
    v_eq = ca * va / cb  # 计算等当点体积
    v_end = 2.0 * v_eq if V_max is None else require_positive(V_max, "V_max", unit="L")  # 确定滴定终点体积
    if v_end <= 0:  # 检查终点体积
        raise ValidationError("V_max 必须大于 0")  # 抛出体积异常
    n_acid = ca * va  # 计算酸的初始物质的量
    pka = -np.log10(ka)  # 计算 pKa
    kb = 1.0e-14 / ka  # 计算共轭碱解离常数
    volumes = np.linspace(0.0, v_end, n_points)  # 构造滴定体积网格
    ph = np.zeros_like(volumes)  # 初始化 pH 数组
    for i, vb in enumerate(volumes):  # 逐点计算 pH
        n_oh = cb * vb  # 计算已加入 OH- 物质的量
        total_v = va + vb  # 计算总体积
        if n_oh <= 0:  # 初始弱酸溶液
            h_plus = (-ka + np.sqrt(ka ** 2 + 4.0 * ka * ca)) / 2.0  # 求弱酸电离氢离子浓度
            ph[i] = -np.log10(h_plus)  # 计算 pH
        elif n_oh < n_acid:  # 等当点前的缓冲体系
            ph[i] = pka + np.log10(n_oh / (n_acid - n_oh))  # Henderson-Hasselbalch 方程
        elif np.isclose(n_oh, n_acid, rtol=1e-12):  # 等当点处
            c_salt = n_acid / total_v  # 计算盐浓度
            oh = (-kb + np.sqrt(kb ** 2 + 4.0 * kb * c_salt)) / 2.0  # 求水解 OH- 浓度
            ph[i] = 14.0 + np.log10(oh)  # 计算 pH
        else:  # 等当点后过量强碱
            oh = (n_oh - n_acid) / total_v  # 计算过量 OH- 浓度
            ph[i] = 14.0 + np.log10(oh)  # 计算 pH
    return TitrationResult(volumes, ph, v_eq)  # 返回结果对象
