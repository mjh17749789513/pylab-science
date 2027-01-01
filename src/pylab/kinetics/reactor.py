"""反应器 ODE 求解：多物种多反应质量作用动力学积分。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 用于数组计算
from scipy.integrate import solve_ivp  # 导入刚性/非刚性 ODE 求解器

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常
from ..core.validate import as_array, require_nonnegative, require_positive  # 导入校验函数

__all__ = ["Reaction", "ReactorResult", "solve_reactor"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变反应类
class Reaction:  # 基元反应定义
    """反应计量系数、速率常数与速率级数。"""  # 类文档字符串

    name: str  # 反应名称
    stoichiometry: dict[str, float]  # 计量系数（反应物为负，生成物为正）
    rate_constant: float  # 速率常数 k
    order: dict[str, float] | None = None  # 各物种反应级数，缺省用计量系数绝对值

    def rate(self, concentrations: dict[str, float]) -> float:  # 计算当前反应速率
        """按质量作用定律 r = k·∏ c_i^{n_i} 计算反应速率。"""  # 方法文档字符串
        orders = self.order if self.order is not None else {s: abs(v) for s, v in self.stoichiometry.items() if v < 0}  # 确定反应级数
        value = self.rate_constant  # 初始化速率为 k
        for species, n in orders.items():  # 遍历反应级数
            value *= max(concentrations[species], 0.0) ** n  # 乘以浓度幂次
        return float(value)  # 返回反应速率


@dataclass(frozen=True)  # 定义不可变反应结果类
class ReactorResult:  # 反应器积分结果
    """时间网格与各物种浓度时间序列。"""  # 类文档字符串

    t: np.ndarray  # 时间数组
    concentrations: dict[str, np.ndarray]  # 物种名到浓度数组的映射
    success: bool  # 求解是否成功
    message: str  # 求解器消息


def solve_reactor(species, reactions, y0, t_span, *, method: str = "RK45", rtol: float = 1e-6, atol: float = 1e-9, n_points: int = 100) -> ReactorResult:  # 积分反应器 ODE
    """对多物种多反应体系积分质量作用 ODE，返回浓度-时间曲线。"""  # 函数文档字符串
    species_list = list(species)  # 复制物种列表
    if not species_list or len(set(species_list)) != len(species_list):  # 检查物种非空且无重复
        raise ValidationError("species 必须非空且无重复")  # 抛出物种异常
    if not reactions:  # 检查反应非空
        raise ValidationError("reactions 不能为空")  # 抛出反应异常
    if not set(y0).issuperset(species_list):  # 检查初值覆盖全部物种
        raise ValidationError("y0 必须包含全部物种的初始浓度")  # 抛出初值异常
    for rxn in reactions:  # 逐反应校验
        if not isinstance(rxn, Reaction):  # 检查反应类型
            raise ValidationError("reactions 元素须为 Reaction 实例")  # 抛出类型异常
        if not set(rxn.stoichiometry).issubset(species_list):  # 检查计量物种已声明
            raise ValidationError(f"反应 {rxn.name!r} 含未声明物种")  # 抛出物种异常
        if rxn.rate_constant < 0:  # 检查速率常数非负
            raise ValidationError("速率常数不能为负")  # 抛出参数异常
        if rxn.order is not None and not set(rxn.order).issubset(species_list):  # 检查级数物种已声明
            raise ValidationError(f"反应 {rxn.name!r} 的级数含未声明物种")  # 抛出级数异常
    y_init = np.array([require_nonnegative(y0[s], f"y0[{s!r}]") for s in species_list], dtype=np.float64)  # 组装非负初值向量
    t0 = require_nonnegative(t_span[0], "t_span[0]")  # 校验起始时间
    t1 = require_positive(t_span[1], "t_span[1]")  # 校验终止时间
    if t1 <= t0:  # 检查终止时间大于起始时间
        raise ValidationError("t_span[1] 必须大于 t_span[0]")  # 抛出时间区间异常
    if rtol <= 0 or atol <= 0:  # 检查容差
        raise ValidationError("rtol 与 atol 必须为正数")  # 抛出容差异常
    if n_points < 2:  # 检查输出点数
        raise ValidationError("n_points 至少为 2")  # 抛出点数异常

    def rhs(_t, y):  # 定义 ODE 右端函数
        """按化学计量矩阵与反应速率组装 dc/dt。"""  # 内部函数文档字符串
        c = {s: max(float(y[i]), 0.0) for i, s in enumerate(species_list)}  # 构造当前浓度字典并截断负值
        dydt = np.zeros_like(y)  # 初始化导数向量
        for rxn in reactions:  # 遍历全部反应
            r = rxn.rate(c)  # 计算该反应速率
            for s, nu in rxn.stoichiometry.items():  # 遍历计量系数
                dydt[species_list.index(s)] += nu * r  # 累加物种浓度变化率
        return dydt  # 返回导数向量

    grid = np.linspace(t0, t1, n_points)  # 构造输出时间网格
    sol = solve_ivp(rhs, (t0, t1), y_init, t_eval=grid, method=method, rtol=rtol, atol=atol)  # 调用 SciPy ODE 求解器
    if not sol.success:  # 若求解失败
        raise ConvergenceError(f"反应器积分失败: {sol.message}")  # 抛出收敛异常
    conc = {s: np.maximum(sol.y[i], 0.0) for i, s in enumerate(species_list)}  # 截断数值负浓度并组装字典
    return ReactorResult(sol.t, conc, True, sol.message)  # 返回结果对象
