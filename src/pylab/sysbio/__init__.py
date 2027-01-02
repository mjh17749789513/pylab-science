"""系统生物学子包：代谢网络建模、通量平衡分析（FBA）、反应敲除与通量变异性分析。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

import numpy as np  # 导入 NumPy 数值内核
from scipy.optimize import linprog as _sp_linprog  # 导入 SciPy 线性规划

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常

__all__ = ["MetabolicModel", "FBAResult", "fba", "knockout", "flux_variability"]  # 公开导出列表

_FLUX_INF = 1000.0  # 通量缺省上界（无量纲，cobrapy 惯例）


class MetabolicModel:  # 代谢网络模型类（不可变）
    """化学计量矩阵形式的代谢网络模型。

    由代谢物列表与反应字典构建 S 矩阵（m×n，行=代谢物，列=反应），
    每个反应给出化学计量系数字典与通量上下界（lb/ub）。

    示例:
        >>> model = MetabolicModel(
        ...     ["A", "B", "X"],
        ...     {"EX_A": {"stoich": {"A": -1}, "lb": -10, "ub": 0},
        ...      "v1": {"stoich": {"A": -1, "B": 1}},
        ...      "BIOMASS": {"stoich": {"B": -1, "X": 1}},
        ...      "EX_X": {"stoich": {"X": -1}, "lb": 0}})
        >>> model.shape
        (3, 4)
    """  # 类文档字符串

    __slots__ = ("metabolites", "reactions", "S", "lower_bounds", "upper_bounds")  # 限定字段集合

    def __init__(self, metabolites, reactions):  # 构造代谢模型
        mets = [str(m) for m in metabolites]  # 代谢物名列表
        if not mets or len(set(mets)) != len(mets):  # 非空且不重复
            raise ValidationError("metabolites 必须为非空且无重复的代谢物名列表")  # 抛出内容异常
        if not isinstance(reactions, dict) or not reactions:  # 反应表非空字典
            raise ValidationError("reactions 必须为非空的反应定义字典")  # 抛出内容异常
        m = len(mets)  # 代谢物数
        names = list(reactions.keys())  # 反应名列表
        n = len(names)  # 反应数
        S = np.zeros((m, n))  # 化学计量矩阵
        lb = np.zeros(n)  # 下界
        ub = np.full(n, _FLUX_INF)  # 上界
        for j, (rname, spec) in enumerate(reactions.items()):  # 逐反应
            if not isinstance(spec, dict):  # 反应定义为字典
                raise ValidationError(f"反应 {rname!r} 的定义必须为字典，实际为 {type(spec).__name__}")  # 抛出类型异常
            stoich = spec.get("stoich", spec.get("stoichiometry"))  # 化学计量字段
            if not isinstance(stoich, dict) or not stoich:  # 化学计量非空
                raise ValidationError(f"反应 {rname!r} 缺少非空 stoich 字典（如 {{'glc': -1, 'g6p': 1}}）")  # 抛出内容异常
            for met, coef in stoich.items():  # 逐化学计量项
                met = str(met)  # 代谢物名
                if met not in mets:  # 必须在代谢物表中
                    raise ValidationError(f"反应 {rname!r} 引用了未声明的代谢物 {met!r}")  # 抛出引用异常
                c = float(coef)  # 系数
                if c == 0.0:  # 零系数无意义
                    raise ValidationError(f"反应 {rname!r} 中代谢物 {met!r} 的系数为 0")  # 抛出数值异常
                S[mets.index(met), j] = c  # 写入 S 矩阵（底物为负、产物为正）
            lo = float(spec.get("lb", 0.0))  # 通量下界
            up = float(spec.get("ub", _FLUX_INF))  # 通量上界
            if lo > up:  # 界序校验
                raise ValidationError(f"反应 {rname!r} 的下界 {lo} 大于上界 {up}")  # 抛出界序异常
            lb[j], ub[j] = lo, up  # 写入界
        object.__setattr__(self, "metabolites", tuple(mets))  # 代谢物元组
        object.__setattr__(self, "reactions", tuple(names))  # 反应名元组
        object.__setattr__(self, "S", S)  # S 矩阵
        object.__setattr__(self, "lower_bounds", lb)  # 下界向量
        object.__setattr__(self, "upper_bounds", ub)  # 上界向量

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("MetabolicModel 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return f"MetabolicModel({len(self.metabolites)} metabolites × {len(self.reactions)} reactions)"  # 摘要输出

    @property
    def shape(self) -> tuple:  # 模型规模
        """返回 (代谢物数, 反应数)。"""  # 属性文档字符串
        return self.S.shape  # S 矩阵形状

    def reaction_index(self, name) -> int:  # 反应索引
        """返回反应名在模型中的列索引，未知反应抛 ValidationError。"""  # 方法文档字符串
        name = str(name)  # 统一类型
        if name not in self.reactions:  # 未知反应
            raise ValidationError(f"未知反应 {name!r}，可选 {list(self.reactions)}")  # 抛出引用异常
        return self.reactions.index(name)  # 列索引

    def with_bounds(self, name, lb=None, ub=None) -> "MetabolicModel":  # 派生界修改模型
        """返回修改某一反应通量界后的新模型（原模型保持不变）。"""  # 方法文档字符串
        j = self.reaction_index(name)  # 反应索引
        new_lb = self.lower_bounds.copy()  # 复制下界
        new_ub = self.upper_bounds.copy()  # 复制上界
        if lb is not None:  # 修改下界
            new_lb[j] = float(lb)  # 写入
        if ub is not None:  # 修改上界
            new_ub[j] = float(ub)  # 写入
        if np.any(new_lb > new_ub):  # 界序校验
            raise ValidationError(f"反应 {name!r} 修改后的界序非法：lb={new_lb[j]} > ub={new_ub[j]}")  # 抛出界序异常
        model = MetabolicModel.__new__(MetabolicModel)  # 直接实例化避免重复校验
        object.__setattr__(model, "metabolites", self.metabolites)  # 复用代谢物
        object.__setattr__(model, "reactions", self.reactions)  # 复用反应名
        object.__setattr__(model, "S", self.S.copy())  # 复制 S
        object.__setattr__(model, "lower_bounds", new_lb)  # 新下界
        object.__setattr__(model, "upper_bounds", new_ub)  # 新上界
        return model  # 返回派生模型


class FBAResult:  # FBA 结果类（不可变）
    """通量平衡分析结果：目标值、通量分布、活性反应与求解状态。"""  # 类文档字符串

    __slots__ = ("objective_value", "fluxes", "reaction_names", "active_reactions", "status", "success", "direction")  # 限定字段集合

    def __init__(self, objective_value, fluxes, reaction_names, status, direction):  # 构造结果
        arr = np.asarray(fluxes, dtype=np.float64)  # 通量数组化
        if arr.ndim != 1 or not np.all(np.isfinite(arr)):  # 必须为有限一维
            raise ValidationError("fluxes 必须为有限一维数组")  # 抛出校验异常
        names = tuple(str(x) for x in reaction_names)  # 反应名元组
        if len(names) != arr.size:  # 名字数量必须一致
            raise ValidationError(f"反应名数量 ({len(names)}) 与通量个数 ({arr.size}) 不一致")  # 抛出一致性异常
        object.__setattr__(self, "objective_value", float(objective_value))  # 目标函数值
        object.__setattr__(self, "fluxes", arr)  # 通量分布
        object.__setattr__(self, "reaction_names", names)  # 反应名表
        object.__setattr__(self, "active_reactions", tuple(names[k] for k in range(arr.size) if abs(arr[k]) > 1e-9))  # 活性反应
        object.__setattr__(self, "status", str(status))  # 求解器状态
        object.__setattr__(self, "success", True)  # 求解成功才构造
        object.__setattr__(self, "direction", str(direction))  # 优化方向

    def __setattr__(self, name, value):  # 禁止修改字段
        raise AttributeError("FBAResult 为不可变对象")  # 抛出属性异常

    def __repr__(self) -> str:  # 开发者友好表示
        return (f"FBAResult(objective={self.objective_value:.4f}, success={self.success}, "  # 摘要目标值
                f"direction='{self.direction}')")  # 摘要方向

    def flux(self, reaction) -> float:  # 单反应通量
        """返回指定反应的最优通量，未知反应抛 ValidationError。"""  # 方法文档字符串
        reaction = str(reaction)  # 统一类型
        if reaction not in self.reaction_names:  # 未知反应
            raise ValidationError(f"未知反应 {reaction!r}，可选 {list(self.reaction_names)}")  # 抛出引用异常
        return float(self.fluxes[self.reaction_names.index(reaction)])  # 按索引取通量

    def flux_table(self) -> dict:  # 通量表
        """返回 {反应名: 通量} 字典。"""  # 方法文档字符串
        return {name: float(self.fluxes[j]) for j, name in enumerate(self.reaction_names)}  # 组装表


def _solve_lp(c, model, direction, extra_ub=None, extra_b=None):  # LP 求解核心
    """以稳态约束 S v = 0 求解线性规划，可附加不等式约束 A_ub v ≤ b_ub。

    SciPy linprog 恒做最小化，max 方向通过目标取负实现，返回时还原符号。"""  # 函数文档字符串
    obj = c if direction == "min" else -c  # 统一为最小化
    kwargs = dict(A_eq=model.S, b_eq=np.zeros(model.S.shape[0]),  # 稳态等式约束
                  bounds=list(zip(model.lower_bounds, model.upper_bounds)), method="highs")  # 通量界
    if extra_ub is not None:  # 附加不等式约束
        kwargs["A_ub"] = extra_ub  # 约束矩阵
        kwargs["b_ub"] = extra_b  # 约束右端
    res = _sp_linprog(obj, **kwargs)  # HiGHS 求解
    if not res.success:  # 求解失败
        status_map = {2: "不可行（infeasible）", 3: "无界（unbounded）"}  # 常见状态码
        reason = status_map.get(res.status, str(res.message))  # 状态解释
        raise ConvergenceError(f"FBA 线性规划求解失败（{reason}），请检查模型与通量界")  # 抛出收敛异常
    value = float(res.fun) if direction == "min" else float(-res.fun)  # 还原优化方向
    return value, np.asarray(res.x, dtype=np.float64), str(res.message)  # 返回 (最优值, 通量, 消息)


def fba(model, objective, direction="max") -> FBAResult:  # 通量平衡分析
    """对代谢模型执行通量平衡分析（FBA）。

    在稳态假设（S·v = 0）与通量界约束下最大化/最小化目标反应通量。

    参数:
        model: MetabolicModel 代谢网络模型
        objective: 目标反应名（如生物质反应 "BIOMASS"）
        direction: "max"（默认）或 "min"
    """  # 函数文档字符串
    if not isinstance(model, MetabolicModel):  # 模型类型校验
        raise ValidationError(f"model 必须为 MetabolicModel 对象，实际为 {type(model).__name__}")  # 抛出类型异常
    if direction not in ("max", "min"):  # 方向校验
        raise ValidationError(f"direction 必须为 'max' 或 'min'，实际为 {direction!r}")  # 抛出校验异常
    j = model.reaction_index(objective)  # 目标反应索引
    c = np.zeros(model.shape[1])  # 目标向量
    c[j] = 1.0  # 单位系数
    value, fluxes, status = _solve_lp(c, model, direction)  # LP 求解
    return FBAResult(value, fluxes, model.reactions, status, direction)  # 构造结果


def knockout(model, reaction, objective, direction="max") -> FBAResult:  # 反应敲除分析
    """把指定反应通量界置零后重新做 FBA，用于反应/基因敲除的表型预测。

    目标值显著下降或求解不可行即提示敲除致死表型；原模型保持不变。"""  # 函数文档字符串
    if not isinstance(model, MetabolicModel):  # 模型类型校验
        raise ValidationError(f"model 必须为 MetabolicModel 对象，实际为 {type(model).__name__}")  # 抛出类型异常
    model_ko = model.with_bounds(reaction, lb=0.0, ub=0.0)  # 目标反应界置零（幂等）
    return fba(model_ko, objective, direction)  # 敲除后 FBA


def flux_variability(model, objective, fraction=0.9, direction="max") -> dict:  # 通量变异性分析
    """通量变异性分析（FVA）：在目标值保持在最优值一定比例内的约束下，
    逐反应求通量的最小/最大可达范围。

    direction="max" 时要求目标通量 ≥ optimum×fraction；
    direction="min" 时要求目标通量 ≤ optimum + (1−fraction)×|optimum|。

    返回 {反应名: (min_flux, max_flux)} 字典。"""  # 函数文档字符串
    if not isinstance(model, MetabolicModel):  # 模型类型校验
        raise ValidationError(f"model 必须为 MetabolicModel 对象，实际为 {type(model).__name__}")  # 抛出类型异常
    fraction = float(fraction)  # 比例参数
    if not 0.0 < fraction <= 1.0:  # 必须在 (0, 1] 内
        raise ValidationError(f"fraction 必须在 (0, 1] 内，实际为 {fraction}")  # 抛出范围异常
    if direction not in ("max", "min"):  # 方向校验
        raise ValidationError(f"direction 必须为 'max' 或 'min'，实际为 {direction!r}")  # 抛出校验异常
    n = model.shape[1]  # 反应数
    j = model.reaction_index(objective)  # 目标反应索引
    c0 = np.zeros(n)  # 初次优化目标
    c0[j] = 1.0  # 目标系数
    opt, _, _ = _solve_lp(c0, model, direction)  # 原始最优值
    if direction == "max":  # max 情形：目标通量 ≥ fraction·optimum
        threshold = opt * fraction  # 允许下限
        a_ub, b_ub = -c0.reshape(1, -1), np.array([-threshold])  # −c0·v ≤ −threshold
    else:  # min 情形：目标通量 ≤ optimum + (1−fraction)·|optimum|
        threshold = opt + (1.0 - fraction) * abs(opt)  # 允许上限
        a_ub, b_ub = c0.reshape(1, -1), np.array([threshold])  # c0·v ≤ threshold
    out = {}  # 结果字典
    bounds = list(zip(model.lower_bounds, model.upper_bounds))  # 通量界
    for k in range(n):  # 逐反应求范围
        ek = np.zeros(n)  # 单反应目标
        ek[k] = 1.0  # 单位系数
        pair = []  # 收集 (min, max)
        for maximize in (False, True):  # 先 min 后 max
            c = -ek if maximize else ek  # linprog 恒最小化：max 用负目标
            res = _sp_linprog(c, A_eq=model.S, b_eq=np.zeros(model.S.shape[0]),  # 稳态等式
                              A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")  # 目标阈值与界
            if not res.success:  # 该方向不可行
                pair.append(float("nan"))  # 填 NaN
            else:  # 求解成功
                pair.append(float(-res.fun) if maximize else float(res.fun))  # 还原真实极值
        out[model.reactions[k]] = (pair[0], pair[1])  # (min, max)
    return out  # 返回范围表
