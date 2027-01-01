"""反应器 ODE 求解：多物种多反应质量作用动力学积分。"""  # 模块文档字符串

import time  # 导入时间模块用于耗时统计
from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 用于数组计算
from scipy.integrate import solve_ivp  # 导入刚性/非刚性 ODE 求解器

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与校验异常
from ..core.validate import as_array, require_nonnegative, require_positive  # 导入校验函数

__all__ = ["Reaction", "ReactorResult", "solve_reactor"]  # 公开导出列表

_CLIP_WARN_RATIO = 0.05  # 右端截断频率告警阈值（截断调用占比超过 5% 时警告）


@dataclass(frozen=True)  # 定义不可变反应类
class Reaction:  # 基元反应定义
    """反应计量系数、速率常数与速率级数。

    速率约定（重要）：速率常数 k 对应**反应进度速率**
    r = k · ∏ c_i^{n_i}，各物种变化率为 dc_i/dt += ν_i · r（ν_i 为计量系数）。

    对 2A→C 型二级反应：若文献/教材给出的是**物种消耗速率**
    d[A]/dt = -k'·[A]²（即 k' 直接作为 A 的消耗系数），则此处应传
    ``rate_constant = k' / 2``。对速率级数与计量不一致的反应（如
    Robertson 基准中的 2B→C 项），可用计量 ``{"B": -1, "C": 1}`` 配
    ``order={"B": 2}`` 与文献 k 值直接表达。直接照搬文献 k 值而不核对
    口径，会构造出速率快一倍或含义完全不同的体系。

    注意：第 4 个位置参数是 ``order``（速率级数），**不是产物计量**。
    产物计量必须写在 ``stoichiometry``（正值），或用关键字
    ``products={"B": 1}`` 传入；若把产物计量误传到 ``order``，构造期会
    抛 :class:`ValidationError`，避免静默平线或发散结果。
    """  # 类文档字符串（含速率约定说明与第 4 参辨析）

    name: str  # 反应名称
    stoichiometry: dict[str, float]  # 计量系数（反应物为负，生成物为正）
    rate_constant: float  # 速率常数 k（反应进度速率口径，见类文档）
    order: dict[str, float] | None = None  # 各物种反应级数，缺省用计量系数绝对值
    products: dict[str, float] | None = None  # 可选产物计量（仅正数，合并进 stoichiometry）

    def __post_init__(self) -> None:  # 构造期校验（fail-fast）
        """在对象创建时立即校验结构性错误，避免静默错误结果。"""  # 方法文档字符串
        if self.products:  # 合并可选产物计量（便于按"反应物/产物"分栏书写）
            merged = dict(self.stoichiometry)  # 复制计量字典
            for sp, nu in self.products.items():  # 逐产物检查
                if not (isinstance(nu, (int, float)) and nu > 0):  # 产物计量须为正
                    raise ValidationError(f"反应 {self.name!r} 的 products 计量系数必须为正，{sp!r}={nu!r}")  # 抛出校验异常
                merged[sp] = merged.get(sp, 0.0) + float(nu)  # 累加产物计量（同物种可同时出现在两栏）
            object.__setattr__(self, "stoichiometry", merged)  # 冻结对象写回合并后的完整计量
        if not self.stoichiometry:  # 检查计量字典非空
            raise ValidationError(f"反应 {self.name!r} 的 stoichiometry 不能为空")  # 抛出异常
        if self.rate_constant < 0:  # 检查速率常数非负
            raise ValidationError(f"反应 {self.name!r} 的速率常数不能为负")  # 抛出异常
        if self.order is not None:  # 校验级数语义（0.6.6：拦截把产物计量误传第 4 参 order）
            reactants = {s for s, v in self.stoichiometry.items() if v < 0}  # 反应物集合
            order_species = set(self.order)  # 级数键集合
            if order_species and not (order_species & reactants):  # 级数键完全不含反应物（典型误传产物计量）
                example = dict(self.stoichiometry)  # 构造正确写法示例
                for sp in sorted(order_species):  # 将误传的键补为产物计量
                    example[sp] = example.get(sp, 0.0) + float(self.order[sp])
                suggested_products = {s: self.order[s] for s in sorted(order_species)}  # 给出 products 关键字写法
                raise ValidationError(  # 抛出可诊断异常，杜绝静默平线/发散
                    f"反应 {self.name!r} 的第 4 个参数 order={self.order!r} 未包含任何反应物物种，"
                    "疑似把产物化学计量误传到了 order（这会导致速率依赖产物浓度，出现恒初值平线或发散）。"
                    "正确写法：产物计量须写入 stoichiometry "
                    f"（如 {example!r}），或用关键字 products={suggested_products!r}；"
                    "order 仅用于指定速率级数（如 order={'A': 1}），零级反应请显式传 order={}"
                )  # 明确给出原因与修复写法
        if not any(v < 0 for v in self.stoichiometry.values()) and self.order is None:  # 无反应物且未显式声明级数
            raise ValidationError(  # 抛出校验异常（缺陷报告 0.6.4 #1：纯生成/湮灭反应静默退化为零级导致浓度无界增长）
                f"反应 {self.name!r} 无反应物（计量系数全为正，如纯生成/湮灭），"
                "速率级数无法由计量系数推断，静默按零级处理会导致浓度无界增长；"
                "若确为零级反应请显式传 order={}，否则请提供含反应物与级数的 order 字典"
            )  # 要求用户显式声明意图

    def rate(self, concentrations: dict[str, float]) -> float:  # 计算当前反应速率
        """按质量作用定律 r = k·∏ c_i^{n_i} 计算反应进度速率。"""  # 方法文档字符串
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
    message: str  # 求解器消息（含截断/耗时/守恒等附注信息）


def solve_reactor(species, reactions, y0, t_span, *, method: str = "RK45", rtol: float = 1e-6, atol: float | dict[str, float] = 1e-9, n_points: int = 100, max_step: float | None = None, max_steps: int | None = 1_000_000, clip_negative: bool = True) -> ReactorResult:  # 积分反应器 ODE
    """对多物种多反应体系积分质量作用 ODE，返回浓度-时间曲线。

    速率约定：``Reaction.rate_constant`` 为**反应进度速率**常数，即
    r = k·∏ c_i^{n_i}，物种变化率 = ν_i·r。对 2A→C 型反应，若文献给出
    d[A]/dt = -k'·[A]²，应传 ``k = k'/2``；速率级数与计量不一致时可用
    ``order`` 显式声明（详见 :class:`Reaction` 文档）。

    参数语义说明：

    - ``n_points`` **只控制输出时间网格的密度**（``np.linspace`` 的
      ``t_eval``），不影响积分精度；积分精度由 ``rtol`` / ``atol`` 与
      求解器内部自适应步长决定。增大 ``n_points`` 仅让曲线更平滑。
    - ``max_step``（可选）：限制求解器**内部**步长上限（传给
      ``solve_ivp`` 的 ``max_step``），默认 None 表示由求解器自适应。
    - ``max_steps``：右端函数调用次数上限（默认 100 万次），超过时抛出
      :class:`ConvergenceError`，避免非刚性求解器误用于刚性体系时表现为
      "永远跑不完"。刚性体系请改用 ``method="BDF"`` / ``"LSODA"`` /
      ``"Radau"``（快数个数量级），或显式调大/传 None 解除限制。
    - ``atol``：标量（全物种统一）或 **按物种字典** ``{"A": 1e-9, "B": 1e-12}``
      （必须覆盖全部物种）。注意 scipy 的 ``rtol``/``atol`` 为混合误差控制
      （有效容差 = max(rtol·|y|, atol)）：对量级远小于 ``atol`` 的物种，
      绝对容差将主导其有效精度——量级悬殊的体系（如中间体浓度在 1e-7
      量级、主物种在 1 量级）建议按物种设置 ``atol``，避免容差标尺无意中
      收紧/放宽个别物种导致步长与耗时异常。
    - ``clip_negative``（默认 True）：积分右端与输出结果中的负浓度均截断
      为 0（数值保险，正常体系下截断极少发生且不改变结果）。**已知风险**：
      数学上全负状态向量是截断右端的不动点（max(y,0)=0 ⟹ dc/dt=0），若
      隐式求解器的迭代点整体落入负卦限，可能收敛到全负伪解——该伪解在
      截断调用占比过高时会被自动检测并在 ``message`` 中告警；设为 False
      可关闭截断以诊断（负试探值属隐式求解器正常现象）。

    性能提示：速率常数跨多个数量级（如 0.04 与 3e7 共存）的体系属刚性
    体系，默认 ``method="RK45"`` 计算时间不可行，请使用 ``BDF`` /
    ``LSODA`` / ``Radau``；右端调用次数过多（message 附注）时优先按物种
    调整 ``atol`` 标尺而非盲目收紧 ``rtol``。
    """  # 函数文档字符串（含参数语义、伪解风险与性能提示）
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
        if rxn.order is not None and not set(rxn.order).issubset(species_list):  # 检查级数物种已声明
            raise ValidationError(f"反应 {rxn.name!r} 的级数含未声明物种")  # 抛出级数异常
    if max_step is not None and max_step <= 0:  # 检查 max_step 为正
        raise ValidationError("max_step 必须为正数或 None")  # 抛出参数异常
    if max_steps is not None and max_steps <= 0:  # 检查 max_steps 为正
        raise ValidationError("max_steps 必须为正整数或 None")  # 抛出参数异常
    if isinstance(atol, dict):  # 按物种绝对容差
        missing = [s for s in species_list if s not in atol]  # 缺失物种
        unknown = [s for s in atol if s not in species_list]  # 未知物种
        nonpos = [s for s, v in atol.items() if not (isinstance(v, (int, float)) and v > 0)]  # 非正值
        if missing or unknown or nonpos:  # 任一问题存在
            raise ValidationError(  # 抛出参数异常
                f"atol 字典必须以正数值覆盖全部物种：缺失={missing}，未知={unknown}，非正={nonpos}"
            )  # 给出完整诊断信息
        ivp_atol: float | np.ndarray = np.array([float(atol[s]) for s in species_list], dtype=np.float64)  # 组装按物种容差向量
    else:  # 标量容差
        if not (isinstance(atol, (int, float)) and atol > 0):  # 检查标量容差为正
            raise ValidationError("atol 必须为正数或按物种的正数字典")  # 抛出参数异常
        ivp_atol = float(atol)  # 直接透传标量
    if not (isinstance(rtol, (int, float)) and rtol > 0):  # 检查相对容差为正
        raise ValidationError("rtol 必须为正数")  # 抛出容差异常
    y_init = np.atleast_1d(np.array([require_nonnegative(y0[s], f"y0[{s!r}]") for s in species_list], dtype=np.float64))  # 组装非负初值向量（防御性升维，杜绝 0 维数组）
    t0 = require_nonnegative(t_span[0], "t_span[0]")  # 校验起始时间
    t1 = require_positive(t_span[1], "t_span[1]")  # 校验终止时间
    if t1 <= t0:  # 检查终止时间大于起始时间
        raise ValidationError("t_span[1] 必须大于 t_span[0]")  # 抛出时间区间异常
    if n_points < 2:  # 检查输出点数
        raise ValidationError("n_points 至少为 2")  # 抛出点数异常

    # ---- 预编译：整数索引映射，替代 rhs 内的字典构造与 list.index 查找 ----
    index_of = {s: i for i, s in enumerate(species_list)}  # 物种名到索引的映射（一次构建）
    compiled: list[tuple[float, tuple, tuple]] = []  # 编译后的反应列表
    for rxn in reactions:  # 逐反应编译
        orders = rxn.order if rxn.order is not None else {s: abs(v) for s, v in rxn.stoichiometry.items() if v < 0}  # 确定速率级数（与 rate() 一致）
        order_terms = tuple((index_of[s], float(n)) for s, n in orders.items())  # (物种索引, 级数) 序列
        stoich_terms = tuple((index_of[s], float(nu)) for s, nu in rxn.stoichiometry.items())  # (物种索引, 计量系数) 序列
        compiled.append((float(rxn.rate_constant), order_terms, stoich_terms))  # 存入编译结果

    eval_count = [0]  # 右端函数调用计数（列表包装以便闭包内修改）
    clip_count = [0]  # 右端负浓度截断事件计数

    def rhs(_t, y):  # 定义 ODE 右端函数（预编译版本，无字典构造与名称查找）
        """按编译好的整数索引序列组装 dc/dt。"""  # 内部函数文档字符串
        eval_count[0] += 1  # 累计调用次数
        raw_y = np.asarray(y, dtype=np.float64)  # 原始状态数组
        if raw_y.ndim == 0:  # 0 维状态（异常输入防御）：广播到物种数，杜绝索引崩溃
            y = np.full(len(species_list), float(raw_y), dtype=np.float64)  # 按物种数升维
        else:  # 正常 1 维状态
            y = np.atleast_1d(raw_y)  # 保证至少 1 维
        if max_steps is not None and eval_count[0] > max_steps:  # 超过步数上限
            raise ConvergenceError(  # 主动失败而非无限运行（缺陷报告 0.6.4 #2）
                f"右端函数调用次数超过 max_steps={max_steps}，疑似刚性体系被非刚性求解器（如 RK45）积分；"
                "请改用 method='BDF' / 'LSODA' / 'Radau'，或调大 max_steps"
            )  # 抛出收敛异常并给出求解器建议
        if not np.all(np.isfinite(y)):  # 试探状态含 NaN/inf（体系发散或速率常数设定不当）
            raise ConvergenceError(  # 包装为可诊断异常，避免 NaN 深入求解器 LU 分解抛裸 ValueError
                "右端函数收到非有限状态（NaN/inf）：体系可能发散，或速率常数/计量系数设定不当；"
                "请检查反应速率常数的口径（反应进度速率 vs 物种消耗速率）与数量级"
            )  # 抛出收敛异常
        if clip_negative:  # 截断模式（默认，数值保险）
            if (y < 0.0).any():  # 试探状态存在负分量
                clip_count[0] += int(np.count_nonzero(y < 0.0))  # 累计截断事件数（用于伪解启发式检测）
            c = np.maximum(y, 0.0)  # 数组级截断
        else:  # 诊断模式，保留原始数值
            c = y  # 直接使用原数组（允许隐式求解器的微小负试探值）
        dydt = np.zeros_like(y)  # 初始化导数向量
        for k_val, order_terms, stoich_terms in compiled:  # 遍历编译后的反应
            r = k_val  # 初始化速率为 k
            for idx, n in order_terms:  # 遍历级数项（整数索引）
                r *= c[idx] ** n  # 乘以浓度幂次
            for idx, nu in stoich_terms:  # 遍历计量项（整数索引）
                dydt[idx] += nu * r  # 累加物种浓度变化率
        if not np.all(np.isfinite(dydt)):  # 导数含 NaN/inf（如巨大试探值导致的溢出）
            raise ConvergenceError(  # 同样包装为可诊断异常
                "右端函数产生非有限导数（NaN/inf）：试探步长过大或体系刚性过强；"
                "请改用 method='BDF' / 'LSODA' / 'Radau' 并适当缩小 t_span 或减小速率常数数量级跨度"
            )  # 抛出收敛异常
        return dydt  # 返回导数向量

    grid = np.linspace(t0, t1, n_points)  # 构造输出时间网格（仅决定输出点，不影响精度）
    ivp_kwargs = {"max_step": max_step} if max_step is not None else {}  # 可选内部步长上限
    t_start = time.monotonic()  # 记录积分起始时刻
    sol = solve_ivp(rhs, (t0, t1), y_init, t_eval=grid, method=method, rtol=rtol, atol=ivp_atol, **ivp_kwargs)  # 调用 SciPy ODE 求解器
    elapsed = time.monotonic() - t_start  # 积分耗时（秒）
    if not sol.success:  # 若求解失败
        raise ConvergenceError(f"反应器积分失败: {sol.message}")  # 抛出收敛异常
    notes: list[str] = []  # message 附注列表（截断/伪解/性能告警）
    sol_y = np.atleast_2d(np.asarray(sol.y, dtype=np.float64))  # 统一为 (n_species, n_points) 结果矩阵（单物种/单点防御）
    if sol_y.shape[0] < len(species_list):  # 结果行数不足（异常求解器输出防御）
        sol_y = np.vstack([sol_y, np.zeros((len(species_list) - sol_y.shape[0], sol_y.shape[1]), dtype=np.float64)])
    if clip_negative:  # 结果阶段截断（输出保证非负）
        neg_points = int(np.count_nonzero(sol_y < 0.0))  # 结果中负浓度数据点数
        conc = {s: np.maximum(sol_y[i], 0.0) for i, s in enumerate(species_list)}  # 截断数值负浓度并组装字典
        if neg_points:  # 结果含负值格点（缺陷报告 0.6.4 #4：截断透明化）
            notes.append(  # 追加说明
                f"{neg_points} 个数据点的浓度为负值，已截断为 0（微小负值属刚性求解器正常现象；"
                "如需观察原始轨迹请传 clip_negative=False）"
            )  # 附注内容
        ratio = clip_count[0] / eval_count[0] if eval_count[0] else 0.0  # 右端截断频率
        if ratio > _CLIP_WARN_RATIO:  # 截断占比过高（缺陷报告 0.6.4 #4：全负不动点伪解启发式检测）
            notes.append(  # 追加伪解告警
                f"警告：右端截断频繁发生（{clip_count[0]}/{eval_count[0]} 次调用），"
                "结果可能不可信（全负不动点伪解风险），请传 clip_negative=False 复核轨迹"
            )  # 附注内容
    else:  # 诊断模式：结果不做截断
        neg_points = int(np.count_nonzero(sol_y < 0.0))  # 结果中负浓度数据点数
        conc = {s: np.array(sol_y[i], dtype=np.float64, copy=True) for i, s in enumerate(species_list)}  # 直接返回原始数组
        if neg_points:  # 结果含负浓度
            notes.append(f"clip_negative=False：结果含 {neg_points} 个负浓度数据点，未做截断")  # 附注说明
    # 平线轨迹诊断（0.6.6）：初始反应速率非零但全程浓度恒为初值 → 提示计量/级数误设
    r0 = np.array([  # 各反应在初值处的反应速率
        k_val * np.prod([y_init[idx] ** n for idx, n in order_terms]) if order_terms else k_val
        for k_val, order_terms, _ in compiled
    ], dtype=np.float64)  # 计算初速
    if np.any(r0 > 0.0) and np.all(np.abs(sol_y - y_init[:, None]) <= 1e-12 * np.maximum(1.0, np.abs(y_init[:, None]))):  # 初速非零却全程平线
        notes.append(  # 追加静默错误诊断
            "警告：初始反应速率非零但所有物种浓度全程恒等于初值；请检查 Reaction.stoichiometry "
            "是否包含产物计量（产物不能只写在第 4 个参数 order 中），或是否存在互相抵消的计量设定"
        )  # 附注内容
    if sol.nfev > 500_000:  # 右端调用次数过多（性能告警：容差标尺或求解器选择问题）
        notes.append(  # 追加性能告警（缺陷报告 0.6.4：混合容差标尺导致显式法不可用的缓释）
            f"右端调用 {sol.nfev} 次偏多（耗时 {elapsed:.1f}s）：量级悬殊体系建议按物种设置 atol"
            "（对量级远小于 atol 的物种适当放宽），并确认已使用 BDF/LSODA/Radau 刚性求解器"
        )  # 附注内容
    message = str(sol.message)  # 基础消息
    if notes:  # 存在附注
        message = f"{message}（{'；'.join(notes)}）"  # 以中文顿号连接附注
    return ReactorResult(np.atleast_1d(np.asarray(sol.t, dtype=np.float64)), conc, True, message)  # 返回结果对象（时间数组保证 1 维）
