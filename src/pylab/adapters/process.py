"""反应工程适配器：Cantera 机理加载与平衡组成计算。"""  # 模块文档字符串

from ..core.exceptions import BackendNotFoundError, ValidationError  # 导入后端与校验异常
from ..core.registry import require_backend  # 导入可选后端加载器
from ..core.validate import require_positive  # 导入正数校验函数
from .base import AdapterResult, BaseAdapter  # 导入适配器基类与结果类

__all__ = ["CanteraAdapter"]  # 公开导出列表


class CanteraAdapter(BaseAdapter):  # Cantera 反应机理适配器
    """加载 Cantera 机理文件并查询物种、反应数与平衡状态。"""  # 类文档字符串

    capability = "mechanism"  # 声明能力标签
    backend_name = "cantera"  # 首选后端名

    def is_available(self) -> bool:  # 检查 Cantera 可用性
        """返回 Cantera 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, mechanism: str, *, T: float = 298.15, P: float = 101325.0, equilibrate: bool = False, composition: dict[str, float] | None = None) -> AdapterResult:  # 加载机理并可选求平衡
        """返回机理物种/反应数及可选平衡温度和摩尔分数。

        ``composition`` 为初始摩尔分数字典（如 ``{"CH4": 0.5, "O2": 1.0}``，无需归一化）；
        省略时沿用 Cantera 默认组成。``T`` 按 K、``P`` 按 Pa 解释，也可传 Quantity。
        """  # 函数文档字符串
        if not self.is_available():  # 若 Cantera 未安装
            raise BackendNotFoundError("反应机理计算需要 Cantera，请执行 pip install 'pylab-science[process]'")  # 抛出后端缺失异常
        ct = require_backend(self.backend_name, feature="mechanism")  # 加载 Cantera
        if not mechanism:  # 检查机理文件非空
            raise ValidationError("mechanism 文件路径不能为空")  # 抛出参数异常
        t_k = require_positive(T, "T", unit="K")  # 温度统一换算为开尔文
        p_pa = require_positive(P, "P", unit="Pa")  # 压强统一换算为帕斯卡
        gas = ct.Solution(mechanism)  # 加载机理文件
        if composition is not None:  # 若指定初始组成
            if not isinstance(composition, dict) or not composition:  # 组成必须为非空字典
                raise ValidationError("composition 必须为非空字典，如 {'CH4': 1.0, 'O2': 2.0}")  # 抛出参数异常
            if any(not isinstance(v, (int, float)) or v < 0 for v in composition.values()):  # 摩尔分数必须为非负数
                raise ValidationError("composition 的摩尔分数必须为非负数值")  # 抛出参数异常
            if sum(composition.values()) <= 0:  # 总摩尔分数必须为正
                raise ValidationError("composition 的摩尔分数之和必须大于 0")  # 抛出参数异常
            try:  # 组成键必须与机理物种名匹配
                gas.TPX = t_k, p_pa, composition  # 同时设置温度、压强与初始组成（Cantera 自动归一化）
            except Exception as exc:  # 物种名不匹配或设置失败
                raise ValidationError(f"composition 与机理物种不匹配: {exc}") from exc  # 抛出参数异常
        else:  # 未指定组成时沿用默认组成
            gas.TP = t_k, p_pa  # 设置初始温度与压强
        if equilibrate:  # 若要求化学平衡
            gas.equilibrate("TP")  # 执行等温等压平衡计算
        state = {"n_species": gas.n_species, "n_reactions": gas.n_reactions, "species": list(gas.species_names), "T": gas.T, "P": gas.P, "X": dict(zip(gas.species_names, gas.X))}  # 汇总状态信息
        return AdapterResult(state, self.backend_name, self.capability, {"mechanism": mechanism, "equilibrated": equilibrate, "composition": composition})  # 返回结果对象
