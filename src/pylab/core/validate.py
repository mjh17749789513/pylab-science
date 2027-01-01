"""输入校验与统一数组转换：在领域 API 边界执行单位归一化与物理约束检查。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组转换与有限性检查

from .exceptions import ValidationError  # 导入输入校验异常
from .units import Quantity, to_si_value  # 导入单位量类型与 SI 归一化函数

__all__ = ["as_array", "as_float", "require_positive", "require_nonnegative", "require_temperature"]  # 公开导出列表


def as_array(value, name: str = "value", *, unit: str | None = None, ndim: int | None = None) -> np.ndarray:  # 转换为 float64 数组
    """把标量、列表或 Quantity 转为有限 float64 数组，必要时换算到 SI。"""  # 函数文档字符串
    raw = to_si_value(value, unit) if unit else (value.magnitude if isinstance(value, Quantity) else value)  # 提取数值并按需换算
    try:  # 尝试数组化
        arr = np.asarray(raw, dtype=np.float64)  # 转换为 float64 数组
    except (TypeError, ValueError) as exc:  # 捕获无法数值化的输入
        raise ValidationError(f"{name} 无法转换为数值数组: {exc}") from exc  # 抛出带参数名的校验异常
    if arr.size == 0:  # 若数组为空
        raise ValidationError(f"{name} 不能为空")  # 抛出空数组异常
    if not np.all(np.isfinite(arr)):  # 若存在 NaN 或无穷大
        raise ValidationError(f"{name} 包含 NaN 或无穷大")  # 抛出非有限值异常
    if ndim is not None and arr.ndim != ndim:  # 若指定了维度且不匹配
        raise ValidationError(f"{name} 期望 {ndim} 维数组，实际为 {arr.ndim} 维")  # 抛出维度异常
    return arr  # 返回校验后的数组


def as_float(value, name: str = "value", *, unit: str | None = None) -> float:  # 转换为有限标量
    """把单元素输入转换为有限标量浮点数。"""  # 函数文档字符串
    arr = as_array(value, name, unit=unit)  # 先按统一规则转换为数组
    if arr.size != 1:  # 若元素数量不是一
        raise ValidationError(f"{name} 必须为标量，实际包含 {arr.size} 个元素")  # 抛出非标量异常
    return float(arr.reshape(-1)[0])  # 返回展平后的浮点标量


def require_positive(value, name: str = "value", *, unit: str | None = None) -> float:  # 要求严格正数
    """要求输入为严格大于零的标量。"""  # 函数文档字符串
    out = as_float(value, name, unit=unit)  # 先转换为标量
    if out <= 0:  # 若不大于零
        raise ValidationError(f"{name} 必须大于 0，实际为 {out}")  # 抛出正性校验异常
    return out  # 返回合法正数


def require_nonnegative(value, name: str = "value", *, unit: str | None = None) -> float:  # 要求非负数
    """要求输入为大于等于零的标量。"""  # 函数文档字符串
    out = as_float(value, name, unit=unit)  # 先转换为标量
    if out < 0:  # 若小于零
        raise ValidationError(f"{name} 不能为负，实际为 {out}")  # 抛出非负性校验异常
    return out  # 返回合法非负数


def require_temperature(T, name: str = "T") -> float:  # 要求绝对温度
    """校验绝对温度大于 0 K，支持 Quantity、纯数值与带单位字符串。"""  # 函数文档字符串
    if isinstance(T, Quantity):  # 若输入是带单位量
        t_k = T.to("K").magnitude  # 换算为开尔文数组
    elif isinstance(T, (int, float, np.number)):  # 若输入是纯数值
        t_k = float(T)  # 纯数值按开尔文解释
    elif isinstance(T, str) and T.endswith(("degC", "°C", "degF", "°F", "K")):  # 若输入是带单位温度字符串
        t_k = Quantity.from_string(T).to("K").magnitude  # 解析并换算为开尔文
    else:  # 其他类型均为非法
        raise ValidationError(f"{name} 不是合法温度表示: {T!r}")  # 抛出温度类型异常
    return require_positive(t_k, name)  # 返回校验为正的开尔文标量
