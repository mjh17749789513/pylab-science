"""相平衡经验关联式：Antoine 蒸气压、沸点反解与可选 thermo 后端集成。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 支持数组运算

from ..core.config import get_config  # 导入全局配置读取函数
from ..core.exceptions import BackendNotFoundError, ValidationError  # 导入后端与校验异常
from ..core.registry import is_available  # 导入后端可用性查询
from ..core.units import Quantity  # 导入带单位量类型
from ..core.validate import require_positive  # 导入正数校验函数
from ..data.reference import get_antoine  # 导入内置 Antoine 系数查询
from .thermochemistry import clausius_clapeyron  # 导入克劳修斯-克拉佩龙方程

__all__ = ["antoine_vapor_pressure", "vapor_pressure", "boiling_point_antoine", "antoine_metadata", "clausius_clapeyron"]  # 公开导出列表

_MMHG_TO_PA = 133.322387415  # 毫米汞柱换算为帕斯卡的系数


def antoine_metadata(name: str) -> dict[str, object]:  # 查询 Antoine 系数与有效区间
    """返回指定物质的 Antoine 系数及适用温度范围。"""  # 函数文档字符串
    return get_antoine(name)  # 委托内置数据层查询


def antoine_vapor_pressure(name: str, T):  # 计算 Antoine 蒸气压
    """按内置 Antoine 系数计算饱和蒸气压，返回 Quantity(Pa)。

    ``T`` 支持 Quantity（如 ``Quantity(80.1, "degC")``）、K 数值或带单位字符串
    （如 ``"80.1 degC"``、``"353.25 K"``）。
    """  # 函数文档字符串
    coeff = get_antoine(name)  # 查询系数表，缺失时抛出 DataNotFoundError
    if isinstance(T, str):  # 兼容带单位字符串温度
        T = Quantity.from_string(T)  # 解析为带单位量
    t_k = require_positive(T, "T", unit="K")  # 温度换算为开尔文
    t_c = np.asarray(t_k, dtype=np.float64) - 273.15  # 转换为摄氏度用于关联式
    t_min = float(coeff["Tmin_C"])  # 读取适用温度下限
    t_max = float(coeff["Tmax_C"])  # 读取适用温度上限
    if np.any(t_c < t_min) or np.any(t_c > t_max):  # 检查是否超出标定区间
        raise ValidationError(f"温度超出 {name!r} 的 Antoine 有效区间 [{t_min}, {t_max}] °C")  # 抛出外推异常
    log_p = float(coeff["A"]) - float(coeff["B"]) / (float(coeff["C"]) + t_c)  # 计算 log10(P_mmHg)
    p_pa = (10.0 ** log_p) * _MMHG_TO_PA  # 换算为帕斯卡
    result = Quantity(p_pa, "Pa")  # 包装为带单位量
    result.metadata = {"model": "Antoine", "source": coeff["source"], "species": name}  # 附加来源元数据
    return result  # 返回蒸气压量


def boiling_point_antoine(name: str, P):  # 反解 Antoine 沸点
    """由给定压强反解饱和沸点，返回 Quantity(K)。"""  # 函数文档字符串
    coeff = get_antoine(name)  # 查询系数表
    if isinstance(P, Quantity):  # 若输入带单位量
        p_mmhg = require_positive(P.to("mmHg").magnitude, "P")  # 按所给单位换算为 mmHg
    elif isinstance(P, str):  # 若输入为带单位字符串
        p_mmhg = require_positive(Quantity.from_string(P).to("mmHg").magnitude, "P")  # 解析并换算为 mmHg
    else:  # 纯数值遵循全库 SI 惯例
        p_mmhg = require_positive(P, "P", unit="Pa") / _MMHG_TO_PA  # 默认按 Pa 解释为 mmHg
    log_p = np.log10(p_mmhg)  # 计算 log10(P_mmHg)
    denominator = float(coeff["A"]) - log_p  # 计算分母 A - log10(P)
    if np.any(denominator <= 0):  # 检查分母为正
        raise ValidationError("给定压强超出 Antoine 方程可反解范围")  # 抛出范围异常
    t_c = float(coeff["B"]) / denominator - float(coeff["C"])  # 反解摄氏温度
    result = Quantity(t_c + 273.15, "K")  # 转换为开尔文并包装
    result.metadata = {"model": "Antoine-inverse", "species": name}  # 附加元数据
    return result  # 返回沸点量


def vapor_pressure(name: str, T, *, backend: str | None = None):  # 通用蒸气压入口
    """优先调用可选 thermo 后端，缺失时回退内置 Antoine 实现。

    ``backend`` 取值：``None``（自动选择 thermo/内置）、``"thermo"``（强制外部后端，缺失则抛异常）、
    ``"builtin"``（强制使用内置 Antoine 关联式，便于离线复现与对照）。
    """  # 函数文档字符串
    if isinstance(T, str):  # 兼容带单位字符串温度
        T = Quantity.from_string(T)  # 解析为带单位量
    t_k = require_positive(T, "T", unit="K")  # 校验并换算温度
    if backend not in (None, "thermo", "builtin"):  # 仅支持自动/外部/内置三种选择
        raise BackendNotFoundError(f"蒸气压功能不支持后端: {backend!r}")  # 抛出后端异常
    use_external = backend == "thermo" or (backend is None and get_config().auto_backend and is_available("thermo"))  # 决定是否使用外部后端
    if use_external:  # 若启用 thermo 后端
        from ..core.registry import require_backend  # 延迟导入后端加载函数
        thermo_mod = require_backend("thermo", feature="vapor_pressure")  # 加载 thermo 模块
        key = name.strip().lower()  # 规范化物质名称
        if hasattr(thermo_mod, "Chemical"):  # 若 thermo 提供 Chemical 类
            try:  # 尝试高精度查询
                chem = thermo_mod.Chemical(key, T=t_k)  # 按指定温度构造物质对象
                p = chem.Psat  # thermo 的 Psat 已是 SI 单位 Pa
                result = Quantity(float(np.asarray(p, dtype=np.float64).reshape(-1)[0]), "Pa")  # 包装为 Pa 量
                result.metadata = {"model": "thermo.Chemical.Psat", "species": name, "backend": "thermo"}  # 附加元数据
                return result  # 返回高精度蒸气压
            except Exception:  # 若物质不在 thermo 数据库中
                pass  # 回退到内置实现
    return antoine_vapor_pressure(name, t_k)  # 返回内置 Antoine 结果
