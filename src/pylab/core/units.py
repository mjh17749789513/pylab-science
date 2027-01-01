"""轻量单位系统：内置 SI 换算与量纲校验，可选切换至 pint 后端。"""  # 模块文档字符串

import re  # 导入正则表达式模块用于解析复合单位
from dataclasses import dataclass  # 导入数据类装饰器
from typing import Any  # 导入任意类型注解

import numpy as np  # 导入 NumPy 用于数组化数值

from .exceptions import DimensionalityError, ValidationError  # 导入量纲与校验异常类

__all__ = ["Quantity", "convert", "to_si_value", "dimensionality", "use_pint", "unit_registry"]  # 公开导出列表

DIM_ORDER = ("m", "kg", "s", "K", "mol", "A")  # SI 基本量纲顺序
_ZERO = (0, 0, 0, 0, 0, 0)  # 无量纲量纲向量常量


@dataclass(frozen=True)  # 定义不可变单位元数据类
class UnitDef:  # 单位定义类
    """单位相对 SI 的换算因子、偏移与量纲向量。"""  # 类文档字符串

    symbol: str  # 单位符号
    factor: float  # 乘到 SI 的换算因子
    dim: tuple[int, ...]  # SI 基本量纲指数向量
    offset: float = 0.0  # 仿射温度换算偏移，默认为零


def _u(symbol: str, factor: float, dim: tuple[int, ...], offset: float = 0.0) -> UnitDef:  # 构造单位定义
    """创建 UnitDef 实例的简写工厂函数。"""  # 函数文档字符串
    return UnitDef(symbol, factor, dim, offset)  # 返回构造好的单位定义


_UNITS: dict[str, UnitDef] = {  # 内置单位换算表
    "1": _u("1", 1.0, _ZERO),  # 无量纲单位
    "dimensionless": _u("1", 1.0, _ZERO),  # 无量纲别名
    "ppm": _u("ppm", 1e-6, _ZERO),  # 百万分之一（无量纲）
    "mol": _u("mol", 1.0, (0, 0, 0, 0, 1, 0)),  # 物质的量
    "kmol": _u("kmol", 1e3, (0, 0, 0, 0, 1, 0)),  # 千摩尔
    "m": _u("m", 1.0, (1, 0, 0, 0, 0, 0)),  # 米
    "cm": _u("cm", 1e-2, (1, 0, 0, 0, 0, 0)),  # 厘米
    "mm": _u("mm", 1e-3, (1, 0, 0, 0, 0, 0)),  # 毫米
    "um": _u("um", 1e-6, (1, 0, 0, 0, 0, 0)),  # 微米
    "nm": _u("nm", 1e-9, (1, 0, 0, 0, 0, 0)),  # 纳米
    "pm": _u("pm", 1e-12, (1, 0, 0, 0, 0, 0)),  # 皮米
    "angstrom": _u("angstrom", 1e-10, (1, 0, 0, 0, 0, 0)),  # 埃
    "km": _u("km", 1e3, (1, 0, 0, 0, 0, 0)),  # 千米
    "m^2": _u("m^2", 1.0, (2, 0, 0, 0, 0, 0)),  # 平方米
    "m^3": _u("m^3", 1.0, (3, 0, 0, 0, 0, 0)),  # 立方米
    "L": _u("L", 1e-3, (3, 0, 0, 0, 0, 0)),  # 升
    "mL": _u("mL", 1e-6, (3, 0, 0, 0, 0, 0)),  # 毫升
    "cm^3": _u("cm^3", 1e-6, (3, 0, 0, 0, 0, 0)),  # 立方厘米
    "kg": _u("kg", 1.0, (0, 1, 0, 0, 0, 0)),  # 千克
    "g": _u("g", 1e-3, (0, 1, 0, 0, 0, 0)),  # 克
    "mg": _u("mg", 1e-6, (0, 1, 0, 0, 0, 0)),  # 毫克
    "amu": _u("amu", 1.66053906660e-27, (0, 1, 0, 0, 0, 0)),  # 原子质量单位
    "s": _u("s", 1.0, (0, 0, 1, 0, 0, 0)),  # 秒
    "ms": _u("ms", 1e-3, (0, 0, 1, 0, 0, 0)),  # 毫秒
    "us": _u("us", 1e-6, (0, 0, 1, 0, 0, 0)),  # 微秒
    "ns": _u("ns", 1e-9, (0, 0, 1, 0, 0, 0)),  # 纳秒
    "min": _u("min", 60.0, (0, 0, 1, 0, 0, 0)),  # 分钟
    "h": _u("h", 3600.0, (0, 0, 1, 0, 0, 0)),  # 小时
    "day": _u("day", 86400.0, (0, 0, 1, 0, 0, 0)),  # 天
    "K": _u("K", 1.0, (0, 0, 0, 1, 0, 0)),  # 开尔文
    "degC": _u("degC", 1.0, (0, 0, 0, 1, 0, 0), offset=273.15),  # 摄氏度
    "degF": _u("degF", 5.0 / 9.0, (0, 0, 0, 1, 0, 0), offset=459.67 * 5.0 / 9.0),  # 华氏度
    "Pa": _u("Pa", 1.0, (-1, 1, -2, 0, 0, 0)),  # 帕斯卡 kg/(m·s²)
    "kPa": _u("kPa", 1e3, (-1, 1, -2, 0, 0, 0)),  # 千帕
    "MPa": _u("MPa", 1e6, (-1, 1, -2, 0, 0, 0)),  # 兆帕
    "bar": _u("bar", 1e5, (-1, 1, -2, 0, 0, 0)),  # 巴
    "atm": _u("atm", 101325.0, (-1, 1, -2, 0, 0, 0)),  # 标准大气压
    "mmHg": _u("mmHg", 133.322387415, (-1, 1, -2, 0, 0, 0)),  # 毫米汞柱
    "torr": _u("torr", 101325.0 / 760.0, (-1, 1, -2, 0, 0, 0)),  # 托
    "J": _u("J", 1.0, (2, 1, -2, 0, 0, 0)),  # 焦耳
    "kJ": _u("kJ", 1e3, (2, 1, -2, 0, 0, 0)),  # 千焦
    "cal": _u("cal", 4.184, (2, 1, -2, 0, 0, 0)),  # 卡
    "kcal": _u("kcal", 4184.0, (2, 1, -2, 0, 0, 0)),  # 千卡
    "eV": _u("eV", 1.602176634e-19, (2, 1, -2, 0, 0, 0)),  # 电子伏
    "cm^-1": _u("cm^-1", 1.9864458571489286e-23, (2, 1, -2, 0, 0, 0)),  # 波数
    "W": _u("W", 1.0, (2, 1, -3, 0, 0, 0)),  # 瓦特
    "C": _u("C", 1.0, (0, 0, 1, 0, 0, 1)),  # 库仑
    "V": _u("V", 1.0, (2, 1, -3, 0, 0, -1)),  # 伏特
    "Hz": _u("Hz", 1.0, (0, 0, -1, 0, 0, 0)),  # 赫兹
    "kHz": _u("kHz", 1e3, (0, 0, -1, 0, 0, 0)),  # 千赫兹
    "MHz": _u("MHz", 1e6, (0, 0, -1, 0, 0, 0)),  # 兆赫兹
    "GHz": _u("GHz", 1e9, (0, 0, -1, 0, 0, 0)),  # 吉赫兹
    "J/mol": _u("J/mol", 1.0, (2, 1, -2, 0, -1, 0)),  # 焦耳每摩尔
    "kJ/mol": _u("kJ/mol", 1e3, (2, 1, -2, 0, -1, 0)),  # 千焦每摩尔
    "kcal/mol": _u("kcal/mol", 4184.0, (2, 1, -2, 0, -1, 0)),  # 千卡每摩尔
    "J/(mol*K)": _u("J/(mol*K)", 1.0, (2, 1, -2, -1, -1, 0)),  # 摩尔熵单位
    "mol/L": _u("mol/L", 1e3, (-3, 0, 0, 0, 1, 0)),  # 摩尔每升
    "M": _u("M", 1e3, (-3, 0, 0, 0, 1, 0)),  # 摩尔浓度
    "mM": _u("mM", 1.0, (-3, 0, 0, 0, 1, 0)),  # 毫摩尔浓度
    "g/mol": _u("g/mol", 1e-3, (0, 1, 0, 0, -1, 0)),  # 摩尔质量单位
}  # 内置单位表结束


def _combine(a: UnitDef, b: UnitDef, *, divide: bool = False) -> UnitDef:  # 组合两个单位的定义
    """按乘或除组合两个单位，并把结果注册进单位表。"""  # 函数文档字符串
    sign = -1 if divide else 1  # 除法取负指数，乘法取正指数
    dim = tuple(x + sign * y for x, y in zip(a.dim, b.dim))  # 逐项合成量纲向量
    factor = a.factor / b.factor if divide else a.factor * b.factor  # 合成 SI 换算因子
    symbol = f"{a.symbol}/{b.symbol}" if divide else f"{a.symbol}*{b.symbol}"  # 生成组合符号
    result = _u(symbol, factor, dim)  # 构造组合单位定义
    _UNITS[symbol] = result  # 将组合单位注册进单位表以支持后续换算
    return result  # 返回组合单位定义


def _parse_compound(unit: str) -> UnitDef:  # 解析乘除构成的复合单位
    """解析形如 Pa*m^6/mol^2 的复合单位表达式。"""  # 函数文档字符串
    if "/" in unit:  # 若表达式含除号
        num, den = unit.split("/", 1)  # 按首个除号切分分子与分母
        return _combine(_lookup(num.strip()), _lookup(den.strip()), divide=True)  # 组合分子与分母单位
    acc: UnitDef | None = None  # 初始化累积单位结果为空
    for part in re.split(r"(?=[*/])", unit):  # 按乘除符号切分单位表达式
        if not part:  # 跳过空片段
            continue  # 继续下一片段
        op = part[0] if part[0] in "*/" else ""  # 提取运算符
        token = part[1:] if op else part  # 提取单位记号
        cur = _lookup(token.strip())  # 查找该记号的单位定义
        acc = cur if acc is None else _combine(acc, cur, divide=(op == "/"))  # 累积组合结果
    if acc is None:  # 若未解析出任何单位
        raise DimensionalityError(f"无法解析单位: {unit!r}")  # 抛出量纲错误
    return acc  # 返回解析得到的单位定义


def _lookup(unit: str) -> UnitDef:  # 查找或解析单位定义
    """根据单位字符串返回 UnitDef，未知单位抛异常。"""  # 函数文档字符串
    if unit in _UNITS:  # 若单位已在表中
        return _UNITS[unit]  # 直接返回定义
    if any(ch in unit for ch in "*/"):  # 若含乘除符号，优先按复合单位解析
        return _parse_compound(unit)  # 转交复合单位解析器
    m = re.fullmatch(r"([a-zA-Z°0-9\-]+)\^([+-]?\d+)", unit)  # 匹配单一单位的整数幂
    if m:  # 若匹配成功
        base, power = _lookup(m.group(1)), int(m.group(2))  # 解析底单位与幂次
        return _u(unit, base.factor ** power, tuple(d * power for d in base.dim))  # 返回幂次单位定义
    raise DimensionalityError(f"未知单位: {unit!r}")  # 抛出未知单位异常


def dimensionality(unit: str) -> tuple[int, ...]:  # 获取单位的量纲向量
    """返回单位的 SI 基本量纲向量 (m, kg, s, K, mol, A)。"""  # 函数文档字符串
    return _lookup(unit).dim  # 返回单位定义中的量纲向量


def convert(value, src: str, dst: str):  # 在兼容单位间换算数值
    """在量纲兼容的两个单位之间换算标量或数组。"""  # 函数文档字符串
    a, b = _lookup(src), _lookup(dst)  # 查询源单位与目标单位定义
    if a.dim != b.dim:  # 若两者量纲不一致
        raise DimensionalityError(f"量纲不兼容: {src!r} -> {dst!r}")  # 抛出量纲错误
    arr = np.asarray(value, dtype=np.float64)  # 将输入转换为浮点数数组
    si = arr * a.factor + a.offset  # 先变换到 SI 基准值（含仿射偏移）
    out = (si - b.offset) / b.factor  # 再从 SI 变换到目标单位
    return float(out) if out.ndim == 0 else out  # 标量返回 float，数组返回 ndarray


def to_si_value(value, expected_unit: str | None = None):  # 提取并归一化数值
    """从 Quantity 或原始输入提取数值，按目标单位换算到 SI。"""  # 函数文档字符串
    if isinstance(value, Quantity):  # 若输入是带单位量
        if expected_unit is not None:  # 若指定了期望的 SI 单位
            return value.to(expected_unit).magnitude  # 换算至期望单位并取数值
        return value.to_si().magnitude  # 换算至默认 SI 单位并取数值
    return value  # 无单位输入原样返回


@dataclass  # 定义为可变数据类以支持算术运算
class Quantity:  # 带单位的物理量类
    """带单位的物理量，支持加减乘除、幂运算与量纲检查。"""  # 类文档字符串

    magnitude: Any  # 数值或数组部分
    unit: str  # 单位符号字符串

    def __post_init__(self) -> None:  # 初始化后执行校验与规范化
        """校验单位合法性并把数值转为 float64 数组。"""  # 方法文档字符串
        self.unit = str(self.unit)  # 确保单位是字符串
        _lookup(self.unit)  # 校验单位是否已知
        self.magnitude = np.asarray(self.magnitude, dtype=np.float64)  # 数值数组化

    @property  # 定义为只读属性
    def dim(self) -> tuple[int, ...]:  # 返回量纲向量
        """返回该物理量的量纲向量。"""  # 属性文档字符串
        return dimensionality(self.unit)  # 委托量纲查询函数

    @property  # 定义为只读属性
    def shape(self):  # 返回数值数组形状
        """返回数值部分的数组形状。"""  # 属性文档字符串
        return self.magnitude.shape  # 返回底层数组形状

    def to(self, unit: str) -> "Quantity":  # 换算到指定单位
        """返回换算到目标单位的新 Quantity。"""  # 方法文档字符串
        return Quantity(convert(self.magnitude, self.unit, unit), unit)  # 换算并构造新对象

    def to_si(self) -> "Quantity":  # 换算到默认 SI 单位
        """返回换算到对应量纲 SI 基准单位的新 Quantity。"""  # 方法文档字符串
        for symbol, udef in _UNITS.items():  # 遍历所有已知单位
            if udef.dim == self.dim and udef.factor == 1.0 and udef.offset == 0.0:  # 匹配 SI 基准单位
                return self.to(symbol)  # 换算到该 SI 单位
        return self.to(self.unit)  # 无对应基准时保持原单位

    @classmethod  # 定义为类方法
    def from_string(cls, text: str) -> "Quantity":  # 从字符串解析带单位数值
        """解析 '298.15 K' 或 '1.5 bar' 形式字符串。"""  # 方法文档字符串
        m = re.fullmatch(r"\s*([+-]?[\d.eE+-]+)\s*(.*)", text.strip())  # 匹配数值与单位部分
        if not m:  # 若格式不匹配
            raise ValidationError(f"无法解析带单位数值: {text!r}")  # 抛出输入校验异常
        return cls(float(m.group(1)), m.group(2).strip() or "1")  # 构造 Quantity 返回

    def _check_dim(self, other: "Quantity") -> None:  # 校验两量纲是否一致
        """加减运算前检查双方量纲是否相同。"""  # 方法文档字符串
        if self.dim != other.dim:  # 若量纲不一致
            raise DimensionalityError(f"量纲不匹配: {self.unit!r} 与 {other.unit!r}")  # 抛出量纲异常

    def __add__(self, other):  # 实现加法运算
        """同量纲相加，返回左侧单位下的新 Quantity。"""  # 方法文档字符串
        if isinstance(other, Quantity):  # 仅支持与 Quantity 相加
            self._check_dim(other)  # 校验量纲一致
            return Quantity(self.magnitude + other.to(self.unit).magnitude, self.unit)  # 换算后相加
        return NotImplemented  # 其他类型交还 Python 处理

    def __sub__(self, other):  # 实现减法运算
        """同量纲相减，返回左侧单位下的新 Quantity。"""  # 方法文档字符串
        if isinstance(other, Quantity):  # 仅支持与 Quantity 相减
            self._check_dim(other)  # 校验量纲一致
            return Quantity(self.magnitude - other.to(self.unit).magnitude, self.unit)  # 换算后相减
        return NotImplemented  # 其他类型交还 Python 处理

    def __mul__(self, other):  # 实现乘法运算
        """与 Quantity 或标量相乘，组合量纲。"""  # 方法文档字符串
        if isinstance(other, Quantity):  # 若右侧带单位
            combined = _combine(_lookup(self.unit), _lookup(other.unit))  # 组合单位定义
            return Quantity(self.magnitude * other.magnitude, combined.symbol)  # 返回带组合单位的新量
        return Quantity(self.magnitude * other, self.unit)  # 与标量相乘保持单位不变

    __rmul__ = __mul__  # 右乘复用左乘实现

    def __truediv__(self, other):  # 实现除法运算
        """与 Quantity 或标量相除，组合量纲。"""  # 方法文档字符串
        if isinstance(other, Quantity):  # 若右侧带单位
            combined = _combine(_lookup(self.unit), _lookup(other.unit), divide=True)  # 相除组合单位
            return Quantity(self.magnitude / other.magnitude, combined.symbol)  # 返回带组合单位的新量
        return Quantity(self.magnitude / other, self.unit)  # 除以标量保持单位不变

    def __rtruediv__(self, other):  # 实现标量除以 Quantity
        """返回标量除以该物理量的新 Quantity。"""  # 方法文档字符串
        return Quantity(other / self.magnitude, f"1/({self.unit})")  # 构造倒数单位的新量

    def __pow__(self, power: int):  # 实现整数次幂
        """物理量整体取整数次幂，量纲指数同步放大。"""  # 方法文档字符串
        udef = _lookup(self.unit)  # 查询底单位定义
        symbol = f"({self.unit})^{power}"  # 构造幂单位符号
        result = _u(symbol, udef.factor ** power, tuple(d * power for d in udef.dim))  # 构造幂单位定义
        _UNITS[symbol] = result  # 注册幂单位以便后续换算
        return Quantity(self.magnitude ** power, symbol)  # 返回取幂后的新量

    def __neg__(self):  # 实现取负运算
        """返回数值取负、单位不变的新 Quantity。"""  # 方法文档字符串
        return Quantity(-self.magnitude, self.unit)  # 数值取负并保留单位

    def __repr__(self) -> str:  # 返回开发者友好表示
        """返回可用于重建对象的字符串表示。"""  # 方法文档字符串
        return f"Quantity({self.magnitude!r}, {self.unit!r})"  # 格式化输出数值与单位

    def __format__(self, spec: str) -> str:  # 实现格式化输出
        """按给定格式说明符输出数值并附带单位。"""  # 方法文档字符串
        value = float(self.magnitude) if self.magnitude.ndim == 0 else self.magnitude  # 标量转为 Python float 以支持数字格式符
        return f"{value:{spec}} {self.unit}"  # 格式化数值并拼接单位


_PINT_REGISTRY: Any = None  # 保存可选的 pint 单位注册表


def use_pint(enabled: bool = True):  # 切换至 pint 单位后端
    """启用或关闭 pint 后端；未安装 pint 时抛出 BackendNotFoundError。"""  # 函数文档字符串
    global _PINT_REGISTRY  # 声明修改模块级 pint 注册表变量
    if not enabled:  # 若要求关闭 pint
        _PINT_REGISTRY = None  # 清空注册表引用
        return None  # 返回 None 表示已切回内置单位系统
    try:  # 尝试导入 pint
        import pint  # type: ignore  # 导入可选依赖 pint
    except ImportError as exc:  # 若 pint 未安装
        from .exceptions import BackendNotFoundError  # 导入后端缺失异常
        raise BackendNotFoundError("pint 未安装，请执行 pip install 'pylab-science[units]'") from exc  # 抛出带安装提示的异常
    if _PINT_REGISTRY is None:  # 若尚未创建注册表
        _PINT_REGISTRY = pint.UnitRegistry()  # 创建 pint 单位注册表
    return _PINT_REGISTRY  # 返回 pint 注册表供高级用户直接使用


def unit_registry() -> dict[str, tuple[int, ...]]:  # 返回单位及其量纲表
    """返回内置支持的全部单位与量纲映射的副本。"""  # 函数文档字符串
    return {k: v.dim for k, v in _UNITS.items()}  # 构造单位符号到量纲向量的字典副本
