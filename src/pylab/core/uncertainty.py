"""不确定度传播：带单位的「数值 ± 标准不确定度」类型与一阶（线性）误差传播。"""

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器
import math  # 导入平方根/指数等标量数学函数

import numpy as np  # 导入 NumPy 用于标量判断

from .exceptions import DimensionalityError, ValidationError  # 导入量纲与参数校验异常
from .units import Quantity, _combine, _lookup, convert, dimensionality  # 导入单位换算与复合单位工具

__all__ = ["Uncertainty", "exp_uncertainty", "log_uncertainty"]  # 公开导出列表


def _compose(unit_a: str, unit_b: str, *, divide: bool = False) -> str:  # 组合两个单位符号
    """按乘或除组合单位并注册，规则与 Quantity 的乘除一致。"""  # 函数文档字符串
    if not divide:  # 乘法路径
        if unit_a == "1":  # 无量纲乘任意单位
            return unit_b  # 返回另一单位
        if unit_b == "1":  # 任意单位乘无量纲
            return unit_a  # 返回原单位
    elif unit_b == "1":  # 除以无量纲保持单位
        return unit_a  # 返回原单位
    return _combine(_lookup(unit_a), _lookup(unit_b), divide=divide).symbol  # 组合并取符号（内部自动注册）


def _coerce(other):  # 把右侧操作数规范为 Uncertainty
    """把 Uncertainty、标量或 Quantity 统一转换为 Uncertainty（精确量 sigma=0）。"""  # 函数文档字符串
    if isinstance(other, Uncertainty):  # 已是目标类型
        return other  # 原样返回
    if isinstance(other, Quantity):  # 带单位的精确量
        if other.magnitude.size != 1:  # 仅支持标量 Quantity
            raise ValidationError("Uncertainty 仅支持标量 Quantity 运算")  # 抛出形状异常
        return Uncertainty(float(other.magnitude.reshape(-1)[0]), 0.0, other.unit)  # 转成零不确定度
    if isinstance(other, (int, float, np.integer, np.floating)) and not isinstance(other, bool):  # 普通数值
        return Uncertainty(float(other), 0.0, "1")  # 视为无量纲精确数
    return None  # 不支持的类型交还 Python


@dataclass(frozen=True)  # 定义不可变不确定度类型
class Uncertainty:  # 带单位的数值 ± 标准不确定度
    """带单位的「数值 ± 标准不确定度」，支持一阶独立误差传播。

    运算假设各输入相互独立（协方差为零），按一阶泰勒展开传播：
    乘除用相对误差合成，加减用绝对误差平方和开方。若变量间存在相关性，
    应先在协方差层面合并或改用蒙特卡罗方法。

    >>> u = Uncertainty(10.0, 0.3, "cm").to("m")
    >>> round(u.value, 4), round(u.sigma, 5), u.unit
    (0.1, 0.003, 'm')
    >>> r = Uncertainty(2.0, 0.1, "m") * Uncertainty(3.0, 0.2, "s")
    >>> round(r.value, 6), round(r.sigma, 6), r.unit
    (6.0, 0.5, 'm*s')
    """  # 类文档字符串

    value: float  # 中心值
    sigma: float = 0.0  # 标准不确定度（非负）
    unit: str = "1"  # 单位符号（无量纲为 "1"）

    def __post_init__(self) -> None:  # 构造期校验与规范化
        """校验数值有限、sigma 非负且单位可识别，并规范为 float/str。"""  # 方法文档字符串
        v = float(self.value)  # 中心值规范为 float
        s = float(self.sigma)  # 不确定度规范为 float
        u = str(self.unit).strip() or "1"  # 空单位视为无量纲
        if not np.isfinite(v):  # 中心值必须有限
            raise ValidationError(f"value 必须为有限数，实际为 {self.value!r}")  # 抛出数值异常
        if not np.isfinite(s) or s < 0.0:  # sigma 必须非负有限
            raise ValidationError(f"sigma 必须为非负有限数，实际为 {self.sigma!r}")  # 抛出数值异常
        dimensionality(u)  # 校验单位存在（否则抛 DimensionalityError）
        object.__setattr__(self, "value", v)  # 写回规范化中心值
        object.__setattr__(self, "sigma", s)  # 写回规范化不确定度
        object.__setattr__(self, "unit", u)  # 写回规范化单位

    @property  # 只读属性：量纲向量
    def dim(self) -> tuple[int, ...]:  # 量纲向量
        """返回该量的 SI 基本量纲向量。"""  # 属性文档字符串
        return dimensionality(self.unit)  # 委托单位系统查询

    @property  # 只读属性：相对不确定度
    def relative(self) -> float:  # 相对标准不确定度
        """相对标准不确定度 sigma/|value|；value 为 0 且 sigma > 0 时返回 inf。"""  # 属性文档字符串
        if self.value == 0.0:  # 中心值为零相对误差无定义
            return 0.0 if self.sigma == 0.0 else float("inf")  # 精确零返回 0，否则无穷大
        return self.sigma / abs(self.value)  # 相对不确定度

    def to(self, unit: str) -> "Uncertainty":  # 单位换算
        """换算到量纲兼容的目标单位（不确定度按线性比例缩放，不受温度偏移影响）。"""  # 方法文档字符串
        target = str(unit).strip() or "1"  # 目标单位
        if dimensionality(target) != self.dim:  # 量纲必须一致
            raise DimensionalityError(f"量纲不兼容: {self.unit!r} -> {target!r}")  # 抛出量纲异常
        new_value = convert(self.value, self.unit, target)  # 中心值按仿射规则换算
        scale = abs(convert(1.0, self.unit, target) - convert(0.0, self.unit, target))  # 仅取线性比例因子
        return Uncertainty(new_value, self.sigma * scale, target)  # 返回换算后的不确定度

    def __add__(self, other):  # 加法
        """同量纲相加，绝对不确定度平方和开方。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化右操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        if o.dim != self.dim:  # 量纲必须一致
            raise DimensionalityError(f"量纲不匹配: {self.unit!r} 与 {o.unit!r}")  # 抛出量纲异常
        oc = o.to(self.unit)  # 换算到左侧单位
        return Uncertainty(self.value + oc.value, math.hypot(self.sigma, oc.sigma), self.unit)  # 误差平方和开方

    __radd__ = __add__  # 加法交换律复用

    def __sub__(self, other):  # 减法
        """同量纲相减，绝对不确定度平方和开方。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化右操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        if o.dim != self.dim:  # 量纲必须一致
            raise DimensionalityError(f"量纲不匹配: {self.unit!r} 与 {o.unit!r}")  # 抛出量纲异常
        oc = o.to(self.unit)  # 换算到左侧单位
        return Uncertainty(self.value - oc.value, math.hypot(self.sigma, oc.sigma), self.unit)  # 误差平方和开方

    def __rsub__(self, other):  # 右减法
        """标量或 Quantity 减去本量。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化左操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        return o.__sub__(self)  # 复用减法实现

    def __mul__(self, other):  # 乘法
        """相乘并按相对误差合成绝对不确定度（对零值同样稳健）。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化右操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        unit = _compose(self.unit, o.unit)  # 组合单位
        value = self.value * o.value  # 中心值
        sigma = math.hypot(o.value * self.sigma, self.value * o.sigma)  # 一阶传播 sqrt((σ₁v₂)²+(v₁σ₂)²)
        return Uncertainty(value, sigma, unit)  # 返回乘积

    __rmul__ = __mul__  # 乘法交换律复用

    def __truediv__(self, other):  # 除法
        """相除并按一阶传播合成不确定度。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化右操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        if o.value == 0.0:  # 除数不能为零
            raise ValidationError("除数不能为 0")  # 抛出除零异常
        unit = _compose(self.unit, o.unit, divide=True)  # 组合单位
        value = self.value / o.value  # 中心值
        sigma = math.hypot(self.sigma / o.value, self.value * o.sigma / (o.value * o.value))  # 一阶传播 sqrt((σ₁/v₂)²+(v₁σ₂/v₂²)²)
        return Uncertainty(value, sigma, unit)  # 返回商

    def __rtruediv__(self, other):  # 右除法
        """标量或 Quantity 除以本量。"""  # 方法文档字符串
        o = _coerce(other)  # 规范化左操作数
        if o is None:  # 不支持的类型
            return NotImplemented  # 交还 Python
        return o.__truediv__(self)  # 复用除法实现

    def __pow__(self, power):  # 整数次幂
        """整数次幂，不确定度按 |p·v^(p-1)|·σ 传播。"""  # 方法文档字符串
        if isinstance(power, bool) or not isinstance(power, (int, np.integer)):  # 仅支持整数次幂
            raise ValidationError(f"Uncertainty 仅支持整数次幂，实际为 {power!r}")  # 抛出参数异常
        p = int(power)  # 规范为整数
        if p == 0:  # 零次幂恒为 1
            return Uncertainty(1.0, 0.0, "1")  # 返回精确 1
        if self.value == 0.0 and p < 0:  # 负次幂在零处无定义
            raise ValidationError("0 不能取负整数次幂")  # 抛出除零异常
        unit = self.unit if p == 1 else (Quantity(1.0, self.unit) ** p).unit  # 组合幂单位（注册到单位表）
        sigma = abs(p * (self.value ** (p - 1))) * self.sigma  # 一阶传播
        return Uncertainty(self.value ** p, sigma, unit)  # 返回幂运算结果

    def __neg__(self):  # 取负
        """中心值取负，不确定度不变。"""  # 方法文档字符串
        return Uncertainty(-self.value, self.sigma, self.unit)  # 返回相反数

    def __pos__(self):  # 取正
        """返回自身副本。"""  # 方法文档字符串
        return self  # 不可变对象直接返回

    def __abs__(self):  # 绝对值
        """中心值取绝对值，不确定度不变。"""  # 方法文档字符串
        return Uncertainty(abs(self.value), self.sigma, self.unit)  # 返回绝对值

    def __float__(self):  # 转浮点
        """返回中心值（丢弃不确定度，便于与普通数值比较）。"""  # 方法文档字符串
        return self.value  # 返回中心值

    def sqrt(self):  # 平方根
        """对无量纲量求平方根，不确定度 σ/(2√v)。"""  # 方法文档字符串
        if self.unit != "1":  # 仅支持无量纲量
            raise DimensionalityError(f"sqrt 仅支持无量纲量，当前单位为 {self.unit!r}")  # 抛出量纲异常
        if self.value <= 0.0:  # 线性传播在 0 处失效
            raise ValidationError("sqrt 要求中心值大于 0（线性误差传播在 0 处失效）")  # 抛出取值异常
        root = math.sqrt(self.value)  # 平方根中心值
        return Uncertainty(root, self.sigma / (2.0 * root), "1")  # 一阶传播

    def __str__(self) -> str:  # 人类可读输出
        """格式化为「value ± sigma unit」。"""  # 方法文档字符串
        suffix = "" if self.unit == "1" else f" {self.unit}"  # 无量纲不打印单位
        return f"{self.value:g} ± {self.sigma:g}{suffix}"  # 拼接可读字符串

    def __repr__(self) -> str:  # 开发者友好表示
        """返回可重建对象的字符串表示。"""  # 方法文档字符串
        return f"Uncertainty({self.value!r}, {self.sigma!r}, {self.unit!r})"  # 构造函数风格输出

    def __format__(self, spec: str) -> str:  # 格式化输出
        """按数字格式符分别格式化中心值与不确定度。"""  # 方法文档字符串
        suffix = "" if self.unit == "1" else f" {self.unit}"  # 无量纲不打印单位
        return f"{format(self.value, spec)} ± {format(self.sigma, spec)}{suffix}"  # 格式化拼接


def exp_uncertainty(u: Uncertainty) -> Uncertainty:  # 指数函数传播
    """对无量纲量取指数 e^u，相对不确定度等于 σ_u；结果单位仍为无量纲。"""  # 函数文档字符串
    if not isinstance(u, Uncertainty):  # 参数类型校验
        raise ValidationError("exp_uncertainty 需要 Uncertainty 输入")  # 抛出类型异常
    if u.unit != "1":  # 指数自变量必须无量纲
        raise DimensionalityError(f"exp_uncertainty 要求无量纲输入，当前单位为 {u.unit!r}")  # 抛出量纲异常
    value = math.exp(u.value)  # 指数中心值
    return Uncertainty(value, abs(value) * u.sigma, "1")  # 导数 e^u × σ


def log_uncertainty(u: Uncertainty) -> Uncertainty:  # 对数函数传播
    """对无量纲正量取自然对数，不确定度为 σ/|u|；结果无量纲。"""  # 函数文档字符串
    if not isinstance(u, Uncertainty):  # 参数类型校验
        raise ValidationError("log_uncertainty 需要 Uncertainty 输入")  # 抛出类型异常
    if u.unit != "1":  # 对数自变量必须无量纲
        raise DimensionalityError(f"log_uncertainty 要求无量纲输入，当前单位为 {u.unit!r}")  # 抛出量纲异常
    if u.value <= 0.0:  # 对数定义域要求正数
        raise ValidationError("log_uncertainty 要求中心值大于 0")  # 抛出取值异常
    return Uncertainty(math.log(u.value), u.sigma / abs(u.value), "1")  # 导数 1/u × σ
