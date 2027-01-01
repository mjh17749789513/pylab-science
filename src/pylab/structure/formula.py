"""元素信息与分子式解析：支持嵌套括号、摩尔质量与质量分数计算。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器
import re  # 导入正则表达式模块用于分子式分词

from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据与校验异常
from ..data.reference import ELEMENTS, get_element  # 导入内置元素表与查询函数

__all__ = ["Element", "Formula", "element_mass", "molecular_weight"]  # 公开导出列表

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)|(\()|(\))|(\d+)")  # 分子式记号正则（元素/括号/数字）


@dataclass(frozen=True)  # 定义不可变元素信息类
class Element:  # 元素封装类
    """元素符号、原子序数、相对原子质量、电负性与共价半径。"""  # 类文档字符串

    symbol: str  # 元素符号
    atomic_number: int  # 原子序数
    mass: float  # 相对原子质量(u)
    electronegativity: float | None  # 电负性(Pauling)
    covalent_radius: float | None  # 共价半径(Å)

    @classmethod  # 定义为类方法
    def from_symbol(cls, symbol: str) -> "Element":  # 按符号构造元素
        """根据元素符号从内置周期表构造 Element。"""  # 方法文档字符串
        z, mass, en, radius = get_element(symbol)  # 查询元素基础数据
        return cls(symbol.strip().capitalize(), z, mass, en, radius)  # 返回元素对象


def element_mass(symbol: str) -> float:  # 查询元素相对原子质量
    """返回指定元素的相对原子质量(u)。"""  # 函数文档字符串
    return get_element(symbol)[1]  # 返回元素表第二列质量


class Formula:  # 分子式解析类
    """解析化学式并计算元素组成、摩尔质量与质量分数。"""  # 类文档字符串

    def __init__(self, text: str) -> None:  # 解析输入分子式
        """解析分子式字符串，未知元素或非法语法抛异常。"""  # 方法文档字符串
        if not isinstance(text, str) or not text.strip():  # 检查输入非空字符串
            raise ValidationError("分子式必须为非空字符串")  # 抛出输入异常
        self.text = text.strip()  # 保存原始分子式文本
        self.counts: dict[str, int] = self._parse(self.text)  # 解析并保存元素计数表

    @staticmethod  # 定义为静态方法
    def _parse(text: str) -> dict[str, int]:  # 递归下降解析分子式
        """用递归下降法解析带括号与倍数的分子式。"""  # 方法文档字符串
        pos = 0  # 初始化扫描位置
        counts: dict[str, int] = {}  # 初始化元素计数字典
        stack: list[dict[str, int]] = []  # 初始化括号作用域栈

        def parse_group() -> None:  # 解析当前括号层级
            """递归解析一个括号组内的所有元素记号。"""  # 内部函数文档字符串
            nonlocal pos  # 声明修改外层扫描位置
            while pos < len(text):  # 循环直到文本末尾
                m = _TOKEN.match(text, pos)  # 从当前位置匹配一个记号
                if m is None:  # 若无法匹配任何记号
                    raise ValidationError(f"分子式语法错误，位置 {pos}: {text!r}")  # 抛出语法异常
                pos = m.end()  # 推进扫描位置
                if m.group(3):  # 若匹配到左括号
                    stack.append({})  # 推入新的括号作用域
                    parse_group()  # 递归解析括号内内容
                    if pos >= len(text) or text[pos] != ")":  # 检查是否存在右括号
                        raise ValidationError(f"分子式缺少右括号: {text!r}")  # 抛出括号异常
                    pos += 1  # 跳过右括号
                    mult_m = re.match(r"\d+", text[pos:])  # 读取括号后的倍数
                    mult = int(mult_m.group()) if mult_m else 1  # 无数字则倍数为 1
                    pos += len(mult_m.group()) if mult_m else 0  # 推进扫描位置越过倍数数字
                    if mult <= 0:  # 检查倍数必须为正
                        raise ValidationError("括号倍数必须为正整数")  # 抛出倍数异常
                    group = stack.pop()  # 弹出括号内计数
                    target = stack[-1] if stack else counts  # 选择当前作用域
                    for sym, cnt in group.items():  # 遍历括号内元素
                        target[sym] = target.get(sym, 0) + cnt * mult  # 累加倍数后的计数
                elif m.group(4):  # 若匹配到右括号
                    pos = m.start()  # 回退扫描位置，交由匹配左括号的层级统一消费
                    return  # 返回上层递归
                elif m.group(5):  # 若匹配到孤立数字（非法位置）
                    raise ValidationError(f"分子式中出现孤立数字: {text!r}")  # 抛出语法异常
                else:  # 若匹配到元素符号
                    sym = m.group(1)  # 提取元素符号
                    if sym not in ELEMENTS:  # 检查元素是否在内置表中
                        raise DataNotFoundError(f"未知元素符号: {sym!r}")  # 抛出未知元素异常
                    num = int(m.group(2)) if m.group(2) else 1  # 读取元素下标，缺省为 1
                    if num <= 0:  # 检查下标为正
                        raise ValidationError("元素下标必须为正整数")  # 抛出下标异常
                    target = stack[-1] if stack else counts  # 选择当前作用域
                    target[sym] = target.get(sym, 0) + num  # 累加元素计数

        parse_group()  # 启动递归解析
        if stack:  # 若仍有未闭合括号
            raise ValidationError(f"分子式括号未闭合: {text!r}")  # 抛出括号异常
        if pos != len(text):  # 若未扫描到末尾
            raise ValidationError(f"分子式存在无法解析的尾部: {text[pos:]!r}")  # 抛出尾部异常
        return counts  # 返回元素计数表

    @property  # 定义为只读属性
    def molar_mass(self) -> float:  # 计算摩尔质量
        """返回摩尔质量，单位 g/mol。"""  # 属性文档字符串
        return sum(element_mass(sym) * cnt for sym, cnt in self.counts.items())  # 按计数加权求和

    def mass_fraction(self, symbol: str) -> float:  # 计算元素质量分数
        """返回指定元素在化合物中的质量分数(0~1)。"""  # 方法文档字符串
        sym = symbol.strip().capitalize()  # 规范化元素符号
        if sym not in self.counts:  # 若元素不存在于分子式
            raise DataNotFoundError(f"分子式 {self.text!r} 中不含元素 {sym!r}")  # 抛出数据缺失异常
        return element_mass(sym) * self.counts[sym] / self.molar_mass  # 返回质量分数

    def atoms(self) -> list[str]:  # 展开全部原子列表
        """返回按元素符号顺序展开的原子列表。"""  # 方法文档字符串
        out: list[str] = []  # 初始化原子列表
        for sym, cnt in self.counts.items():  # 遍历元素计数
            out.extend([sym] * cnt)  # 重复追加对应数量的原子符号
        return out  # 返回原子列表

    def __repr__(self) -> str:  # 返回开发者表示
        """返回 Formula 的字符串表示。"""  # 方法文档字符串
        return f"Formula({self.text!r})"  # 格式化输出原始分子式

    def __str__(self) -> str:  # 返回用户友好表示
        """返回原始分子式文本。"""  # 方法文档字符串
        return self.text  # 返回分子式文本


def molecular_weight(text: str) -> float:  # 计算分子式摩尔质量
    """返回给定分子式的摩尔质量，单位 g/mol。"""  # 函数文档字符串
    return Formula(text).molar_mass  # 构造 Formula 并返回其摩尔质量
