"""适配器抽象基类与能力发现：统一外部物理化学库的接入协议。"""  # 模块文档字符串

from abc import ABC, abstractmethod  # 导入抽象基类工具
from dataclasses import dataclass  # 导入数据类装饰器
from typing import Any  # 导入任意类型注解

from ..core.registry import BACKENDS, is_available  # 导入后端注册表与探测函数

__all__ = ["AdapterResult", "BaseAdapter", "find_backend_for_capability"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变适配结果类
class AdapterResult:  # 第三方后端调用结果
    """统一封装数值结果、后端来源与能力标签。"""  # 类文档字符串

    value: Any  # 计算结果
    backend: str  # 提供结果的后端名
    capability: str  # 使用的能力标签
    metadata: dict[str, Any]  # 附加元数据


class BaseAdapter(ABC):  # 适配器抽象基类
    """所有可选后端适配器必须实现的统一契约。"""  # 类文档字符串

    capability: str = ""  # 适配器声明的能力标签
    backend_name: str = ""  # 首选后端名称

    @abstractmethod  # 声明子类必须实现
    def is_available(self) -> bool:  # 检查后端可用性
        """返回首选后端在当前环境是否可导入。"""  # 方法文档字符串

    @abstractmethod  # 声明子类必须实现
    def compute(self, *args, **kwargs) -> AdapterResult:  # 执行适配调用
        """调用后端并返回统一 AdapterResult。"""  # 方法文档字符串


def find_backend_for_capability(capability: str) -> str | None:  # 按能力查找可用后端
    """遍历注册表，返回具备指定能力且当前可用的后端名。"""  # 函数文档字符串
    for name, spec in BACKENDS.items():  # 遍历全部已注册后端
        if capability in spec.capabilities and is_available(name):  # 匹配能力且可用
            return name  # 返回第一个可用后端
    return None  # 无可用后端时返回 None
