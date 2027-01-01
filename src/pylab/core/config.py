"""全局配置与上下文管理器：支持临时覆盖选项并自动恢复。"""  # 模块文档字符串

from contextlib import contextmanager  # 导入上下文管理器装饰器
from dataclasses import dataclass, field, replace  # 导入不可变数据类工具
from typing import Any, Iterator  # 导入任意类型与迭代器类型注解

__all__ = ["PylabConfig", "get_config", "set_option", "reset_config", "option_context", "register_option"]  # 公开导出列表

_DEFAULTS: dict[str, Any] = {  # 定义默认配置项字典
    "style": "publication",  # 默认绘图样式为出版级
    "precision": 4,  # 默认数值显示精度为 4 位
    "strict_units": False,  # 默认不强制要求带单位输入
    "auto_backend": True,  # 默认自动探测可选后端
    "cache_size": 256,  # 默认内存缓存条目上限
    "random_seed": None,  # 默认不固定随机种子
    "log_level": "WARNING",  # 默认日志级别为警告
}  # 默认配置字典结束


@dataclass(frozen=True)  # 定义为不可变配置数据类
class PylabConfig:  # 配置对象类
    """不可变配置对象，需通过 set_option 或 option_context 修改。"""  # 类文档字符串

    style: str = "publication"  # 绘图样式字段
    precision: int = 4  # 数值显示精度字段
    strict_units: bool = False  # 严格单位模式开关
    auto_backend: bool = True  # 自动后端探测开关
    cache_size: int = 256  # 缓存容量字段
    random_seed: int | None = None  # 可复现性随机种子字段
    log_level: str = "WARNING"  # 日志级别字段
    extras: dict[str, Any] = field(default_factory=dict)  # 用户自定义扩展配置字段

    def as_dict(self) -> dict[str, Any]:  # 将配置对象导出为普通字典
        """返回包含标准字段与扩展字段的字典。"""  # 方法文档字符串
        return {**self.__dict__, **self.extras}  # 合并标准字段与扩展字段后返回


_CONFIG = PylabConfig()  # 创建模块级全局配置实例


def get_config() -> PylabConfig:  # 读取当前全局配置
    """返回当前全局配置对象。"""  # 函数文档字符串
    return _CONFIG  # 返回全局配置实例


def _validate(key: str, value: Any) -> None:  # 校验配置项名称与取值
    """检查配置键是否已知且取值合法。"""  # 函数文档字符串
    known = set(PylabConfig().__dict__) | set(_CONFIG.extras)  # 合并内置键与已注册扩展键
    if key not in known:  # 若配置键不在已知集合中
        raise KeyError(f"未知配置项: {key!r}")  # 抛出键错误并提示未知键
    if key == "style" and value not in ("publication", "presentation", "dark", "default"):  # 校验样式取值
        raise ValueError(f"不支持的绘图样式: {value!r}")  # 抛出值错误并列出合法样式
    if key == "precision" and (not isinstance(value, int) or value < 0):  # 校验精度为非负整数
        raise TypeError("precision 必须为非负整数")  # 抛出类型错误说明约束


def register_option(key: str, default: Any = None) -> None:  # 注册自定义扩展配置项
    """注册允许设置的自定义配置项，未注册的键仍被拒绝。"""  # 函数文档字符串
    global _CONFIG  # 声明修改模块级全局配置变量
    if not isinstance(key, str) or not key or key in PylabConfig().__dict__:  # 检查键名合法且不与内置字段冲突
        raise KeyError(f"无法注册配置项: {key!r}")  # 抛出键异常
    extras = dict(_CONFIG.extras)  # 复制扩展配置字典
    extras.setdefault(key, default)  # 写入默认值（若尚未存在）
    _CONFIG = replace(_CONFIG, extras=extras)  # 生成更新后的不可变配置


def set_option(key: str, value: Any) -> None:  # 设置单项全局配置
    """设置全局配置项，未知键将抛出 KeyError。"""  # 函数文档字符串
    global _CONFIG  # 声明修改模块级全局配置变量
    _validate(key, value)  # 先执行键与值的合法性校验
    if key in PylabConfig().__dict__:  # 若键属于内置标准字段
        _CONFIG = replace(_CONFIG, **{key: value})  # 使用 dataclasses.replace 生成新配置
    else:  # 若键属于扩展字段
        extras = dict(_CONFIG.extras)  # 复制已有扩展配置字典
        extras[key] = value  # 写入新的扩展配置项
        _CONFIG = replace(_CONFIG, extras=extras)  # 生成包含新扩展项的不可变配置


def reset_config() -> None:  # 恢复默认配置
    """将全局配置重置为默认值。"""  # 函数文档字符串
    global _CONFIG  # 声明修改模块级全局配置变量
    _CONFIG = PylabConfig()  # 重新创建默认配置实例


@contextmanager  # 装饰为上下文管理器
def option_context(**kwargs: Any) -> Iterator[PylabConfig]:  # 临时覆盖若干配置
    """在 with 块内临时生效，退出后自动恢复原配置。"""  # 函数文档字符串
    global _CONFIG  # 声明修改模块级全局配置变量
    snapshot = _CONFIG  # 保存进入上下文前的配置快照
    try:  # 尝试应用临时配置
        for key, value in kwargs.items():  # 遍历所有传入的配置项
            set_option(key, value)  # 逐项设置临时值
        yield _CONFIG  # 将临时配置交付给 with 块使用
    finally:  # 无论是否异常都执行恢复
        _CONFIG = snapshot  # 恢复进入上下文前的配置快照
