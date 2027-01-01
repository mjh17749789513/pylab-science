"""可选后端注册表：声明、探测与按需加载第三方物理化学库。"""  # 模块文档字符串

import importlib  # 导入动态导入模块
import importlib.util  # 导入模块查找工具
from dataclasses import dataclass  # 导入数据类装饰器
from typing import Any, Callable  # 导入任意类型与可调用类型注解

from .config import get_config  # 导入全局配置读取函数
from .exceptions import BackendNotFoundError  # 导入后端缺失异常

__all__ = [  # 声明公开导出列表
    "BackendSpec", "BackendStatus", "BACKENDS", "is_available",  # 后端规格与状态查询
    "available_backends", "require_backend", "get_backend", "register_backend",  # 加载与注册接口
]  # 导出列表结束


@dataclass(frozen=True)  # 定义不可变后端声明类
class BackendSpec:  # 后端声明
    """后端导入名、所属 extras 分组、能力标签与加载器。"""  # 类文档字符串

    name: str  # 后端简称
    import_name: str  # Python 导入模块名
    extra: str  # 所属 extras 安装分组
    capabilities: tuple[str, ...]  # 提供的能力标签元组
    loader: Callable[[], Any]  # 惰性加载器可调用对象


@dataclass(frozen=True)  # 定义不可变后端状态类
class BackendStatus:  # 后端状态快照
    """后端的可用性、加载状态与能力清单。"""  # 类文档字符串

    name: str  # 后端简称
    available: bool  # 当前环境是否可导入
    loaded: bool  # 是否已在本次会话中加载
    extra: str  # 所属 extras 分组
    capabilities: tuple[str, ...]  # 能力标签元组


def _default_loader(import_name: str) -> Callable[[], Any]:  # 构造默认导入加载器
    """生成一个按模块名导入并返回模块的闭包。"""  # 函数文档字符串
    def _load():  # 定义惰性加载闭包
        return importlib.import_module(import_name)  # 动态导入目标模块
    return _load  # 返回闭包


BACKENDS: dict[str, BackendSpec] = {}  # 全局后端注册表
_LOADED: dict[str, Any] = {}  # 已加载后端模块缓存


def register_backend(name: str, import_name: str, extra: str, capabilities: tuple[str, ...], loader: Callable[[], Any] | None = None) -> None:  # 注册新后端
    """注册可选后端供插件或内置适配器使用。"""  # 函数文档字符串
    BACKENDS[name] = BackendSpec(name, import_name, extra, capabilities, loader or _default_loader(import_name))  # 写入注册表


register_backend("numpy", "numpy", "core", ("array", "linalg", "fft"))  # 注册 NumPy 后端
register_backend("scipy", "scipy", "core", ("optimize", "integrate", "signal", "interpolate", "stats"))  # 注册 SciPy 后端
register_backend("matplotlib", "matplotlib", "core", ("plotting", "interactive"))  # 注册 Matplotlib 后端
register_backend("pint", "pint", "units", ("units",))  # 注册 pint 单位后端
register_backend("periodictable", "periodictable", "chem", ("elements", "isotopes", "neutron_scattering"))  # 注册元素数据后端
register_backend("thermo", "thermo", "chem", ("properties", "vapor_pressure", "phase_equilibrium"))  # 注册物性后端
register_backend("chempy", "chempy", "chem", ("equilibrium", "kinetics", "chemistry"))  # 注册化学平衡后端
register_backend("ase", "ase", "quantum", ("atoms", "geometry", "dft_io"))  # 注册原子模拟后端
register_backend("rdkit", "rdkit", "quantum", ("smiles", "descriptors", "conformers"))  # 注册分子信息学后端
register_backend("pymatgen", "pymatgen", "quantum", ("crystals", "phase_diagram", "materials"))  # 注册材料分析后端
register_backend("cantera", "cantera", "process", ("mechanism", "reactor", "combustion"))  # 注册反应机理后端
register_backend("pandas", "pandas", "data", ("tabular", "io"))  # 注册表格数据后端
register_backend("xarray", "xarray", "data", ("labeled_array", "netcdf"))  # 注册标注数组后端


def get_backend(name: str):  # 获取后端模块实例
    """按名称惰性加载后端模块，缺失时抛出带安装提示的异常。"""  # 函数文档字符串
    if name in _LOADED:  # 若已缓存该后端
        return _LOADED[name]  # 直接返回缓存模块
    spec = BACKENDS.get(name)  # 查询后端声明
    if spec is None:  # 若后端未注册
        raise BackendNotFoundError(f"未注册的后端: {name!r}")  # 抛出未注册异常
    try:  # 尝试执行加载器
        module = spec.loader()  # 调用惰性加载函数
    except ImportError as exc:  # 若导入失败
        raise BackendNotFoundError(f"后端 {name!r} 不可用，请执行: pip install 'pylab-science[{spec.extra}]'") from exc  # 抛出带安装命令的异常
    _LOADED[name] = module  # 缓存已加载模块
    return module  # 返回后端模块


def is_available(name: str) -> bool:  # 检查后端是否可用
    """不抛异常地检查后端在当前环境是否可导入。"""  # 函数文档字符串
    spec = BACKENDS.get(name)  # 查询后端声明
    if spec is None:  # 若后端未注册
        return False  # 返回不可用
    if importlib.util.find_spec(spec.import_name) is None:  # 若模块说明不存在
        return False  # 返回不可用且避免导入开销
    try:  # 尝试实际加载以捕获导入期异常
        get_backend(name)  # 加载后端
        return True  # 返回可用
    except Exception:  # 捕获任意导入异常
        return False  # 返回不可用


def require_backend(name: str, *, feature: str | None = None):  # 显式声明后端依赖
    """领域函数显式要求指定可选后端，并返回其模块。"""  # 函数文档字符串
    if not get_config().auto_backend:  # 若用户关闭了自动后端探测
        raise BackendNotFoundError(f"自动后端探测已关闭，无法使用 {name!r}" + (f" (功能: {feature})" if feature else ""))  # 抛出关闭提示异常
    return get_backend(name)  # 返回加载的后端模块


def available_backends() -> dict[str, BackendStatus]:  # 列出所有后端状态
    """返回全部已注册后端的状态快照字典。"""  # 函数文档字符串
    return {name: BackendStatus(name, is_available(name), name in _LOADED, spec.extra, spec.capabilities) for name, spec in BACKENDS.items()}  # 构造状态快照字典
