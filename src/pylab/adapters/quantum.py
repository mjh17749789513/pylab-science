"""量子化学与原子结构适配器：ASE 与晶体结构接口。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于坐标数组

from ..core.exceptions import BackendNotFoundError, ValidationError  # 导入后端与校验异常
from ..core.registry import require_backend  # 导入可选后端加载器
from .base import AdapterResult, BaseAdapter  # 导入适配器基类与结果类

__all__ = ["ASEAdapter", "PymatgenAdapter"]  # 公开导出列表


class ASEAdapter(BaseAdapter):  # ASE 原子结构适配器
    """把 ASE.Atoms 对象或 XYZ 文件转换为 pylab 标准坐标与质量。"""  # 类文档字符串

    capability = "atoms"  # 声明能力标签
    backend_name = "ase"  # 首选后端名

    def is_available(self) -> bool:  # 检查 ASE 可用性
        """返回 ASE 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, atoms) -> AdapterResult:  # 提取原子结构数据
        """返回元素符号、坐标(N,3)与原子质量数组。"""  # 函数文档字符串
        if not self.is_available():  # 若 ASE 未安装
            raise BackendNotFoundError("ASE 结构解析需要安装，请执行 pip install 'pylab-science[quantum]'")  # 抛出后端缺失异常
        require_backend(self.backend_name, feature="atoms")  # 确认 ASE 已安装且允许自动探测
        if isinstance(atoms, str):  # 若输入为 XYZ 文件路径
            from ase import io as ase_io  # 导入 ASE 文件读取子模块（顶层包不直接暴露 io）
            try:  # 读取结构文件并转换解析异常
                obj = ase_io.read(atoms)  # 使用 ASE 读取文件
            except Exception as exc:  # 文件缺失或格式非法
                raise ValidationError(f"ASE 无法读取结构文件 {atoms!r}: {exc}") from exc  # 抛出参数异常
        else:  # 否则视为 Atoms 对象
            obj = atoms  # 直接使用传入对象
        if not hasattr(obj, "get_positions"):  # 检查对象是否具备坐标接口
            raise ValidationError("传入对象不是合法的 ASE.Atoms 或 XYZ 路径")  # 抛出类型异常
        return AdapterResult({  # 构造统一结果
            "symbols": list(obj.get_chemical_symbols()),  # 元素符号列表
            "positions": np.asarray(obj.get_positions(), dtype=np.float64),  # 坐标数组
            "masses": np.asarray(obj.get_masses(), dtype=np.float64),  # 原子质量数组
        }, self.backend_name, self.capability, {"natoms": len(obj)})  # 返回结果对象


class PymatgenAdapter(BaseAdapter):  # 晶体结构适配器
    """通过 pymatgen 计算晶胞体积与晶体密度（晶格参数或 CIF 文件）。"""  # 类文档字符串

    capability = "crystals"  # 声明能力标签
    backend_name = "pymatgen"  # 首选后端名

    def is_available(self) -> bool:  # 检查 pymatgen 可用性
        """返回 pymatgen 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, a=None, b=None, c=None, *, alpha: float = 90.0, beta: float = 90.0, gamma: float = 90.0, cif=None) -> AdapterResult:  # 计算晶胞性质
        """返回晶胞体积（Å^3）；传入 cif 路径时另含晶体密度（g/cm^3）与组成。"""  # 函数文档字符串
        if not self.is_available():  # 若 pymatgen 未安装
            raise BackendNotFoundError("晶体结构计算需要 pymatgen，请执行 pip install 'pylab-science[quantum]'")  # 抛出后端缺失异常
        require_backend(self.backend_name, feature="crystals")  # 确认 pymatgen 已安装且允许自动探测
        from pymatgen.core import Lattice  # 导入晶格类（顶层包不直接暴露 core）
        if cif is not None:  # 若给定 CIF 结构文件
            from pymatgen.core import Structure  # 导入晶体结构类
            try:  # 读取 CIF 并转换解析异常
                structure = Structure.from_file(cif)  # 使用 pymatgen 解析
            except Exception as exc:  # 文件缺失或格式非法
                raise ValidationError(f"pymatgen 无法读取 CIF 文件 {cif!r}: {exc}") from exc  # 抛出参数异常
            value = {  # 汇总结构信息
                "formula": structure.composition.reduced_formula,  # 约化化学式
                "volume_A3": float(structure.volume),  # 晶胞体积 Å^3
                "density_g_cm3": float(structure.density),  # 晶体密度 g/cm^3
                "n_sites": int(structure.num_sites),  # 晶胞位点数
            }  # 结束构造
            return AdapterResult(value, self.backend_name, self.capability, {"cif": cif})  # 返回结果对象
        if a is None or b is None or c is None:  # 未给 CIF 时三轴长必须齐全
            raise ValidationError("必须给出晶格参数 a、b、c 或指定 cif 文件路径")  # 抛出参数异常
        for name, val in (("a", a), ("b", b), ("c", c)):  # 校验轴长为正
            if not isinstance(val, (int, float)) or val <= 0:  # 轴长必须为正数
                raise ValidationError(f"晶格参数 {name} 必须为正数，实际为 {val!r}")  # 抛出参数异常
        try:  # 尝试构造晶格（角度非法时 pymatgen 抛异常）
            lattice = Lattice.from_parameters(float(a), float(b), float(c), float(alpha), float(beta), float(gamma))  # 由六参数构造
        except Exception as exc:  # 角度组合非法
            raise ValidationError(f"晶格参数非法（a={a}, b={b}, c={c}, 角度 {alpha}/{beta}/{gamma}）: {exc}") from exc  # 抛出参数异常
        value = {"volume_A3": float(lattice.volume), "abc": (float(a), float(b), float(c)), "angles": (float(alpha), float(beta), float(gamma))}  # 汇总晶格信息
        return AdapterResult(value, self.backend_name, self.capability, {"source": "lattice_parameters"})  # 返回结果对象
