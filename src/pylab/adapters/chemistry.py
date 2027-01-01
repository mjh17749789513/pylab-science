"""化学信息与物性适配器：periodictable、thermo 与 RDKit。"""  # 模块文档字符串

from ..core.exceptions import BackendNotFoundError, DataNotFoundError, ValidationError  # 导入后端、数据与参数异常
from ..core.registry import require_backend  # 导入可选后端加载函数
from ..core.units import Quantity  # 导入带单位量
from ..core.validate import require_positive  # 导入正数校验函数
from ..data.reference import get_element  # 导入内置元素表查询
from ..thermo.phase import antoine_vapor_pressure  # 导入内置蒸气压回退实现
from .base import AdapterResult, BaseAdapter  # 导入适配器基类与结果类

__all__ = ["ChempyAdapter", "PeriodicTableAdapter", "SmilesAdapter", "ThermoPropertyAdapter"]  # 公开导出列表


class PeriodicTableAdapter(BaseAdapter):  # 元素周期表适配器
    """优先使用 periodictable，缺失时回退内置元素表。"""  # 类文档字符串

    capability = "elements"  # 声明能力标签
    backend_name = "periodictable"  # 首选后端名

    def is_available(self) -> bool:  # 检查 periodictable 可用性
        """返回 periodictable 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, symbol: str) -> AdapterResult:  # 查询元素相对原子质量
        """返回元素相对原子质量及所使用的数据源。"""  # 函数文档字符串
        if self.is_available():  # 若外部后端可用
            pt = require_backend(self.backend_name, feature="elements")  # 加载 periodictable
            try:  # 尝试查询元素
                element = pt.elements.symbol(symbol.strip().capitalize())  # 按元素符号查询（elements[z] 按原子序数索引，不可用字符串）
                mass = float(element.mass)  # 读取相对原子质量
                return AdapterResult(mass, self.backend_name, self.capability, {"symbol": symbol})  # 返回高精度结果
            except (AttributeError, KeyError, ValueError):  # 若元素不存在
                pass  # 回退内置表
        return AdapterResult(get_element(symbol)[1], "builtin", self.capability, {"symbol": symbol})  # 返回内置数据结果


class ThermoPropertyAdapter(BaseAdapter):  # 物性适配器
    """优先使用 thermo 库计算饱和蒸气压，缺失时回退 Antoine。"""  # 类文档字符串

    capability = "vapor_pressure"  # 声明能力标签
    backend_name = "thermo"  # 首选后端名

    def is_available(self) -> bool:  # 检查 thermo 可用性
        """返回 thermo 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, name: str, T=298.15):  # 计算指定温度下的饱和蒸气压
        """返回带单位的饱和蒸气压与来源元数据；thermo 缺失或查不到物质时回退 Antoine。"""  # 函数文档字符串
        t_k = require_positive(T, "T", unit="K")  # 温度统一换算为开尔文
        if self.is_available():  # 若 thermo 可用
            mod = require_backend(self.backend_name, feature="vapor_pressure")  # 加载 thermo
            try:  # 尝试查询物质
                chem = mod.Chemical(name.strip().lower(), T=t_k)  # 按指定温度构造物质对象
                p = float(chem.Psat)  # thermo 返回 SI 单位 Pa
                if p > 0.0:  # 仅接受物理上有效的正压强
                    return AdapterResult(Quantity(p, "Pa"), self.backend_name, self.capability, {"species": name, "T": t_k})  # 返回结果
            except Exception:  # 若物质不在数据库中
                pass  # 回退内置实现
        q = antoine_vapor_pressure(name, t_k)  # 调用内置 Antoine
        return AdapterResult(q, "builtin", self.capability, {"species": name, "T": t_k})  # 返回回退结果


class SmilesAdapter(BaseAdapter):  # SMILES 分子式适配器
    """通过 RDKit 从 SMILES 解析分子式与摩尔质量。"""  # 类文档字符串

    capability = "smiles"  # 声明能力标签
    backend_name = "rdkit"  # 首选后端名

    def is_available(self) -> bool:  # 检查 RDKit 可用性
        """返回 RDKit 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, smiles: str) -> AdapterResult:  # 解析 SMILES
        """返回分子式与摩尔质量；RDKit 缺失或 SMILES 非法则抛异常。"""  # 函数文档字符串
        if not isinstance(smiles, str) or not smiles.strip():  # 拒绝空字符串与非字符串输入
            raise ValidationError("smiles 必须为非空字符串")  # 抛出参数异常
        if not self.is_available():  # 若 RDKit 未安装
            raise BackendNotFoundError("SMILES 解析需要 RDKit，请执行 pip install 'pylab-science[quantum]'")  # 抛出后端缺失异常
        require_backend(self.backend_name, feature="smiles")  # 确认 RDKit 已安装且允许自动探测
        from rdkit import Chem  # 导入 RDKit 化学核心子模块（顶层包不直接暴露 Chem）
        from rdkit.Chem import Descriptors, rdMolDescriptors  # 导入分子描述与分子量工具
        mol = Chem.MolFromSmiles(smiles)  # 从 SMILES 构造分子
        if mol is None or mol.GetNumAtoms() == 0:  # 若解析失败或为空分子
            raise DataNotFoundError(f"无法解析 SMILES: {smiles!r}")  # 抛出数据异常
        formula = rdMolDescriptors.CalcMolFormula(mol)  # 计算分子式
        exact_mass = rdMolDescriptors.CalcExactMolWt(mol)  # 计算精确摩尔质量（单同位素）
        molar_mass = Descriptors.MolWt(mol)  # 计算平均摩尔质量
        return AdapterResult({"formula": formula, "exact_mass": exact_mass, "molar_mass": molar_mass}, self.backend_name, self.capability, {"smiles": smiles})  # 返回结果


class ChempyAdapter(BaseAdapter):  # 化学计量与平衡适配器
    """通过 chempy 配平化学方程式并交叉校验摩尔质量。"""  # 类文档字符串

    capability = "equilibrium"  # 声明能力标签
    backend_name = "chempy"  # 首选后端名

    def is_available(self) -> bool:  # 检查 chempy 可用性
        """返回 chempy 是否已安装。"""  # 方法文档字符串
        from ..core.registry import is_available  # 延迟导入探测函数
        return is_available(self.backend_name)  # 返回探测结果

    def compute(self, reactants, products) -> AdapterResult:  # 配平化学方程式
        """返回配平后的反应物与产物化学计量系数字典。"""  # 函数文档字符串
        for name, items in (("reactants", reactants), ("products", products)):  # 校验两侧输入
            if not isinstance(items, (list, tuple, set)) or not items:  # 必须为非空集合
                raise ValidationError(f"{name} 必须为非空的化学式集合")  # 抛出参数异常
            if any(not isinstance(f, str) or not f.strip() for f in items):  # 化学式必须为非空字符串
                raise ValidationError(f"{name} 中存在非法化学式: {items!r}")  # 抛出参数异常
        if not self.is_available():  # 若 chempy 未安装
            raise BackendNotFoundError("方程式配平需要 chempy，请执行 pip install 'pylab-science[chem]'")  # 抛出后端缺失异常
        chempy = require_backend(self.backend_name, feature="equilibrium")  # 加载 chempy
        try:  # 尝试配平
            reac, prod = chempy.balance_stoichiometry(set(reactants), set(products))  # 求解化学计量系数
        except Exception as exc:  # 方程式无法配平（原子不守恒等）
            raise DataNotFoundError(f"无法配平方程式 {set(reactants)} -> {set(products)}: {exc}") from exc  # 抛出数据异常
        return AdapterResult(  # 构造统一结果
            {"reactants": {k: float(v) for k, v in reac.items()}, "products": {k: float(v) for k, v in prod.items()}},  # 系数字典
            self.backend_name, self.capability, {"reactants": sorted(reactants), "products": sorted(products)},  # 元数据
        )  # 返回结果对象
