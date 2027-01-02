"""可选后端真实调用测试：pint / thermo / RDKit / ASE / Cantera / periodictable / chempy / pymatgen / pandas / xarray（缺失时跳过）。"""  # 模块文档字符串

import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.adapters import (  # 导入全部适配器
    ASEAdapter, CanteraAdapter, ChempyAdapter, PeriodicTableAdapter, PymatgenAdapter,  # 化学结构与平衡
    SmilesAdapter, ThermoPropertyAdapter, find_backend_for_capability,  # 物性与能力发现
)  # 导入结束
from pylab.core.exceptions import ValidationError  # 导入参数异常

__all__ = []  # 测试模块无公开导出

requires_pint = pytest.mark.skipif(not pl.core.is_available("pint"), reason="需要安装 pint")  # pint 条件标记
requires_thermo = pytest.mark.skipif(not pl.core.is_available("thermo"), reason="需要安装 thermo")  # thermo 条件标记
requires_rdkit = pytest.mark.skipif(not pl.core.is_available("rdkit"), reason="需要安装 RDKit")  # RDKit 条件标记
requires_ase = pytest.mark.skipif(not pl.core.is_available("ase"), reason="需要安装 ASE")  # ASE 条件标记
requires_cantera = pytest.mark.skipif(not pl.core.is_available("cantera"), reason="需要安装 Cantera")  # Cantera 条件标记
requires_periodictable = pytest.mark.skipif(not pl.core.is_available("periodictable"), reason="需要安装 periodictable")  # periodictable 条件标记
requires_chempy = pytest.mark.skipif(not pl.core.is_available("chempy"), reason="需要安装 chempy")  # chempy 条件标记
requires_pymatgen = pytest.mark.skipif(not pl.core.is_available("pymatgen"), reason="需要安装 pymatgen")  # pymatgen 条件标记
requires_pandas = pytest.mark.skipif(not pl.core.is_available("pandas"), reason="需要安装 pandas")  # pandas 条件标记
requires_xarray = pytest.mark.skipif(not pl.core.is_available("xarray"), reason="需要安装 xarray")  # xarray 条件标记


def test_all_registered_backends_available():  # 测试全部已注册后端状态
    """在依赖齐全的环境下，验证 13 个注册后端全部可用且能力发现正确。"""
    status = pl.core.available_backends()  # 读取全部后端状态
    assert len(status) == 13  # 注册后端总数
    missing = [name for name, info in status.items() if not info.available]  # 找出不可用后端
    if missing:  # 最小环境（如 CI）缺可选依赖时整例跳过，与套件跳过约定一致
        pytest.skip(f"可选后端缺失：{', '.join(missing)}")  # 显式声明跳过原因
    assert missing == []  # 全部可用
    assert find_backend_for_capability("elements") == "periodictable"  # 元素能力命中
    assert find_backend_for_capability("equilibrium") == "chempy"  # 平衡能力命中
    assert find_backend_for_capability("crystals") == "pymatgen"  # 晶体能力命中
    assert find_backend_for_capability("tabular") == "pandas"  # 表格能力命中
    assert find_backend_for_capability("labeled_array") == "xarray"  # 标注数组能力命中


@requires_periodictable  # 仅在 periodictable 可用时执行
def test_real_periodictable_elements():  # 测试 periodictable 真实元素数据
    """验证按符号查询真实元素质量（elements.symbol，而非按原子序数索引）。"""
    adapter = PeriodicTableAdapter()  # 构造适配器
    res = adapter.compute("Fe")  # 铁
    assert res.backend == "periodictable"  # 使用真实后端而非内置回退
    assert res.value == pytest.approx(55.845, abs=1e-3)  # 与 IUPAC 值一致
    assert adapter.compute("O").value == pytest.approx(15.999, abs=1e-3)  # 氧
    assert adapter.compute("C").value == pytest.approx(12.011, abs=1e-3)  # 碳
    assert find_backend_for_capability("elements") == "periodictable"  # 能力发现命中
    with pytest.raises(pl.DataNotFoundError):  # 未知元素：外部与内置表均无此符号
        adapter.compute("Xx")  # 两级查询均失败


@requires_chempy  # 仅在 chempy 可用时执行
def test_real_chempy_balance():  # 测试 chempy 真实方程式配平
    """验证甲烷燃烧配平、异常输入与能力发现。"""
    adapter = ChempyAdapter()  # 构造适配器
    res = adapter.compute(["CH4", "O2"], ["CO2", "H2O"])  # 甲烷燃烧
    assert res.backend == "chempy"  # 使用真实后端
    assert res.value["reactants"] == {"CH4": 1.0, "O2": 2.0}  # 反应物系数
    assert res.value["products"] == {"CO2": 1.0, "H2O": 2.0}  # 产物系数
    res2 = adapter.compute({"KMnO4", "HCl"}, {"KCl", "MnCl2", "H2O", "Cl2"})  # 高锰酸钾与浓盐酸
    assert res2.value["reactants"]["KMnO4"] == 2.0 and res2.value["reactants"]["HCl"] == 16.0  # 系数配平
    assert find_backend_for_capability("equilibrium") == "chempy"  # 能力发现命中
    with pytest.raises(ValidationError):  # 空反应物
        adapter.compute([], ["CO2"])  # 非法输入
    with pytest.raises(ValidationError):  # 非字符串化学式
        adapter.compute([1], ["CO2"])  # 非法类型
    with pytest.raises(pl.DataNotFoundError):  # 无法配平
        adapter.compute(["CH4"], ["H2O2"])  # 原子不守恒


@requires_pymatgen  # 仅在 pymatgen 可用时执行
def test_real_pymatgen_crystal(tmp_path):  # 测试 pymatgen 真实晶体计算
    """验证晶格参数体积、CIF 密度与异常处理。"""
    adapter = PymatgenAdapter()  # 构造适配器
    res = adapter.compute(7.865, 4.731, 9.421, alpha=90.0, beta=90.0, gamma=90.0)  # BaCl2 正交晶胞
    assert res.backend == "pymatgen"  # 使用真实后端
    assert res.value["volume_A3"] == pytest.approx(350.549, abs=1e-2)  # a·b·c
    mono = adapter.compute(3.51, 9.71, 8.05, beta=111.85)  # NaHCO3 单斜晶胞
    assert mono.value["volume_A3"] == pytest.approx(254.651, abs=1e-2)  # a·b·c·sin(beta)
    assert find_backend_for_capability("crystals") == "pymatgen"  # 能力发现命中
    with pytest.raises(ValidationError):  # 缺少轴长
        adapter.compute(3.0, 4.0)  # 参数不足
    with pytest.raises(ValidationError):  # 负轴长
        adapter.compute(-1.0, 2.0, 3.0)  # 非法参数
    with pytest.raises(ValidationError):  # 缺失 CIF
        adapter.compute(cif=str(tmp_path / "missing.cif"))  # 文件不存在


@requires_pandas  # 仅在 pandas 可用时执行
def test_real_pandas_backend():  # 测试 pandas 后端注册与真实导入
    """验证 pandas 经注册表加载且表格能力发现正确。"""
    import pandas as pd  # 仅在可用时导入
    backend = pl.core.get_backend("pandas")  # 经注册表加载
    assert backend is pd  # 加载的是同一个模块
    df = pd.DataFrame({"x": [1, 2, 3], "y": [4.0, 5.0, 6.0]})  # 构造表格
    assert list(df.columns) == ["x", "y"] and len(df) == 3  # 基本可用
    assert find_backend_for_capability("tabular") == "pandas"  # 能力发现命中


@requires_xarray  # 仅在 xarray 可用时执行
def test_real_xarray_backend():  # 测试 xarray 后端注册与真实导入
    """验证 xarray 经注册表加载且标注数组能力发现正确。"""
    import xarray as xr  # 仅在可用时导入
    backend = pl.core.get_backend("xarray")  # 经注册表加载
    assert backend is xr  # 加载的是同一个模块
    da = xr.DataArray([1.0, 2.0, 3.0], coords={"t": [10.0, 20.0, 30.0]}, dims="t")  # 构造标注数组
    assert float(da.sel(t=20.0)) == pytest.approx(2.0)  # 按坐标选取
    assert find_backend_for_capability("labeled_array") == "xarray"  # 能力发现命中


@requires_pint  # 仅在 pint 可用时执行
def test_real_pint_registry():  # 测试 pint 单位后端
    """验证 use_pint 返回的注册表可做复合单位与仿射温度换算。"""
    registry = pl.core.use_pint()  # 启用 pint
    try:  # 确保测试后恢复内置单位系统
        assert float(registry("1 bar").to("Pa").magnitude) == pytest.approx(100000.0)  # 压力换算
        assert float(registry("1 kcal").to("J").magnitude) == pytest.approx(4184.0)  # 能量换算
        assert float(registry("25 degC").to("K").magnitude) == pytest.approx(298.15)  # 摄氏转开尔文
        assert float(registry("1 kJ/mol").to("eV/particle").magnitude) == pytest.approx(0.010364, rel=1e-4)  # 摩尔能量换算
        assert find_backend_for_capability("units") == "pint"  # 能力发现命中 pint
    finally:  # 始终关闭 pint 后端
        assert pl.core.use_pint(False) is None  # 恢复内置单位系统


@requires_thermo  # 仅在 thermo 可用时执行
def test_real_thermo_vapor_pressure():  # 测试 thermo 真实物性后端
    """验证 thermo 路径按指定温度返回 Pa 单位的饱和蒸气压。"""
    adapter = ThermoPropertyAdapter()  # 构造适配器
    res = adapter.compute("water", 298.15)  # 25 °C
    assert res.backend == "thermo"  # 使用 thermo 而非回退
    assert res.value.unit == "Pa"  # 单位标记为 Pa
    assert res.value.magnitude == pytest.approx(3169.93, rel=1e-3)  # thermo 数值（实测 3169.93 Pa）
    hot = adapter.compute("water", 373.15)  # 100 °C
    assert hot.value.magnitude == pytest.approx(101325.0, rel=1e-2)  # 接近 1 atm（thermo 给 101418 Pa）
    assert hot.metadata["T"] == pytest.approx(373.15)  # 元数据记录实际温度
    q = pl.thermo.vapor_pressure("water", pl.Quantity(100.0, "degC"))  # 通用入口 + Quantity 温度
    assert q.magnitude == pytest.approx(101325.0, rel=1e-2)  # 与适配器一致
    q_antoine = pl.thermo.vapor_pressure("water", 298.15, backend="builtin")  # 强制内置 Antoine
    assert q_antoine.metadata["model"] == "Antoine"  # 内置路径元数据
    assert find_backend_for_capability("vapor_pressure") == "thermo"  # 能力发现命中 thermo
    with pytest.raises(ValidationError):  # 非法温度
        adapter.compute("water", -1.0)  # 负开尔文


@requires_rdkit  # 仅在 RDKit 可用时执行
def test_real_rdkit_smiles():  # 测试 RDKit 真实解析
    """验证 SMILES 解析的分子式、精确质量与平均摩尔质量。"""
    adapter = SmilesAdapter()  # 构造适配器
    ethanol = adapter.compute("CCO")  # 乙醇
    assert ethanol.backend == "rdkit"  # 来源为 RDKit
    assert ethanol.value["formula"] == "C2H6O"  # 分子式
    assert ethanol.value["exact_mass"] == pytest.approx(46.0419, abs=1e-3)  # 单同位素质量
    assert ethanol.value["molar_mass"] == pytest.approx(46.069, abs=0.01)  # 平均摩尔质量
    ester = adapter.compute("CC(=O)OCC")  # 乙酸乙酯
    assert ester.value["formula"] == "C4H8O2"  # 分子式
    assert ester.value["molar_mass"] == pytest.approx(88.106, abs=0.01)  # 平均摩尔质量
    assert find_backend_for_capability("smiles") == "rdkit"  # 能力发现命中 rdkit
    with pytest.raises(pl.DataNotFoundError):  # 非法 SMILES
        adapter.compute("C1CC")  # 未闭合环
    with pytest.raises(ValidationError):  # 空字符串
        adapter.compute("")  # 非法输入


@requires_ase  # 仅在 ASE 可用时执行
def test_real_ase_structure(tmp_path):  # 测试 ASE 真实结构读取
    """验证 ASE 读取 XYZ 文件与 Atoms 对象两种入口。"""
    from ase import Atoms  # 仅在 ASE 可用时导入

    xyz = tmp_path / "water.xyz"  # 临时 XYZ 文件
    xyz.write_text("3\nwater\nO 0.000 0.000 0.000\nH 0.757 0.586 0.000\nH -0.757 0.586 0.000\n", encoding="utf-8")  # 写入水分子
    adapter = ASEAdapter()  # 构造适配器
    res = adapter.compute(str(xyz))  # 从文件读取
    assert res.backend == "ase"  # 来源为 ASE
    assert res.value["symbols"] == ["O", "H", "H"]  # 元素顺序保持文件顺序
    assert res.value["positions"].shape == (3, 3)  # 坐标形状
    assert res.value["masses"][0] == pytest.approx(15.999, abs=1e-3)  # 氧原子质量
    atoms = Atoms("H2O", positions=[[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])  # 内存对象
    res2 = adapter.compute(atoms)  # 从对象读取
    assert res2.metadata["natoms"] == 3  # 原子数
    assert res2.value["positions"].shape == (3, 3)  # 坐标形状
    assert find_backend_for_capability("atoms") == "ase"  # 能力发现命中 ase
    with pytest.raises(ValidationError):  # 缺失文件
        adapter.compute(str(tmp_path / "missing.xyz"))  # 文件不存在
    with pytest.raises(ValidationError):  # 非 Atoms 对象
        adapter.compute(123)  # 非法输入


@requires_cantera  # 仅在 Cantera 可用时执行
def test_real_cantera_mechanism():  # 测试 Cantera 真实机理计算
    """验证 gri30 机理加载、富氧甲烷平衡组成与异常处理。"""
    adapter = CanteraAdapter()  # 构造适配器
    info = adapter.compute("gri30.yaml")  # 仅加载机理
    assert info.backend == "cantera"  # 来源为 Cantera
    assert info.value["n_species"] == 53 and info.value["n_reactions"] == 325  # gri30 规模
    assert "CH4" in info.value["species"] and "CO2" in info.value["species"]  # 关键物种存在
    eq = adapter.compute("gri30.yaml", T=1500, P=101325, equilibrate=True, composition={"CH4": 1.0, "O2": 2.0})  # 富氧燃烧
    assert eq.metadata["equilibrated"] is True  # 已执行平衡
    x = eq.value["X"]  # 平衡摩尔分数
    assert sum(x.values()) == pytest.approx(1.0)  # 归一
    assert x["H2O"] > 0.5 and x["CO2"] > 0.2  # 主要产物为 H2O 与 CO2
    assert x["CH4"] < 1e-3  # 甲烷基本耗尽
    assert eq.value["T"] == pytest.approx(1500.0, rel=1e-9)  # 等温等压平衡保持 T
    assert eq.value["P"] == pytest.approx(101325.0, rel=1e-9)  # 保持 P
    q = adapter.compute("gri30.yaml", T=pl.Quantity(1000.0, "K"), P=pl.Quantity(1.0, "bar"))  # Quantity 温压
    assert q.value["T"] == pytest.approx(1000.0) and q.value["P"] == pytest.approx(1e5)  # 单位换算生效
    assert find_backend_for_capability("mechanism") == "cantera"  # 能力发现命中 cantera
    with pytest.raises(ValidationError):  # 非法组成键
        adapter.compute("gri30.yaml", composition={"NOT_A_SPECIES": 1.0})  # 未知物种
    with pytest.raises(ValidationError):  # 空组成
        adapter.compute("gri30.yaml", composition={})  # 空字典
    with pytest.raises(ValidationError):  # 负摩尔分数
        adapter.compute("gri30.yaml", composition={"CH4": -0.1})  # 非法值
    with pytest.raises(ValidationError):  # 负温度
        adapter.compute("gri30.yaml", T=-10.0)  # 非法温度
