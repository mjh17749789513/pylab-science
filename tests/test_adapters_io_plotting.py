"""适配器、绘图、IO、兼容层与命令行全功能测试。"""  # 模块文档字符串

import re  # 导入正则模块用于读取 pyproject 版本
import warnings  # 导入警告模块
from pathlib import Path  # 导入路径类

import matplotlib.pyplot as plt  # 导入 Matplotlib 用于图形断言
import numpy as np  # 导入 NumPy 用于坐标数组
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.adapters import ASEAdapter, CanteraAdapter, PeriodicTableAdapter, SmilesAdapter, ThermoPropertyAdapter, find_backend_for_capability  # 导入适配器
from pylab.core.exceptions import BackendNotFoundError, DataNotFoundError, ValidationError  # 导入异常类
from pylab.io import load_spectrum_csv, load_xyz, save_results_json  # 导入 IO 函数
from pylab.plotting import get_style, plot_kinetics, plot_phase_curve, plot_reaction_energy, plot_spectrum, plot_titration, save_figure, set_style  # 导入绘图函数

__all__ = []  # 测试模块无公开导出


def test_top_level_isolation():  # 测试顶层命名空间隔离
    """验证顶层不批量导出 matplotlib.pylab 绘图函数。"""  # 函数文档字符串
    pyproject = (Path(__file__).resolve().parent.parent / "pyproject.toml").read_text(encoding="utf-8")  # 读取打包元数据
    expected_version = re.search(r'^version = "([^"]+)"', pyproject, re.M).group(1)  # 提取声明版本
    assert pl.__version__ == expected_version  # 运行时版本与打包元数据一致
    assert not hasattr(pl, "plot")  # 不污染顶层 plot 命名
    assert hasattr(pl, "thermo") and hasattr(pl, "plotting")  # 领域命名空间存在
    with warnings.catch_warnings(record=True) as caught:  # 捕获警告
        warnings.simplefilter("always")  # 允许全部警告
        old = pl.compat.get_matplotlib_pylab()  # 获取兼容入口
    assert old is not None  # 返回旧模块
    assert any(issubclass(w.category, DeprecationWarning) for w in caught)  # 发出弃用警告


def test_cli_and_data():  # 测试命令行与内置数据
    """验证 CLI 子命令输出与内置数据集查询。"""  # 函数文档字符串
    assert pl.cli.main(["version"]) == 0  # version 命令
    assert pl.cli.main(["backends"]) == 0  # backends 命令
    assert pl.cli.main(["data"]) == 0  # data 命令
    assert pl.data.get_element("Fe")[0] == 26  # 元素查询
    assert pl.data.get_antoine("water")["A"] > 0  # Antoine 查询
    assert pl.data.get_thermo("CO2(g)")[0] < 0  # 热化学查询
    with pytest.raises(DataNotFoundError):  # 期望数据异常
        pl.data.get_element("Zz")  # 未知元素


def test_adapters():  # 测试适配器与降级
    """验证周期表与物性适配器回退、能力发现与缺失后端异常。"""  # 函数文档字符串
    pt = PeriodicTableAdapter()  # 构造周期表适配器
    res = pt.compute("C")  # 查询碳
    assert res.value == pytest.approx(12.011)  # 质量正确
    assert res.backend in ("builtin", "periodictable")  # 来源合法
    thermo_adapter = ThermoPropertyAdapter()  # 构造物性适配器
    pres = thermo_adapter.compute("water", 298.15)  # 25 摄氏度蒸气压
    assert pres.value.magnitude == pytest.approx(3167.0, rel=1e-2)  # 3167 Pa 附近
    assert pres.backend in ("builtin", "thermo")  # 来源为内置或 thermo
    ph = thermo_adapter.compute("water", 373.15)  # 100 摄氏度蒸气压
    assert ph.value.magnitude == pytest.approx(101325.0, rel=1.5e-2)  # 必须真正按 T 计算，约 1 atm
    assert find_backend_for_capability("array") == "numpy"  # 能力发现命中核心后端
    assert find_backend_for_capability("elements") in (None, "periodictable")  # 可选后端按环境决定
    assert find_backend_for_capability("no_such_capability") is None  # 无能力返回 None
    if SmilesAdapter().is_available():  # 已安装 RDKit 时走真实解析路径
        out = SmilesAdapter().compute("CCO")  # 乙醇
        assert out.backend == "rdkit"  # 来源为 RDKit
        assert out.value["formula"] == "C2H6O"  # 分子式正确
        assert out.value["molar_mass"] == pytest.approx(46.069, abs=0.01)  # 平均摩尔质量
        with pytest.raises(DataNotFoundError):  # 非法 SMILES 抛数据异常
            SmilesAdapter().compute("C1CC")  # 未闭合环
    else:  # 未安装时验证缺失降级
        with pytest.raises(BackendNotFoundError):  # 期望后端异常
            SmilesAdapter().compute("CCO")  # RDKit 缺失
    if ASEAdapter().is_available():  # 已安装 ASE 时走真实解析路径
        from ase import Atoms  # 仅在 ASE 可用时导入用于构造对象
        atoms = Atoms("H2O", positions=[[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])  # 水分子
        out = ASEAdapter().compute(atoms)  # 提取结构
        assert out.backend == "ase"  # 来源为 ASE
        assert out.value["positions"].shape == (3, 3)  # 坐标形状
        assert out.value["symbols"] == ["H", "H", "O"] or out.value["symbols"] == ["O", "H", "H"]  # 元素符合
        with pytest.raises(ValidationError):  # 文件不存在应抛参数异常
            ASEAdapter().compute("definitely_missing_structure.xyz")  # 缺失文件
    else:  # 未安装时验证缺失降级
        with pytest.raises(BackendNotFoundError):  # 期望后端异常
            ASEAdapter().compute("mol.xyz")  # ASE 缺失
    if CanteraAdapter().is_available():  # 已安装 Cantera 时加载内置 gri30 机理
        out = CanteraAdapter().compute("gri30.yaml", T=1500, P=101325, equilibrate=True, composition={"CH4": 1.0, "O2": 2.0})  # 甲烷富氧燃烧平衡
        assert out.backend == "cantera"  # 来源为 Cantera
        assert out.value["n_species"] > 0 and out.value["n_reactions"] > 0  # 机理非空
        assert sum(out.value["X"].values()) == pytest.approx(1.0)  # 摩尔分数归一
        assert out.value["X"]["H2O"] > 0.5  # 主要产物为水
        with pytest.raises(ValidationError):  # 未知物种应抛参数异常
            CanteraAdapter().compute("gri30.yaml", composition={"NOT_A_SPECIES": 1.0})  # 非法组成
    else:  # 未安装时验证缺失降级
        with pytest.raises(BackendNotFoundError):  # 期望后端异常
            CanteraAdapter().compute("mech.yaml")  # Cantera 缺失


def test_plotting(tmp_path):  # 测试全部绘图函数与导出
    """验证谱图、动力学、滴定、相曲线与能量图输出及异常。"""  # 函数文档字符串
    set_style("publication")  # 设置出版样式
    assert "publication" in get_style()  # 样式表可读
    with pytest.raises(ValidationError):  # 期望样式异常
        set_style("unknown")  # 非法样式
    sp = pl.spectroscopy.simulate_spectrum([(1500, 1.0)], (1400, 1600, 201), fwhm=20)  # 构造谱图
    ax = plot_spectrum(sp, peak_labels=True, label="sim")  # 绘制谱图
    out = save_figure(ax, tmp_path / "nested" / "spec.png", dpi=72)  # 导出 PNG（父目录不存在时自动创建）
    assert out.exists() and out.stat().st_size > 0  # 文件已生成
    r1 = pl.kinetics.Reaction("A->B", {"A": -1.0, "B": 1.0}, 0.2)  # 一级反应
    sol = pl.kinetics.solve_reactor(["A", "B"], [r1], {"A": 1.0, "B": 0.0}, (0, 5), n_points=11)  # 求解
    ax2 = plot_kinetics(sol)  # 绘制动力学曲线
    assert len(ax2.lines) == 2  # 两条物种曲线
    titr = pl.kinetics.titration_curve(1.8e-5, 0.1, 0.05, 0.1, n_points=21)  # 滴定计算
    ax3 = plot_titration(titr)  # 绘制滴定曲线
    assert len(ax3.lines) >= 1  # 存在曲线
    ax4 = plot_phase_curve("water", np.linspace(280.0, 360.0, 10))  # 绘制蒸气压曲线
    assert ax4.get_yscale() == "log"  # 对数纵轴
    rr = pl.thermo.reaction_thermochemistry({"CO(g)": -1, "H2O(g)": -1, "CO2(g)": 1, "H2(g)": 1})  # 反应热力学
    ax5 = plot_reaction_energy(rr)  # 绘制能量图
    assert len(ax5.patches) == 3  # 三根柱
    plt.close("all")  # 关闭所有图形
    with pytest.raises(ValidationError):  # 期望类型异常
        plot_spectrum("bad")  # 非 Spectrum
    with pytest.raises(ValidationError):  # 期望导出异常
        save_figure("bad", tmp_path / "x.png")  # 非 Figure/Axes


def test_io(tmp_path):  # 测试 CSV、XYZ 与 JSON 读写
    """验证谱图 CSV、分子 XYZ 与结果 JSON 的读写及异常。"""  # 函数文档字符串
    csv_path = tmp_path / "nested" / "data.csv"  # CSV 路径（父目录不存在时自动创建）
    pl.spectroscopy.Spectrum([1, 2, 3], [0.1, 1.0, 0.1]).save_csv(csv_path)  # 保存谱图
    sp = load_spectrum_csv(csv_path)  # 读取谱图
    assert sp.x.size == 3  # 行数一致
    xyz_path = tmp_path / "mol.xyz"  # XYZ 路径
    xyz_path.write_text("2\nwater\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\n", encoding="utf-8")  # 写入 XYZ
    symbols, coords = load_xyz(xyz_path)  # 读取 XYZ
    assert symbols == ["O", "H"]  # 元素符号
    assert coords.shape == (2, 3)  # 坐标形状
    assert load_xyz(xyz_path)[1][1, 2] == pytest.approx(0.96)  # 坐标值
    json_path = save_results_json({"energy": np.float64(1.5), "coords": coords}, tmp_path / "out.json")  # 保存 JSON
    assert json_path.exists()  # JSON 文件存在
    xyz_path.write_text("bad\n", encoding="utf-8")  # 写入不完整 XYZ
    with pytest.raises(ValidationError):  # 期望 XYZ 格式异常
        load_xyz(xyz_path)  # 读取不完整 XYZ
    with pytest.raises(ValidationError):  # 期望 JSON 类型异常
        save_results_json([1, 2], tmp_path / "bad.json")  # 非字典输入
