"""通用材料估算模型全功能测试：正常路径与异常抛出。"""  # 模块文档字符串

import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 导入被测包
from pylab.research import materials as m  # 导入通用材料模型模块
from pylab.core.constants import R  # 导入物理常数

__all__ = []  # 测试文件无公开导出


def test_crystal_density_cubic_and_tetragonal():  # 测试立方与四方晶胞密度
    """验证 KCl 立方晶胞与 MnO2 四方晶胞的 X 射线密度计算。"""  # 函数文档字符串
    rho_kcl = m.crystal_density(74.551e-3, 629.2e-12, Z=4.0)  # KCl 面心立方
    assert rho_kcl == pytest.approx(1987.9, rel=1e-3)  # 约 1.988 g/cm^3
    rho_mno2 = m.crystal_density(86.9368e-3, 4.4008e-10, c=2.8745e-10, Z=2.0)  # β-MnO2 金红石型
    assert rho_mno2 == pytest.approx(5186.3, rel=1e-3)  # 约 5.186 g/cm^3
    with pytest.raises(pl.ValidationError):  # 期望质量异常
        m.crystal_density(-1.0, 1e-9)  # 负摩尔质量
    with pytest.raises(pl.ValidationError):  # 期望 Z 异常
        m.crystal_density(0.1, 1e-9, Z=0.0)  # 零 Z
    with pytest.raises(pl.ValidationError):  # 期望 c 轴异常
        m.crystal_density(0.1, 1e-9, c=-1e-9)  # 负 c 轴


def test_crystal_density_general_cells():  # 测试正交/单斜/三斜晶胞与显式体积
    """验证通用晶胞公式、显式晶胞体积入口、Quantity 单位换算与参数异常分支。"""  # 函数文档字符串
    rho_bacl2 = m.crystal_density(  # BaCl2 正交晶胞 Pnma
        208.233e-3, pl.Quantity(786.5, "pm"), pl.Quantity(942.1, "pm"), Z=4.0,  # 摩尔质量、a 与 c
        b=pl.Quantity(473.1, "pm"),  # b 轴
    )  # 晶胞密度计算
    assert rho_bacl2 == pytest.approx(3945.5, rel=1e-3)  # 与五物质研究结果一致
    rho_nahco3 = m.crystal_density(  # NaHCO3 单斜晶胞 P2_1/c
        84.007e-3, pl.Quantity(3.51, "angstrom"), pl.Quantity(8.05, "angstrom"), Z=4.0,  # a 与 c
        b=pl.Quantity(9.71, "angstrom"), beta=111.85,  # b 轴与 beta 角
    )  # 晶胞密度计算
    assert rho_nahco3 == pytest.approx(2191.2, rel=1e-3)  # 约 2.191 g/cm^3
    rho_cubic = m.crystal_density(0.074551, 629.2e-12, Z=4.0)  # 立方 KCl 原始用法保持兼容
    assert m.crystal_density(0.074551, a=629.2e-12, Z=4.0) == pytest.approx(rho_cubic)  # 关键字 a 等价
    assert m.crystal_density(0.074551, cell_volume=(629.2e-12) ** 3, Z=4.0) == pytest.approx(rho_cubic)  # 显式体积入口等价
    assert m.crystal_density(0.074551, 629.2e-12, 629.2e-12, 4.0, b=629.2e-12) == pytest.approx(rho_cubic)  # 正交三轴 90 度退化为立方
    with pytest.raises(pl.ValidationError):  # 体积与轴长互斥
        m.crystal_density(0.1, 1e-9, cell_volume=1e-27)  # 同时给出 a 与 cell_volume
    with pytest.raises(pl.ValidationError):  # 缺少 a 与体积
        m.crystal_density(0.1)  # 两者都未给出
    with pytest.raises(pl.ValidationError):  # 给出 b 但缺少 c
        m.crystal_density(0.1, 1e-9, b=1e-9)  # c 缺失
    with pytest.raises(pl.ValidationError):  # 晶胞角超出范围
        m.crystal_density(0.1, 1e-9, b=1e-9, c=1e-9, alpha=200.0)  # 角度 200 度非法
    with pytest.raises(pl.ValidationError):  # 角度组合导致体积因子非正
        m.crystal_density(0.1, 1e-9, b=1e-9, c=1e-9, alpha=170.0, beta=170.0, gamma=170.0)  # 退化组合
    with pytest.raises(pl.ValidationError):  # 负晶胞体积
        m.crystal_density(0.1, cell_volume=-1e-27)  # 非法体积


def test_lattice_energy_models():  # 测试 Born-Landé 与 Kapustinskii 晶格能
    """验证两种离子晶格能模型的数值与异常分支。"""  # 函数文档字符串
    u_bl = m.born_lande_lattice_energy(1.0, 1.0, 314.6e-12, born_exponent=9.0)  # KCl Born-Landé
    assert u_bl == pytest.approx(-686.0e3, rel=1e-3)  # 约 -686 kJ/mol
    u_kap = m.kapustinskii_lattice_energy(2.0, 1.0, 1.0, 319.0)  # Kapustinskii 估算
    assert u_kap == pytest.approx(-672.1e3, rel=1e-3)  # 约 -672 kJ/mol
    with pytest.raises(pl.ValidationError):  # 期望 Born 指数异常
        m.born_lande_lattice_energy(1.0, 1.0, 314.6e-12, born_exponent=1.0)  # 指数等于 1
    with pytest.raises(pl.ValidationError):  # 期望电荷异常
        m.born_lande_lattice_energy(-1.0, 1.0, 314.6e-12)  # 负电荷数
    with pytest.raises(pl.ValidationError):  # 期望半径异常
        m.kapustinskii_lattice_energy(2.0, 1.0, 1.0, 30.0)  # 半径和小于 34.5 pm


def test_rackett_liquid_density():  # 测试 Rackett 饱和液体密度
    """验证乙醇 Rackett 密度计算与超临界/参数异常。"""  # 函数文档字符串
    rho = m.rackett_liquid_density(293.15, 514.0, 6.324e6, 0.250, 46.0684e-3)  # 20 °C 乙醇
    assert rho == pytest.approx(810.24, rel=1e-3)  # 约 810.2 kg/m^3
    with pytest.raises(pl.ValidationError):  # 期望 Z_ra 异常
        m.rackett_liquid_density(293.15, 514.0, 6.324e6, 1.2, 46.0684e-3)  # Z_ra >= 1
    with pytest.raises(pl.ValidationError):  # 期望超临界异常
        m.rackett_liquid_density(600.0, 514.0, 6.324e6, 0.250, 46.0684e-3)  # T > Tc


def test_vant_hoff_solubility():  # 测试 van't Hoff 溶解度标定与外推
    """验证两点标定溶解焓与溶解度外推的往返一致性。"""  # 函数文档字符串
    dh = m.calibrate_vant_hoff(293.15, 34.03, 373.15, 56.37)  # KCl 20/100 °C 标定
    assert dh == pytest.approx(5737.8, rel=1e-3)  # 表观溶解焓约 5.74 kJ/mol
    assert m.vant_hoff_solubility(293.15, 293.15, 34.03, dh) == pytest.approx(34.03)  # 参考点往返
    assert m.vant_hoff_solubility(373.15, 293.15, 34.03, dh) == pytest.approx(56.37)  # 第二点往返
    with pytest.raises(pl.ValidationError):  # 期望同温异常
        m.calibrate_vant_hoff(293.15, 34.03, 293.15, 56.37)  # T1 == T2
    with pytest.raises(pl.ValidationError):  # 期望溶解度异常
        m.vant_hoff_solubility(300.0, 293.15, -1.0, dh)  # 负参考溶解度


def test_arrhenius_viscosity():  # 测试 Arrhenius 黏度标定与计算
    """验证两点标定流动活化能与黏度计算的往返一致性。"""  # 函数文档字符串
    a, ea = m.calibrate_arrhenius_viscosity(273.15, 1.720e-3, 348.15, 0.452e-3)  # 乙醇 0/75 °C
    assert ea == pytest.approx(14088.9, rel=1e-3)  # 流动活化能约 14.09 kJ/mol
    assert m.arrhenius_viscosity(273.15, a, ea) == pytest.approx(1.720e-3, rel=1e-6)  # 第一点往返
    assert m.arrhenius_viscosity(348.15, a, ea) == pytest.approx(0.452e-3, rel=1e-6)  # 第二点往返
    with pytest.raises(pl.ValidationError):  # 期望同温异常
        m.calibrate_arrhenius_viscosity(273.15, 1.720e-3, 273.15, 0.452e-3)  # T1 == T2
    with pytest.raises(pl.ValidationError):  # 期望黏度异常
        m.arrhenius_viscosity(300.0, -1.0, ea)  # 负指前因子


def test_dulong_petit_heat_capacity():  # 测试杜隆-珀替热容
    """验证双原子与三原子固体的经典摩尔热容。"""  # 函数文档字符串
    assert m.dulong_petit_heat_capacity(2) == pytest.approx(6.0 * R)  # KCl 型双原子
    assert m.dulong_petit_heat_capacity(3) == pytest.approx(9.0 * R)  # MnO2 型三原子
    with pytest.raises(pl.ValidationError):  # 期望原子数异常
        m.dulong_petit_heat_capacity(0)  # 零原子数


def test_reaction_enthalpy_entropy_and_decomposition():  # 测试反应热力学与分解温度
    """验证分项焓熵计算、分解温度求解及异常抛出。"""  # 函数文档字符串
    hf = {"MnO2(s)": -520.0, "Mn2O3(s)": -959.0, "O2(g)": 0.0}  # 生成焓 kJ/mol
    s = {"MnO2(s)": 53.1, "Mn2O3(s)": 110.5, "O2(g)": 205.15}  # 标准熵 J/(mol·K)
    stoich = {"Mn2O3(s)": 2.0, "O2(g)": 1.0, "MnO2(s)": -4.0}  # 4MnO2 → 2Mn2O3 + O2
    dh, ds = m.reaction_enthalpy_entropy(stoich, hf, s)  # 计算反应焓与熵
    assert dh == pytest.approx(162000.0)  # ΔrH = 162 kJ/mol
    assert ds == pytest.approx(213.75)  # ΔrS ≈ 213.75 J/(mol·K)
    assert m.thermal_decomposition_temperature(stoich, hf, s) == pytest.approx(757.895, rel=1e-4)  # T_eq
    with pytest.raises(pl.ValidationError):  # 期望空字典异常
        m.reaction_enthalpy_entropy({}, hf, s)  # 空计量字典
    with pytest.raises(pl.DataNotFoundError):  # 期望缺物种异常
        m.reaction_enthalpy_entropy({"X": 1.0}, hf, s)  # 缺失数据
    with pytest.raises(pl.ValidationError):  # 期望熵减异常
        m.thermal_decomposition_temperature({"MnO2(s)": 1.0}, hf, s)  # ΔrS < 0


def test_ideal_solution_density_and_oxidation_number():  # 测试溶液密度与氧化数
    """验证体积加和溶液密度、电中性氧化数与异常分支。"""  # 函数文档字符串
    rho = m.ideal_solution_density(10.0, 1987.9, 998.2)  # 10% KCl 溶液
    assert rho == pytest.approx(1050.5, rel=1e-3)  # 约 1050.5 kg/m^3
    assert m.oxidation_number({"Mn": 1, "O": 2}, "Mn", "O", anion_ox=-2.0) == pytest.approx(4.0)  # Mn(IV)
    with pytest.raises(pl.ValidationError):  # 期望质量分数异常
        m.ideal_solution_density(101.0, 1987.9, 998.2)  # 超过 100%
    with pytest.raises(pl.DataNotFoundError):  # 期望元素缺失异常
        m.oxidation_number({"Mn": 1, "O": 2}, "Fe", "O")  # 不存在 Fe


def test_oxidation_number_known_ox_mapping():  # 测试多元素价态映射
    """验证 known_ox 映射处理 HCO3- 等共存体系及缺少映射时的异常。"""  # 函数文档字符串
    nahco3 = pl.structure.Formula("NaHCO3").counts  # 元素计数 Na1 H1 C1 O3
    assert m.oxidation_number(nahco3, "C", known_ox={"Na": 1, "H": 1, "O": -2}) == pytest.approx(4.0)  # C(+4)
    assert m.oxidation_number(nahco3, "C", "O", known_ox={"Na": 1, "H": 1, "O": -2}) == pytest.approx(4.0)  # 指定 anion 时仍以映射为准
    assert m.oxidation_number({"K": 1, "Mn": 1, "O": 4}, "Mn", known_ox={"K": 1, "O": -2}) == pytest.approx(7.0)  # KMnO4 中 Mn(+7)
    assert m.oxidation_number({"Fe": 1, "O": 1}, "Fe", "O", anion_ox=-2) == pytest.approx(2.0)  # 原二元用法保持兼容
    with pytest.raises(pl.DataNotFoundError):  # 映射缺少元素
        m.oxidation_number(nahco3, "C", known_ox={"Na": 1, "H": 1})  # 缺少 O
    with pytest.raises(pl.ValidationError):  # 待求元素不应在映射中
        m.oxidation_number(nahco3, "C", known_ox={"C": 4, "Na": 1, "H": 1, "O": -2})  # C 出现在 known_ox
    with pytest.raises(pl.ValidationError):  # 既无 anion 也无 known_ox
        m.oxidation_number(nahco3, "C")  # 无法确定其他元素价态
    with pytest.raises(pl.ValidationError):  # known_ox 类型非法
        m.oxidation_number(nahco3, "C", known_ox=[1, 1, 4, -2])  # 列表而非字典
    with pytest.raises(pl.ValidationError):  # 计数必须为正
        m.oxidation_number({"Na": 0, "C": 1, "O": 3}, "C", known_ox={"Na": 1, "O": -2})  # 零计数
    with pytest.raises(pl.ValidationError):  # 计数表为空
        m.oxidation_number({}, "C", known_ox={})  # 空字典


def test_dulong_petit_docstring_states_boundary():  # 测试适用边界写入文档
    """验证 Dulong-Petit 文档明确标注适用体系与失效风险。"""  # 函数文档字符串
    doc = m.dulong_petit_heat_capacity.__doc__ or ""  # 读取函数文档
    assert "重原子离子晶体" in doc and "高估" in doc  # 适用对象与失效提示均存在
