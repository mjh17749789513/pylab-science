"""晶体材料子包测试（0.8.0）：Lattice / Structure / CIF 读写 / XRD 模拟。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入库内异常
from pylab.materials import Lattice, Structure, XRDResult, xrd_pattern  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def test_lattice_cubic_volume_and_matrix():  # 立方晶格体积与基矢
    lat = Lattice.cubic(4.21)  # 构造立方晶格
    assert lat.volume == pytest.approx(4.21**3, rel=1e-12)  # 体积 = a³
    mat = lat.matrix  # 取基矢矩阵
    assert np.allclose(np.linalg.norm(mat, axis=1), 4.21)  # 三个基矢长度均为 a
    assert np.allclose(mat @ mat.T, np.eye(3) * 4.21**2, atol=1e-12)  # 立方基矢相互正交


def test_lattice_hexagonal_reciprocal_d_hkl():  # 六方晶格倒格矢与面间距
    lat = Lattice.hexagonal(3.21, 5.15)  # 构造六方晶格
    assert lat.d_hkl(0, 0, 1) == pytest.approx(5.15, rel=1e-9)  # (001) 面间距 = c
    assert lat.d_hkl(1, 0, 0) == pytest.approx(3.21 * np.sqrt(3) / 2, rel=1e-6)  # (100) 面间距 = a√3/2
    with pytest.raises(ValidationError):  # (000) 非法
        lat.d_hkl(0, 0, 0)  # 应抛异常


def test_lattice_degenerate_angles_rejected():  # 退化夹角被拒绝
    with pytest.raises(ValidationError):  # 夹角 180° 线性退化
        Lattice(4.0, 4.0, 4.0, alpha=90.0, beta=90.0, gamma=180.0)  # 应抛异常
    with pytest.raises(ValidationError):  # 负晶格常数非法
        Lattice(-1.0, 4.0, 4.0)  # 应抛异常


def test_lattice_immutable():  # 晶格不可变
    lat = Lattice.cubic(4.21)  # 构造晶格
    with pytest.raises(AttributeError):  # 修改字段应被拒绝
        lat.a = 5.0  # 触发不可变守卫


def test_structure_density_formula_and_distance():  # 结构密度、化学式与距离
    s = Structure(Lattice.cubic(4.21), ["Mg", "O", "Mg", "O"],  # 构造 MgO 示例结构
                  [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]])  # 位点分数坐标
    assert s.formula() == "MgO"  # 化学式约简正确
    assert s.density == pytest.approx(1.79, rel=0.02)  # 理论密度约 1.79 g/cm³
    assert s.distance(0, 1) == pytest.approx(2.105, rel=1e-6)  # 最小镜像 Mg–O 距离 = a/2
    assert s.cart_coords.shape == (4, 3)  # 笛卡尔坐标形状
    assert s.composition() == {"Mg": 2, "O": 2}  # 组成统计


def test_structure_fractional_wrapping_and_neighbors():  # 分数坐标折叠与近邻
    s = Structure(Lattice.cubic(4.0), ["Na", "Cl"],  # 构造两位点结构
                  [[1.25, -0.25, 0.0], [0.0, 0.0, 0.0]])  # 超出 [0,1) 的坐标
    assert np.allclose(s.frac_coords[0], [0.25, 0.75, 0.0])  # 坐标折叠到 [0,1)
    near = s.neighbors(1, 5.0)  # 查询位点 1 半径 5 Å 内近邻
    assert len(near) == 1 and near[0][0] == 0  # 位点 0 在截断内
    assert near[0][2] == pytest.approx(np.sqrt(2.0), rel=1e-9)  # 距离 = √(1²+1²) = 2√2 Å


def test_cif_roundtrip(tmp_path):  # CIF 写读回环
    lat = Lattice(4.5, 4.0, 3.5, alpha=88.0, beta=95.0, gamma=100.0)  # 三斜晶格
    s = Structure(lat, ["Fe", "O"], [[0.1, 0.2, 0.3], [0.6, 0.7, 0.8]])  # 一般位置结构
    path = tmp_path / "sample.cif"  # 临时文件
    s.to(str(path))  # 写出 CIF
    s2 = Structure.from_file(str(path))  # 读回
    assert np.allclose(s2.lattice.parameters, lat.parameters, atol=1e-6)  # 晶格参数回环一致
    assert s2.species == s.species  # 物种一致
    assert np.allclose(s2.frac_coords, s.frac_coords, atol=1e-6)  # 坐标回环一致


def test_cif_missing_cell_rejected(tmp_path):  # 缺失晶胞参数的 CIF 被拒绝
    path = tmp_path / "bad.cif"  # 构造残缺 CIF
    path.write_text("data_x\n_cell_length_a 4.0\n")  # 只有 a 无其余参数
    with pytest.raises(ValidationError):  # 解析应失败
        Structure.from_file(str(path))  # 应抛异常


def test_xrd_bragg_positions():  # XRD 峰位满足 Bragg 条件
    s = Structure(Lattice.cubic(4.21), ["Mg", "O", "Mg", "O"],  # MgO 示例结构
                  [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]])  # 位点
    x = xrd_pattern(s)  # CuKa 默认波长
    assert isinstance(x, XRDResult)  # 返回类型
    lam = 1.5406  # CuKa 波长
    for tt, hkl in zip(x.two_theta, x.hkl):  # 逐峰校验
        d = s.lattice.d_hkl(*hkl)  # 晶面间距
        expected = np.degrees(2 * np.arcsin(lam / (2 * d)))  # Bragg 公式
        assert tt == pytest.approx(expected, abs=1e-3)  # 峰位精确
    assert x.intensity.max() == pytest.approx(100.0)  # 归一化最大强度 100
    assert len(x) == x.two_theta.size  # 峰数一致


def test_xrd_range_and_wavelength_validation():  # XRD 参数校验
    s = Structure(Lattice.cubic(4.0), ["Si"], [[0, 0, 0]])  # 单原子结构
    with pytest.raises(ValidationError):  # 非法范围
        xrd_pattern(s, two_theta_range=(90, 10))  # 上下界颠倒应抛异常
    with pytest.raises(ValidationError):  # 非法波长名
        xrd_pattern(s, wavelength="XyzKa")  # 未知特征线应抛异常
    x = xrd_pattern(s, wavelength=0.7107, two_theta_range=(5, 60))  # MoKa 数值波长
    assert x.two_theta.size > 0  # 能给出峰
