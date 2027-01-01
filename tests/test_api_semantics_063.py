# -*- coding: utf-8 -*-
"""0.6.3 回归测试：物理/数学模块 API 语义与一致性（Issue #A~#E）。"""

import math

import numpy as np
import pytest

from pylab.kinetics import half_life
from pylab.linalg import cond, det, eig, lstsq, qr, rank, svd
from pylab.spectroscopy import wavenumber_to_wavelength, wavelength_to_energy
from pylab.structure import angle, vector_angle
from pylab.structure.formula import Formula


# ---------- Issue #A：angle 顶点语义 ----------

def test_angle_vertex_semantics_right_angle():  # 直角基准
    """以 b 为顶点的 ∠abc：正交向量得 90°。"""  # 函数文档字符串
    assert angle((1, 0, 0), (0, 0, 0), (0, 1, 0)) == pytest.approx(90.0)


def test_angle_water_hoh_104_52():  # 水分子键角回归（NIST 平衡几何）
    """水分子 H-O-H 键角：顶点为 O，期望 104.52°。"""  # 函数文档字符串
    d, half = 0.9572, math.radians(104.52)  # O-H 键长与半键角
    h1 = (d * math.sin(half / 2), d * math.cos(half / 2), 0.0)  # 氢 1 坐标
    h2 = (-d * math.sin(half / 2), d * math.cos(half / 2), 0.0)  # 氢 2 坐标
    assert angle(h1, (0.0, 0.0, 0.0), h2) == pytest.approx(104.52, abs=1e-9)  # 顶点语义验证


def test_angle_vector_center_is_geometric_not_bond():  # 苯环中心语义澄清
    """以环中心为顶点得到几何向量夹角（60°），不是环内角 120°。"""  # 函数文档字符串
    c2 = (math.cos(math.pi / 3), math.sin(math.pi / 3), 0.0)  # 相邻碳坐标
    got = angle((1.0, 0.0, 0.0), (0.0, 0.0, 0.0), c2)  # 以中心为顶点
    assert got == pytest.approx(60.0, abs=1e-9)  # 几何夹角为 60°


def test_vector_angle_alias_matches_angle():  # 别名一致性
    """vector_angle 与 angle 结果完全一致。"""  # 函数文档字符串
    assert vector_angle((1, 0, 0), (0, 0, 0), (0, -1, 0)) == pytest.approx(90.0)  # 别名可用


# ---------- Issue #B：光谱换算 Quantity 返回 ----------

def test_wavenumber_to_wavelength_default_float():  # 默认行为兼容
    """默认仍返回 float，CO 伸缩 2143 cm^-1 → 4.666 μm。"""  # 函数文档字符串
    v = wavenumber_to_wavelength(2143.0)  # 默认调用
    assert isinstance(v, float)  # 类型不变
    assert v == pytest.approx(4.666356, abs=1e-5)  # NIST 基频


def test_wavenumber_to_wavelength_quantity():  # Quantity 返回
    """return_quantity=True 返回带 μm 量纲的 Quantity。"""  # 函数文档字符串
    q = wavenumber_to_wavelength(2143.0, return_quantity=True)  # 量纲调用
    assert float(q.magnitude) == pytest.approx(4.666356, abs=1e-5)  # 数值一致
    assert str(q.unit).lower().startswith(("um", "micrometer", "μm"))  # 单位为微米


def test_wavelength_to_energy_regression_nist():  # NIST 光谱常数回归
    """Hα 656.28 nm → 1.889 eV；Ly-α 121.567 nm → 10.199 eV。"""  # 函数文档字符串
    assert wavelength_to_energy(656.28) == pytest.approx(1.889, abs=1e-3)  # 巴尔末 α
    assert wavelength_to_energy(121.567) == pytest.approx(10.199, abs=1e-3)  # 莱曼 α
    q = wavelength_to_energy(656.28, return_quantity=True)  # 量纲调用
    assert float(q.magnitude) == pytest.approx(1.889, abs=1e-3)  # 数值一致


# ---------- Issue #C：分解结果类解包 ----------

def test_svd_unpack_numpy_style():  # numpy 迁移写法
    """u, s, vh = svd(A) 解包与 numpy 完全一致。"""  # 函数文档字符串
    a = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])  # 长方矩阵
    u, s, vh = svd(a, full_matrices=False)  # 解包
    assert np.allclose(u @ np.diag(s) @ vh, a)  # 重构一致


def test_qr_eig_lstsq_unpack():  # 其余结果类解包
    """QRResult / EigenResult / LeastSquaresResult 均支持解包。"""  # 函数文档字符串
    q, r = qr(np.array([[1.0, 2.0], [3.0, 4.0]]))  # QR 解包
    assert np.allclose(q @ r, np.array([[1.0, 2.0], [3.0, 4.0]]))  # 重构一致
    w, v = eig(np.diag([1.0, 2.0]))  # 特征分解解包
    assert np.allclose(np.sort(w), [1.0, 2.0])  # 特征值一致
    x, res, rk_, sv_ = lstsq(np.array([[1.0, 0.0], [1.0, 1.0], [1.0, 2.0]]), np.array([6.0, 0.0, 0.0]))  # 最小二乘解包
    assert np.allclose(x, [5.0, -3.0])  # 正规方程解析解一致


# ---------- Issue #D：half_life 一级反应 c0 可省 ----------

def test_half_life_first_order_none_c0():  # 一级反应免 c0
    """half_life(None, k) 合法且返回 ln2/k。"""  # 函数文档字符串
    t = half_life(None, 1.209e-4)  # ¹⁴C 衰变常数
    assert t == pytest.approx(5734.6, rel=1e-3)  # ≈5730 a
    assert t == pytest.approx(math.log(2) / 1.209e-4, rel=1e-12)  # 解析一致


def test_half_life_radon222():  # ²²²Rn 经典核素
    """k=0.1811 /d 对应 ²²²Rn 半衰期 ≈3.8235 d。"""  # 函数文档字符串
    assert half_life(None, 0.1811) == pytest.approx(3.8235, rel=5e-3)  # 文献值


def test_half_life_higher_order_requires_c0():  # 非一级仍需 c0
    """二级反应省略 c0 应抛 ValidationError。"""  # 函数文档字符串
    from pylab.core.exceptions import ValidationError  # 导入异常
    with pytest.raises(ValidationError):  # 必须报错
        half_life(None, 0.5, order=2.0)  # 缺初始浓度
    assert half_life(0.1, 0.5, order=2.0) == pytest.approx(20.0)  # 1/(k·c0)


# ---------- Issue #E：真实数据回归 ----------

def test_molar_mass_iupac():  # IUPAC 分子量
    """H2O 18.015、C6H6 78.114 g/mol（IUPAC 圆整值）。"""  # 函数文档字符串
    assert Formula("H2O").molar_mass == pytest.approx(18.01528, abs=1e-2)  # 水
    assert Formula("C6H6").molar_mass == pytest.approx(78.11184, abs=1e-2)  # 苯


def test_linalg_analytic_regressions():  # 解析解回归
    """det / cond / rank 与解析值一致。"""  # 函数文档字符串
    assert det([[4.0, 7.0], [2.0, 6.0]]) == pytest.approx(10.0, abs=1e-12)  # 行列式
    assert cond(np.eye(4)) == pytest.approx(1.0, abs=1e-12)  # 单位矩阵条件数
    assert rank([[1.0, 2.0], [2.0, 4.0]]) == 1  # 亏秩识别
