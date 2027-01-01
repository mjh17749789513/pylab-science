"""分子结构与几何子包全功能测试：元素、分子式与几何量。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于坐标数组
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import DataNotFoundError, ValidationError  # 导入异常类
from pylab.structure import formula, geometry  # 导入结构子模块

__all__ = []  # 测试模块无公开导出


def test_element_and_formula():  # 测试元素与分子式解析
    """验证元素查询、嵌套括号分子式、摩尔质量与质量分数。"""  # 函数文档字符串
    el = formula.Element.from_symbol("c")  # 大小写规范化查询碳
    assert el.atomic_number == 6  # 原子序数
    assert el.mass == pytest.approx(12.011)  # 相对原子质量
    assert formula.element_mass("O") == pytest.approx(15.999)  # 元素质量函数
    f = formula.Formula("Ca(OH)2")  # 解析氢氧化钙
    assert f.counts == {"Ca": 1, "O": 2, "H": 2}  # 元素计数
    assert f.molar_mass == pytest.approx(74.092, rel=1e-4)  # 摩尔质量
    assert f.mass_fraction("O") == pytest.approx(31.998 / 74.092, rel=1e-4)  # 氧质量分数
    assert len(f.atoms()) == 5  # 展开原子数
    assert formula.molecular_weight("Fe2(SO4)3") == pytest.approx(399.858, rel=1e-4)  # 复杂括号
    assert str(f) == "Ca(OH)2"  # 字符串表示


def test_formula_errors():  # 测试分子式异常抛出
    """验证未知元素、括号不闭合、孤立数字与非法下标异常。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 期望空式异常
        formula.Formula("")  # 空分子式
    with pytest.raises(DataNotFoundError):  # 期望元素异常
        formula.Formula("Xx2O")  # 未知元素
    with pytest.raises(ValidationError):  # 期望括号异常
        formula.Formula("Ca(OH2")  # 缺少右括号
    with pytest.raises(ValidationError):  # 期望数字异常
        formula.Formula("H2O3x")  # 非法尾部
    with pytest.raises(ValidationError):  # 期望下标异常
        formula.Formula("H0O")  # 零下标
    with pytest.raises(DataNotFoundError):  # 期望分数异常
        formula.Formula("H2O").mass_fraction("Na")  # 不含该元素


def test_basic_geometry():  # 测试基础几何量
    """验证键长、键角、二面角、质心与回转半径。"""  # 函数文档字符串
    assert geometry.distance([0, 0, 0], [3, 4, 0]) == pytest.approx(5.0)  # 三维勾股距离
    assert geometry.angle([1, 0, 0], [0, 0, 0], [0, 1, 0]) == pytest.approx(90.0)  # 直角键角
    assert abs(geometry.dihedral([1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1])) == pytest.approx(90.0, abs=1e-6)  # 垂直平面二面角绝对值
    coords = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])  # 两点坐标
    assert np.allclose(geometry.center_of_mass(coords), [1.0, 0.0, 0.0])  # 等权质心
    assert np.allclose(geometry.center_of_mass(coords, [1.0, 3.0]), [1.5, 0.0, 0.0])  # 加权质心
    assert geometry.radius_of_gyration(coords) == pytest.approx(1.0)  # 回转半径


def test_kabsch_and_rmsd():  # 测试刚体对齐与 RMSD
    """验证 Kabsch 对齐能消除旋转和平移差异。"""  # 函数文档字符串
    p = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])  # 源四面体
    theta = np.pi / 3  # 旋转角 60 度
    rot = np.array([[np.cos(theta), -np.sin(theta), 0], [np.sin(theta), np.cos(theta), 0], [0, 0, 1]])  # 绕 z 轴旋转矩阵
    q = p @ rot.T + np.array([2.0, -1.0, 0.5])  # 施加旋转与平移
    assert geometry.rmsd(p, q, align=False) > 0.1  # 未对齐 RMSD 较大
    assert geometry.rmsd(p, q, align=True) == pytest.approx(0.0, abs=1e-8)  # 对齐后 RMSD 为零
    r, aligned, dev = geometry.kabsch_align(p, q)  # 获取旋转矩阵与对齐坐标
    assert np.allclose(aligned, q, atol=1e-8)  # 对齐坐标吻合目标
    assert abs(np.linalg.det(r)) == pytest.approx(1.0)  # 旋转矩阵行列式为 1
    assert dev == pytest.approx(0.0, abs=1e-8)  # 偏差为零


def test_geometry_errors():  # 测试几何异常抛出
    """验证坐标维度、重合点、共线点及形状不匹配异常。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 期望维度异常
        geometry._coords([[1, 2]], "bad", 1)  # 非三维坐标
    with pytest.raises(ValidationError):  # 期望退化异常
        geometry.angle([0, 0, 0], [0, 0, 0], [1, 0, 0])  # 重合原子
    with pytest.raises(ValidationError):  # 期望共线异常
        geometry.dihedral([0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0])  # 共线原子
    with pytest.raises(ValidationError):  # 期望形状异常
        geometry.rmsd(np.zeros((3, 3)), np.zeros((4, 3)))  # 原子数不同
    with pytest.raises(ValidationError):  # 期望质量异常
        geometry.center_of_mass(np.zeros((3, 3)), [1.0, -1.0, 1.0])  # 负质量
