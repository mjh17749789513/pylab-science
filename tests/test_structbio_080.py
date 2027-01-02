"""结构生物学子包测试（0.8.0）：PDB 解析、原子选择、叠合与轨迹分析。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入库内异常
from pylab.structbio import (  # 导入被测接口
    Atom, PDBStructure, Trajectory, parse_pdb, parse_trajectory,  # 解析与数据类
    radius_of_gyration_series, rmsd_series, superpose_rmsd,  # 分析函数
)  # 导入结束

__all__ = []  # 测试模块无公开导出

_PDB_MINI = (  # 最小 PDB 文本：3 个 Cα + 1 个水 + 两链片段
    "ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 20.00           N\n"  # 残基 1 N
    "ATOM      2  CA  ALA A   1       1.500   1.000   1.000  1.00 20.00           C\n"  # 残基 1 Cα
    "ATOM      3  CA  GLY A   2       4.000   1.000   1.000  1.00 22.00           C\n"  # 残基 2 Cα
    "ATOM      4  CA  SER A   3       7.000   1.000   1.000  1.00 24.00           C\n"  # 残基 3 Cα
    "ATOM      5  CA  LYS B   4       7.000   5.000   1.000  1.00 26.00           C\n"  # 链 B Cα
    "HETATM    6  O   HOH A  99      10.000  10.000  10.000  1.00 30.00           O\n"  # 水
    "TER\nEND\n"  # 结束行
)  # PDB 文本结束


def test_parse_pdb_basic_fields():  # PDB 解析基本字段
    st = parse_pdb(_PDB_MINI)  # 解析
    assert len(st) == 6  # 原子数
    a0 = st.atoms[0]  # 首原子
    assert a0.record == "ATOM" and a0.name == "N" and a0.resname == "ALA"  # 记录/名称/残基
    assert a0.chain == "A" and a0.resid == 1 and a0.element == "N"  # 链/残基号/元素
    assert np.allclose(a0.coords, [1.0, 1.0, 1.0])  # 坐标
    assert st.atoms[5].record == "HETATM"  # 水为 HETATM
    assert len(st.residues()) == 5  # 唯一残基数（含 HOH 水）


def test_parse_pdb_select_and_ca():  # 原子选择与 Cα 提取
    st = parse_pdb(_PDB_MINI)  # 解析
    ca = st.select(name="CA")  # 全部 Cα
    assert len(ca) == 4  # 4 个 Cα
    np.testing.assert_allclose(st.ca_coords().shape, (4, 3))  # Cα 坐标矩阵形状
    assert len(st.select(chain="B")) == 1  # B 链 1 个原子
    assert len(st.select(element="N")) == 1  # 元素选择
    with pytest.raises(ValidationError):  # 无匹配条件
        st.select(resname="TRP")  # 应抛可诊断异常


def test_pdb_distance_and_contacts():  # 原子间距与链间接触
    st = parse_pdb(_PDB_MINI)  # 解析
    assert st.distance(0, 1) == pytest.approx(0.5, rel=1e-9)  # 残基 1 内 N–Cα 距离
    with pytest.raises(ValidationError):  # 索引越界
        st.distance(0, 99)  # 应抛异常
    contacts = st.contacts(cutoff=4.5, chains=("A", "B"))  # 链间接触
    assert len(contacts) >= 1  # Cα A3 与 Cα B4 相距 4 Å
    assert all(d <= 4.5 for _, _, d in contacts)  # 距离均低于截断


def test_parse_pdb_rejects_bad_input():  # 非法 PDB 输入
    with pytest.raises(ValidationError):  # 无原子记录
        parse_pdb("HEADER test\nEND\n")  # 应抛异常
    bad = "ATOM      1  CA  ALA A   1       xxx   1.000   1.000  1.00 20.00           C\nEND\n"  # 坐标非法
    with pytest.raises(ValidationError):  # 应抛异常
        parse_pdb(bad)  # 坐标解析失败


def test_superpose_rmsd_rigid_transform():  # 刚体变换 RMSD 为零
    rng = np.random.default_rng(2)  # 随机源
    P = rng.normal(0, 1, (12, 3))  # 原始坐标
    rot_true = np.linalg.qr(rng.normal(size=(3, 3)))[0]  # 随机正交旋转
    Q = P @ rot_true.T + np.array([3.0, -2.0, 5.0])  # 旋转 + 平移（无噪声）
    r, rot, trans = superpose_rmsd(P, Q)  # 叠合
    assert r == pytest.approx(0.0, abs=1e-8)  # 刚体变换 RMSD = 0
    Q_back = (P @ rot.T) + trans  # 应用返回的变换
    np.testing.assert_allclose(Q_back, Q, atol=1e-6)  # 变换恢复目标坐标
    with pytest.raises(ValidationError):  # 形状不一致
        superpose_rmsd(P, Q[:-1])  # 应抛异常
    with pytest.raises(ValidationError):  # 原子过少
        superpose_rmsd(P[:2], Q[:2])  # 少于 3 点应抛异常


def _pdb_frame(coords):  # 由坐标生成单帧 PDB 文本
    """把 n×3 坐标写为多行 ATOM 记录文本。"""  # 辅助函数文档
    lines = []  # 行缓冲
    for i, (x, y, z) in enumerate(coords, start=1):  # 逐原子
        lines.append(f"ATOM  {i:5d}  CA  GLY A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C\n")  # 组装行
    return "".join(lines)  # 拼接


def test_trajectory_multimodel_and_series():  # 多模型轨迹与序列分析
    rng = np.random.default_rng(4)  # 随机源
    base = rng.normal(0, 1, (10, 3))  # 参考构象
    frame2 = base + rng.normal(0, 0.05, (10, 3))  # 小噪声扰动帧
    frame3 = base + rng.normal(0, 0.20, (10, 3))  # 大噪声扰动帧
    text = "MODEL 1\n" + _pdb_frame(base) + "ENDMDL\nMODEL 2\n" + _pdb_frame(frame2) + "ENDMDL\nMODEL 3\n" + _pdb_frame(frame3) + "ENDMDL\n"  # 组装多模型文本
    traj = parse_trajectory(text)  # 解析
    assert isinstance(traj, Trajectory)  # 返回类型
    assert len(traj) == 3  # 帧数
    rmsd = traj.rmsd_series()  # 首帧参考 RMSD 序列
    assert rmsd[0] == pytest.approx(0.0, abs=1e-9)  # 首帧对自身为零
    assert 0.05 < rmsd[1] < 0.15  # 小噪声帧 RMSD 约 0.05√3
    assert rmsd[2] > rmsd[1]  # 大噪声帧 RMSD 更大
    rg = traj.radius_of_gyration_series()  # 回旋半径序列
    assert rg.shape == (3,) and np.all(rg > 0)  # 每帧 Rg 为正
    np.testing.assert_allclose(rg, rg[0], rtol=0.12)  # 小扰动下各帧 Rg 近似不变
    rmsd_avg = traj.rmsd_series(reference="average")  # 平均构象参考
    assert rmsd_avg.shape == (3,)  # 形状正确
    with pytest.raises(ValidationError):  # 非法参考选项
        traj.rmsd_series(reference="last")  # 应抛异常
    sub = traj.rmsd_series(selection=list(range(5)))  # 子集计算
    assert sub.shape == (3,)  # 子集序列形状


def test_trajectory_function_entrypoints_and_validation():  # 函数式入口与校验
    coords = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0], [0, 0, 3]], dtype=float)  # 四点构象
    traj = parse_trajectory("MODEL 1\n" + _pdb_frame(coords) + "ENDMDL\n")  # 单帧轨迹
    r1 = rmsd_series(traj)  # 函数式 RMSD
    r2 = radius_of_gyration_series(traj)  # 函数式 Rg
    assert r1.size == 1 and r2.size == 1  # 单帧序列
    assert r1[0] == pytest.approx(0.0, abs=1e-9)  # 自身 RMSD 为零
    with pytest.raises(ValidationError):  # 类型错误
        rmsd_series([coords])  # 非 Trajectory 应抛异常
    with pytest.raises(ValidationError):  # 空轨迹
        Trajectory([])  # 应抛异常
    with pytest.raises(ValidationError):  # 帧原子数不一致
        Trajectory([coords, coords[:-1]])  # 应抛异常


def test_atom_immutable():  # 原子对象不可变
    st = parse_pdb(_PDB_MINI)  # 解析
    with pytest.raises(AttributeError):  # 修改应被拒绝
        st.atoms[0].coords = np.zeros(3)  # 触发不可变守卫
    with pytest.raises(AttributeError):  # 结构不可变
        st.atoms = ()  # 触发不可变守卫
