"""稀疏矩阵与迭代求解器子包测试。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于构造对照
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常

__all__ = []  # 测试模块无公开导出


def _tridiag(n: int):  # 构造 n×n 三对角矩阵
    """返回 (data, rows, cols) 三元组与稠密对照矩阵。"""  # 函数文档字符串
    rows, cols, vals = [], [], []  # 初始化三元组
    for i in range(n):  # 遍历对角元
        rows.append(i); cols.append(i); vals.append(4.0)  # 主对角 4
        if i > 0:  # 次对角
            rows.append(i); cols.append(i - 1); vals.append(-1.0)  # 下对角 -1
        if i < n - 1:  # 上对角
            rows.append(i); cols.append(i + 1); vals.append(-1.0)  # 上对角 -1
    dense = np.zeros((n, n))  # 构造稠密对照
    dense[rows, cols] = vals  # 填充非零元
    return vals, rows, cols, dense  # 返回三元组与稠密矩阵


def test_sparse_matrix_construction():  # 测试稀疏矩阵构造与格式转换
    """验证 COO 三元组构造、格式转换、稠密互转与 nnz 统计。"""
    m = pl.linalg.sparse_matrix([1.0, 2.0, 3.0, 4.0], [0, 0, 1, 2], [0, 2, 1, 2], (3, 3))  # 构造 CSR
    assert m.format == "csr"  # 默认 CSR 格式
    assert pl.linalg.nnz(m) == 4  # 非零元个数
    assert pl.linalg.to_dense(m) == pytest.approx(np.array([[1.0, 0.0, 2.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.0]]))  # 稠密对照
    m_csc = pl.linalg.to_sparse(m, fmt="csc")  # 转 CSC
    assert m_csc.format == "csc" and m_csc.nnz == 4  # 格式与非零元保持
    m_coo = pl.linalg.sparse_matrix([5.0], [1], [1], fmt="coo")  # 单元素 COO
    assert m_coo.format == "coo"  # 格式生效
    inferred = pl.linalg.sparse_matrix([1.0, 1.0], [0, 2], [3, 0])  # 未给形状时推断
    assert inferred.shape == (3, 4)  # 最小包容形状
    with pytest.raises(ValidationError):  # 长度不一致
        pl.linalg.sparse_matrix([1.0, 2.0], [0], [0])  # data 与 rows 不匹配
    with pytest.raises(ValidationError):  # 索引越界
        pl.linalg.sparse_matrix([1.0], [0], [5], (2, 2))  # 列索引越界
    with pytest.raises(ValidationError):  # 非法格式
        pl.linalg.sparse_matrix([1.0], [0], [0], fmt="dense")  # 未知格式
    with pytest.raises(ValidationError):  # 空 data
        pl.linalg.sparse_matrix([], [], [])  # 空三元组
    with pytest.raises(ValidationError):  # NaN 数值
        pl.linalg.sparse_matrix([float("nan")], [0], [0])  # 非有限值
    with pytest.raises(ValidationError):  # 一维输入
        pl.linalg.to_sparse([1.0, 2.0, 3.0])  # 向量不可转稀疏


def test_sparse_direct_solve():  # 测试稀疏直接法求解
    """验证 spsolve(direct) 与稠密解一致、残差校验与奇异矩阵异常。"""
    vals, rows, cols, dense = _tridiag(200)  # 200 阶三对角
    A = pl.linalg.sparse_matrix(vals, rows, cols, (200, 200))  # 构造稀疏矩阵
    b = np.arange(1, 201, dtype=float)  # 右端项
    x = pl.linalg.spsolve(A, b)  # 直接法求解
    x_dense = pl.linalg.solve(dense, b)  # 稠密对照解
    assert x == pytest.approx(x_dense, abs=1e-10)  # 两种解法一致
    assert np.linalg.norm(b - A @ x) / np.linalg.norm(b) < 1e-10  # 相对残差
    x2 = pl.linalg.spsolve(A, np.column_stack([b, b]))  # 多右端项
    assert x2.shape == (200, 2)  # 解矩阵形状
    singular = pl.linalg.sparse_matrix([0.0, 1.0], [0, 1], [0, 1], (2, 2))  # 奇异矩阵
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        pl.linalg.spsolve(singular, [1.0, 2.0])  # 零对角不可解
    with pytest.raises(ValidationError):  # 非方阵
        pl.linalg.spsolve(pl.linalg.sparse_matrix([1.0, 2.0, 3.0], [0, 0, 1], [0, 1, 2], (2, 3)), [1.0, 2.0])  # 2×3
    with pytest.raises(ValidationError):  # 行数不匹配
        pl.linalg.spsolve(A, np.arange(5.0))  # 右端项长度不符
    with pytest.raises(ValidationError):  # 非法求解器
        pl.linalg.spsolve(A, b, solver="spsolve")  # 未知方式


def test_sparse_iterative_solvers():  # 测试 cg/gmres/bicgstab 迭代法
    """验证三种 Krylov 迭代法收敛、残差一致与异常分支。"""
    vals, rows, cols, _ = _tridiag(200)  # 三对角（对称正定）
    A = pl.linalg.sparse_matrix(vals, rows, cols, (200, 200))  # 构造稀疏矩阵
    b = np.arange(1, 201, dtype=float)  # 右端项
    x_direct = pl.linalg.spsolve(A, b)  # 直接法对照解
    for fn in (pl.linalg.cg, pl.linalg.gmres, pl.linalg.bicgstab):  # 遍历三种迭代法
        result = fn(A, b, tol=1e-10)  # 执行迭代求解
        assert isinstance(result, pl.linalg.SparseSolveResult)  # 返回结果数据类
        assert result.converged is True  # 已收敛
        assert result.solution == pytest.approx(x_direct, abs=1e-7)  # 与直接法一致
        assert result.residual < 1e-6 * np.linalg.norm(b)  # 残差足够小
    bad = pl.linalg.sparse_matrix([1.0, 2.0, 3.0], [0, 0, 1], [0, 1, 0], (2, 2))  # 非对称矩阵
    with pytest.raises(ValidationError):  # cg 入口即拦截非对称矩阵
        pl.linalg.cg(bad, [1.0, 1.0], tol=1e-12, maxiter=1)  # 非对称不满足 cg 前提
    with pytest.raises(ValidationError):  # 非法容差
        pl.linalg.gmres(A, b, tol=0.0)  # tol 必须在 (0, 1)
    with pytest.raises(ValidationError):  # 非法迭代次数
        pl.linalg.bicgstab(A, b, maxiter=-1)  # maxiter 必须为正
    with pytest.raises(ValidationError):  # NaN 容差
        pl.linalg.cg(A, b, tol=float("nan"))  # 非有限容差


def test_sparse_matmul_and_conversions():  # 测试稀疏乘法与转换
    """验证稀疏×稀疏、稀疏×稠密、稠密↔稀疏往返与 nnz。"""
    vals, rows, cols, dense = _tridiag(50)  # 三对角矩阵
    A = pl.linalg.sparse_matrix(vals, rows, cols, (50, 50))  # 稀疏形式
    b = np.arange(1, 51, dtype=float)  # 向量
    sp_sp = pl.linalg.spmatmul(A, pl.linalg.to_sparse(np.eye(50)))  # 稀疏×稀疏
    assert sp_sp.format == "csr"  # 返回 CSR
    assert pl.linalg.to_dense(sp_sp) == pytest.approx(dense)  # A @ I = A
    sp_dense = pl.linalg.spmatmul(A, b)  # 稀疏×稠密向量
    assert sp_dense == pytest.approx(dense @ b)  # 与稠密乘法一致
    mat2 = pl.linalg.spmatmul(A, np.eye(50))  # 稀疏×稠密矩阵
    assert mat2 == pytest.approx(dense)  # A @ I = A
    roundtrip = pl.linalg.to_dense(pl.linalg.to_sparse(dense))  # 稠密↔稀疏往返
    assert roundtrip == pytest.approx(dense)  # 往返无损
    with pytest.raises(ValidationError):  # 内维不匹配
        pl.linalg.spmatmul(A, np.zeros((7, 7)))  # 形状不符
    with pytest.raises(ValidationError):  # 二维稀疏要求
        pl.linalg.spmatmul(A, np.zeros((7, 7, 7)))  # 三维右操作数
