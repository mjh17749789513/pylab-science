"""迭代求解器收敛判据回归（0.7.0）：cg 不再对非正定/奇异矩阵谎报收敛。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造对照矩阵
import pytest  # 导入 pytest 测试框架
import scipy.sparse as sp  # 导入 SciPy 稀疏矩阵用于特殊结构构造

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常

__all__ = []  # 测试模块无公开导出


def _tridiag(n: int):  # 构造对称正定三对角矩阵
    """返回 n 阶对称正定三对角 CSR 矩阵。"""  # 函数文档字符串
    rows, cols, vals = [], [], []  # 初始化三元组
    for i in range(n):  # 遍历每一行
        rows.append(i); cols.append(i); vals.append(4.0)  # 主对角 4
        if i > 0:  # 次对角存在
            rows.append(i); cols.append(i - 1); vals.append(-1.0)  # 下对角 -1
        if i < n - 1:  # 上对角存在
            rows.append(i); cols.append(i + 1); vals.append(-1.0)  # 上对角 -1
    return pl.linalg.sparse_matrix(vals, rows, cols, (n, n))  # 返回 CSR 稀疏矩阵


def test_cg_rejects_non_symmetric_entry():  # cg 入口拒绝非对称矩阵
    """非对称矩阵不满足 cg 前提，应在入口抛 ValidationError。"""  # 函数文档字符串
    bad = pl.linalg.sparse_matrix([1.0, 2.0, 3.0], [0, 0, 1], [0, 1, 0], (2, 2))  # [[1,2],[3,0]] 非对称
    with pytest.raises(ValidationError):  # 期望参数校验异常
        pl.linalg.cg(bad, [1.0, 1.0])  # 直接调用 cg


def test_cg_indefinite_diagonal_raises_instead_of_false_convergence():  # 复现报告中 diag(-1,...) 场景
    """对角元被覆盖为 -1 的不定矩阵必须报错，不得返回 converged=True。"""  # 函数文档字符串
    a = sp.csr_matrix(np.diag([-1.0, 1.0, 1.0, 1.0, 1.0]))  # 不定（det=-1，非奇异但非正定）
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        pl.linalg.cg(a, np.ones(5), tol=1e-10)  # 报告中的调用形态


def test_cg_negative_definite_raises():  # 负定矩阵
    """负定矩阵首个曲率即 pᵀAp<0，应立即报错。"""  # 函数文档字符串
    a = sp.csr_matrix(-np.eye(3))  # 负定
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        pl.linalg.cg(a, np.ones(3))  # 负定矩阵不满足正定前提


def test_cg_singular_inconsistent_does_not_claim_convergence():  # 奇异不相容方程组
    """奇异且 b 不在列空间时，cg 必须报未收敛而不是 converged=True。"""  # 函数文档字符串
    a = sp.csr_matrix(np.array([[1.0, 1.0], [1.0, 1.0]]))  # 秩 1 奇异矩阵
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        pl.linalg.cg(a, np.array([1.0, 2.0]))  # b 不在列空间，残差无法归零


def test_cg_singular_consistent_returns_valid_solution():  # 奇异相容方程组
    """奇异但相容时返回的 x 应满足残差判据，残差与解均有效。"""  # 函数文档字符串
    a = sp.csr_matrix(np.array([[1.0, 1.0], [1.0, 1.0]]))  # 秩 1 奇异矩阵
    result = pl.linalg.cg(a, np.ones(2), tol=1e-10)  # b 在列空间内
    assert result.converged is True  # 收敛标志
    assert result.residual <= 1e-10 * np.linalg.norm(np.ones(2))  # 相对残差达标
    assert np.allclose(a @ result.solution, np.ones(2))  # 解满足方程


def test_cg_reports_real_iteration_count_and_residual():  # 迭代次数与残差统计
    """收敛时 iterations 应为正的真实次数，残差与直接法一致。"""  # 函数文档字符串
    n = 200  # 方程阶数
    a = _tridiag(n)  # 对称正定三对角
    b = np.arange(1, n + 1, dtype=float)  # 右端项
    x_ref = pl.linalg.spsolve(a, b)  # 直接法对照解
    result = pl.linalg.cg(a, b, tol=1e-10)  # 共轭梯度求解
    assert result.converged is True  # 已收敛
    assert result.iterations > 0  # 迭代次数为真实计数而非恒 0
    assert result.residual <= 1e-10 * np.linalg.norm(b)  # 相对残差满足容差
    assert np.allclose(result.solution, x_ref, atol=1e-7)  # 与直接法一致


def test_krylov_reports_iterations_and_verifies_residual():  # gmres/bicgstab 统计
    """gmres 与 bicgstab 的 iterations 为正，且收敛判定依赖真实残差。"""  # 函数文档字符串
    n = 200  # 方程阶数
    a = _tridiag(n)  # 对称正定三对角
    b = np.arange(1, n + 1, dtype=float)  # 右端项
    for fn in (pl.linalg.gmres, pl.linalg.bicgstab):  # 遍历两种 Krylov 方法
        result = fn(a, b, tol=1e-10)  # 求解
        assert result.converged is True  # 已收敛
        assert result.iterations > 0  # 迭代次数为正
        assert result.residual <= 1e-10 * np.linalg.norm(b) * (1 + 1e-6)  # 真实残差达标


def test_cg_maxiter_too_small_raises():  # 迭代次数不足
    """maxiter=1 且 tol 极小时必须抛 ConvergenceError，不得假收敛。"""  # 函数文档字符串
    a = _tridiag(200)  # 对称正定三对角
    b = np.arange(1, 201, dtype=float)  # 右端项
    with pytest.raises(ConvergenceError):  # 期望收敛异常
        pl.linalg.cg(a, b, tol=1e-12, maxiter=1)  # 一步远不够收敛


def test_cg_rejects_multi_rhs():  # 多右端项
    """cg 仅支持一维右端项，多右端项应显式报错而不是误判收敛。"""  # 函数文档字符串
    a = _tridiag(10)  # 小规模正定矩阵
    b = np.ones((10, 2))  # 两个右端项
    with pytest.raises(ValidationError):  # 期望参数校验异常
        pl.linalg.cg(a, b)  # 多右端项不受支持
