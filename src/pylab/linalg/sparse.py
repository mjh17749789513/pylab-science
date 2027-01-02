"""稀疏矩阵与迭代求解器：CSR/CSC/COO 构造、直接法与 Krylov 子空间迭代法。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 数组内核
import scipy.sparse as sp  # 导入 SciPy 稀疏矩阵模块
import scipy.sparse.linalg as spla  # 导入 SciPy 稀疏线性求解模块

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与参数校验异常
from ..core.validate import as_array  # 导入有限 float64 数组转换函数

__all__ = [  # 声明公开导出列表
    "SparseSolveResult", "sparse_matrix", "to_sparse", "to_dense", "nnz",  # 构造与转换
    "spsolve", "cg", "gmres", "bicgstab", "spmatmul",  # 求解与乘法
]  # 导出列表结束

_VALID_FORMATS = ("csr", "csc", "coo", "lil", "dia", "bsr")  # 支持的稀疏存储格式
_VALID_SOLVERS = ("direct", "cg", "gmres", "bicgstab")  # spsolve 支持的求解方式


@dataclass(frozen=True)  # 定义不可变迭代求解结果
class SparseSolveResult:  # 迭代法求解结果
    """迭代求解解向量、迭代次数、最终残差范数与收敛标志。"""  # 类文档字符串

    solution: np.ndarray  # 解向量或多右端项解矩阵
    iterations: int  # 实际迭代次数（info 为 0 时视为收敛）
    residual: float  # 最终残差范数 ‖b − A·x‖₂
    converged: bool  # 是否在最大迭代次数内收敛


def _check_format(fmt) -> str:  # 校验稀疏格式
    """校验存储格式字符串并返回小写形式。"""  # 函数文档字符串
    if not isinstance(fmt, str) or fmt.strip().lower() not in _VALID_FORMATS:  # 仅接受已知格式
        raise ValidationError(f"稀疏格式必须是 {'/'.join(_VALID_FORMATS)} 之一，实际为 {fmt!r}")  # 抛出参数异常
    return fmt.strip().lower()  # 返回规范化格式


def _as_sparse(A, name: str = "A"):  # 校验稀疏矩阵输入
    """把输入转换为有限 float64 的 CSR 稀疏矩阵。"""  # 函数文档字符串
    if sp.issparse(A):  # 若已是稀疏矩阵
        mat = A.tocsr()  # 统一转为 CSR
    else:  # 否则视为稠密矩阵
        arr = as_array(A, name)  # 复用统一数值校验（含 NaN/Inf 检查）
        if arr.ndim != 2:  # 稀疏矩阵必须为二维
            raise ValidationError(f"{name} 必须为二维矩阵，实际为 {arr.ndim} 维")  # 抛出维度异常
        mat = sp.csr_matrix(arr)  # 由稠密数组构造 CSR
    if mat.shape[0] == 0 or mat.shape[1] == 0:  # 拒绝空矩阵
        raise ValidationError(f"{name} 不能为空矩阵")  # 抛出空矩阵异常
    if not np.isfinite(mat.data).all():  # 稀疏存储值必须有限
        raise ValidationError(f"{name} 含非有限值（NaN/Inf）")  # 抛出数值异常
    return mat  # 返回 CSR 矩阵


def _check_square(A, name: str = "A") -> None:  # 校验方阵
    """检查稀疏矩阵为方阵。"""  # 函数文档字符串
    if A.shape[0] != A.shape[1]:  # 求解与迭代法要求方阵
        raise ValidationError(f"{name} 必须为方阵，实际形状为 {A.shape}")  # 抛出形状异常


def sparse_matrix(data, rows, cols, shape=None, *, fmt: str = "csr"):  # 由三元组构造稀疏矩阵
    """按 COO 三元组 ``(data, rows, cols)`` 构造稀疏矩阵，可指定形状与存储格式。"""  # 函数文档字符串
    fmt = _check_format(fmt)  # 校验存储格式
    vals = as_array(data, "data")  # 校验非零元数值
    r = as_array(rows, "rows")  # 校验行索引
    c = as_array(cols, "cols")  # 校验列索引
    if vals.ndim != 1 or r.ndim != 1 or c.ndim != 1:  # 三元组必须为一维
        raise ValidationError("data、rows、cols 必须均为一维数组")  # 抛出维度异常
    if not (len(vals) == len(r) == len(c)):  # 三元组长度必须一致
        raise ValidationError(f"data/rows/cols 长度不一致: {len(vals)}/{len(r)}/{len(c)}")  # 抛出形状异常
    if len(vals) == 0:  # 拒绝空三元组
        raise ValidationError("data 不能为空")  # 抛出空数组异常
    if shape is None:  # 未给形状时按最大索引推断
        shape = (int(r.max()) + 1, int(c.max()) + 1)  # 最小包容形状
    if len(shape) != 2 or shape[0] <= 0 or shape[1] <= 0:  # 形状必须为正
        raise ValidationError(f"shape 必须为正的二维形状，实际为 {shape!r}")  # 抛出形状异常
    if r.min() < 0 or c.min() < 0 or r.max() >= shape[0] or c.max() >= shape[1]:  # 索引不得越界
        raise ValidationError("rows/cols 索引越界（必须位于 [0, shape) 内）")  # 抛出索引异常
    mat = sp.coo_matrix((vals, (r.astype(np.int64), c.astype(np.int64))), shape=tuple(shape))  # 构造 COO
    return mat.asformat(fmt)  # 转为目标格式返回


def to_sparse(A, *, fmt: str = "csr"):  # 稠密转稀疏
    """把稠密矩阵转换为指定格式的稀疏矩阵（已是稀疏矩阵时仅转换格式）。"""  # 函数文档字符串
    fmt = _check_format(fmt)  # 校验存储格式
    return _as_sparse(A).asformat(fmt)  # 统一校验后转换格式


def to_dense(A) -> np.ndarray:  # 稀疏转稠密
    """把稀疏矩阵转换回稠密 ndarray。"""  # 函数文档字符串
    return _as_sparse(A).toarray()  # 转为稠密数组


def nnz(A) -> int:  # 统计非零元个数
    """返回稀疏矩阵显式存储的非零元个数。"""  # 函数文档字符串
    return int(_as_sparse(A).nnz)  # 读取 nnz 属性


def spsolve(A, b, *, solver: str = "direct", tol: float = 1e-10, maxiter=None):  # 稀疏线性方程组求解
    """求解稀疏线性方程组 ``A x = b``；``solver`` 支持 direct/cg/gmres/bicgstab。

    ``direct`` 返回解 ndarray 并校验相对残差；迭代法返回 ``SparseSolveResult``。
    """  # 函数文档字符串
    if solver not in _VALID_SOLVERS:  # 仅接受已知求解方式
        raise ValidationError(f"solver 必须是 {'/'.join(_VALID_SOLVERS)} 之一，实际为 {solver!r}")  # 抛出参数异常
    mat = _as_sparse(A)  # 校验稀疏矩阵
    _check_square(mat)  # 求解要求方阵
    rhs = as_array(b, "b")  # 校验右端项
    if rhs.ndim not in (1, 2):  # 仅接受向量或矩阵右端项
        raise ValidationError(f"b 必须为一维向量或二维矩阵，实际为 {rhs.ndim} 维")  # 抛出维度异常
    if rhs.shape[0] != mat.shape[0]:  # 行数必须与 A 一致
        raise ValidationError(f"b 的行数 {rhs.shape[0]} 与 A 的行数 {mat.shape[0]} 不一致")  # 抛出形状异常
    if solver == "direct":  # 直接法路径
        import warnings  # 导入告警抑制工具（scipy 对奇异矩阵只发警告不抛异常）
        with warnings.catch_warnings():  # 抑制 MatrixRankWarning
            warnings.simplefilter("ignore")  # 改为显式检测非有限解
            x = spla.spsolve(mat, rhs)  # 调用 SuperLU 直接求解
        x = np.asarray(x, dtype=np.float64)  # 统一为数组
        if not np.isfinite(x).all():  # 奇异或病态矩阵会产生 inf/nan 解
            raise ConvergenceError("稀疏矩阵奇异或病态，直接法求解失败（解含非有限值）")  # 抛出收敛异常
        resid = float(np.linalg.norm(rhs - mat @ x))  # 计算残差范数
        scale = max(float(np.linalg.norm(rhs)), 1e-300)  # 相对残差基准
        if not np.isfinite(resid) or resid / scale > 1e-6:  # 与稠密 solve 一致的残差校验
            raise ConvergenceError(f"直接法残差过大: 相对残差 {resid / scale:.3e} > 1e-6")  # 抛出收敛异常
        return x  # 返回解数组
    result = _iterative_solve(mat, rhs, solver, tol, maxiter)  # 迭代法统一入口
    if not result.converged:  # 未在最大迭代次数内收敛
        raise ConvergenceError(f"{solver} 未收敛（迭代 {result.iterations} 次，残差 {result.residual:.3e}）")  # 抛出收敛异常
    return result  # 返回迭代结果对象


def _iterative_solve(mat, rhs, solver: str, tol, maxiter) -> SparseSolveResult:  # 迭代法统一封装
    """按算法分派迭代求解并校验收敛判据。"""  # 函数文档字符串
    if not isinstance(tol, (int, float)) or not 0.0 < float(tol) < 1.0:  # 容差必须位于 (0, 1)
        raise ValidationError(f"tol 必须位于 (0, 1) 区间，实际为 {tol!r}")  # 抛出参数异常
    if maxiter is not None and (not isinstance(maxiter, int) or maxiter <= 0):  # 迭代次数必须为正整数
        raise ValidationError(f"maxiter 必须为正整数，实际为 {maxiter!r}")  # 抛出参数异常
    if solver == "cg":  # 共轭梯度法使用自带实现，显式校验对称性与正定性
        return _cg_solve(mat, rhs, float(tol), maxiter)  # 返回 CG 结果对象
    return _krylov_solve(mat, rhs, solver, float(tol), maxiter)  # 其余 Krylov 法委托 SciPy 并复核残差


def _cg_solve(mat, rhs, tol: float, maxiter: int | None) -> SparseSolveResult:  # 共轭梯度法实现
    """共轭梯度法：校验对称性、检测非正定崩溃、按相对残差复核收敛。

    仅对对称正定矩阵有收敛保证：入口先检查 A 与 Aᵀ 的最大相对偏差；迭代中若出现
    pᵀAp ≤ 0 说明矩阵非正定或过程已数值崩溃，直接抛 ``ConvergenceError`` 而不是
    谎报 ``converged=True``。收敛判据使用真实残差 ‖b − Ax‖₂ ≤ tol·‖b‖₂。
    """  # 函数文档字符串
    if rhs.ndim != 1:  # 多右端项会改变收敛判据语义
        raise ValidationError("cg 仅支持一维右端项 b；多右端项请逐列调用")  # 抛出让用户显式逐列求解
    n = mat.shape[0]  # 方程阶数
    asym = float(abs(mat - mat.T).max()) if mat.nnz else 0.0  # 对称性偏差最大元
    scale = max(float(abs(mat).max()) if mat.nnz else 0.0, 1e-300)  # 矩阵元素量级基准
    if asym > 1e-10 * scale:  # 相对偏差超过 1e-10 视为非对称
        raise ValidationError(f"cg 仅适用于对称正定矩阵：A 与 Aᵀ 最大相对偏差 {asym / scale:.2e}，请改用 gmres/bicgstab/spsolve")  # 抛出输入契约异常
    b = np.asarray(rhs, dtype=np.float64).reshape(-1)  # 规范为一维 float64
    bnorm = float(np.linalg.norm(b))  # 右端项 2-范数
    if bnorm == 0.0:  # 零右端项零步收敛
        return SparseSolveResult(np.zeros(n), 0, 0.0, True)  # 零解即精确解
    limit = n if maxiter is None else int(maxiter)  # 最大迭代数（默认每维一步）
    x = np.zeros(n, dtype=np.float64)  # 初值取零向量
    r = b.copy()  # 初始残差 r0 = b − A·0
    p = r.copy()  # 初始搜索方向 p0 = r0
    rs = float(r @ r)  # 当前 r·r
    iters = 0  # 实际迭代计数
    while iters < limit:  # 迭代主循环
        ap = mat @ p  # 计算 A·p
        pap = float(p @ ap)  # 曲率 pᵀAp，正定矩阵必为正
        if not np.isfinite(pap) or pap <= 0.0:  # 非正定或数值崩溃
            resid_now = float(np.linalg.norm(b - mat @ x))  # 计算当前真实残差
            if np.isfinite(resid_now) and resid_now <= tol * bnorm:  # 已有迭代点已满足残差
                return SparseSolveResult(x, iters, resid_now, True)  # 返回合法解
            raise ConvergenceError(f"cg 检测到 pᵀAp = {pap:.3e} ≤ 0：矩阵非正定或过程数值崩溃（迭代 {iters} 次，真实残差 {resid_now:.3e}），请改用 gmres/bicgstab/spsolve")  # 明确报错而非谎报收敛
        alpha = rs / pap  # 步长 α = r·r / pᵀAp
        x = x + alpha * p  # 更新解向量
        r = r - alpha * ap  # 更新残差向量
        iters += 1  # 迭代计数加一
        resid = float(np.linalg.norm(r))  # 递推残差范数
        if resid <= tol * bnorm:  # 递推残差达标
            true_resid = float(np.linalg.norm(b - mat @ x))  # 用真实残差复核，避免递推漂移
            if np.isfinite(true_resid) and true_resid <= tol * bnorm:  # 真实残差同样达标
                return SparseSolveResult(x, iters, true_resid, True)  # 判定收敛并返回
        rs_new = float(r @ r)  # 新的 r·r
        if rs_new == 0.0:  # 残差已精确为零
            return SparseSolveResult(x, iters, 0.0, True)  # 精确解直接返回
        p = r + (rs_new / rs) * p  # 更新搜索方向 p = r + βp
        rs = rs_new  # 滚动 r·r
    resid = float(np.linalg.norm(b - mat @ x))  # 迭代耗尽后的真实残差
    return SparseSolveResult(x, iters, resid, bool(np.isfinite(resid) and resid <= tol * bnorm))  # 未达标则 converged=False


def _krylov_solve(mat, rhs, solver: str, tol: float, maxiter) -> SparseSolveResult:  # GMRES / BiCGSTAB 封装
    """委托 SciPy 迭代求解，用回调统计迭代次数并以真实残差复核收敛。"""  # 函数文档字符串
    fn = getattr(spla, solver)  # 取得 gmres/bicgstab 求解函数
    counter = {"n": 0}  # 迭代次数计数容器

    def _callback(_xk):  # SciPy 每次迭代后的回调
        counter["n"] += 1  # 累加一次迭代

    extra = {"callback_type": "legacy"} if solver == "gmres" else {}  # 显式指定 gmres 回调语义，避免 SciPy 弃用告警
    x, info = fn(mat, rhs, rtol=tol, maxiter=maxiter, callback=_callback, **extra)  # 执行迭代求解
    x = np.asarray(x, dtype=np.float64)  # 规范为 float64 数组
    resid = float(np.linalg.norm(np.asarray(rhs) - mat @ x))  # 计算真实残差范数
    bnorm = max(float(np.linalg.norm(rhs)), 1e-300)  # 右端项范数（避免除零）
    ok = bool(info == 0) and np.isfinite(resid) and resid <= tol * bnorm * (1.0 + 1e-6)  # SciPy 报告成功且真实残差达标
    return SparseSolveResult(solution=x, iterations=counter["n"], residual=resid, converged=ok)  # 返回显式迭代次数与复核后的收敛标志


def cg(A, b, *, tol: float = 1e-10, maxiter=None) -> SparseSolveResult:  # 共轭梯度法
    """用共轭梯度法求解对称正定稀疏方程组，返回 ``SparseSolveResult``。"""  # 函数文档字符串
    result = spsolve(A, b, solver="cg", tol=tol, maxiter=maxiter)  # 复用统一入口
    assert isinstance(result, SparseSolveResult)  # 类型标注辅助
    return result  # 返回迭代结果


def gmres(A, b, *, tol: float = 1e-10, maxiter=None) -> SparseSolveResult:  # 广义极小残量法
    """用 GMRES 求解一般稀疏方程组，返回 ``SparseSolveResult``。"""  # 函数文档字符串
    result = spsolve(A, b, solver="gmres", tol=tol, maxiter=maxiter)  # 复用统一入口
    assert isinstance(result, SparseSolveResult)  # 类型标注辅助
    return result  # 返回迭代结果


def bicgstab(A, b, *, tol: float = 1e-10, maxiter=None) -> SparseSolveResult:  # 双共轭梯度稳定法
    """用 BiCGSTAB 求解一般稀疏方程组，返回 ``SparseSolveResult``。"""  # 函数文档字符串
    result = spsolve(A, b, solver="bicgstab", tol=tol, maxiter=maxiter)  # 复用统一入口
    assert isinstance(result, SparseSolveResult)  # 类型标注辅助
    return result  # 返回迭代结果


def spmatmul(A, B):  # 稀疏矩阵乘法
    """稀疏×稀疏返回稀疏矩阵（CSR），稀疏×稠密返回 ndarray。"""  # 函数文档字符串
    left = _as_sparse(A, "A")  # 校验左操作数
    if sp.issparse(B):  # 右操作数为稀疏矩阵
        right = _as_sparse(B, "B")  # 校验右操作数
        if left.shape[1] != right.shape[0]:  # 内维必须一致
            raise ValidationError(f"矩阵乘法形状不匹配: {left.shape} @ {right.shape}")  # 抛出形状异常
        return (left @ right).tocsr()  # 返回稀疏乘积
    right = as_array(B, "B")  # 右操作数为稠密数组
    if right.ndim not in (1, 2):  # 仅接受向量或矩阵
        raise ValidationError(f"B 必须为一维向量或二维矩阵，实际为 {right.ndim} 维")  # 抛出维度异常
    if left.shape[1] != right.shape[0]:  # 内维必须一致
        raise ValidationError(f"矩阵乘法形状不匹配: {left.shape} @ {right.shape}")  # 抛出形状异常
    return np.asarray(left @ right, dtype=np.float64)  # 返回稠密乘积
