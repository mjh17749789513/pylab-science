"""通用稠密线性代数：线性方程组求解、矩阵逆与行列式、特征值、SVD、QR 与最小二乘。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 线性代数内核

from ..core.exceptions import ConvergenceError, ValidationError  # 导入收敛与参数校验异常
from ..core.validate import as_array  # 导入有限 float64 数组转换函数

__all__ = [  # 声明公开导出列表
    "EigenResult", "LeastSquaresResult", "QRResult", "SVDResult",  # 结果数据类
    "cholesky", "cond", "cross", "det", "eig", "eigh", "inv", "kron",  # 分解与向量运算
    "lstsq", "matmul", "matrix_power", "norm", "qr", "rank", "solve", "svd", "trace",  # 矩阵运算与性质
]  # 导出列表结束


@dataclass(frozen=True)  # 定义不可变特征分解结果
class EigenResult:  # 特征值分解结果
    """特征值、右特征向量矩阵与是否来自实对称/Hermitian 矩阵。

    支持 numpy 风格解包：``w, v = eig(A)``。
    """  # 类文档字符串

    eigenvalues: np.ndarray  # 特征值数组（eigh 按升序）
    eigenvectors: np.ndarray  # 特征向量矩阵，第 j 列为第 j 个特征值对应的向量
    is_hermitian: bool = False  # 是否由 eigh 的实对称路径得到

    def __iter__(self):  # 序列解包支持
        yield from (self.eigenvalues, self.eigenvectors)  # 按 (特征值, 特征向量) 顺序


@dataclass(frozen=True)  # 定义不可变奇异值分解结果
class SVDResult:  # 奇异值分解结果
    """A = U · diag(s) · Vh，s 按降序排列。

    支持 numpy 风格解包：``u, s, vh = svd(A)``。
    """  # 类文档字符串

    U: np.ndarray  # 左奇异向量矩阵
    s: np.ndarray  # 奇异值数组（降序）
    Vh: np.ndarray  # 右奇异向量矩阵的共轭转置

    def __iter__(self):  # 序列解包支持
        yield from (self.U, self.s, self.Vh)  # 按 (U, s, Vh) 顺序


@dataclass(frozen=True)  # 定义不可变 QR 分解结果
class QRResult:  # QR 分解结果
    """A = Q · R，Q 列正交，R 为上三角矩阵。

    支持 numpy 风格解包：``q, r = qr(A)``。
    """  # 类文档字符串

    Q: np.ndarray  # 正交/列正交矩阵
    R: np.ndarray  # 上三角矩阵

    def __iter__(self):  # 序列解包支持
        yield from (self.Q, self.R)  # 按 (Q, R) 顺序


@dataclass(frozen=True)  # 定义不可变最小二乘结果
class LeastSquaresResult:  # 最小二乘解结果
    """最小二乘解、残差平方和、秩与奇异值。

    支持解包：``x, res = lstsq(A, b)``（前两个字段）。
    """  # 类文档字符串

    solution: np.ndarray  # 最小二乘解 x
    residuals: np.ndarray  # 残差平方和（rank < n 或 m <= n 时为空数组）
    rank: int  # 系数矩阵的数值秩
    singular_values: np.ndarray  # 系数矩阵奇异值（降序）

    def __iter__(self):  # 序列解包支持
        yield from (self.solution, self.residuals, self.rank, self.singular_values)  # 按字段顺序


def _as_matrix(a, name: str = "A", *, square: bool = False) -> np.ndarray:  # 校验矩阵输入
    """把输入转换为有限 float64 二维矩阵，并按需校验方阵。"""  # 函数文档字符串
    arr = as_array(a, name)  # 复用统一数值校验（含空数组、NaN/Inf 检查）
    if arr.ndim != 2:  # 线性代数矩阵必须为二维
        raise ValidationError(f"{name} 必须为二维矩阵，实际为 {arr.ndim} 维")  # 抛出维度异常
    if arr.shape[0] == 0 or arr.shape[1] == 0:  # 拒绝空矩阵
        raise ValidationError(f"{name} 不能为空矩阵")  # 抛出空矩阵异常
    if square and arr.shape[0] != arr.shape[1]:  # 需要方阵时检查行列数相等
        raise ValidationError(f"{name} 必须为方阵，实际形状为 {arr.shape}")  # 抛出形状异常
    return arr  # 返回校验后的矩阵


def _as_rhs(b, n_rows: int) -> np.ndarray:  # 校验线性方程右端项
    """校验右端项为长度/行数匹配的一维或二维数组。"""  # 函数文档字符串
    rhs = as_array(b, "b")  # 统一转换为有限 float64 数组
    if rhs.ndim not in (1, 2):  # 仅接受向量或矩阵右端项
        raise ValidationError(f"b 必须为一维向量或二维矩阵，实际为 {rhs.ndim} 维")  # 抛出维度异常
    if rhs.shape[0] != n_rows:  # 行数必须与 A 的行数一致
        raise ValidationError(f"b 的行数 {rhs.shape[0]} 与 A 的行数 {n_rows} 不一致")  # 抛出形状异常
    return rhs  # 返回校验后的右端项


def solve(A, b) -> np.ndarray:  # 求解线性方程组 A x = b
    """求解稠密线性方程组 ``A x = b``，支持单个或多个右端项。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验系数矩阵为方阵
    rhs = _as_rhs(b, mat.shape[0])  # 校验右端项
    try:  # 调用 NumPy 求解器并统一异常语义
        sol = np.linalg.solve(mat, rhs)  # 高斯消元求解
    except np.linalg.LinAlgError as exc:  # 奇异或数值退化
        raise ConvergenceError("矩阵奇异或接近奇异，线性方程组无唯一解") from exc  # 转换为库内收敛异常
    if not np.all(np.isfinite(sol)):  # 解中不允许出现非有限值
        raise ConvergenceError("线性方程组求解结果包含非有限值")  # 抛出收敛异常
    scale = max(float(np.linalg.norm(rhs)), 1.0)  # 构造相对残差归一化尺度
    residual = float(np.linalg.norm(mat @ sol - rhs)) / scale  # 计算相对残差
    if not np.isfinite(residual) or residual > 1e-6:  # 残差过大说明数值不可信
        raise ConvergenceError(f"线性方程组求解残差过大: {residual:.3e}")  # 抛出收敛异常
    return sol  # 返回解向量或解矩阵


def inv(A) -> np.ndarray:  # 求矩阵逆
    """返回方阵 A 的逆矩阵，奇异时抛出 ``ConvergenceError``。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    try:  # 调用 NumPy 求逆
        out = np.linalg.inv(mat)  # 计算逆矩阵
    except np.linalg.LinAlgError as exc:  # 奇异矩阵
        raise ConvergenceError("矩阵奇异，不存在逆矩阵") from exc  # 转换为库内收敛异常
    if not np.all(np.isfinite(out)):  # 检查结果有限性
        raise ConvergenceError("矩阵求逆结果包含非有限值")  # 抛出收敛异常
    return out  # 返回逆矩阵


def det(A) -> float:  # 计算行列式
    """返回方阵 A 的行列式（float）。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    value = float(np.linalg.det(mat))  # 计算行列式并转为 Python 浮点
    if not np.isfinite(value):  # 检查有限性
        raise ConvergenceError("行列式计算得到非有限值")  # 抛出收敛异常
    return value  # 返回行列式


def norm(x, ord=None, axis=None, *, keepdims: bool = False):  # 计算向量或矩阵范数
    """计算向量/矩阵范数；标量输入返回 float，按轴归约时返回 ndarray。"""  # 函数文档字符串
    arr = as_array(x, "x")  # 校验输入为非空有限数组
    try:  # 将 NumPy 的 ord 校验错误转换为库异常
        result = np.linalg.norm(arr, ord=ord, axis=axis, keepdims=keepdims)  # 计算范数
    except (ValueError, TypeError) as exc:  # ord/axis 组合非法
        raise ValidationError(f"范数参数非法: {exc}") from exc  # 抛出参数异常
    out = np.asarray(result, dtype=np.float64)  # 统一为浮点数组便于判断维度
    return float(out) if out.ndim == 0 else out  # 标量返回 float，否则返回 ndarray


def rank(A, *, tol=None) -> int:  # 计算矩阵数值秩
    """基于 SVD 返回矩阵的数值秩，可显式指定奇异值阈值 ``tol``。"""  # 函数文档字符串
    mat = _as_matrix(A, "A")  # 校验矩阵
    if tol is not None:  # 若显式给出阈值
        tol_value = float(as_array(tol, "tol").reshape(-1)[0])  # 转为标量
        if tol_value < 0:  # 阈值不可为负
            raise ValidationError("tol 不能为负")  # 抛出参数异常
    else:  # 默认阈值交由 NumPy 按维度与精度确定
        tol_value = None  # 保持默认
    return int(np.linalg.matrix_rank(mat, tol=tol_value))  # 返回数值秩


def cond(A, p=None) -> float:  # 计算条件数
    """返回矩阵关于指定范数 p 的条件数（2-范数下为 σ_max/σ_min）。"""  # 函数文档字符串
    mat = _as_matrix(A, "A")  # 校验矩阵
    try:  # 转换非法 p 值异常
        value = float(np.linalg.cond(mat, p=p))  # 计算条件数
    except (ValueError, TypeError) as exc:  # p 非法
        raise ValidationError(f"条件数范数参数非法: {exc}") from exc  # 抛出参数异常
    return value  # 返回条件数（奇异矩阵为 inf）


def trace(A) -> float:  # 计算矩阵迹
    """返回方阵 A 的迹（主对角线元素之和，float）。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    return float(np.trace(mat))  # 迹等于特征值之和


def matrix_power(A, n: int) -> np.ndarray:  # 矩阵整数幂
    """返回方阵 A 的 n 次幂；n=0 返回单位矩阵，n 为负数时按逆矩阵幂计算（要求 A 可逆）。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    if not isinstance(n, int):  # 校验指数类型
        raise ValidationError("n 必须为整数")  # 抛出指数异常
    out = np.asarray(np.linalg.matrix_power(mat, n), dtype=np.float64)  # 计算整数幂
    if not np.all(np.isfinite(out)):  # 检查结果有限性
        raise ConvergenceError("矩阵幂结果包含非有限值（可能不可逆或病态）")  # 抛出收敛异常
    return out  # 返回幂矩阵


def kron(A, B) -> np.ndarray:  # 克罗内克积
    """返回矩阵 A 与 B 的克罗内克积（分块放大积）。"""  # 函数文档字符串
    mat_a = _as_matrix(A, "A")  # 校验左矩阵
    mat_b = _as_matrix(B, "B")  # 校验右矩阵
    return np.asarray(np.kron(mat_a, mat_b), dtype=np.float64)  # 返回克罗内克积


def cross(a, b) -> np.ndarray:  # 三维叉积
    """返回两个三维向量的叉积 a×b（模长为平行四边形面积）。"""  # 函数文档字符串
    va = as_array(a, "a")  # 校验左向量
    vb = as_array(b, "b")  # 校验右向量
    if va.shape != (3,) or vb.shape != (3,):  # 校验维度
        raise ValidationError("叉积要求两个形状为 (3,) 的三维向量")  # 抛出维度异常
    return np.cross(va, vb)  # 返回叉积


def eig(A) -> EigenResult:  # 一般矩阵特征分解
    """返回一般方阵的特征值与右特征向量，特征向量按列存放。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    try:  # 调用非对称特征求解器
        vals, vecs = np.linalg.eig(mat)  # 求解特征值与右特征向量
    except np.linalg.LinAlgError as exc:  # 不收敛
        raise ConvergenceError("特征值分解未收敛") from exc  # 抛出收敛异常
    if not (np.all(np.isfinite(vals)) and np.all(np.isfinite(vecs))):  # 检查有限性
        raise ConvergenceError("特征值分解结果包含非有限值")  # 抛出收敛异常
    return EigenResult(vals, vecs, False)  # 返回分解结果


def eigh(A) -> EigenResult:  # 实对称矩阵特征分解
    """返回实对称矩阵的特征值（升序）与正交特征向量；非对称输入抛 ``ValidationError``。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    if not np.allclose(mat, mat.T, rtol=1e-8, atol=1e-12):  # 实对称性检查
        raise ValidationError("eigh 仅支持实对称矩阵，请先验证 A == A.T")  # 抛出参数异常
    try:  # 调用对称特征求解器
        vals, vecs = np.linalg.eigh(mat)  # 求解实特征值与正交特征向量
    except np.linalg.LinAlgError as exc:  # 不收敛
        raise ConvergenceError("对称矩阵特征分解未收敛") from exc  # 抛出收敛异常
    return EigenResult(vals, vecs, True)  # 返回分解结果


def svd(A, *, full_matrices: bool = True) -> SVDResult:  # 奇异值分解
    """返回 ``A = U · diag(s) · Vh``，奇异值降序排列。"""  # 函数文档字符串
    mat = _as_matrix(A, "A")  # 校验矩阵
    try:  # 调用 SVD 并统一异常
        U, s, Vh = np.linalg.svd(mat, full_matrices=full_matrices)  # 计算瘦/全 SVD
    except np.linalg.LinAlgError as exc:  # 不收敛
        raise ConvergenceError("奇异值分解未收敛") from exc  # 抛出收敛异常
    return SVDResult(U, s, Vh)  # 返回结果数据类


def qr(A, *, mode: str = "reduced") -> QRResult:  # QR 分解
    """返回 ``A = Q · R``；``mode`` 支持 ``"reduced"`` 与 ``"complete"``。"""  # 函数文档字符串
    mat = _as_matrix(A, "A")  # 校验矩阵
    if mode not in ("reduced", "complete"):  # 仅支持两种完整度模式
        raise ValidationError("mode 必须为 'reduced' 或 'complete'")  # 抛出参数异常
    try:  # 调用 NumPy QR 分解
        Q, R = np.linalg.qr(mat, mode=mode)  # 计算正交矩阵与上三角矩阵
    except np.linalg.LinAlgError as exc:  # 不收敛
        raise ConvergenceError("QR 分解未收敛") from exc  # 抛出收敛异常
    return QRResult(Q, R)  # 返回结果数据类


def cholesky(A) -> np.ndarray:  # Cholesky 分解
    """返回对称正定矩阵的下三角 Cholesky 因子 L（A = L·Lᵀ）。"""  # 函数文档字符串
    mat = _as_matrix(A, "A", square=True)  # 校验方阵
    if not np.allclose(mat, mat.T, rtol=1e-8, atol=1e-12):  # 对称性检查
        raise ValidationError("cholesky 仅支持实对称矩阵")  # 抛出参数异常
    try:  # 调用 NumPy Cholesky
        return np.linalg.cholesky(mat)  # 返回下三角因子
    except np.linalg.LinAlgError as exc:  # 非正定
        raise ConvergenceError("矩阵不是正定矩阵，Cholesky 分解失败") from exc  # 抛出收敛异常


def lstsq(A, b, *, rcond=None) -> LeastSquaresResult:  # 最小二乘求解
    """求解 ``min_x ||A x - b||₂``，支持一维/二维右端项与秩亏情形。"""  # 函数文档字符串
    mat = _as_matrix(A, "A")  # 校验系数矩阵
    rhs = _as_rhs(b, mat.shape[0])  # 校验右端项
    if rcond is not None:  # 若指定截断参数
        rcond_value = float(as_array(rcond, "rcond").reshape(-1)[0])  # 转为标量
        if rcond_value < 0:  # 截断参数不可为负
            raise ValidationError("rcond 不能为负")  # 抛出参数异常
    else:  # 默认使用机器精度截断
        rcond_value = None  # 保持默认
    try:  # 调用 NumPy 最小二乘
        x, residuals, rnk, s = np.linalg.lstsq(mat, rhs, rcond=rcond_value)  # SVD 求解
    except np.linalg.LinAlgError as exc:  # 不收敛
        raise ConvergenceError("最小二乘求解未收敛") from exc  # 抛出收敛异常
    if not np.all(np.isfinite(x)):  # 检查解有限性
        raise ConvergenceError("最小二乘解包含非有限值")  # 抛出收敛异常
    return LeastSquaresResult(x, np.asarray(residuals, dtype=np.float64), int(rnk), np.asarray(s, dtype=np.float64))  # 返回结果数据类


def matmul(A, B) -> np.ndarray:  # 矩阵乘法
    """计算矩阵乘积 ``A @ B``，支持矩阵-矩阵、矩阵-向量与向量-向量。"""  # 函数文档字符串
    left = as_array(A, "A")  # 校验左操作数
    right = as_array(B, "B")  # 校验右操作数
    if left.ndim not in (1, 2) or right.ndim not in (1, 2):  # 仅支持一维/二维
        raise ValidationError("matmul 仅支持一维或二维数组")  # 抛出维度异常
    try:  # 调用 NumPy 矩阵乘法并统一异常
        out = np.matmul(left, right)  # 计算乘积
    except ValueError as exc:  # 形状不匹配
        raise ValidationError(f"矩阵乘法形状不匹配: {left.shape} @ {right.shape}") from exc  # 抛出形状异常
    return out  # 返回乘积结果
