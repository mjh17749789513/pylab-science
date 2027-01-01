"""线性代数子包：通用稠密矩阵求解、特征分解、最小二乘、稀疏矩阵与迭代求解器。"""  # 模块文档字符串

from .matrix import (  # 从实现模块导入公开接口
    EigenResult, LeastSquaresResult, QRResult, SVDResult,  # 结果数据类
    cholesky, cond, det, eig, eigh, inv, lstsq, matmul, norm, qr, rank, solve, svd,  # 计算函数
)  # 导入结束
from .sparse import (  # 从稀疏模块导入公开接口
    SparseSolveResult,  # 迭代求解结果数据类
    bicgstab, cg, gmres, nnz, sparse_matrix, spmatmul, spsolve, to_dense, to_sparse,  # 稀疏求解函数
)  # 导入结束

__all__ = [  # 声明公开导出列表
    "EigenResult", "LeastSquaresResult", "QRResult", "SVDResult", "SparseSolveResult",  # 结果数据类
    "cholesky", "cond", "det", "eig", "eigh", "inv", "lstsq",  # 分解与求解
    "matmul", "norm", "qr", "rank", "solve", "svd",  # 矩阵运算与性质
    "nnz", "sparse_matrix", "spmatmul", "spsolve", "to_dense", "to_sparse",  # 稀疏构造与直接法
    "bicgstab", "cg", "gmres",  # Krylov 子空间迭代法
]  # 导出列表结束
