"""分子几何计算：键长、键角、二面角、质心、回转半径与 Kabsch 对齐。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于向量与矩阵运算

from ..core.exceptions import ValidationError  # 导入参数校验异常

__all__ = ["distance", "angle", "vector_angle", "dihedral", "center_of_mass", "radius_of_gyration", "kabsch_align", "rmsd"]  # 公开导出列表


def _coords(points, name: str, min_rows: int) -> np.ndarray:  # 校验坐标数组形状
    """把输入转换为 (N, 3) 的 float64 坐标数组并检查行数。"""  # 函数文档字符串
    arr = np.asarray(points, dtype=np.float64)  # 转换为浮点数数组
    if arr.ndim == 1:  # 若传入单个三维点
        if arr.shape != (3,):  # 检查长度必须为 3
            raise ValidationError(f"{name} 单点坐标长度必须为 3")  # 抛出形状异常
        arr = arr.reshape(1, 3)  # 升维为 (1, 3) 数组
    if arr.ndim != 2 or arr.shape[1] != 3:  # 检查必须为二维且每行三列
        raise ValidationError(f"{name} 必须为 (N, 3) 坐标数组")  # 抛出形状异常
    if arr.shape[0] < min_rows:  # 检查最少原子数
        raise ValidationError(f"{name} 至少需要 {min_rows} 个原子")  # 抛出数量异常
    if not np.all(np.isfinite(arr)):  # 检查有限性
        raise ValidationError(f"{name} 包含 NaN 或无穷大")  # 抛出数值异常
    return arr  # 返回合法坐标数组


def distance(a, b) -> float:  # 计算两点间距离
    """返回两个三维坐标点之间的欧氏距离。"""  # 函数文档字符串
    pa = _coords(a, "a", 1)[-1]  # 取 a 的最后一个三维点
    pb = _coords(b, "b", 1)[-1]  # 取 b 的最后一个三维点
    return float(np.linalg.norm(pa - pb))  # 返回欧氏范数


def angle(a, b, c) -> float:  # 计算三点键角
    """返回以 **b 为顶点原子** 的键角 ∠abc，单位度，范围 [0, 180]。

    按化学惯例，第二个参数 b 是顶点原子：函数计算向量 b→a 与 b→c 的夹角。
    例如水分子的 H-O-H 键角应写 ``angle(H1, O, H2)``。

    >>> angle((1, 0, 0), (0, 0, 0), (0, 1, 0))   # 两向量垂直
    90.0

    注意：若传入的三个点不共享真实顶点原子（如把环中心当顶点），
    得到的是几何向量夹角而非化学键角。以正六边形苯环为例（顶点位于
    半径 1 的圆上，圆心为原点）：

    - 化学键角 ∠C6-C1-C2 必须以真实碳骨架 C1 为顶点：
      ``angle(C6, C1, C2)`` 返回 **120°**；
    - 若把环心作为顶点 ``angle(C1, 环心, C2)``（或环心处于任意位置），
      圆心与相邻两个碳构成等边三角形，返回 **60°**——这是中心角而非键角。

    纯向量夹角语义请用别名 ``vector_angle``；多原子依次构成的折线角
    请用 ``dihedral``。
    """  # 函数文档字符串
    pts = _coords(np.vstack([a, b, c]), "points", 3)  # 合并三个点并校验
    v1 = pts[0] - pts[1]  # 计算从顶点 b 指向 a 的向量
    v2 = pts[2] - pts[1]  # 计算从顶点 b 指向 c 的向量
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)  # 计算两个向量长度
    if n1 == 0 or n2 == 0:  # 检查是否存在重合点
        raise ValidationError("键角计算中相邻原子不能重合")  # 抛出退化异常
    cos_theta = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))  # 计算并截断余弦值
    return float(np.degrees(np.arccos(cos_theta)))  # 转换为角度返回


def vector_angle(a, b, c) -> float:  # 向量夹角别名
    """``angle`` 的别名：以 b 为顶点的向量夹角 ∠abc，单位度 [0, 180]。"""  # 函数文档字符串
    return angle(a, b, c)  # 直接委托主实现


def dihedral(a, b, c, d) -> float:  # 计算四点二面角
    """返回 a-b-c-d 四点构成的二面角，单位度(-180~180)。"""  # 函数文档字符串
    pts = _coords(np.vstack([a, b, c, d]), "points", 4)  # 合并四个点并校验
    b0 = -(pts[1] - pts[0])  # 计算第一条键向量
    b1 = pts[2] - pts[1]  # 计算中间键向量
    b2 = pts[3] - pts[2]  # 计算第三条键向量
    b1_norm = b1 / np.linalg.norm(b1)  # 归一化中间键向量
    v = b0 - np.dot(b0, b1_norm) * b1_norm  # 构造垂直于中间键的向量 v
    w = b2 - np.dot(b2, b1_norm) * b1_norm  # 构造垂直于中间键的向量 w
    if np.linalg.norm(v) == 0 or np.linalg.norm(w) == 0:  # 检查三点共线退化
        raise ValidationError("二面角计算中原子共线，角度未定义")  # 抛出退化异常
    x = np.dot(v, w)  # 计算两投影向量点积
    y = np.dot(np.cross(b1_norm, v), w)  # 计算叉积分量确定符号
    return float(np.degrees(np.arctan2(y, x)))  # 返回带符号二面角


def center_of_mass(coords, masses=None) -> np.ndarray:  # 计算质心坐标
    """按原子质量加权计算质心，缺省质量均等。"""  # 函数文档字符串
    arr = _coords(coords, "coords", 1)  # 校验坐标数组
    if masses is None:  # 若未给出质量
        w = np.ones(arr.shape[0], dtype=np.float64)  # 使用等权
    else:  # 若给出质量
        w = np.asarray(masses, dtype=np.float64)  # 转换质量数组
        if w.shape != (arr.shape[0],) or np.any(w < 0) or w.sum() == 0:  # 校验质量形状与有效性
            raise ValidationError("masses 长度必须等于原子数、非负且总和大于 0")  # 抛出质量异常
    return np.average(arr, axis=0, weights=w)  # 返回加权质心坐标


def radius_of_gyration(coords, masses=None) -> float:  # 计算回转半径
    """返回相对于质心的质量加权回转半径。"""  # 函数文档字符串
    arr = _coords(coords, "coords", 1)  # 校验坐标数组
    w = np.ones(arr.shape[0], dtype=np.float64) if masses is None else np.asarray(masses, dtype=np.float64)  # 准备权重
    com = center_of_mass(arr, w)  # 计算质心
    return float(np.sqrt(np.average(np.sum((arr - com) ** 2, axis=1), weights=w)))  # 返回回转半径


def kabsch_align(P, Q):  # 计算最优刚体旋转对齐
    """求使 P@R 最接近 Q 的最优旋转矩阵 R 与均方根偏差。"""  # 函数文档字符串
    p = _coords(P, "P", 3)  # 校验源坐标
    q = _coords(Q, "Q", 3)  # 校验目标坐标
    if p.shape != q.shape:  # 检查两组坐标原子数一致
        raise ValidationError("P 与 Q 的形状必须相同")  # 抛出形状异常
    pc, qc = p - p.mean(axis=0), q - q.mean(axis=0)  # 中心化两组坐标
    h = pc.T @ qc  # 计算协方差矩阵
    u, _, vt = np.linalg.svd(h)  # 奇异值分解
    d = np.sign(np.linalg.det(vt.T @ u.T))  # 计算手性修正符号
    diag = np.diag([1.0, 1.0, d])  # 构造修正对角矩阵
    rot = vt.T @ diag @ u.T  # 得到最优旋转矩阵
    aligned = pc @ rot.T + q.mean(axis=0)  # 将源坐标旋转并平移到目标坐标系
    dev = float(np.sqrt(np.mean(np.sum((aligned - q) ** 2, axis=1))))  # 计算对齐后的 RMSD
    return rot, aligned, dev  # 返回旋转矩阵、对齐坐标与 RMSD


def rmsd(P, Q, *, align: bool = True) -> float:  # 计算均方根偏差
    """返回两组坐标的 RMSD；align=True 时先做 Kabsch 刚体对齐。"""  # 函数文档字符串
    p = _coords(P, "P", 1)  # 校验源坐标
    q = _coords(Q, "Q", 1)  # 校验目标坐标
    if p.shape != q.shape:  # 检查形状一致
        raise ValidationError("P 与 Q 的形状必须相同")  # 抛出形状异常
    if align:  # 若要求先对齐
        return kabsch_align(p, q)[2]  # 返回 Kabsch 对齐后的 RMSD
    return float(np.sqrt(np.mean(np.sum((p - q) ** 2, axis=1))))  # 返回未对齐 RMSD
