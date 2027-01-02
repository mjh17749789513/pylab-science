"""偏微分方程有限差分子包：一维热传导方程与一维波动方程（显式格式与 Crank-Nicolson）。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解

from dataclasses import dataclass  # 导入数据类装饰器
from typing import Callable  # 导入可调用类型注解

import numpy as np  # 导入 NumPy 数值内核
from scipy.linalg import solve_banded  # 导入带状线性方程组直接求解器

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.validate import as_array  # 导入有限数组转换函数

__all__ = ["PDEResult", "heat_equation", "wave_equation"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变 PDE 结果
class PDEResult:  # 偏微分方程数值解结果
    """PDE 有限差分解：空间网格 ``x``、时间网格 ``t`` 与解数组 ``u``。

    形状约定：``u`` 的形状为 ``(n_t + 1, n_x)``，即第 n 行为时刻 ``t[n]`` 的整条
    空间分布，``u[n, j] = u(x[j], t[n])``。
    """  # 类文档字符串

    x: np.ndarray  # 空间网格，形状 (n_x,)
    t: np.ndarray  # 时间网格，形状 (n_t + 1,)
    u: np.ndarray  # 解数组，形状 (n_t + 1, n_x)
    method: str  # 实际使用的格式名
    message: str  # 网格与稳定性诊断信息


def _check_u0(u0, x, name: str) -> np.ndarray:  # 校验初值/空间网格
    """校验初值为与 x 等长的有限一维数组。"""  # 函数文档字符串
    arr = as_array(u0, name)  # 复用统一数值校验
    if arr.ndim != 1 or arr.size != x.size:  # 必须等长一维
        raise ValidationError(f"{name} 必须为与 x 等长的一维数组，实际形状 {arr.shape}，x 长度 {x.size}")  # 抛出形状异常
    return arr.astype(np.float64)  # 统一 float64


def _check_space(x, name: str = "x") -> tuple[np.ndarray, float]:  # 校验空间网格
    """校验均匀空间网格并返回 (x 数组, dx)。"""  # 函数文档字符串
    xg = as_array(x, name)  # 校验数值有限
    if xg.ndim != 1 or xg.size < 3:  # 至少 3 个节点
        raise ValidationError(f"{name} 必须为长度不小于 3 的一维空间网格，实际形状 {xg.shape}")  # 抛出形状异常
    diffs = np.diff(xg)  # 相邻节点间距
    if np.any(diffs <= 0):  # 必须严格递增
        raise ValidationError(f"{name} 必须严格递增")  # 抛出单调性异常
    dx = float(diffs[0])  # 均匀步长
    if float(np.max(np.abs(diffs - dx))) > 1e-6 * abs(dx):  # 允许 1e-6 相对偏差
        raise ValidationError(f"{name} 必须为均匀网格（相邻间距相对偏差超过 1e-6）")  # 抛出均匀性异常
    return xg.astype(np.float64), dx  # 返回网格与步长


def _check_time(t_span, n_t) -> tuple[float, float, float]:  # 校验时间区间与步数
    """校验时间区间与步数，返回 (t0, t1, dt)。"""  # 函数文档字符串
    if len(t_span) != 2:  # 必须是二元组
        raise ValidationError("t_span 必须为 (t0, t1) 二元组")  # 抛出区间异常
    t0, t1 = float(t_span[0]), float(t_span[1])  # 取端点
    if not (np.isfinite(t0) and np.isfinite(t1)):  # 端点有限
        raise ValidationError("t_span 端点必须有限")  # 抛出区间异常
    if t1 <= t0:  # 必须正时间方向
        raise ValidationError(f"t_span 必须满足 t0 < t1，实际为 {t_span!r}")  # 抛出方向异常
    if isinstance(n_t, bool) or not isinstance(n_t, int) or n_t < 1:  # 步数为正整数
        raise ValidationError(f"n_t 必须为正整数，实际为 {n_t!r}")  # 抛出步数异常
    return t0, t1, (t1 - t0) / n_t  # 返回起点、终点与步长


def _parse_bc(bc, name: str) -> tuple[str, Callable[[float], float]]:  # 解析边界条件
    """把边界条件规范为 (类型, 回调)。

    支持四类写法：
      * ``None`` → 齐次 Dirichlet（u = 0）；
      * 常数 → 常数 Dirichlet；
      * 回调 ``f(t)`` → 时变 Dirichlet 边界值；
      * ``("neumann", 常数或回调)`` → Neumann 边界 ∂u/∂x = g(t)；
      * ``("dirichlet", 常数或回调)`` → 显式声明的 Dirichlet。
    """  # 函数文档字符串
    if bc is None:  # 缺省为零 Dirichlet
        return "dirichlet", (lambda t: 0.0)  # 常零边界
    if isinstance(bc, (int, float, np.number)) and not isinstance(bc, bool):  # 常数 Dirichlet
        const = float(bc)  # 固化常数
        return "dirichlet", (lambda t: const)  # 返回常值回调
    if callable(bc):  # 回调视为时变 Dirichlet
        return "dirichlet", (lambda t: float(bc(t)))  # 包装为浮点返回
    if isinstance(bc, tuple) and len(bc) == 2:  # 带类型前缀的写法
        kind = str(bc[0]).lower()  # 规范化类型名
        spec = bc[1]  # 边界值或回调
        if kind in ("dirichlet", "neumann"):  # 仅接受两类边界
            if callable(spec):  # 回调形式
                return kind, (lambda t: float(spec(t)))  # 包装为浮点
            if isinstance(spec, (int, float, np.number)) and not isinstance(spec, bool):  # 常数形式
                const = float(spec)  # 固化常数
                return kind, (lambda t: const)  # 返回常值回调
    raise ValidationError(f"{name} 必须为 None、常数、回调 f(t) 或 ('neumann', 值/回调)，实际为 {bc!r}")  # 抛出格式异常


def _bc_value(fn: Callable[[float], float], t: float, name: str) -> float:  # 求值并校验边界值
    """求边界回调在时刻 t 的值并校验有限性。"""  # 函数文档字符串
    value = float(fn(t))  # 调用回调
    if not np.isfinite(value):  # 边界值必须有限
        raise ValidationError(f"{name} 在 t={t:g} 处返回非有限值 {value!r}")  # 抛出数值异常
    return value  # 返回有限边界值


def _banded_diag(nx: int, off: float, diag: float) -> np.ndarray:  # 构造三对角带状矩阵骨架
    """构造主对角 diag、上下副对角 off 的带状矩阵存储（solve_banded 布局）。"""  # 函数文档字符串
    ab = np.zeros((3, nx), dtype=np.float64)  # 三行分别存上对角、主对角、下对角
    ab[1, :] = diag  # 主对角
    ab[0, 1:] = off  # 上副对角 a[j−1, j]
    ab[2, :-1] = off  # 下副对角 a[j+1, j]
    return ab  # 返回带状矩阵


def heat_equation(u0, x, t_span, alpha, *, n_t: int = 100, bc_left=None, bc_right=None,  # 一维热传导方程
                  method: str = "crank-nicolson") -> PDEResult:  # 返回 PDEResult
    """求解一维热传导方程 ∂u/∂t = α·∂²u/∂x²，初值 ``u0(x)``，边界由回调给出。

    ``method`` 可选 ``"crank-nicolson"``（默认，无条件稳定，二阶精度）或
    ``"explicit"``（前向欧拉，条件稳定，要求 r = α·dt/dx² ≤ 0.5）。

    边界条件 ``bc_left`` / ``bc_right`` 语法见模块说明：``None`` 为零 Dirichlet，
    常数或回调 ``f(t)`` 为 Dirichlet 值，``("neumann", 值/回调)`` 为 ∂u/∂x = g(t)。

    >>> x = np.linspace(0.0, 1.0, 101)
    >>> res = heat_equation(np.sin(np.pi * x), x, (0.0, 0.1), 1.0, n_t=200)
    >>> round(float(res.u[-1, 50]), 4)        # 解析值 exp(−π²·0.1)·sin(π/2) ≈ 0.3727
    0.3727
    """  # 函数文档字符串
    key = str(method).strip().lower()  # 规范化格式名
    if key == "cn":  # 常见简写
        key = "crank-nicolson"  # 统一为全称
    if key not in ("explicit", "crank-nicolson"):  # 校验格式白名单
        raise ValidationError(f"method 必须为 'explicit' 或 'crank-nicolson'，实际为 {method!r}")  # 抛出格式异常
    xg, dx = _check_space(x)  # 校验空间网格
    u_init = _check_u0(u0, xg, "u0")  # 校验初值
    a = float(alpha)  # 扩散系数
    if not np.isfinite(a) or a <= 0:  # α 必须为正有限数
        raise ValidationError(f"alpha 必须为正有限数，实际为 {alpha!r}")  # 抛出参数异常
    t0, t1, dt = _check_time(t_span, n_t)  # 校验时间
    left_kind, left_fn = _parse_bc(bc_left, "bc_left")  # 解析左边界
    right_kind, right_fn = _parse_bc(bc_right, "bc_right")  # 解析右边界
    nx = xg.size  # 空间节点数
    r = a * dt / (dx * dx)  # 显式格式无量纲数
    tgrid = np.linspace(t0, t1, n_t + 1)  # 时间网格
    u = np.empty((n_t + 1, nx), dtype=np.float64)  # 解数组 (n_t+1, nx)
    u[0] = u_init  # 写入初值
    if key == "explicit":  # 显式前向欧拉格式
        if r > 0.5:  # 违反稳定性条件
            raise ValidationError(f"显式格式不稳定：r = α·dt/dx² = {r:.3f} > 0.5，请增大 n_t（减小 dt）或改用 crank-nicolson")  # 抛出不稳定性异常
        for n in range(n_t):  # 逐时间步推进
            un = u[n]  # 当前时刻分布
            tn, tn1 = tgrid[n], tgrid[n + 1]  # 当前与下一时刻
            new = np.empty(nx, dtype=np.float64)  # 下一时刻分布缓存
            new[1:-1] = un[1:-1] + r * (un[:-2] - 2.0 * un[1:-1] + un[2:])  # 内部节点显式更新
            if left_kind == "dirichlet":  # 左边界 Dirichlet
                new[0] = _bc_value(left_fn, tn1, "bc_left")  # 直接取边界值
            else:  # 左边界 Neumann（虚节点消元）
                g = _bc_value(left_fn, tn, "bc_left")  # 边界导数
                new[0] = un[0] + r * (2.0 * un[1] - 2.0 * un[0] - 2.0 * dx * g)  # 二阶虚节点格式
            if right_kind == "dirichlet":  # 右边界 Dirichlet
                new[-1] = _bc_value(right_fn, tn1, "bc_right")  # 直接取边界值
            else:  # 右边界 Neumann（虚节点消元）
                g = _bc_value(right_fn, tn, "bc_right")  # 边界导数
                new[-1] = un[-1] + r * (2.0 * un[-2] - 2.0 * un[-1] + 2.0 * dx * g)  # 二阶虚节点格式
            u[n + 1] = new  # 写入下一时刻
    else:  # Crank-Nicolson 格式（时间中心、空间中心，无条件稳定）
        ab = _banded_diag(nx, -0.5 * r, 1.0 + r)  # 左端三对角矩阵
        if left_kind == "dirichlet":  # 左边界约束行
            ab[1, 0] = 1.0  # 对角置 1
            ab[0, 1] = 0.0  # 清除行内上副对角
        else:  # 左边界 Neumann 约束行
            ab[1, 0] = 1.0 + r  # 对角 1+r
            ab[0, 1] = -r  # 上副对角 −r
        if right_kind == "dirichlet":  # 右边界约束行
            ab[1, -1] = 1.0  # 对角置 1
            ab[2, -2] = 0.0  # 清除行内下副对角
        else:  # 右边界 Neumann 约束行
            ab[1, -1] = 1.0 + r  # 对角 1+r
            ab[2, -2] = -r  # 下副对角 −r
        for n in range(n_t):  # 逐时间步推进
            un = u[n]  # 当前时刻分布
            tn, tn1 = tgrid[n], tgrid[n + 1]  # 当前与下一时刻
            rhs = np.empty(nx, dtype=np.float64)  # 右端项缓存
            rhs[1:-1] = 0.5 * r * un[:-2] + (1.0 - r) * un[1:-1] + 0.5 * r * un[2:]  # 内部节点右端
            if left_kind == "dirichlet":  # 左 Dirichlet：直接给定新时刻边界值
                rhs[0] = _bc_value(left_fn, tn1, "bc_left")  # 边界值作为方程右端
            else:  # 左 Neumann：含新旧两时刻导数项
                g_n = _bc_value(left_fn, tn, "bc_left")  # t^n 导数
                g_n1 = _bc_value(left_fn, tn1, "bc_left")  # t^{n+1} 导数
                rhs[0] = (1.0 - r) * un[0] + r * un[1] - r * dx * (g_n1 + g_n)  # 虚节点消元后的右端
            if right_kind == "dirichlet":  # 右 Dirichlet
                rhs[-1] = _bc_value(right_fn, tn1, "bc_right")  # 边界值作为方程右端
            else:  # 右 Neumann
                g_n = _bc_value(right_fn, tn, "bc_right")  # t^n 导数
                g_n1 = _bc_value(right_fn, tn1, "bc_right")  # t^{n+1} 导数
                rhs[-1] = (1.0 - r) * un[-1] + r * un[-2] + r * dx * (g_n1 + g_n)  # 虚节点消元后的右端
            u[n + 1] = solve_banded((1, 1), ab, rhs)  # 解三对角方程组得到下一时刻
    message = f"heat_equation[{key}]：nx={nx}, n_t={n_t}, dt={dt:.4g}, dx={dx:.4g}, r={r:.4g}；边界 左={left_kind}, 右={right_kind}"  # 汇总诊断
    return PDEResult(xg, tgrid, u, key, message)  # 返回结果对象


def wave_equation(u0, v0, x, t_span, c, *, n_t: int = 100, bc_left=None, bc_right=None,  # 一维波动方程
                  method: str = "explicit") -> PDEResult:  # 返回 PDEResult
    """求解一维波动方程 ∂²u/∂t² = c²·∂²u/∂x²，初值位移 ``u0(x)`` 与初速度 ``v0(x)``。

    ``method`` 可选 ``"explicit"``（默认，蛙跳格式，要求 Courant 数 ν = c·dt/dx ≤ 1）
    或 ``"crank-nicolson"``（时间中心隐式，无条件稳定）。边界条件语法与
    :func:`heat_equation` 相同。

    >>> x = np.linspace(0.0, 1.0, 101)
    >>> res = wave_equation(np.sin(np.pi * x), np.zeros_like(x), x, (0.0, 0.5), 1.0, n_t=200)
    >>> abs(float(res.u[-1, 50])) < 1e-3      # 解析解 cos(π·0.5)·sin(π/2) = 0，误差 O(dt²+dx²)
    True
    """  # 函数文档字符串
    key = str(method).strip().lower()  # 规范化格式名
    if key == "cn":  # 常见简写
        key = "crank-nicolson"  # 统一为全称
    if key not in ("explicit", "crank-nicolson"):  # 校验格式白名单
        raise ValidationError(f"method 必须为 'explicit' 或 'crank-nicolson'，实际为 {method!r}")  # 抛出格式异常
    xg, dx = _check_space(x)  # 校验空间网格
    u_init = _check_u0(u0, xg, "u0")  # 校验初位移
    v_init = _check_u0(v0, xg, "v0")  # 校验初速度
    wave_speed = float(c)  # 波速
    if not np.isfinite(wave_speed) or wave_speed <= 0:  # 波速必须为正有限数
        raise ValidationError(f"c 必须为正有限数，实际为 {c!r}")  # 抛出参数异常
    t0, t1, dt = _check_time(t_span, n_t)  # 校验时间
    left_kind, left_fn = _parse_bc(bc_left, "bc_left")  # 解析左边界
    right_kind, right_fn = _parse_bc(bc_right, "bc_right")  # 解析右边界
    nx = xg.size  # 空间节点数
    nu = wave_speed * dt / dx  # Courant 数
    nu2 = nu * nu  # 平方用于离散公式
    if key == "explicit" and nu > 1.0:  # 显式蛙跳格式 CFL 条件
        raise ValidationError(f"显式蛙跳格式违反 Courant 条件：c·dt/dx = {nu:.3f} > 1，请增大 n_t 或改用 crank-nicolson")  # 抛出稳定性异常
    tgrid = np.linspace(t0, t1, n_t + 1)  # 时间网格
    u = np.empty((n_t + 1, nx), dtype=np.float64)  # 解数组 (n_t+1, nx)
    u[0] = u_init  # 写入初位移
    # 第一步由 Taylor 展开 u¹ = u⁰ + dt·v⁰ + ½·ν²·L u⁰ 生成（二阶精度）
    first = u_init + dt * v_init  # 平流部分初值
    first[1:-1] += 0.5 * nu2 * (u_init[:-2] - 2.0 * u_init[1:-1] + u_init[2:])  # 内部节点二阶曲率项
    if left_kind == "dirichlet":  # 左边界 Dirichlet
        first[0] = _bc_value(left_fn, tgrid[1], "bc_left")  # 直接取 t¹ 边界值
    else:  # 左边界 Neumann
        g = _bc_value(left_fn, tgrid[0], "bc_left")  # t⁰ 边界导数
        first[0] += 0.5 * nu2 * (2.0 * u_init[1] - 2.0 * u_init[0] - 2.0 * dx * g)  # 虚节点曲率项
    if right_kind == "dirichlet":  # 右边界 Dirichlet
        first[-1] = _bc_value(right_fn, tgrid[1], "bc_right")  # 直接取 t¹ 边界值
    else:  # 右边界 Neumann
        g = _bc_value(right_fn, tgrid[0], "bc_right")  # t⁰ 边界导数
        first[-1] += 0.5 * nu2 * (2.0 * u_init[-2] - 2.0 * u_init[-1] + 2.0 * dx * g)  # 虚节点曲率项
    u[1] = first  # 写入第一层
    if n_t == 1:  # 只需一层时间推进
        return PDEResult(xg, tgrid, u, key, f"wave_equation[{key}]：nx={nx}, n_t=1；边界 左={left_kind}, 右={right_kind}")  # 直接返回
    if key == "explicit":  # 显式蛙跳格式
        for n in range(1, n_t):  # 从已知两层 t^{n-1}, t^n 推出 t^{n+1}
            un, up = u[n], u[n - 1]  # 当前层与上一层
            tn, tn1 = tgrid[n], tgrid[n + 1]  # 当前与下一时刻
            new = np.empty(nx, dtype=np.float64)  # 下一层缓存
            new[1:-1] = 2.0 * un[1:-1] - up[1:-1] + nu2 * (un[:-2] - 2.0 * un[1:-1] + un[2:])  # 内部节点蛙跳更新
            if left_kind == "dirichlet":  # 左 Dirichlet
                new[0] = _bc_value(left_fn, tn1, "bc_left")  # 新时刻边界值
            else:  # 左 Neumann
                g = _bc_value(left_fn, tn, "bc_left")  # t^n 边界导数
                new[0] = 2.0 * un[0] - up[0] + nu2 * (2.0 * un[1] - 2.0 * un[0] - 2.0 * dx * g)  # 虚节点蛙跳更新
            if right_kind == "dirichlet":  # 右 Dirichlet
                new[-1] = _bc_value(right_fn, tn1, "bc_right")  # 新时刻边界值
            else:  # 右 Neumann
                g = _bc_value(right_fn, tn, "bc_right")  # t^n 边界导数
                new[-1] = 2.0 * un[-1] - up[-1] + nu2 * (2.0 * un[-2] - 2.0 * un[-1] + 2.0 * dx * g)  # 虚节点蛙跳更新
            u[n + 1] = new  # 写入下一层
    else:  # Crank-Nicolson 隐式格式
        ab = _banded_diag(nx, -0.5 * nu2, 1.0 + nu2)  # 左端三对角矩阵
        if left_kind == "dirichlet":  # 左边界约束行
            ab[1, 0] = 1.0  # 对角置 1
            ab[0, 1] = 0.0  # 清除行内上副对角
        else:  # 左 Neumann 约束行
            ab[1, 0] = 1.0 + nu2  # 对角 1+ν²
            ab[0, 1] = -nu2  # 上副对角 −ν²
        if right_kind == "dirichlet":  # 右边界约束行
            ab[1, -1] = 1.0  # 对角置 1
            ab[2, -2] = 0.0  # 清除行内下副对角
        else:  # 右 Neumann 约束行
            ab[1, -1] = 1.0 + nu2  # 对角 1+ν²
            ab[2, -2] = -nu2  # 下副对角 −ν²
        for n in range(1, n_t):  # 从 t^{n-1}, t^n 推出 t^{n+1}
            un, up = u[n], u[n - 1]  # 当前层与上一层
            tn, tn1, tnm1 = tgrid[n], tgrid[n + 1], tgrid[n - 1]  # 三个相邻时刻
            rhs = np.empty(nx, dtype=np.float64)  # 右端项缓存
            rhs[1:-1] = 2.0 * un[1:-1] + 0.5 * nu2 * up[:-2] - (1.0 + nu2) * up[1:-1] + 0.5 * nu2 * up[2:]  # 内部节点右端（2uⁿ − uⁿ⁻¹ + ½ν²L uⁿ⁻¹）
            if left_kind == "dirichlet":  # 左 Dirichlet
                rhs[0] = _bc_value(left_fn, tn1, "bc_left")  # 新时刻边界值
            else:  # 左 Neumann
                g_n1 = _bc_value(left_fn, tn1, "bc_left")  # t^{n+1} 导数
                g_nm1 = _bc_value(left_fn, tnm1, "bc_left")  # t^{n−1} 导数
                rhs[0] = 2.0 * un[0] + nu2 * up[1] - (1.0 + nu2) * up[0] - nu2 * dx * (g_nm1 + g_n1)  # 虚节点消元右端
            if right_kind == "dirichlet":  # 右 Dirichlet
                rhs[-1] = _bc_value(right_fn, tn1, "bc_right")  # 新时刻边界值
            else:  # 右 Neumann
                g_n1 = _bc_value(right_fn, tn1, "bc_right")  # t^{n+1} 导数
                g_nm1 = _bc_value(right_fn, tnm1, "bc_right")  # t^{n−1} 导数
                rhs[-1] = 2.0 * un[-1] + nu2 * up[-2] - (1.0 + nu2) * up[-1] + nu2 * dx * (g_nm1 + g_n1)  # 虚节点消元右端
            u[n + 1] = solve_banded((1, 1), ab, rhs)  # 解三对角方程组得到下一层
    message = f"wave_equation[{key}]：nx={nx}, n_t={n_t}, dt={dt:.4g}, dx={dx:.4g}, Courant={nu:.4g}；边界 左={left_kind}, 右={right_kind}"  # 汇总诊断
    return PDEResult(xg, tgrid, u, key, message)  # 返回结果对象
