"""常微分方程（ODE）数值求解：自适应 RK45、显式欧拉与经典四阶龙格-库塔。"""  # 模块文档字符串

from dataclasses import dataclass  # 导入数据类装饰器

import numpy as np  # 导入 NumPy 数值内核
from scipy.integrate import solve_ivp  # 导入 SciPy 自适应求解器

from ..core.exceptions import ConvergenceError, ValidationError  # 导入参数校验异常
from ..core.validate import as_array  # 导入有限数组转换函数

__all__ = ["ODEResult", "solve", "euler", "rk4"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变求解结果
class ODEResult:  # 常微分方程求解结果
    """ODE 数值解：时间网格 ``t`` 与状态数组 ``y``。

    **形状约定（重要）**：``y`` 的形状是 ``(n_states, n_points)``，即第 i 行为第 i 个
    状态分量、第 j 列为第 j 个时间点，与 ``scipy.integrate.solve_ivp(...).y`` 一致；
    初学者常误记为 ``(n_points, n_states)``（那是 ``scipy.integrate.odeint`` 的转置约定）。
    因此取终值应写 ``y[:, -1]``，取第 0 个分量全程应写 ``y[0, :]``，不要写 ``y[-1, 0]``。
    """  # 类文档字符串

    t: np.ndarray  # 时间网格（升序一维数组，形状 (n_points,)）
    y: np.ndarray  # 状态数组，形状 (n_states, n_points)，与 solve_ivp 相同
    success: bool  # 是否求解成功
    message: str  # 求解器状态消息
    nfev: int  # 右端函数调用次数


def _rhs(f, y0):  # 包装并校验右端函数
    """把用户右端函数包装为返回有限 float64 一维数组的统一形式。"""  # 函数文档字符串
    n = y0.size  # 状态维数

    def wrapped(t, y):  # 统一右端求值
        out = np.asarray(f(t, y), dtype=np.float64)  # 求值并转数组
        if out.shape == ():  # 标量右端（单状态方程）
            out = out.reshape(1)  # 升维
        if out.shape != (n,):  # 校验输出维数
            raise ValidationError(f"右端函数返回形状 {out.shape} 与状态维数 {(n,)} 不符")  # 抛出形状异常
        if not np.all(np.isfinite(out)):  # 检查有限性
            raise ConvergenceError("右端函数出现 NaN 或无穷大，积分发散")  # 抛出发散异常
        return out  # 返回统一形状

    return wrapped  # 返回包装函数


def _prepare(t_span, y0, t_eval=None):  # 校验公共入参
    """校验时间区间、初值与输出网格，返回 (y0数组, t_eval数组或None)。"""  # 函数文档字符串
    if len(t_span) != 2 or not (np.isfinite(t_span[0]) and np.isfinite(t_span[1])):  # 校验区间
        raise ValidationError("t_span 必须为 (t0, tf) 且端点有限")  # 抛出区间异常
    if float(t_span[1]) <= float(t_span[0]):  # 检查方向
        raise ValidationError("t_span 必须满足 t0 < tf")  # 抛出方向异常
    y = as_array(np.atleast_1d(y0), "y0")  # 初值转一维有限数组
    if t_eval is not None:  # 若给定输出网格
        te = as_array(np.asarray(t_eval, dtype=np.float64), "t_eval")  # 校验网格
        if te.ndim != 1 or te.size == 0 or np.any(np.diff(te) <= 0):  # 校验升序
            raise ValidationError("t_eval 必须为严格升序的一维非空数组")  # 抛出网格异常
        if te[0] < t_span[0] or te[-1] > t_span[1]:  # 检查网格范围
            raise ValidationError("t_eval 必须落在 [t0, tf] 区间内")  # 抛出范围异常
        return y, te  # 返回校验结果
    return y, None  # 未给定网格


def solve(f, t_span, y0, method: str = "rk45", *, t_eval=None, rtol: float = 1e-6,
          atol: float = 1e-9, max_step=float("inf")) -> ODEResult:  # 自适应求解入口
    """求解一阶常微分方程组 dy/dt = f(t, y)，返回 ODEResult。

    method 可选 ``"rk45"``（Dormand-Prince，默认）、``"rk23"``、
    ``"dop853"``、``"radau"``、``"bdf"``、``"lsoda"``。刚性方程建议
    ``"radau"`` / ``"bdf"`` / ``"lsoda"``。

    **返回形状（务必留意）**：``r.y`` 为 ``(n_states, n_points)``，与
    ``scipy.integrate.solve_ivp`` 完全一致，而与 ``scipy.integrate.odeint`` 的
    ``(n_points, n_states)`` 相反。取某时刻全体状态用 ``r.y[:, k]``，
    取某状态全程用 ``r.y[i, :]``；照 odeint 习惯写 ``r.y[k, :]`` 不会报错但取错行。

    >>> r = solve(lambda t, y: -0.5 * y, (0.0, 2.0), 1.0, t_eval=[0.5, 1.0])
    >>> r.y.shape                     # (n_states, n_points) = (1, 2)
    (1, 2)
    >>> round(float(r.y[0, -1]), 4)   # 解析解 exp(-0.5) ≈ 0.6065
    0.6065
    """  # 函数文档字符串
    methods = {"rk45", "rk23", "dop853", "radau", "bdf", "lsoda"}  # 支持的方法集合
    if not isinstance(method, str) or method.lower() not in methods:  # 校验方法名（大小写不敏感）
        raise ValidationError(f"method 必须为 {' / '.join(sorted(methods))} 之一")  # 抛出方法异常
    canonical = {"rk45": "RK45", "rk23": "RK23", "dop853": "DOP853",  # SciPy 规范方法名映射
                 "radau": "Radau", "bdf": "BDF", "lsoda": "LSODA"}  # 映射表结束
    y_init, t_eval_arr = _prepare(t_span, y0, t_eval)  # 校验公共入参
    if rtol <= 0 or atol < 0:  # 校验容差
        raise ValidationError("rtol 必须为正，atol 必须非负")  # 抛出容差异常
    sol = solve_ivp(_rhs(f, y_init), tuple(float(v) for v in t_span), y_init,  # 调用 SciPy
                    method=canonical[method.lower()], t_eval=t_eval_arr, rtol=rtol, atol=atol, max_step=max_step)  # 求解
    if not sol.success:  # 检查求解状态
        raise ConvergenceError(f"ODE 求解失败: {sol.message}")  # 抛出收敛异常
    return ODEResult(sol.t, sol.y, True, sol.message, int(sol.nfev))  # 返回结果对象


def _fixed_step(f, t_span, y0, n_steps, scheme):  # 固定步长通用框架
    """按给定单步格式在均匀网格上推进，返回 ODEResult。"""  # 函数文档字符串
    if not isinstance(n_steps, int) or n_steps < 1:  # 校验步数
        raise ValidationError("n_steps 必须为正整数")  # 抛出步数异常
    y_init, _ = _prepare(t_span, y0)  # 校验区间与初值
    t0, tf = float(t_span[0]), float(t_span[1])  # 区间端点
    h = (tf - t0) / n_steps  # 均匀步长
    rhs = _rhs(f, y_init)  # 包装右端函数
    t_grid = np.linspace(t0, tf, n_steps + 1)  # 时间网格
    y = np.empty((y_init.size, n_steps + 1), dtype=np.float64)  # 状态存储
    y[:, 0] = y_init  # 写入初值
    nfev = 0  # 右端调用计数
    yn = y_init.copy()  # 当前状态
    for i in range(n_steps):  # 逐时间步推进
        tn = t_grid[i]  # 当前时刻
        yn, k = scheme(rhs, tn, yn, h)  # 单步推进并取末级估值
        nfev += k  # 累计调用次数
        y[:, i + 1] = yn  # 写入新状态
    return ODEResult(t_grid, y, True, "fixed-step", nfev)  # 返回结果对象


def euler(f, t_span, y0, n_steps: int) -> ODEResult:  # 显式欧拉法
    """显式欧拉法（一阶精度，O(h)）：y_{n+1} = y_n + h·f(t_n, y_n)。

    >>> r = euler(lambda t, y: y, (0.0, 1.0), 1.0, 10000)
    >>> bool(abs(r.y[0, -1] - np.e) < 2e-3)    # 误差 O(h) ≈ e·h
    True
    """  # 函数文档字符串

    def scheme(rhs, tn, yn, h):  # 欧拉单步
        return yn + h * rhs(tn, yn), 1  # 一次右端求值

    return _fixed_step(f, t_span, y0, n_steps, scheme)  # 进入通用框架


def rk4(f, t_span, y0, n_steps: int) -> ODEResult:  # 经典四阶龙格-库塔
    """经典 RK4（四阶精度，O(h⁴)）：比欧拉法在同等步数下精度高数个量级。"""  # 函数文档字符串

    def scheme(rhs, tn, yn, h):  # RK4 单步
        k1 = rhs(tn, yn)  # 第一级
        k2 = rhs(tn + h / 2.0, yn + h / 2.0 * k1)  # 第二级
        k3 = rhs(tn + h / 2.0, yn + h / 2.0 * k2)  # 第三级
        k4 = rhs(tn + h, yn + h * k3)  # 第四级
        return yn + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 4  # 加权组合推进

    return _fixed_step(f, t_span, y0, n_steps, scheme)  # 进入通用框架
