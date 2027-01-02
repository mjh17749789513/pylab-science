"""数值方法进阶 Demo：特殊函数 / 最优化拟合 / PDE 有限差分 / 蒙特卡罗积分与不确定度。"""  # 模块文档字符串
# 运行方式：pip install pylab-science && python advanced_numerics_demo.py

from pathlib import Path  # 导入路径类定位输出目录

import matplotlib  # 导入 Matplotlib 配置后端
import numpy as np  # 导入 NumPy

matplotlib.use("Agg")  # 无显示环境下导出图片
import matplotlib.pyplot as plt  # 导入绘图接口

import pylab_science as pl  # 通过规范入口导入被测包

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 跨平台产物目录（仓库根 outputs/）


def _setup_font() -> None:  # 配置跨平台中文字体
    """按平台选择可用中文字体，缺失时回退 DejaVu Sans。"""  # 函数文档字符串
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "WenQuanYi Micro Hei", "DejaVu Sans"]  # 中文字体回退链
    plt.rcParams["axes.unicode_minus"] = False  # 负号正常显示


def main() -> None:  # 演示主函数
    """依次演示五个新增数值模块并导出 2×3 图版。"""  # 函数文档字符串
    _setup_font()  # 配置字体
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))  # 创建 2×3 图版

    print("=== 1. 特殊函数：Bessel J/Y ===")  # 段落标题
    x_bessel = np.linspace(0.05, 12.0, 400)  # Bessel 自变量网格（Y 需 x > 0）
    for order, color in ((0, "C0"), (1, "C1"), (2, "C2")):  # 三个阶数
        ax[0, 0].plot(x_bessel, pl.special.bessel_j(order, x_bessel), color=color, lw=1.8, label=f"J_{order}")  # 第一类
    for order, color in ((0, "C3"), (1, "C4")):  # 两个 Y 阶数
        ax[0, 0].plot(x_bessel, pl.special.bessel_y(order, x_bessel), color=color, lw=1.4, ls="--", label=f"Y_{order}")  # 第二类
    ax[0, 0].set_ylim(-1.0, 1.2)  # 限制纵轴
    ax[0, 0].axhline(0.0, color="gray", lw=0.8)  # 零线
    ax[0, 0].set_title("Bessel 函数 J_n / Y_n")  # 面板标题
    ax[0, 0].set_xlabel("x")  # 横轴
    ax[0, 0].legend(ncol=2, fontsize=8)  # 图例
    ax[0, 0].grid(alpha=0.3)  # 网格
    print(f"  J_0(1.0) = {pl.special.bessel_j(0, 1.0):.8f}   Γ(1/2) = {pl.special.gamma(0.5):.8f} = √π")  # 打印基本值
    print(f"  B(2,3)   = {pl.special.beta(2.0, 3.0):.8f} = 1/12   erf(1) = {pl.special.erf(1.0):.8f}")  # 打印 Beta 与 erf

    print("\n=== 2. 正交多项式：Legendre / Hermite / Laguerre ===")  # 段落标题
    x_leg = np.linspace(-1.0, 1.0, 300)  # Legendre 定义域
    for n in range(4):  # P_0 ~ P_3
        ax[0, 1].plot(x_leg, pl.special.legendre_p(n, x_leg), lw=1.8, label=f"P_{n}(x)")  # 逐阶绘制
    ax[0, 1].set_title("Legendre 多项式 P_n(x)")  # 面板标题
    ax[0, 1].set_xlabel("x")  # 横轴
    ax[0, 1].legend(ncol=2, fontsize=8)  # 图例
    ax[0, 1].grid(alpha=0.3)  # 网格
    print(f"  P_2(0.5) = {pl.special.legendre_p(2, 0.5):.6f}   H_3(1) = {pl.special.hermite_h(3, 1.0):.6f}   L_2(0.5) = {pl.special.laguerre_l(2, 0.5):.6f}")  # 打印低阶多项式值

    print("\n=== 3. 最优化：指数衰减曲线拟合 ===")  # 段落标题
    rng = np.random.default_rng(2027)  # 固定随机种子
    x_fit = np.linspace(0.0, 2.0, 40)  # 拟合自变量
    y_true = 2.0 * np.exp(-1.5 * x_fit)  # 真模型
    y_noisy = y_true + 0.02 * rng.standard_normal(x_fit.size)  # 含噪观测
    fit = pl.optimize.curve_fit(lambda t, a, b: a * np.exp(-b * t), x_fit, y_noisy, p0=[1.0, 1.0])  # 非线性最小二乘
    a_hat, b_hat = fit.params  # 最优参数
    print(f"  a = {a_hat:.5f} ± {fit.stderr[0]:.5f}   b = {b_hat:.5f} ± {fit.stderr[1]:.5f}   R² = {fit.r2:.6f}")  # 打印参数与标准误
    ax[0, 2].plot(x_fit, y_noisy, "o", ms=4, label="含噪数据")  # 数据点
    ax[0, 2].plot(x_fit, a_hat * np.exp(-b_hat * x_fit), "-", lw=2, label="拟合曲线")  # 拟合曲线
    ax[0, 2].plot(x_fit, y_true, ":", lw=1.5, label="真值 2e^(-1.5t)")  # 真模型
    ax[0, 2].set_title(f"curve_fit：a={a_hat:.3f}±{fit.stderr[0]:.3f}, b={b_hat:.3f}±{fit.stderr[1]:.3f}")  # 面板标题
    ax[0, 2].set_xlabel("t / s")  # 横轴
    ax[0, 2].legend(fontsize=8)  # 图例
    ax[0, 2].grid(alpha=0.3)  # 网格
    opt = pl.optimize.minimize(lambda v: (v[0] - 1.0) ** 2 + (v[1] + 2.0) ** 2, [0.0, 0.0], method="bfgs")  # BFGS 极小化
    print(f"  minimize(bfgs): x = {opt.x}, fun = {opt.fun:.3e}, nit = {opt.nit}")  # 打印极小化结果

    print("\n=== 4. PDE：一维热传导（Crank-Nicolson） ===")  # 段落标题
    x_grid = np.linspace(0.0, 1.0, 81)  # 空间网格
    u_init = np.sin(np.pi * x_grid)  # 初值
    heat = pl.pde.heat_equation(u_init, x_grid, (0.0, 0.2), 1.0, n_t=80, method="crank-nicolson")  # CN 求解
    exact_end = np.exp(-np.pi ** 2 * 0.2) * u_init  # 末时刻解析解
    print(f"  CN 末时刻最大误差 = {np.max(np.abs(heat.u[-1] - exact_end)):.3e}；{heat.message}")  # 打印误差与诊断
    ax[1, 0].plot(x_grid, heat.u[0], "--", label="t=0")  # 初值
    ax[1, 0].plot(x_grid, heat.u[40], lw=1.8, label="t=0.1")  # 中间时刻
    ax[1, 0].plot(x_grid, heat.u[-1], lw=1.8, label="t=0.2")  # 末时刻
    ax[1, 0].plot(x_grid, exact_end, ":", color="k", label="解析解 t=0.2")  # 解析解
    ax[1, 0].set_title("热传导方程 CN 格式（u_t = u_xx）")  # 面板标题
    ax[1, 0].set_xlabel("x")  # 横轴
    ax[1, 0].legend(fontsize=8)  # 图例
    ax[1, 0].grid(alpha=0.3)  # 网格

    print("\n=== 5. PDE：一维波动方程（显式 vs Crank-Nicolson） ===")  # 段落标题
    v_init = np.zeros_like(x_grid)  # 初速度为零
    wave_exp = pl.pde.wave_equation(u_init, v_init, x_grid, (0.0, 0.3), 1.0, n_t=60, method="explicit")  # 显式蛙跳
    wave_cn = pl.pde.wave_equation(u_init, v_init, x_grid, (0.0, 0.3), 1.0, n_t=60, method="crank-nicolson")  # CN
    exact_wave = np.sin(np.pi * x_grid) * np.cos(np.pi * 0.3)  # 解析解
    print(f"  显式最大误差 = {np.max(np.abs(wave_exp.u[-1] - exact_wave)):.3e}；CN 最大误差 = {np.max(np.abs(wave_cn.u[-1] - exact_wave)):.3e}")  # 打印两种格式误差
    ax[1, 1].plot(x_grid, exact_wave, "k:", lw=1.5, label="解析解")  # 解析解
    ax[1, 1].plot(x_grid, wave_exp.u[-1], lw=1.6, label="显式蛙跳")  # 显式
    ax[1, 1].plot(x_grid, wave_cn.u[-1], "--", lw=1.6, label="Crank-Nicolson")  # CN
    ax[1, 1].set_title("波动方程 t=0.3 波剖面（u_tt = u_xx）")  # 面板标题
    ax[1, 1].set_xlabel("x")  # 横轴
    ax[1, 1].legend(fontsize=8)  # 图例
    ax[1, 1].grid(alpha=0.3)  # 网格

    print("\n=== 6. 多维积分与不确定度传播 ===")  # 段落标题
    double_val = pl.calculus.dblquad(lambda y, x: x * y, 0.0, 1.0, 0.0, lambda x: x)  # 二重积分
    triple_val = pl.calculus.tplquad(lambda z, y, x: 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0)  # 三重积分
    print(f"  dblquad(∫∫x·y) = {double_val:.10f} = 1/8；tplquad(单位立方体) = {triple_val:.10f}")  # 打印精确积分
    sizes = [200, 800, 3200, 12800, 51200]  # 蒙特卡罗样本梯度
    values, errors = [], []  # 各样本量下的估计与标准误
    for n in sizes:  # 逐档采样
        mc = pl.calculus.monte_carlo_integrate(lambda p: p[:, 0] ** 2, [(0.0, 1.0)], n=n, seed=42)  # ∫x²dx = 1/3
        values.append(mc.value)  # 记录估计值
        errors.append(mc.error)  # 记录标准误
    print(f"  Monte Carlo ∫x² (n=51200) = {values[-1]:.6f} ± {errors[-1]:.6f}（真值 1/3）")  # 打印蒙特卡罗结果
    ax[1, 2].semilogx(sizes, values, "o-", label="MC 估计")  # 估计值随样本量
    ax[1, 2].errorbar(sizes, values, yerr=errors, fmt="none", ecolor="orange", capsize=3)  # ±1σ 误差棒
    ax[1, 2].axhline(1.0 / 3.0, color="crimson", ls="--", label="真值 1/3")  # 真值参考
    ax[1, 2].set_title("蒙特卡罗积分收敛（误差 ∝ 1/√n）")  # 面板标题
    ax[1, 2].set_xlabel("样本数 n")  # 横轴
    ax[1, 2].set_ylabel("$\\int_0^1 x^2\\,dx$ 估计")  # 纵轴
    ax[1, 2].legend(fontsize=8)  # 图例
    ax[1, 2].grid(alpha=0.3)  # 网格

    u_len = pl.Uncertainty(2.00, 0.02, "m")  # 长度 2.00 ± 0.02 m
    u_time = pl.Uncertainty(4.0, 0.1, "s")  # 时间 4.0 ± 0.1 s
    speed = u_len / u_time  # 速度及其不确定度
    print(f"  不确定度传播：v = {speed}（相对不确定度 {speed.relative:.2%}）")  # 打印速度与相对误差
    print(f"  单位换算：{u_len.to('cm')}；带单位 Quantity 运算：{u_len + pl.Quantity(0.5, 'm')}")  # 打印换算与 Quantity 互操作
    plt.tight_layout()  # 自动布局
    out = OUTPUT_DIR / "advanced_numerics_demo.png"  # 输出路径
    plt.savefig(out, dpi=130)  # 保存图版
    print(f"\n已保存 {out}")  # 完成提示


if __name__ == "__main__":  # 脚本入口
    main()  # 运行主函数
