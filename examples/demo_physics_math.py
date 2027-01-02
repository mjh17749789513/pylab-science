"""物理与数学专项 Demo：本征模、阻尼振动、黑体谱、稀疏 CG、微积分求根与信号去噪。"""  # 模块文档字符串
# 运行方式：pip install pylab-science && python demo_physics_math.py

from pathlib import Path  # 导入路径类定位输出目录

import matplotlib  # 导入 Matplotlib 配置后端
import numpy as np  # 导入 NumPy

matplotlib.use("Agg")  # 无显示环境下导出图片
import matplotlib.pyplot as plt  # 导入绘图接口

from pylab.calculus import derivative, find_root, integrate, interpolate  # 导入微积分与插值
from pylab.core.constants import c, h, k_B  # 导入物理常数（光速、普朗克常数、玻尔兹曼常数）
from pylab.linalg import cg, eigh, sparse_matrix  # 导入特征分解与稀疏迭代求解
from pylab.ode import solve as ode_solve  # 导入通用 ODE 求解器
from pylab.signal import fft, fftfreq, savgol_denoise  # 导入 FFT 与去噪

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 跨平台产物目录（仓库根 outputs/）


def _setup_font() -> None:  # 配置跨平台中文字体
    """按平台选择可用中文字体，缺失时回退 DejaVu Sans。"""  # 函数文档字符串
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "WenQuanYi Micro Hei", "DejaVu Sans"]  # 中文字体回退链
    plt.rcParams["axes.unicode_minus"] = False  # 负号正常显示


def main() -> None:  # 演示主函数
    """运行 6 个面板的物理/数学演示并导出图版。"""  # 函数文档字符串
    _setup_font()  # 配置字体
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))  # 创建 2×3 图版

    print("=== 物理1. 量子一维链（紧束缚 / 离散拉普拉斯本征模） ===")  # 段落标题
    n_sites = 60  # 链长
    hamiltonian = np.zeros((n_sites, n_sites))  # 哈密顿量矩阵
    for i in range(n_sites):  # 逐格点填充
        hamiltonian[i, i] = 2.0  # 对角元
        if i > 0:  # 左邻耦合
            hamiltonian[i, i - 1] = hamiltonian[i - 1, i] = -1.0  # 最近邻跃迁
    eigvals, _ = eigh(hamiltonian)  # 特征分解
    eigvals = np.sort(np.asarray(eigvals))  # 升序本征值
    exact_low = [(np.pi * n / (n_sites + 1)) ** 2 for n in range(1, 6)]  # 连续极限低 5 模
    print("  数值最低5模:", np.round(eigvals[:5], 6))  # 打印数值本征值
    print("  连续极限解:", np.round(exact_low, 6))  # 打印解析参考
    ax[0, 0].plot(eigvals[:12], "o-", label="数值本征值")  # 数值本征谱
    ax[0, 0].plot(range(1, 13), [(np.pi * n / (n_sites + 1)) ** 2 for n in range(1, 13)], "s--", label="$E_n \\propto n^2$")  # 解析谱
    ax[0, 0].set_title("离散拉普拉斯本征谱（驻波模）")  # 面板标题
    ax[0, 0].legend()  # 图例
    ax[0, 0].grid(alpha=0.3)  # 网格

    print("\n=== 物理2. 阻尼谐振子 m x'' + γ x' + k x = 0 ===")  # 段落标题

    def oscillator(t, y):  # 阻尼谐振子右端函数
        return [y[1], -2.0 * y[1] - 100.0 * y[0]]  # [x', x'']

    sol = ode_solve(oscillator, (0.0, 10.0), [1.0, 0.0], method="rk45", t_eval=np.linspace(0.0, 10.0, 600))  # 自适应 RK45
    print(f"  success={sol.success} nfev={sol.nfev} 终值 x={np.asarray(sol.y)[0, -1]:.3e}")  # 打印状态与调用次数
    ax[0, 1].plot(sol.t, np.asarray(sol.y)[0], lw=1.8)  # 位移时间曲线（y 形状 (n_states, n_points)）
    ax[0, 1].set_title("欠阻尼振动 (ζ=0.1, ω₀=10)")  # 面板标题
    ax[0, 1].set_xlabel("t / s")  # 横轴
    ax[0, 1].grid(alpha=0.3)  # 网格

    print("\n=== 物理3. 数值积分 / FFT（Planck 黑体谱） ===")  # 段落标题
    lam_um = np.linspace(0.2, 3.0, 600)  # 波长网格（μm）

    def planck(wavelength_um, temp):  # Planck 谱辐亮度
        x = h * c / (wavelength_um * 1e-6 * k_B * temp)  # 无量纲参数 hc/(λkT)
        return 2.0 * h * c ** 2 / (wavelength_um * 1e-6) ** 5 / np.expm1(x)  # 谱辐亮度

    radiance = planck(lam_um, 5800.0)  # 5800 K 黑体谱
    total = integrate(lambda l: planck(l, 5800.0), 0.2, 3.0, n=2000)  # 可见-近红外波段积分
    peak_um = float(lam_um[np.argmax(radiance)])  # 数值峰值波长
    print(f"  5800 K 波段积分辐亮度 = {total:.3e} W/m²/sr")  # 打印积分
    print(f"  Wien 峰值 = {peak_um:.4f} μm（理论 0.5011）")  # 打印峰值波长
    ax[0, 2].plot(lam_um, radiance / radiance.max(), lw=2, label="5800 K")  # 归一化黑体谱
    ax[0, 2].axvline(peak_um, ls="--", c="r")  # 峰位参考线
    ax[0, 2].set_title("Planck 谱与 Wien 峰位")  # 面板标题
    ax[0, 2].set_xlabel("λ / μm")  # 横轴
    ax[0, 2].legend()  # 图例
    ax[0, 2].grid(alpha=0.3)  # 网格

    print("\n=== 数学1. 稀疏线性系统（CG） ===")  # 段落标题
    n = 200  # 未知数个数
    xtrue = np.ones(n)  # 构造真解
    rows, cols, vals = [], [], []  # 三对角矩阵三元组
    for i in range(n):  # 逐行填充
        rows.append(i); cols.append(i); vals.append(4.0)  # 主对角
        for j in (i - 1, i + 1):  # 相邻列
            if 0 <= j < n:  # 边界检查
                rows.append(i); cols.append(j); vals.append(-1.0)  # 次对角
    mat = sparse_matrix(np.array(vals), np.array(rows), np.array(cols), shape=(n, n))  # 构造 CSR 矩阵
    b = np.asarray(mat @ xtrue).ravel()  # 右端项由 b = A·xtrue 生成，保证 xtrue 是真解
    result = cg(mat, b, tol=1e-10)  # 共轭梯度求解
    sol_vec = np.asarray(result.solution).ravel()  # 解向量
    print(f"  converged={result.converged} iters={result.iterations} resid={result.residual:.2e} err={np.abs(sol_vec - xtrue).max():.2e}")  # 打印收敛诊断
    ax[1, 0].plot(sol_vec, ".-", ms=3, label="CG 解")  # 解向量
    ax[1, 0].plot(xtrue, "--", label="真解")  # 真解参考
    ax[1, 0].set_title(f"CG 稀疏求解 (n={n}, iters={result.iterations})")  # 面板标题
    ax[1, 0].legend()  # 图例
    ax[1, 0].grid(alpha=0.3)  # 网格

    print("\n=== 数学2. 求根 / 数值微分 / 积分 / 插值 ===")  # 段落标题
    root = find_root(lambda x: np.exp(-x) - x, 0.0, 2.0)  # 解 exp(−x)=x
    d_sin = derivative(np.sin, 1.0)  # sin 在 1 处导数
    integral_exp = integrate(np.exp, 0.0, 1.0)  # ∫₀¹ eˣ dx
    print(f"  解 exp(-x)=x -> 根 = {root:.10f}  (Omega 常数 = 0.5671432904)")  # 打印求根结果
    print(f"  d/dx sin(x) @x=1 = {d_sin:.10f}    cos(1) = {np.cos(1.0):.10f}")  # 打印导数对照
    print(f"  ∫₀¹ exp(x) dx = {integral_exp:.10f}    e−1 = {np.e - 1.0:.10f}")  # 打印积分对照
    xs = np.linspace(0.0, 4.0, 9)  # 样本节点
    ys = np.exp(-xs) * np.sin(3.0 * xs)  # 样本值
    xi = np.linspace(0.0, 4.0, 200)  # 插值网格
    yi = interpolate(xs, ys, xi, method="cubic")  # 三次样条
    ax[1, 1].plot(xs, ys, "o", label="样本点")  # 样本
    ax[1, 1].plot(xi, yi, "-", lw=1.6, label="三次插值")  # 样条
    ax[1, 1].plot(xi, np.exp(-xi) * np.sin(3.0 * xi), ":", label="真值")  # 真函数
    ax[1, 1].set_title("插值 / 求根 / 微积分")  # 面板标题
    ax[1, 1].legend()  # 图例
    ax[1, 1].grid(alpha=0.3)  # 网格

    print("\n=== 数学3. 信号处理去噪（Savitzky-Golay） ===")  # 段落标题
    t = np.linspace(0.0, 2.0, 1000)  # 时间网格
    signal_clean = np.sin(2.0 * np.pi * 5.0 * t) + 0.5 * np.sin(2.0 * np.pi * 23.0 * t)  # 双频干净信号
    noisy = signal_clean + 0.4 * np.random.default_rng(0).standard_normal(t.size)  # 叠加高斯噪声
    clean = np.asarray(savgol_denoise(noisy, window_length=31, polyorder=3))  # SG 平滑
    err_noisy = float(np.abs(noisy - signal_clean).mean())  # 含噪平均绝对误差
    err_clean = float(np.abs(clean - signal_clean).mean())  # 去噪平均绝对误差
    spectrum = np.abs(fft(noisy))  # 频谱幅值
    freqs = fftfreq(t.size, t[1] - t[0])  # 频率轴（前 1 行仅用于展示接口可用）
    print(f"  平均绝对误差: 含噪 {err_noisy:.4f} → 去噪 {err_clean:.4f}（改善 {err_noisy / err_clean:.1f}×）")  # 打印改善倍数
    ax[1, 2].plot(t, noisy, alpha=0.3, lw=0.6, label="含噪")  # 含噪信号
    ax[1, 2].plot(t, clean, lw=1.8, label="SG 去噪")  # 去噪信号
    ax[1, 2].plot(t, signal_clean, ls=":", label="真信号")  # 真信号
    ax[1, 2].set_title(f"去噪（MAE 改善 {err_noisy / err_clean:.1f}×）")  # 面板标题
    ax[1, 2].legend(fontsize=8)  # 图例
    ax[1, 2].grid(alpha=0.3)  # 网格
    plt.tight_layout()  # 自动布局
    out = OUTPUT_DIR / "demo_physics_math.png"  # 输出路径
    plt.savefig(out, dpi=130)  # 保存图版
    print(f"\n已保存 {out}")  # 完成提示


if __name__ == "__main__":  # 脚本入口
    main()  # 运行主函数
