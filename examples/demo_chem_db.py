"""化学数据库 Demo：苯/甲苯蒸气压对比、甲烷燃烧热力学、乙醇红外特征峰识别。"""  # 模块文档字符串
# 运行方式：pip install pylab-science && python demo_chem_db.py

from pathlib import Path  # 导入路径类定位输出目录

import matplotlib  # 导入 Matplotlib 配置后端
import numpy as np  # 导入 NumPy 构造温度网格

matplotlib.use("Agg")  # 无显示环境下导出图片
import matplotlib.pyplot as plt  # 导入绘图接口

from pylab.data import IR_GROUPS  # 导入红外特征基团表
from pylab.spectroscopy import fit_peaks, simulate_ir_peaks  # 导入红外模拟与峰拟合
from pylab.thermo import antoine_metadata, antoine_vapor_pressure, reaction_thermochemistry  # 导入 Antoine 与反应热力学

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 跨平台产物目录（仓库根 outputs/）
CH4_COMBUSTION = {"CH4(g)": -1, "O2(g)": -2, "CO2(g)": 1, "H2O(g)": 2}  # 甲烷完全燃烧计量


def _setup_font() -> None:  # 配置跨平台中文字体
    """按平台选择可用中文字体，缺失时回退 DejaVu Sans。"""  # 函数文档字符串
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "WenQuanYi Micro Hei", "DejaVu Sans"]  # 中文字体回退链
    plt.rcParams["axes.unicode_minus"] = False  # 负号正常显示


def main() -> None:  # 演示主函数
    """运行三段化学数据库演示并导出三联图版。"""  # 函数文档字符串
    _setup_font()  # 配置字体
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))  # 创建 1×3 图版

    print("=== 1. Antoine 蒸气压对比（苯 vs 甲苯） ===")  # 段落标题
    for name in ("benzene", "toluene"):  # 遍历两种溶剂
        meta = antoine_metadata(name)  # 读取 Antoine 系数与有效温区
        temps_c = np.linspace(meta["Tmin_C"], meta["Tmax_C"], 200)  # 温区采样（°C）
        p_kpa = np.array([float(antoine_vapor_pressure(name, tc + 273.15).to("kPa").magnitude) for tc in temps_c])  # 逐点蒸气压（kPa）
        ax[0].plot(temps_c, p_kpa, lw=2, label=name)  # 绘制蒸气压曲线
        bp_c = float(temps_c[np.argmax(p_kpa >= 101.325)])  # 正常沸点：蒸气压首次达到 1 atm 的温度
        p25 = float(antoine_vapor_pressure(name, 298.15).to("kPa").magnitude)  # 25 °C 蒸气压
        print(f"  {name:8s} 正常沸点 ≈ {bp_c:5.1f} °C ; 25 °C 时 {p25:6.2f} kPa")  # 打印沸点与 25 °C 蒸气压
    ax[0].axhline(101.325, ls="--", c="gray", lw=1)  # 1 atm 参考线
    ax[0].text(15, 104, "1 atm", color="gray")  # 标注参考线
    ax[0].set_xlabel("T / °C")  # 横轴标签
    ax[0].set_ylabel("P* / kPa")  # 纵轴标签
    ax[0].set_title("苯 vs 甲苯 蒸气压（苯更易挥发）")  # 面板标题
    ax[0].legend()  # 图例
    ax[0].grid(alpha=0.3)  # 网格

    print("\n=== 2. 甲烷燃烧 CH4 + 2O2 -> CO2 + 2H2O(g) ===")  # 段落标题
    for temp in (298.15, 1000.0):  # 两个代表温度
        r = reaction_thermochemistry(CH4_COMBUSTION, temp)  # 计算反应热力学
        print(f"  T={temp:7.2f} K  ΔH={r.delta_H_kJ:9.2f} kJ/mol  ΔG={r.delta_G_kJ:9.2f} kJ/mol  log10K={r.log10_K:8.2f}  K={r.K:.3e}")  # 打印 kJ/mol 单位结果
    temps = np.linspace(298.15, 2000.0, 120)  # 温度扫描网格
    results = [reaction_thermochemistry(CH4_COMBUSTION, float(t)) for t in temps]  # 逐温度计算
    dg_kj = np.array([r.delta_G_kJ for r in results])  # ΔG°（kJ/mol）
    logk = np.array([r.log10_K for r in results])  # log10K
    ax[1].plot(temps, dg_kj, lw=2, color="crimson")  # 左轴：ΔG°
    ax[1].axhline(0, ls="--", c="gray", lw=1)  # 零线
    ax[1].set_xlabel("T / K")  # 横轴
    ax[1].set_ylabel("ΔG° / kJ·mol$^{-1}$", color="crimson")  # 左纵轴
    ax[1].grid(alpha=0.3)  # 网格
    twin = ax[1].twinx()  # 右轴
    twin.plot(temps, logk, lw=2, color="navy", ls="-.")  # 右轴：log10K
    twin.set_ylabel("log$_{10}$ K", color="navy")  # 右纵轴
    ax[1].set_title("甲烷燃烧：ΔG° 与平衡常数随温度")  # 面板标题

    print("\n=== 3. 乙醇红外特征峰识别 ===")  # 段落标题
    groups = ["O-H(alcohol)", "C-H(sp3)", "C-O(ether)"]  # 乙醇三类特征振动
    print("  参考表:", {g: IR_GROUPS[g][0] for g in groups})  # 打印参考峰位
    spec = simulate_ir_peaks(groups, fwhm=40.0)  # 模拟乙醇红外谱
    fit = fit_peaks(spec, n_peaks=3, fwhm_guess=40.0)  # 三峰拟合
    order = np.argsort([p[0] for p in fit.params])[::-1]  # 按波数从高到低排序，与 groups 一一对应
    for idx, group in zip(order, groups):  # 逐峰对照参考表
        pos = fit.params[idx][0]  # 拟合峰位
        print(f"  拟合峰 {pos:8.1f} cm⁻¹  ≈  {group:14s} 参考 {IR_GROUPS[group][0]}")  # 打印对照
    print(f"  R² = {fit.r2:.5f}")  # 拟合优度
    ax[2].plot(spec.x, spec.y, lw=1.6, color="purple", label="模拟乙醇 IR")  # 绘制谱线
    for p in fit.params:  # 标注拟合峰位
        ax[2].axvline(p[0], ls="--", c="orange", lw=1)  # 峰位竖线
    ax[2].set_xlim(4000, 600)  # 红外谱惯例：高波数在左
    ax[2].set_xlabel("波数 / cm⁻¹")  # 横轴
    ax[2].set_ylabel("吸光度")  # 纵轴
    ax[2].set_title("乙醇 IR：3 特征峰自动识别")  # 面板标题
    ax[2].legend()  # 图例
    ax[2].grid(alpha=0.3)  # 网格
    plt.tight_layout()  # 自动布局
    out = OUTPUT_DIR / "demo_chem_db.png"  # 输出路径
    plt.savefig(out, dpi=130)  # 保存图版
    print(f"\n已保存 {out}")  # 完成提示


if __name__ == "__main__":  # 脚本入口
    main()  # 运行主函数
