"""H₂O 专项研究演示：计算物性、相平衡、热化学、解离与光谱，并导出图版与数据。"""  # 模块文档字符串

import json  # 导入 JSON 模块用于导出研究数据
from pathlib import Path  # 导入路径类用于定位仓库输出目录
import matplotlib  # 导入 Matplotlib 用于配置无界面后端
matplotlib.use("Agg")  # 使用 Agg 后端以支持无显示环境出图
import matplotlib.pyplot as plt  # 导入 pyplot 用于绘制研究图版
from matplotlib import font_manager  # 导入字体管理器用于检测本机已安装字体
_CJK_FONTS = ("Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Noto Sans CJK JP", "PingFang SC", "WenQuanYi Zen Hei")  # 常见中文字体候选（Windows / macOS / Linux）
_INSTALLED_FONTS = {font.name for font in font_manager.fontManager.ttflist}  # 本机已安装字体名集合
plt.rcParams["font.sans-serif"] = [name for name in _CJK_FONTS if name in _INSTALLED_FONTS] + ["DejaVu Sans"]  # 仅启用已安装的中文字体并保留兜底
plt.rcParams["axes.unicode_minus"] = False  # 使用 ASCII 负号避免中文字体缺字
import numpy as np  # 导入 NumPy 用于构造温度网格

import pylab_science as pl  # 通过规范入口导入 pylab 第三方库

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 研究产物输出目录（仓库根目录 outputs/，跨平台可移植）


def main() -> None:  # 执行 H₂O 全流程研究
    """运行 H₂O 综合研究并输出研究图版、CSV 与 JSON 结果。"""  # 函数文档字符串
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    pl.set_option("style", "publication")  # 应用出版级绘图样式
    h = pl.research.h2o  # 简写 H₂O 研究模块
    result = h.study(298.15, n_points=80)  # 在 298.15 K 执行一站式研究
    temps = np.linspace(273.15, 373.15, 101)  # 构造液态水温区网格

    densities = np.array([h.liquid_properties(t).density for t in temps])  # 计算密度序列
    viscosities = np.array([h.liquid_properties(t).viscosity * 1e3 for t in temps])  # 计算黏度序列(mPa·s)
    tensions = np.array([h.liquid_properties(t).surface_tension * 1e3 for t in temps])  # 计算表面张力序列(mN/m)
    pkw_series = np.array([h.ionization(t).pKw for t in temps])  # 计算 pKw 序列
    ph_series = pkw_series / 2.0  # 计算中性 pH 序列

    fig, axes = plt.subplots(2, 3, figsize=(16, 9))  # 创建 2×3 研究图版
    ax = axes[0, 0]  # 取第一子图：密度
    ax.plot(temps, densities, color="#2B6CB0")  # 绘制密度曲线
    ax.axvline(h.H2O_DENSITY_MAX_T, linestyle="--", color="crimson", label="密度极大点")  # 标注反常膨胀峰
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("Density (kg/m^3)")  # 设置纵轴标签
    ax.set_title("液态水密度与反常膨胀")  # 设置子图标题
    ax.legend()  # 显示图例

    ax = axes[0, 1]  # 取第二子图：黏度与表面张力
    ax.plot(temps, viscosities, color="#2C7A7B", label="黏度 (mPa·s)")  # 绘制黏度曲线
    ax.plot(temps, tensions, color="#C05621", label="表面张力 (mN/m)")  # 绘制表面张力曲线
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("Value")  # 设置纵轴标签
    ax.set_title("黏度与表面张力随温度变化")  # 设置子图标题
    ax.legend()  # 显示图例

    ax = axes[0, 2]  # 取第三子图：饱和蒸气压
    curve = result.saturation  # 提取饱和曲线数据
    ax.plot(curve["T"], curve["P"] / 1000.0, color="#2B6CB0", label="IAPWS-IF97 饱和线")  # 绘制蒸气压
    ax.axvline(h.H2O_TRIPLE_POINT[0], linestyle=":", color="gray", label="三相点")  # 标注三相点
    ax.axvline(h.H2O_NORMAL_BOILING_POINT, linestyle="--", color="crimson", label="常压沸点")  # 标注沸点
    ax.axvline(h.H2O_CRITICAL_POINT[0], linestyle=":", color="black", label="临界点")  # 标注临界点
    ax.set_yscale("log")  # 设置对数纵轴
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("P_sat (kPa)")  # 设置纵轴标签
    ax.set_title("水的饱和蒸气压曲线")  # 设置子图标题
    ax.legend(fontsize=7)  # 显示图例

    ax = axes[1, 0]  # 取第四子图：汽化焓
    ax.plot(curve["T"], curve["dHvap"] / 1000.0, color="#805AD5")  # 绘制汽化焓曲线
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("ΔH_vap (kJ/mol)")  # 设置纵轴标签
    ax.set_title("Watson 关联汽化焓（临界点归零）")  # 设置子图标题

    ax = axes[1, 1]  # 取第五子图：pKw 与中性 pH
    ax.plot(temps, pkw_series, color="#2B6CB0", label="pKw")  # 绘制 pKw 曲线
    ax.plot(temps, ph_series, color="#C05621", label="中性 pH")  # 绘制中性 pH 曲线
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("Value")  # 设置纵轴标签
    ax.set_title("水自偶电离随温度变化")  # 设置子图标题
    ax.legend()  # 显示图例

    ax = axes[1, 2]  # 取第六子图：红外模拟谱
    pl.plotting.plot_spectrum(result.spectrum, ax=ax, peak_labels=True)  # 绘制水红外模拟谱
    ax.set_title("液态水红外特征吸收谱")  # 设置子图标题
    fig.tight_layout()  # 调整子图间距
    figure_path = OUTPUT_DIR / "h2o_research_panel.png"  # 图版输出路径
    fig.savefig(figure_path, dpi=150)  # 保存研究图版

    # 生成热化学与状态方程高温对比
    form_l = h.formation_thermodynamics(298.15, phase="l")  # 液态水生成热力学
    form_g = h.formation_thermodynamics(298.15, phase="g")  # 气态水生成热力学
    eos_hot = h.eos_comparison(373.15, 0.03019)  # 373.15 K 饱和蒸汽真实摩尔体积下的方程对比
    p_sat_boil = h.saturation_pressure(373.124).to("kPa").magnitude  # 常压沸点饱和压强

    print("=== H₂O 综合研究结果 (T = 298.15 K) ===")  # 打印标题
    for item in result.conclusions:  # 逐条打印研究结论
        print(" -", item)  # 输出结论
    print(f"液/气生成焓差 = {(form_g.delta_H - form_l.delta_H) / 1000.0:.2f} kJ/mol（汽化焓 298 K）")  # 打印相变焓
    print(f"373.15 K、V_m=30.19 L/mol 状态方程压强: "  # 打印高温方程对比标题
          f"ideal={eos_hot['ideal_gas'] / 1000:.2f} kPa, "  # 理想气体压强
          f"vdW={eos_hot['van_der_waals'] / 1000:.2f} kPa, "  # vdW 压强
          f"PR={eos_hot['peng_robinson'] / 1000:.2f} kPa, "  # PR 压强
          f"IF97={p_sat_boil:.2f} kPa")  # 参考饱和压强

    result.spectrum.save_csv(OUTPUT_DIR / "h2o_ir_spectrum.csv")  # 导出红外谱 CSV
    with open(OUTPUT_DIR / "h2o_saturation.csv", "w", encoding="utf-8") as fp:  # 打开饱和曲线 CSV
        fp.write("T_K,P_Pa,dHvap_J_per_mol\n")  # 写入表头
        for t_k, p_pa, dh in zip(curve["T"], curve["P"], curve["dHvap"]):  # 逐点遍历
            fp.write(f"{t_k:.6f},{p_pa:.6f},{dh:.6f}\n")  # 写入一行数据
    with open(OUTPUT_DIR / "h2o_study_result.json", "w", encoding="utf-8") as fp:  # 打开结果 JSON
        json.dump(result.to_dict(), fp, ensure_ascii=False, indent=2)  # 写入结构化结果
    print(f"研究图版与数据已导出至 {OUTPUT_DIR}")  # 打印输出目录


if __name__ == "__main__":  # 作为脚本直接运行时执行
    main()  # 调用研究主函数
