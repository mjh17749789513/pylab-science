"""H₂O 模型与权威真实数据对比演示：生成对比图版、误差图、CSV 明细与 JSON 报告。"""  # 模块文档字符串

import csv  # 导入 CSV 模块用于导出逐点对比明细
import json  # 导入 JSON 模块用于导出结构化验证报告
from pathlib import Path  # 导入路径类用于定位仓库输出目录
import matplotlib  # 导入 Matplotlib 用于配置无显示后端
matplotlib.use("Agg")  # 使用 Agg 后端以支持无界面出图
import matplotlib.pyplot as plt  # 导入 pyplot 用于绘制对比图版
from matplotlib import font_manager  # 导入字体管理器用于检测本机已安装字体
_CJK_FONTS = ("Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Noto Sans CJK JP", "PingFang SC", "WenQuanYi Zen Hei")  # 常见中文字体候选（Windows / macOS / Linux）
_INSTALLED_FONTS = {font.name for font in font_manager.fontManager.ttflist}  # 本机已安装字体名集合
plt.rcParams["font.sans-serif"] = [name for name in _CJK_FONTS if name in _INSTALLED_FONTS] + ["DejaVu Sans"]  # 仅启用已安装的中文字体并保留兜底
plt.rcParams["axes.unicode_minus"] = False  # 使用 ASCII 负号避免中文字体缺字
import numpy as np  # 导入 NumPy 用于误差条形图布局

import pylab_science as pl  # 通过规范入口导入 pylab 第三方库

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 验证产物输出目录（仓库根目录 outputs/，跨平台可移植）


def _plot_series(ax, report, *, scale=""):  # 绘制单组模型-参考对比
    """在给定坐标轴上绘制模型曲线与权威参考散点。"""  # 函数文档字符串
    xs = np.array([r.x for r in report.rows], dtype=np.float64)  # 提取横坐标
    calc = np.array([r.calculated for r in report.rows], dtype=np.float64)  # 提取计算值
    ref = np.array([r.reference for r in report.rows], dtype=np.float64)  # 提取参考值
    ax.plot(xs, calc, color="#2B6CB0", linewidth=2.0, label="pylab 模型")  # 绘制模型曲线
    ax.scatter(xs, ref, color="#C05621", s=34, zorder=5, label="权威真实数据")  # 绘制参考散点
    if scale == "log":  # 若要求对数纵轴
        ax.set_yscale("log")  # 设置对数纵轴
    tc = xs - 273.15  # 换算摄氏温度用于坐标标注
    ax.set_xlabel("t (°C)")  # 设置横轴标签
    ax.set_ylabel(report.unit)  # 设置纵轴标签
    ax.set_title(f"{report.name}  [MAPE {report.mape:.3f}%, {report.grade}级]")  # 设置子图标题
    ax.legend(fontsize=7)  # 显示图例
    ax.grid(alpha=0.25)  # 显示浅网格


def main() -> None:  # 执行 H₂O 真实数据对比流程
    """运行全量对比、绘制两张图版并导出 CSV/JSON 结果。"""  # 函数文档字符串
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    pl.set_option("style", "publication")  # 应用出版级绘图样式
    v = pl.research.h2o_validation  # 简写验证模块
    report = v.validate_all(tolerance=2.0)  # 执行全量真实数据验证

    fig, axes = plt.subplots(2, 4, figsize=(19, 8.5))  # 创建 2×4 模型-实测对比图版
    layout = (  # 子图与对比报告映射
        (axes[0, 0], "saturation_pressure", "log"),  # 饱和蒸气压（对数轴）
        (axes[0, 1], "enthalpy_of_vaporization", ""),  # 汽化焓
        (axes[0, 2], "density", ""),  # 液态密度
        (axes[0, 3], "viscosity", ""),  # 动力黏度
        (axes[1, 0], "surface_tension", ""),  # 表面张力
        (axes[1, 1], "dielectric_constant", ""),  # 相对介电常数
        (axes[1, 2], "heat_capacity", ""),  # 比定压热容
        (axes[1, 3], "pKw", ""),  # 水解离 pKw
    )  # 布局结束
    for ax, key, scale in layout:  # 遍历全部子图
        _plot_series(ax, report.series[key], scale=scale)  # 绘制该组模型与参考对比
    fig.suptitle("pylab H2O 模型 vs 权威真实数据（IAPWS / NIST / CRC）", fontsize=14)  # 设置总标题
    fig.tight_layout(rect=(0, 0, 1, 0.96))  # 调整子图间距
    panel_path = OUTPUT_DIR / "h2o_validation_panel.png"  # 对比图版路径
    fig.savefig(panel_path, dpi=150)  # 保存对比图版

    summary = report.summary_table()  # 提取误差摘要表
    labels = [f"{item['name']} ({item['grade']})" for item in summary]  # 构造条形图标签
    mape = np.array([item["mape"] for item in summary], dtype=np.float64)  # 提取 MAPE 数组
    max_rel = np.array([item["max_rel_error"] for item in summary], dtype=np.float64)  # 提取最大相对误差
    y_pos = np.arange(len(labels))  # 构造纵向位置
    fig2, ax2 = plt.subplots(figsize=(10, 8.5))  # 创建误差汇总图
    ax2.barh(y_pos - 0.19, mape, height=0.36, color="#2B6CB0", label="MAPE 平均相对误差")  # 绘制 MAPE 条形
    ax2.barh(y_pos + 0.19, max_rel, height=0.36, color="#C05621", label="最大单点相对误差")  # 绘制最大误差条形
    ax2.axvline(report.tolerance, color="crimson", linestyle="--", label=f"容差 ±{report.tolerance:g}%")  # 标注容差线
    ax2.set_yticks(y_pos)  # 设置纵坐标刻度
    ax2.set_yticklabels(labels, fontsize=8)  # 设置纵坐标标签
    ax2.invert_yaxis()  # 反转纵轴使第一项在最上方
    ax2.set_xlabel("相对误差 (%)")  # 设置横轴标签
    ax2.set_title("H2O 各指标相对 IF97 / NIST / CRC 真实数据误差汇总")  # 设置标题
    ax2.legend(fontsize=8)  # 显示图例
    ax2.grid(axis="x", alpha=0.25)  # 显示网格
    fig2.tight_layout()  # 调整布局
    error_path = OUTPUT_DIR / "h2o_validation_errors.png"  # 误差图路径
    fig2.savefig(error_path, dpi=150)  # 保存误差图

    with open(OUTPUT_DIR / "h2o_validation_details.csv", "w", encoding="utf-8", newline="") as fp:  # 打开明细 CSV
        writer = csv.writer(fp)  # 创建 CSV 写入器
        writer.writerow(["group", "name", "x_label", "x", "calculated", "reference", "abs_error", "rel_error_percent", "within_tolerance"])  # 写入表头
        for group, rep in list(report.series.items()) + list(report.point_checks.items()):  # 遍历全部报告
            for row in rep.rows:  # 遍历逐点明细
                writer.writerow([group, rep.name, rep.x_label, row.x, row.calculated, row.reference, row.abs_error, row.rel_error, row.within_tolerance])  # 写入一行
    with open(OUTPUT_DIR / "h2o_validation_summary.csv", "w", encoding="utf-8", newline="") as fp:  # 打开摘要 CSV
        writer = csv.DictWriter(fp, fieldnames=list(summary[0].keys()))  # 创建字典写入器
        writer.writeheader()  # 写入表头
        writer.writerows(summary)  # 写入全部摘要行
    with open(OUTPUT_DIR / "h2o_validation_report.json", "w", encoding="utf-8") as fp:  # 打开报告 JSON
        json.dump(report.to_dict(), fp, ensure_ascii=False, indent=2)  # 写入结构化报告

    print("=== H₂O 与真实数据对比摘要 ===")  # 打印标题
    for item in summary:  # 逐项打印摘要
        print(f"  {item['name']:22s} n={item['n_points']:2d}  MAPE={item['mape']:7.4f}%  max={item['max_rel_error']:7.4f}%  grade={item['grade']}")  # 输出一行
    print("=== 自动验证结论 ===")  # 打印结论标题
    for item in report.conclusions:  # 逐条打印结论
        print(" -", item)  # 输出结论
    print(f"图版与数据已导出至 {OUTPUT_DIR}")  # 打印输出目录


if __name__ == "__main__":  # 作为脚本直接运行时执行
    main()  # 调用演示主函数
