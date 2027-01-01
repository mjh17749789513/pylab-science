"""CSV / JSON / Matplotlib 产物集成与整理演示：使用 pylib 兼容入口生成并校验产物包。"""  # 模块文档字符串

from pathlib import Path  # 导入路径类用于定位仓库输出目录

import matplotlib  # 导入 Matplotlib 用于配置无界面后端
matplotlib.use("Agg")  # 使用 Agg 后端以支持无显示环境出图
import matplotlib.pyplot as plt  # 导入 pyplot 用于绘制示例图版
import numpy as np  # 导入 NumPy 用于生成示例曲线

import pylib as pl  # 通过 pylib 兼容入口导入完整 API

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs" / "artifacts_demo"  # 演示根目录（仓库 outputs/artifacts_demo/）
SOURCE_DIR = OUTPUT_DIR / "source"  # 模拟原始产物目录
TARGET_DIR = OUTPUT_DIR / "bundle"  # 整理后的产物目录


def main() -> None:  # 执行产物集成与整理全流程
    """生成 CSV/JSON/PNG 原始产物，整理为带清单与汇总图版的产物包并校验。"""  # 函数文档字符串
    art = pl.artifacts  # 简写产物集成模块
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保演示根目录存在
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)  # 确保原始产物目录存在
    temps = np.linspace(273.15, 373.15, 40)  # 构造 0~100 °C 温度网格
    pressures = np.array([float(pl.research.h2o.saturation_pressure(t).magnitude) for t in temps])  # 计算 H2O 饱和蒸气压
    csv_rows = [{"T_K": round(float(t), 4), "P_Pa": round(float(p), 4)} for t, p in zip(temps, pressures)]  # 构造 CSV 行字典
    art.write_csv(SOURCE_DIR / "h2o_demo_curve.csv", csv_rows)  # 写出饱和蒸气压 CSV
    art.write_json(  # 写出结构化 JSON 报告
        {"model": "IAPWS-IF97", "points": len(csv_rows), "T_range_K": [273.15, 373.15], "p_end_Pa": float(pressures[-1])},  # JSON 内容
        SOURCE_DIR / "h2o_demo_report.json",  # 输出路径
    )  # JSON 写出结束
    fig, ax = plt.subplots(figsize=(6, 4))  # 创建 Matplotlib 图版
    ax.plot(temps, pressures, color="#2a9d8f")  # 绘制饱和蒸气压曲线
    ax.set_yscale("log")  # 设置对数纵轴
    ax.set_xlabel("T (K)")  # 设置横轴标签
    ax.set_ylabel("P (Pa)")  # 设置纵轴标签
    ax.set_title("H2O saturation pressure (demo)")  # 设置图标题
    fig.tight_layout()  # 调整布局
    fig.savefig(SOURCE_DIR / "h2o_demo_panel.png", dpi=150)  # 保存图版 PNG
    plt.close(fig)  # 关闭画布释放内存

    bundle = art.export_bundle(SOURCE_DIR, TARGET_DIR)  # 一站式整理、生成清单与汇总图版
    bundle.validate()  # 校验所有产物的存在性与 SHA-256
    manifest = art.validate_bundle(TARGET_DIR)  # 从磁盘重新加载并校验清单
    print(f"artifacts: {manifest.to_dict()['count']}, bytes: {manifest.to_dict()['total_bytes']}")  # 打印清单统计
    for item in manifest.artifacts:  # 逐条打印产物信息
        print(f"  {item.group:10s} {item.kind:8s} {item.path}")  # 输出分组、类型与相对路径
    ax = art.plot_csv_series(TARGET_DIR / "h2o" / "h2o_demo_curve.csv", log_y=True)  # 从整理后的 CSV 直接绘图
    ax.figure.savefig(TARGET_DIR / "h2o" / "h2o_from_csv.png", dpi=150)  # 保存由 CSV 重新绘制的图版
    plt.close(ax.figure)  # 关闭画布释放内存


if __name__ == "__main__":  # 仅在直接运行脚本时执行
    main()  # 调用主流程
