"""pylab 全功能演示脚本：覆盖四大领域、绘图与异常抛出。"""  # 模块文档字符串

from pathlib import Path  # 导入路径类用于定位仓库输出目录

import numpy as np  # 导入 NumPy 用于构造示例数组

import pylab_science as pl  # 通过规范入口导入 pylab 第三方库

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 演示产物输出目录（仓库根目录 outputs/）


def main() -> None:  # 演示主函数
    """依次演示热力学、结构、光谱、动力学与绘图功能。"""  # 函数文档字符串
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    pl.set_option("style", "publication")  # 设置出版级绘图样式
    T = pl.Quantity(298.15, "K")  # 构造带单位温度
    P = pl.thermo.antoine_vapor_pressure("water", T)  # 计算水的饱和蒸气压
    print(f"水在 298.15 K 的蒸气压: {P:.2f}")  # 打印带单位蒸气压
    p_ig = pl.thermo.ideal_gas_pressure(1, 0.0244654, 298.15)  # 计算理想气体压强
    print(f"理想气体压强: {p_ig:.1f} Pa")  # 打印压强
    formula = pl.structure.Formula("Ca(OH)2")  # 解析分子式
    print(f"Ca(OH)2 摩尔质量: {formula.molar_mass:.3f} g/mol")  # 打印摩尔质量
    spec = pl.spectroscopy.simulate_ir_peaks(["C=O(ketone)", "C-H(sp3)"])  # 模拟红外谱
    print(f"红外检测峰数: {len(spec.find_peaks())}")  # 打印峰数
    fit_res = pl.spectroscopy.fit_peaks(spec, 2, shape="voigt", fwhm_guess=25.0)  # 拟合两个谱峰
    print(f"双峰拟合 R²: {fit_res.r2:.4f}")  # 打印拟合优度
    rxn = pl.kinetics.Reaction("A->B", {"A": -1.0, "B": 1.0}, 0.2)  # 定义一级反应
    sol = pl.kinetics.solve_reactor(["A", "B"], [rxn], {"A": 1.0, "B": 0.0}, (0, 10))  # 积分反应器
    print(f"10 s 后 A 浓度: {sol.concentrations['A'][-1]:.4f}")  # 打印终点浓度
    titr = pl.kinetics.titration_curve(1.8e-5, 0.1, 0.05, 0.1)  # 计算滴定曲线
    print(f"等当点体积: {titr.equivalence_volume:.4f} L")  # 打印等当点
    try:  # 演示异常抛出
        pl.Quantity(1, "m") + pl.Quantity(1, "s")  # 故意执行量纲不匹配的加法
    except pl.DimensionalityError as exc:  # 捕获量纲异常
        print(f"已捕获预期异常: {exc}")  # 打印异常信息
    ax = pl.plotting.plot_spectrum(spec, peak_labels=True)  # 绘制谱图
    demo_path = OUTPUT_DIR / "pylab_demo.png"  # 演示图输出路径
    pl.plotting.save_figure(ax, demo_path, dpi=72)  # 导出演示图
    print(f"演示完成，图形已导出至 {demo_path}")  # 打印完成提示


if __name__ == "__main__":  # 作为脚本直接运行时执行
    main()  # 调用演示主函数
