"""pylab-science 0.6.9 四段式综合演示：动力学与守恒量 / 速率约定对照 / 光谱 / 热力学。"""  # 模块文档字符串
# 运行方式：pip install pylab-science && python pylab_demo.py
# 专项研究（H₂O、乙醇、KCl、MnO₂）作为 Demo 案例收录于 examples/ 目录，见 docs/DEMOS.md。

from pathlib import Path  # 导入路径类定位演示产物

import matplotlib  # 导入 Matplotlib 配置后端
import numpy as np  # 导入 NumPy 构造示例数据

matplotlib.use("Agg")  # 无显示环境下导出图片
import matplotlib.pyplot as plt  # 导入绘图接口

from pylab.core import ValidationError  # 导入参数校验异常
from pylab.kinetics.reactor import Reaction, solve_reactor  # 导入反应器接口
from pylab.spectroscopy import simulate_spectrum  # 导入光谱模拟接口
from pylab.thermo import antoine_vapor_pressure, equilibrium_constant_from_gibbs  # 导入热力学接口

__all__ = []  # 示例脚本无公开导出

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "outputs"  # 演示产物输出目录（跨平台相对路径）


def _setup_font() -> None:  # 配置跨平台中文字体
    """按平台选择可用中文字体，缺失时回退 DejaVu Sans。"""  # 函数文档字符串
    candidates = [  # 候选字体列表（按优先级）
        "Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "WenQuanYi Micro Hei", "DejaVu Sans",  # 各平台常见字体
    ]  # 候选字体列表结束
    plt.rcParams["font.sans-serif"] = candidates  # 设置字体回退顺序
    plt.rcParams["axes.unicode_minus"] = False  # 避免负号显示为缺字方框


def _classic_robertson() -> list[Reaction]:  # 构造经典 Robertson 体系
    """经典 Robertson 体系：每列计量系数和为零，存在总摩尔守恒量 A+B+C。"""  # 函数文档字符串
    return [  # 返回三条反应
        Reaction("r1", {"A": -1, "B": 1}, 0.04),  # A → B，Σν = 0
        Reaction("r2", {"B": -1, "A": 1}, 1e4, {"B": 1, "C": 1}),  # B + C → A + C（C 催化），Σν = 0
        Reaction("r3", {"B": -1, "C": 1}, 3e7, {"B": 2}),  # B → C，r = k·B²，Σν = 0
    ]  # 反应列表结束


def _strict_robertson() -> list[Reaction]:  # 构造严格计量 2B→C 体系
    """严格计量 2B→C 写法：Σν 列和为 -1/-1/0，总摩尔不守恒（与文献口径是不同体系）。"""  # 函数文档字符串
    return [  # 返回三条反应
        Reaction("r1", {"B": -2, "C": 1}, 3e7, {"B": 2}),  # 2B → C，Σν = -1
        Reaction("r2", {"B": -1, "A": 1, "C": -1}, 1e4, {"B": 1, "C": 1}),  # B + C → A，Σν = -1
        Reaction("r3", {"A": -1, "B": 1}, 0.04),  # A → B，Σν = 0
    ]  # 反应列表结束


def main() -> None:  # 演示主函数
    """依次运行四段演示并导出双联图版。"""  # 函数文档字符串
    _setup_font()  # 配置中文字体
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    species = ["A", "B", "C"]  # 物种顺序
    y0 = {"A": 1.0, "B": 0.0, "C": 0.0}  # 初始浓度

    print("=" * 62)  # 分隔线
    print("① 反应动力学 + 守恒量诊断（经典 Robertson，BDF 积分）")  # 段落标题
    print("=" * 62)  # 分隔线
    res = solve_reactor(species, _classic_robertson(), y0, (0, 40), method="BDF", n_points=400)  # BDF 积分
    cA, cB, cC = (res.concentrations[k][-1] for k in species)  # 提取终点浓度
    print(f"  A(40) = {cA:.6f}   B(40) = {cB:.3e}   C(40) = {cC:.6f}")  # 打印终点浓度
    print(f"  守恒量 : {res.conserved_quantities}")  # 打印推导出的守恒量
    print(f"  最大漂移: {res.invariant_drift:.2e}   success = {res.success}")  # 打印漂移与成功标志

    print("\n" + "=" * 62)  # 分隔线
    print("② 速率约定对照：相同 k 在不同计量口径下代表不同体系")  # 段落标题
    print("=" * 62)  # 分隔线
    strict = solve_reactor(species, _strict_robertson(), y0, (0, 40), method="BDF", n_points=400)  # 严格计量积分
    print(f"  文献口径 Σν=0（C 催化）       → A(40) = {cA:.6f}，A+B+C 守恒")  # 打印文献口径结论
    print(f"  严格计量 ν_B=-2, ν_C=+1       → A(40) = {strict.concentrations['A'][-1]:.6f}，无线性守恒量")  # 打印严格计量结论
    print(f"  严格计量守恒量：{strict.conserved_quantities}（漂移检查不适用，非漏检）")  # 说明空守恒集语义

    print("\n" + "=" * 62)  # 分隔线
    print("③ 光谱模拟与峰拟合")  # 段落标题
    print("=" * 62)  # 分隔线
    wn = np.linspace(2800, 3800, 800)  # 波数网格（cm^-1）
    spec = simulate_spectrum(peaks=[(3400, 1.0), (3320, 0.55)], x=wn, fwhm=35)  # 高斯双峰模拟
    _pk = spec.find_peaks()  # 自动识别峰位
    print(f"  合成光谱点数: {len(spec.x)}   峰值强度: {float(np.max(spec.y)):.4f}")  # 打印谱图规模与峰值
    print(f"  自动找峰: {[(round(p.position, 1), round(p.intensity, 3)) for p in _pk]}")  # 打印峰位与强度

    print("\n" + "=" * 62)  # 分隔线
    print("④ 热力学：水 Antoine 蒸气压 / 平衡常数 / 异常防护")  # 段落标题
    print("=" * 62)  # 分隔线
    pv = antoine_vapor_pressure("water", 373.15)  # 水正常沸点蒸气压
    p_val = getattr(pv, "magnitude", pv)  # 兼容 Quantity 与裸浮点返回
    print(f"  water @ 373.15 K 蒸气压 ≈ {p_val:.1f} Pa（1 atm = 101325 Pa）")  # 打印蒸气压
    try:  # 演示超区间异常防护
        antoine_vapor_pressure("ethanol", 78.35)  # 78.35 K 低于乙醇 Antoine 标定区间
    except ValidationError as exc:  # 捕获预期校验异常
        print(f"  异常防护生效：{type(exc).__name__}（超出 Antoine 区间）")  # 打印防护结果
    K = equilibrium_constant_from_gibbs(237.13e3, 298.15)  # 由 ΔG° 求平衡常数
    k_val = getattr(K, "magnitude", K)  # 兼容 Quantity 与裸浮点返回
    print(f"  ΔG° = 237.13 kJ/mol → K(298 K) = {k_val:.3e}")  # 打印平衡常数

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))  # 创建双联图版
    for k, col in zip(species, ["#c0392b", "#2980b9", "#27ae60"]):  # 逐物种绘制曲线
        ax[0].plot(res.t, res.concentrations[k], lw=2, color=col, label=k)  # 绘制浓度-时间曲线
    ax[0].set_xlabel("时间 t / s")  # 左图横轴标签
    ax[0].set_ylabel("浓度")  # 左图纵轴标签
    ax[0].set_title("经典 Robertson 体系（BDF，0.6.9）")  # 左图标题
    ax[0].legend()  # 左图图例
    ax[0].grid(alpha=0.3)  # 左图网格

    ax[1].plot(spec.x, spec.y, color="#8e44ad", lw=1.8)  # 右图绘制红外谱
    ax[1].set_xlabel("波数 / cm^-1")  # 右图横轴标签
    ax[1].set_ylabel("吸收强度")  # 右图纵轴标签
    ax[1].set_title("合成红外光谱（Gaussian 线型，双峰自动定位）")  # 右图标题
    ax[1].grid(alpha=0.3)  # 右图网格
    plt.tight_layout()  # 紧凑布局
    figure_path = OUTPUT_DIR / "pylab_demo_figure.png"  # 输出路径
    plt.savefig(figure_path, dpi=140)  # 导出图版
    print(f"\n图已保存: {figure_path}")  # 打印输出路径
    print("专项研究 Demo 案例：examples/h2o_study.py、h2o_validation.py、substance_validation.py")  # 引导至归档案例


if __name__ == "__main__":  # 作为脚本直接运行时执行
    main()  # 调用演示主函数
