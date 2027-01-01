# Demo 演示

> 作者：莫谨豪 ｜ 版本：0.6.9 ｜ 许可证：MIT ｜ 配套脚本：[`examples/`](../examples/)

本目录统一收录 `pylab-science` 的全部可运行 Demo：四段式快速上手演示，以及原「专项研究」案例（H₂O、乙醇、KCl、MnO₂ 等）。所有脚本均使用仓库相对路径，可在安装后直接运行。

## 1. 快速上手：四段式综合演示

```bash
pip install pylab-science
python examples/pylab_demo.py
```

脚本 [`examples/pylab_demo.py`](../examples/pylab_demo.py) 包含四段：

| 段落 | 模块 | 内容 | 实测输出 |
| --- | --- | --- | --- |
| ① | `kinetics.reactor` | 经典 Robertson 体系（BDF 积分）与守恒量诊断 | `A(40)=0.715828, B=9.186e-06, C=0.284163`；守恒量 `A+B+C`，最大漂移 `4.44e-16` |
| ② | `kinetics.reactor` | 速率约定对照：文献 Σν=0 口径 vs 严格计量 `2B→C` | 文献口径总摩尔守恒；严格计量口径无线性守恒量（非漏检） |
| ③ | `spectroscopy` | 800 点双峰红外模拟与 `find_peaks` 自动定位 | 3319.4 / 3399.5 cm⁻¹，与设定值 3320 / 3400 cm⁻¹ 吻合 |
| ④ | `thermo` | 水 Antoine 蒸气压、平衡常数与异常防护 | 373.15 K → 101336.5 Pa（相对 1 atm 误差 0.01%）；ΔG°=237.13 kJ/mol → K(298 K)=2.862e-42；乙醇超区间被 `ValidationError` 拦截 |

运行后导出双联图版 `outputs/pylab_demo_figure.png`（左：Robertson 浓度曲线；右：合成红外双峰谱）。

### 守恒量判读要点（0.6.9）

若某 Demo 或用户体系返回 `conserved_quantities = []`、`invariant_drift = 0.0`，应首先检查化学计量矩阵的**列和**：

- 每个反应的 `Σ_i ν_i,j = 0` ⟹ 必存在总摩尔守恒量 `Σ_i c_i`，精确有理数消元必然检出；经典 Robertson 属于此类。
- 若任一反应列和非零（如严格计量 `2B→C`，`ν_B=-2, ν_C=+1`），则总摩尔本身不守恒，体系可能不存在任何线性守恒量。此时 `invariant_drift = 0.0` 仅表示「没有可检查的守恒量」，0.6.9 起会在 `message` 中显式写明「无计量线性守恒量（漂移检查不适用）」，不再让空列表产生「保险已接上」的误读。
- 文献 Robertson 与严格计量 `2B→C` 是两个不同动力学体系，不可混用速率常数与计量系数；详细辨析见 [`API_REFERENCE.md`](API_REFERENCE.md) 与 [`DEFECT_REPORTS.md`](DEFECT_REPORTS.md)。

另有 [`examples/demo.py`](../examples/demo.py) 提供最短全功能冒烟（热力学、结构、光谱、动力学、滴定、异常与绘图），适合作为测试门禁。

## 2. 专项研究 Demo（原专项研究归档）

此前独立成章的 H₂O 与多物质研究已统一纳入 Demo 案例集，脚本位于 `examples/`，报告与图版说明归档于 `docs/demos/`：

| Demo 案例 | 运行命令 | 覆盖内容 | 归档文档 |
| --- | --- | --- | --- |
| H₂O 专题研究 | `python examples/h2o_study.py` | 饱和蒸气压、汽化焓、液态物性、自偶电离、生成热化学、状态方程对比、红外谱；导出 2×3 图版与 CSV/JSON | [`demos/H2O_STUDY.md`](demos/H2O_STUDY.md) |
| H₂O 权威数据验证 | `python examples/h2o_validation.py` | 18 组指标 / 94 个 IAPWS / NIST / CRC 参考点逐点误差统计与 A/B/C/D 分级 | [`demos/H2O_VALIDATION.md`](demos/H2O_VALIDATION.md) |
| 多物质真实数据验证 | `python examples/substance_validation.py` | 乙醇 / KCl / MnO₂ 的 17 组指标 / 50 个参考点对比与误差分级 | [`demos/SUBSTANCE_VALIDATION.md`](demos/SUBSTANCE_VALIDATION.md) |
| 产物集成与整理 | `python examples/artifacts_integration.py` | CSV / JSON / Matplotlib 产物统一整理、清单登记与 SHA-256 校验 | [`ARTIFACTS.md`](ARTIFACTS.md) |

## 3. 教程与 API 参考

- 模块化学习：[`USER_GUIDE.md`](USER_GUIDE.md)（覆盖 `core`、`linalg`、`ode`、`calculus`、`signal`、`structure`、`thermo`、`kinetics`、`spectroscopy`、`data`、`io`、`plotting`、`adapters`、`research`、`compat`、`cli` 全部 16 个模块）
- 签名与契约：[`API_REFERENCE.md`](API_REFERENCE.md)
- 版本变更：[`CHANGELOG.md`](CHANGELOG.md)
