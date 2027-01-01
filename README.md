# pylab-science

> 集成 NumPy、SciPy、Matplotlib 与物理化学库生态的第三方科学计算库

[![PyPI version](https://img.shields.io/pypi/v/pylab-science?color=blue&label=PyPI)](https://pypi.org/project/pylab-science/)
[![Python](https://img.shields.io/pypi/pyversions/pylab-science)](https://pypi.org/project/pylab-science/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Tests](https://img.shields.io/badge/tests-125%20passed-brightgreen)](docs/DEVELOPMENT.md)
[![GitHub Release](https://img.shields.io/github/v/release/mjh17749789513/pylab-science)](https://github.com/mjh17749789513/pylab-science/releases)

| 项目 | 信息 |
| --- | --- |
| 分发名称 | `pylab-science` |
| 规范导入名 | `pylab_science`（兼容别名 `pylib`，无历史冲突环境亦可直接 `import pylab`） |
| 当前版本 | `0.6.0` |
| 专项研究 | `pylab.research.h2o`（H₂O 相平衡 / 物性 / 热化学 / 解离 / 光谱）、`pylab.research.h2o_validation`（IAPWS / NIST / CRC 真实数据对比） |
| 作者 / 维护者 | **jinhao mo** |
| 许可证 | [MIT License](LICENSE) |
| Python 版本 | `>= 3.10` |
| 必需依赖 | `numpy>=1.24`、`scipy>=1.10`、`matplotlib>=3.7` |
| 命令行工具 | `pylab-check`、`pylib-check` |

**许可证**：[MIT](LICENSE) ｜ **Python**：3.10+ ｜ **逐行注释覆盖率**：100% ｜ **测试**：125 passed

---

## 目录

- [为什么选择 pylab-science](#为什么选择-pylab-science)
- [安装](#安装)
- [命名隔离与迁移](#命名隔离与迁移)
- [快速开始](#快速开始)
- [H₂O 专项研究](#h₂o-专项研究)
- [CSV / JSON / Matplotlib 产物集成与整理](#csv--json--matplotlib-产物集成与整理)
- [功能总览](#功能总览)
- [命令行工具](#命令行工具)
- [文档索引](#文档索引)
- [项目结构](#项目结构)
- [测试与质量门禁](#测试与质量门禁)
- [构建与发布](#构建与发布)
- [贡献与安全](#贡献与安全)
- [引用与致谢](#引用与致谢)
- [许可证与作者](#许可证与作者)

---

## 为什么选择 pylab-science

物理化学计算通常需要在多个库之间来回切换：NumPy 做数组计算、SciPy 做优化与积分、Matplotlib 做绘图，再叠加 `periodictable`、`thermo`、`RDKit`、`Cantera` 等专用库，同时还要自行处理单位换算、量纲校验与异常语义。`pylab-science` 把这些能力收敛到**一个受控命名空间**中，提供统一的输入校验、SI 单位体系、可选后端降级与出版级绘图接口。

设计原则：

1. **最小必需依赖**：仅依赖 NumPy、SciPy、Matplotlib 即可安装并运行全部核心功能；物理化学专用库通过 extras 按需安装。
2. **优雅降级**：可选后端缺失时不崩溃，自动回退到内置实现，或抛出带精确安装命令的 `BackendNotFoundError`。
3. **统一单位契约**：内置轻量 `Quantity` 与量纲向量校验，支持 `degC / K / bar / atm / mmHg / kJ/mol / cm^-1` 等常用物理化学单位及复合单位。
4. **不污染全局状态**：顶层只导出受控符号，与 `matplotlib.pylab` 明确隔离。
5. **逐行注释与全量测试**：全部源码逐行注释，测试用例覆盖每个公开 API 的正常路径与错误抛出。

---

## 安装

### 从 PyPI 安装（推荐）

```bash
pip install pylab-science
```

安装后导入与冒烟验证：

```python
import pylab_science as pl           # 规范导入入口
print(pl.__version__)                # 0.6.0
```

```bash
pylab-check version                  # CLI 验证安装
```

### 从源码安装

```bash
git clone https://github.com/mjh17749789513/pylab-science.git
cd pylab-science
pip install .
```

### 开发模式安装（修改代码即时生效）

```bash
pip install -e '.[dev]'
pytest -q
```

### 按需安装可选后端

```bash
pip install 'pylab-science[units]'       # pint 单位后端
pip install 'pylab-science[chem]'        # periodictable / thermo / chempy
pip install 'pylab-science[quantum]'     # ase / rdkit / pymatgen
pip install 'pylab-science[process]'     # cantera 反应机理
pip install 'pylab-science[data]'        # pandas / xarray
pip install 'pylab-science[interactive]' # ipywidgets / jupyterlab
pip install 'pylab-science[all]'         # 全部可选后端
```

### 依赖分组矩阵

| 分组 | 包含库 | 提供的能力标签 |
| --- | --- | --- |
| 核心（必需） | NumPy、SciPy、Matplotlib | `array`、`linalg`、`optimize`、`integrate`、`signal`、`plotting` |
| `units` | pint | `units` |
| `chem` | periodictable、thermo、chempy | `elements`、`isotopes`、`properties`、`vapor_pressure`、`equilibrium` |
| `quantum` | ase、rdkit、pymatgen | `atoms`、`geometry`、`smiles`、`descriptors`、`crystals` |
| `process` | cantera | `mechanism`、`reactor`、`combustion` |
| `data` | pandas、xarray | `tabular`、`io`、`labeled_array` |
| `interactive` | ipywidgets、jupyterlab | 交互式笔记本支持 |
| `dev` | pytest、ruff、mypy、build | 测试、静态检查与构建 |

执行 `pylab-check backends` 可查看当前环境中每个后端的可用状态与所属 extras 分组。`pint`、`thermo`、`RDKit`、`ASE`、`Cantera` 安装后，适配器与单位后端均走真实调用路径，缺失时仍按上述规则降级。

---

## 命名隔离与迁移

本包分发名为 `pylab-science`，实现包名为 `pylab`。由于部分历史环境已存在旧版 `pylab.py`（内容为 `from matplotlib.pylab import *`），该模块会遮蔽同名包，因此提供**规范导入入口**：

```python
import pylab_science as pl  # 推荐：自动将本包源码置顶，规避历史 pylab.py 遮蔽
import pylib as pl          # 0.5.0 新增兼容别名，API 完全一致，额外提供 pylib.artifacts
```

在无历史冲突的干净环境中，以下写法同样有效：

```python
import pylab as pl
```

与 `matplotlib.pylab` 的边界：

- 本包顶层仅导出受控命名空间与领域子包，不提供 `plot()`、`show()` 之类的全局状态绘图函数。
- 迁移期可通过 `pl.compat.get_matplotlib_pylab()` 显式获取旧接口，调用时会发出 `DeprecationWarning`。
- 绘图统一通过 `pl.plotting.*` 完成，由调用方显式传入 `Axes` 并管理生命周期。

---

## 快速开始

### 1. 单位与量纲校验

```python
import pylab_science as pl

T = pl.Quantity(298.15, "K")
T_c = T.to("degC")
print(f"{T:.2f} = {T_c:.2f}")

# 量纲不匹配会抛出 DimensionalityError
try:
    pl.Quantity(1, "m") + pl.Quantity(1, "s")
except pl.DimensionalityError as exc:
    print("已捕获量纲异常:", exc)
```

### 2. 热力学与物性

```python
P = pl.thermo.antoine_vapor_pressure("water", pl.Quantity(298.15, "K"))
print(f"水在 298.15 K 的饱和蒸气压: {P:.2f}")

Tb = pl.thermo.boiling_point_antoine("water", pl.Quantity(1, "atm"))
print(f"水在 1 atm 的沸点: {Tb:.2f}")

p_pr = pl.thermo.peng_robinson_pressure(1.0, 0.0244654, 298.15, 304.1282, 7.3773e6, 0.22394)
```

### 3. 分子结构与几何

```python
f = pl.structure.Formula("Ca(OH)2")
print(f.counts, f.molar_mass)

d = pl.structure.distance([0, 0, 0], [0, 0, 1.5])
theta = pl.structure.angle([1, 0, 0], [0, 0, 0], [0, 1, 0])
rmsd = pl.structure.rmsd(P_coords, Q_coords)
```

### 4. 光谱模拟与拟合

```python
spec = pl.spectroscopy.simulate_ir_peaks(["C=O(ketone)", "C-H(sp3)"])
peaks = spec.find_peaks()
fit = pl.spectroscopy.fit_peaks(spec, 2, shape="voigt", fwhm_guess=25.0)
print(fit.r2)

nmr = pl.spectroscopy.nmr_multiplet(7.2, [7.0], 1, (6.5, 7.9, 501), fwhm=0.05)
```

### 5. 化学反应动力学

```python
rxn = pl.kinetics.Reaction("A->B", {"A": -1.0, "B": 1.0}, 0.2)
sol = pl.kinetics.solve_reactor(["A", "B"], [rxn], {"A": 1.0, "B": 0.0}, (0, 10))
print(sol.concentrations["A"][-1])

titr = pl.kinetics.titration_curve(1.8e-5, 0.1, 0.05, 0.1)
print(titr.equivalence_volume)
```

### 6. 出版级绘图

```python
pl.set_option("style", "publication")
ax = pl.plotting.plot_spectrum(spec, peak_labels=True)
pl.plotting.save_figure(ax, "spectrum.png", dpi=300)
```

完整可运行示例见 [`examples/demo.py`](examples/demo.py)。

## H₂O 专项研究

`pylab.research.h2o` 提供面向水的完整研究能力：

```python
import pylab_science as pl

h = pl.research.h2o
result = h.study(298.15)                       # 一站式研究，返回 8 条结论
print(h.saturation_pressure(373.124).to("kPa")) # 101.325 kPa（IAPWS-IF97 饱和线）
print(h.liquid_properties(298.15).density)      # 997.08 kg/m^3
print(h.ionization(298.15).pKw)                 # 13.999 ≈ 14.000
```

运行 `python examples/h2o_study.py` 可导出 2×3 研究图版、饱和曲线 CSV、红外谱 CSV 与结构化结果 JSON。详见 [H₂O 专项研究文档](docs/H2O_STUDY.md)。

### 与真实权威数据对比

`pylab.research.h2o_validation` 内嵌 11 组权威参考数据集（IAPWS-IF97 / IAPWS-95 / IAPWS-2024 / IAPWS R1-76 / NIST-JANAF / NIST JRES / CRC），对 18 组指标、94 个参考点执行逐点误差统计与 A/B/C/D 分级：

```python
import pylab_science as pl

v = pl.research.h2o_validation
report = v.validate_all(tolerance=2.0)
print(report.summary_table())          # 18 组 MAPE / 最大误差 / 等级
print(report.conclusions)              # 自动定量结论
print(v.compare_saturation_pressure().mape)  # 0.0042%（A 级）
```

关键实测结论：饱和蒸气压 MAPE **0.0042%**、密度 **0.0056%**、表面张力 **0.0360%**、pKw **0.0630%**、标准生成焓 **0.0000%**；Vogel 黏度式 80 °C 偏差 −3.44%（C 级），Watson 汽化焓 0 °C 偏差 +1.57%（B 级）。运行 `python examples/h2o_validation.py` 导出对比图版、误差图、CSV 明细与 JSON 报告，详见 [H₂O 真实数据对比验证报告](docs/H2O_VALIDATION.md)。

### 多物质真实数据验证：乙醇 / KCl / MnO₂

`pylab.research.materials` 提供通用估算模型（晶胞密度、Born-Landé / Kapustinskii 晶格能、Rackett 液体密度、van't Hoff 溶解度、Arrhenius 黏度、Dulong-Petit 热容、分解平衡温度等）；`pylab.research.substance_validation` 内嵌 17 组 NIST / CRC / Lange's / Perry / JANAF 权威基准，对三种物质共 17 组指标、50 个参考点执行逐点误差统计与 A/B/C/D 分级：

```python
import pylab_science as pl

v = pl.research.substance_validation
report = v.validate_all(tolerance=2.0)
print(report.summary_table())          # 17 组 MAPE / 最大误差 / 等级
print(v.validate_substance("kcl")["crystal_density"].grade)  # A
print(v.calculate("kcl_solubility", 298.15))                 # 25 °C 溶解度 g/100g H2O
```

关键实测结论：KCl 晶胞密度偏差 **0.396%**（A 级）、乙醇汽化焓 **0.060%**（A 级）、乙醇燃烧焓 **0.031%**（A 级）；乙醇 Rackett 密度 MAPE **2.596%**、KCl Born-Landé 晶格能偏低 **4.053%**、MnO₂ 晶胞 X 射线密度高于体积密度 **3.188%**、MnO₂ 一阶分解温度偏低 **6.201%**、Dulong-Petit 高估 MnO₂ 热容 **38.318%**。运行 `python examples/substance_validation.py` 导出对比图版与误差报告，详见 [多物质真实数据验证报告](docs/SUBSTANCE_VALIDATION.md)。

### CSV / JSON / Matplotlib 产物集成与整理

0.5.0 起内置 `io.artifacts`（亦可通过 `import pylib as pl; pl.artifacts` 访问），将全部 CSV 表格、JSON 报告与 Matplotlib 图版纳入统一读写、分类整理、清单登记与 SHA-256 完整性校验流程：

```python
import pylib as pl

# 一站式整理 outputs/ → artifacts/，生成 manifest.json / manifest.csv 与 Matplotlib 汇总图版
bundle = pl.artifacts.export_bundle("outputs", "artifacts")
bundle.validate()

# 从 CSV 直接绘图、统计验证评级分布
pl.artifacts.plot_csv_series("artifacts/h2o/h2o_saturation.csv", log_y=True)
pl.artifacts.plot_grade_overview("artifacts/h2o_validation/h2o_validation_summary.csv")
```

整理后的 `artifacts/` 共 **15 件产物**（CSV 6、JSON 3、图版 6），按 `h2o`、`h2o_validation`、`substance_validation`、`overview` 分组，并附 `manifest.json` / `manifest.csv` 与 `artifacts_overview.png`；原始 `outputs/` 保留不变。详见 [产物集成与整理说明](docs/ARTIFACTS.md)。

---

## 功能总览

| 子包 | 主要能力 | 代表 API |
| --- | --- | --- |
| `core` | 物理常数、单位与量纲、配置、后端注册表、分级异常 | `Quantity`、`convert`、`set_option`、`option_context`、`require_backend` |
| `thermo` | 理想气体 / 范德华 / Peng-Robinson 状态方程、热化学、相平衡、Antoine 蒸气压、物性估算 | `ideal_gas_pressure`、`peng_robinson_pressure`、`reaction_thermochemistry`、`antoine_vapor_pressure`、`boiling_point_antoine` |
| `structure` | 元素与分子式解析（含括号）、键长 / 键角 / 二面角、质心、回转半径、Kabsch 对齐、RMSD | `Formula`、`molecular_weight`、`distance`、`dihedral`、`kabsch_align`、`rmsd` |
| `spectroscopy` | `Spectrum` 预处理与峰检测、高斯 / 洛伦兹 / Voigt 线型、红外与核磁模拟、Beer-Lambert、多峰拟合 | `Spectrum.find_peaks`、`voigt`、`simulate_ir_peaks`、`nmr_multiplet`、`fit_peaks` |
| `kinetics` | Arrhenius 方程、积分速率律、半衰期、多反应 ODE 反应器、化学平衡、酸碱滴定曲线 | `arrhenius_rate`、`arrhenius_fit`、`integrated_rate_law`、`solve_reactor`、`solve_equilibrium`、`titration_curve` |
| `linalg` | 通用稠密线性代数：线性方程组、逆、行列式、特征值、SVD、QR、Cholesky、最小二乘、范数与条件数 | `solve`、`inv`、`det`、`eig`、`eigh`、`svd`、`qr`、`cholesky`、`lstsq`、`norm`、`rank`、`cond`、`matmul` |
| `signal` | FFT / IFFT、实序列变换、二维 FFT、频率轴、单边功率谱与谱振幅 | `fft`、`ifft`、`rfft`、`irfft`、`fft2`、`fftfreq`、`rfftfreq`、`fftshift`、`power_spectrum`、`next_fast_len` |
| `adapters` | 外部库适配器与能力发现，内置回退实现；已安装后端走真实调用 | `PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`CanteraAdapter` |
| `plotting` | 出版级样式、谱图 / 动力学 / 滴定 / 相曲线 / 反应能量图、图像导出 | `set_style`、`plot_spectrum`、`plot_titration`、`save_figure` |
| `data` | 内置元素表、Antoine 系数、标准热化学数据、红外基团表 | `get_element`、`get_antoine`、`get_thermo`、`IR_GROUPS` |
| `io` | CSV 谱图、XYZ 坐标、JSON 结果读写；CSV/JSON/Matplotlib 产物统一整理、清单与校验 | `load_spectrum_csv`、`load_xyz`、`save_results_json`、`write_csv`、`read_csv`、`write_json`、`read_json`、`export_bundle`、`validate_bundle`、`plot_csv_series`、`plot_artifact_summary` |
| `compat` | `matplotlib.pylab` 显式迁移入口 | `get_matplotlib_pylab` |
| `research.h2o` | H₂O 相平衡、液态物性、生成热化学、自偶电离、状态方程对比、红外光谱 | `study`、`saturation_pressure`、`liquid_properties`、`ionization`、`formation_thermodynamics`、`eos_comparison`、`ir_spectrum` |
| `research.h2o_validation` | 11 组权威参考数据、逐点误差统计、A/B/C/D 分级与自动结论 | `validate_all`、`compare_series`、`compare_saturation_pressure`、`compare_viscosity`、`compare_thermochemistry`、`compare_eos`、`get_reference` |
| `research.materials` | 通用材料模型：晶胞密度、晶格能、Rackett 密度、van't Hoff 溶解度、Arrhenius 黏度、Dulong-Petit 热容、分解平衡温度 | `crystal_density`、`born_lande_lattice_energy`、`kapustinskii_lattice_energy`、`rackett_liquid_density`、`vant_hoff_solubility`、`thermal_decomposition_temperature` |
| `research.substance_validation` | 乙醇 / KCl / MnO₂ 的 17 组权威真实数据对比与误差分级 | `validate_all`、`validate_substance`、`calculate`、`compare_molar_mass`、`compare_kcl_lattice_energy`、`compare_mno2_decomposition_temperature` |

### 异常语义

| 异常类 | 触发场景 |
| --- | --- |
| `PylabError` | 所有库异常的基类 |
| `ValidationError` | 参数类型、范围、格式、非有限数值或数据解析失败 |
| `DimensionalityError` | 单位未知、单位换算量纲不兼容、Quantity 加减量纲不匹配 |
| `BackendNotFoundError` | 可选后端未安装、未注册或自动探测已关闭 |
| `ConvergenceError` | 拟合、求根或 ODE 积分未收敛 |
| `DataNotFoundError` | 查询的元素、物质、Antoine 系数或热化学数据不存在 |

---

## 命令行工具

安装后提供 `pylab-check` 与等价兼容命令 `pylib-check`：

```bash
pylab-check version    # 显示版本号
pylab-check backends   # 列出全部已注册后端的状态与 extras 分组
pylab-check data       # 列出内置参考数据集规模
pylib-check version    # 兼容别名，与 pylab-check 完全一致
```

---

## 文档索引

| 文档 | 内容 |
| --- | --- |
| [docs/INDEX.md](docs/INDEX.md) | 文档总导航与阅读路径 |
| [docs/INSTALLATION.md](docs/INSTALLATION.md) | 安装、依赖分组、环境自检与故障排查 |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | 分层架构、包布局、后端降级与扩展机制 |
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | 分领域实战教程与完整示例 |
| [docs/API_REFERENCE.md](docs/API_REFERENCE.md) | 全部公开 API 签名、参数、返回与异常 |
| [docs/H2O_STUDY.md](docs/H2O_STUDY.md) | H₂O 专项研究模型、公式、适用范围与研究结论 |
| [docs/H2O_VALIDATION.md](docs/H2O_VALIDATION.md) | H₂O 与 IAPWS / NIST / CRC 真实数据逐点对比、误差成因与改进建议 |
| [docs/SUBSTANCE_VALIDATION.md](docs/SUBSTANCE_VALIDATION.md) | 乙醇 / KCl / MnO₂ 与 NIST / CRC / Perry / JANAF 真实数据对比、物理解读与改进建议 |
| [docs/ARTIFACTS.md](docs/ARTIFACTS.md) | CSV / JSON / Matplotlib 产物集成、目录整理、清单与 SHA-256 校验、`pylib` 兼容入口 |
| [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md) | 开发规范、逐行注释约定、测试与发布流程 |
| [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md) | 贡献流程与代码审查要求 |
| [docs/SECURITY.md](docs/SECURITY.md) | 安全策略与漏洞报告方式 |
| [docs/CHANGELOG.md](docs/CHANGELOG.md) | 版本变更记录 |
| [CITATION.cff](CITATION.cff) | 学术引用元数据 |

---

## 项目结构

```text
pylab-science/
├── LICENSE                 # MIT 许可证（英文原文 + 中文说明）
├── README.md               # 项目说明与主入口文档
├── CITATION.cff            # 学术引用元数据
├── MANIFEST.in             # 源码分发包含清单
├── pyproject.toml          # PEP 621 打包元数据与工具配置
├── docs/                   # 完整文档体系
├── examples/demo.py        # 全功能演示脚本
├── examples/h2o_study.py   # H₂O 专项研究与图版导出
├── examples/h2o_validation.py  # H₂O 真实数据对比图版与误差报告导出
├── examples/substance_validation.py  # 乙醇 / KCl / MnO2 多物质对比图版与报告导出
├── examples/artifacts_integration.py  # CSV / JSON / Matplotlib 产物集成与整理演示
├── outputs/                # 原始研究与验证产物（图版、CSV、JSON，保留不删除）
├── artifacts/              # 按主题整理后的统一产物、清单与汇总图版
├── tests/                  # 全量 pytest 测试程序
└── src/
    ├── pylab/              # 实现包
    │   ├── core/           # 常数、单位、校验、配置、注册表、异常
    │   ├── thermo/         # 热力学与物性
    │   ├── structure/      # 分子结构与几何
    │   ├── spectroscopy/   # 光谱与波谱
    │   ├── kinetics/       # 动力学与反应
    │   ├── linalg/         # 通用矩阵求解与分解
    │   ├── signal/         # FFT 与频域分析
    │   ├── adapters/       # 可选后端适配器
    │   ├── plotting/       # 绘图与导出
    │   ├── data/           # 内置参考数据
    │   ├── io/             # 文件读写与 artifacts 产物集成
    │   ├── compat/         # 兼容入口
    │   ├── research/       # 专项物质研究（H₂O）与通用材料模型、多物质验证
    │   └── cli.py          # 命令行工具
    ├── pylab_science/      # 规范导入入口（规避历史 pylab.py 遮蔽）
    └── pylib/              # 兼容导入别名（转发 pylab_science 并暴露 artifacts）
```

---

## 测试与质量门禁

```bash
cd pylab-science
pip install -e '.[dev]'
pytest -q                                  # 125 个用例，覆盖正常路径与错误抛出
python examples/demo.py                    # 全功能演示，导出 outputs/pylab_demo.png
python examples/h2o_study.py               # H₂O 专项研究，导出图版与数据
python examples/h2o_validation.py          # H₂O 真实数据对比，导出对比图版与误差报告
python examples/substance_validation.py    # 乙醇 / KCl / MnO2 对比，导出图版与误差报告
python examples/artifacts_integration.py   # CSV / JSON / Matplotlib 产物集成与整理演示
pylab-check backends                       # 后端自检
```

质量约定：

- 所有 `.py` 文件**逐行注释**，注释覆盖率检查为 100%（0 行未注释）。
- 每个公开 API 均具备正常路径与异常路径断言，异常类型与错误消息可验证。
- 核心计算仅使用 SI 单位，输入 `Quantity` 自动完成量纲校验与换算。
- 数值精度容差在测试中显式声明，避免平台相关浮点误差导致误报。

---

## 构建与发布

```bash
pip install build twine
python -m build                 # 在 dist/ 生成 wheel 与 sdist
twine check dist/*              # 校验包元数据与长描述渲染
twine upload dist/*             # 上传至 PyPI（需凭据）
```

发布前检查清单：

1. `pyproject.toml` 中的 `version` 与 `docs/CHANGELOG.md` 一致；
2. `LICENSE` 中的版权年份与作者 `jinhao mo` 正确；
3. `README.md` 与 `docs/` 的示例均可实际运行；
4. `pytest -q` 全绿且逐行注释校验为 0 行未注释；
5. `twine check dist/*` 无警告。

---

## 贡献与安全

欢迎提交 Issue 与 Pull Request，请先阅读 [贡献指南](docs/CONTRIBUTING.md) 与 [开发规范](docs/DEVELOPMENT.md)。发现安全相关问题请按 [安全策略](docs/SECURITY.md) 私下报告，不要在公开 Issue 中披露细节。

本项目采用 [Contributor Covenant 2.1](docs/CONTRIBUTING.md#行为准则) 作为行为准则。

---

## 引用与致谢

如在论文、课程或工程项目中引用本库，可参考仓库根目录的 `CITATION.cff`。

本库站在以下开源生态之上：NumPy、SciPy、Matplotlib，以及可选的 pint、periodictable、thermo、chempy、ASE、RDKit、pymatgen、Cantera、pandas、xarray。感谢各项目维护者的贡献。

---

## 许可证与作者

**MIT License** — 详见 [LICENSE](LICENSE)。

Copyright (c) 2027 **jinhao mo**

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
