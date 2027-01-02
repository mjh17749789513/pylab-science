# pylab-science

[![Tests](https://github.com/mjh17749789513/pylab-science/actions/workflows/tests.yml/badge.svg)](https://github.com/mjh17749789513/pylab-science/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/pylab-science)](https://pypi.org/project/pylab-science/)
[![Python](https://img.shields.io/pypi/pyversions/pylab-science)](https://pypi.org/project/pylab-science/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> 集成 NumPy、SciPy、Matplotlib 与物理化学库生态的第三方科学计算库

**辨析**：本库与 `matplotlib.pylab` **无任何关系**，也不提供 `from pylab import *` 式的全局命名空间注入；绘图请使用 `import matplotlib.pyplot as plt`，或本库的 `pylab.plotting` 封装。详见下方[命名隔离与迁移](#命名隔离与迁移)。

| 项目 | 信息 |
| --- | --- |
| 分发名称 | `pylab-science` |
| 规范导入名 | `pylab_science`（兼容别名 `pylib`，无历史冲突环境亦可直接 `import pylab`） |
| 当前版本 | `0.8.0` |
| Demo 演示 | `examples/pylab_demo.py`（四段式快速上手）、`examples/advanced_numerics_demo.py`（0.7.0 数值进阶）；`examples/h2o_study.py` 等专项案例归档于 [Demo 演示](docs/DEMOS.md) |
| 作者 / 维护者 | **莫谨豪** |
| 许可证 | [MIT License](LICENSE) |
| Python 版本 | `>= 3.10` |
| 必需依赖 | `numpy>=1.24`、`scipy>=1.10`、`matplotlib>=3.7` |
| 命令行工具 | `pylab-check`、`pylib-check` |

**许可证**：[MIT](LICENSE) ｜ **Python**：3.10+ ｜ **测试**：[![Tests](https://github.com/mjh17749789513/pylab-science/actions/workflows/tests.yml/badge.svg)](https://github.com/mjh17749789513/pylab-science/actions/workflows/tests.yml) CI 全量运行（本地 `pytest -q` 可复现）｜ **对标验证**：见[对标验证](#对标验证)表（含可重复运行脚本）

---

## 目录

- [为什么选择 pylab-science](#为什么选择-pylab-science)
- [安装](#安装)
- [命名隔离与迁移](#命名隔离与迁移)
- [快速开始](#快速开始)
- [Demo 演示](#demo-演示)
- [教程与模块覆盖](#教程与模块覆盖)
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
5. **全量测试与跨库对标验证**：300+ 测试用例覆盖每个公开 API 的正常路径与错误抛出；关键结果（Antoine 蒸气压、Kabsch 叠合）与 `thermo` / SciPy 权威实现定量对标并固化为 CI 用例。

---

## 安装

### 从源码安装（当前发布方式）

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

### 7. 数值进阶（0.7.0 新增）

```python
import numpy as np
import pylab_science as pl

# 特殊函数
print(f"{pl.special.bessel_j(0, 1.0):.8f}", f"{pl.special.gamma(0.5):.8f}")  # 0.76519769 1.77245385

# 最优化与拟合
fit = pl.optimize.curve_fit(lambda x, a, k: a * np.exp(-k * x),
                            [0.0, 1.0, 2.0, 3.0],
                            [2.0, 2.0 * np.exp(-0.5), 2.0 * np.exp(-1.0), 2.0 * np.exp(-1.5)])
print(fit.params, fit.stderr, fit.r2)                          # [2. 0.5] [0. 0.] 1.0

# 一维热传导（Crank-Nicolson）
x = np.linspace(0.0, np.pi, 21)
sol = pl.pde.heat_equation(np.sin(x), x, (0.0, 0.1), alpha=0.1, n_t=20)
print(sol.u.shape, sol.u[-1, 10])                              # (21, 21) 0.99007017...

# 多维积分
print(pl.calculus.dblquad(lambda y, x: x * y, 0, 1, 0, 1))     # 0.25

# 不确定度传播
v = pl.Uncertainty(10.0, 0.3, "m") / pl.Uncertainty(2.0, 0.1, "s")
print(v, f"{v.relative:.2%}")                                  # 5 ± 0.291548 m/s 5.83%
```

完整可运行示例见 [`examples/demo.py`](examples/demo.py) 与 [`examples/advanced_numerics_demo.py`](examples/advanced_numerics_demo.py)。

### 8. 跨学科扩展（0.8.0 新增）

```python
import numpy as np
import pylab_science as pl

# 晶体材料：晶格 / 结构 / CIF / XRD
lat = pl.materials.Lattice.cubic(4.21)
mgo = pl.materials.Structure(lat, ["Mg", "O", "Mg", "O"],
                             [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]])
print(mgo.formula(), f"{mgo.density:.3f} g/cm3", f"{lat.d_hkl(2, 0, 0):.4f}")   # MgO 1.794 g/cm3 2.1050
mgo.to("MgO.cif"); mgo2 = pl.materials.Structure.from_file("MgO.cif")           # CIF 读写回环
xrd = pl.materials.xrd_pattern(mgo, two_theta_range=(10, 90))
print([(round(t, 2), round(i, 1), h) for t, i, h in xrd.peak_table()[:3]])

# 电化学：EIS 等效电路拟合
f = np.logspace(-2, 4, 60)
Z = pl.echem.simulate_eis(f, "R_0-p(R_1,C_1)-W_1", [0.01, 0.005, 0.1, 0.005])
fit = pl.echem.fit_eis(f, Z, "R_0-p(R_1,C_1)-W_1", [0.02, 0.01, 0.05, 0.01])
print(np.round(fit.params, 5), f"chi2={fit.chi_square:.2e}")                     # 真值 [0.01 0.005 0.1 0.005]
cyc = pl.echem.cycle_analysis([1.0, 1.02, 1.04, 1.03], [0.99, 1.00, 1.01, 0.95])
print(np.round(cyc.coulombic_efficiency, 2), f"fade={cyc.fade_rate_per_cycle:.3f}%/cycle")

# 计量经济学：HC3 稳健标准误 / IV / 面板固定效应
rng = np.random.default_rng(2)
n = 500
abil = rng.normal(0, 1, n); dist = rng.normal(0, 1, n)
edu = 12 + 0.5 * abil - 1.2 * dist + rng.normal(0, 1.0, n)                      # 教育内生（受能力影响）
wage = 5 + 0.8 * edu + 2.0 * abil + rng.normal(0, 1, n)
iv = pl.econometrics.iv_2sls("wage ~ [edu ~ dist]", {"wage": wage, "edu": edu, "dist": dist})
biased = pl.econometrics.ols("wage ~ edu", {"wage": wage, "edu": edu})
print(round(float(biased.params[1]), 3), "->", round(float(iv.params[1]), 3))   # 1.185 -> 0.81（真值 0.8）
ent = np.repeat(np.arange(20), 5); x = rng.normal(0, 1, 100)
fe = pl.econometrics.panel_fe("y ~ x", {"y": 3 + 1.5 * x + np.repeat(rng.normal(0, 2, 20), 5) + rng.normal(0, 0.5, 100), "x": x}, entity=ent)
print("FE x =", round(float(fe.params[0]), 3), "R2w =", round(fe.r2_within, 3))  # ≈1.5

# 结构生物学：PDB 解析与轨迹分析
st = pl.structbio.parse_pdb("ATOM      1  CA  ALA A   1       1.000   1.000   1.000  1.00 20.00           C\nEND")
rng = np.random.default_rng(4)
base = rng.normal(0, 1, (10, 3))
traj = pl.structbio.Trajectory([base, base + rng.normal(0, 0.05, (10, 3))])
print(traj.rmsd_series(), np.round(traj.radius_of_gyration_series(), 3))

# 系统生物学：代谢网络 FBA
model = pl.sysbio.MetabolicModel(
    ["A", "B", "X"],
    {"EX_A": {"stoich": {"A": -1}, "lb": -10, "ub": 0},
     "v1": {"stoich": {"A": -1, "B": 1}},
     "BIOMASS": {"stoich": {"B": -1, "X": 1}},
     "EX_X": {"stoich": {"X": -1}, "lb": 0}})
sol = pl.sysbio.fba(model, "BIOMASS")
print(sol.objective_value, sol.flux_table())                                     # 10.0 {...}
```

完整可运行示例见 [`docs/USER_GUIDE.md`](docs/USER_GUIDE.md) §20–§24。

## Demo 演示

`pylab-science` 的全部可运行示例统一归入 **Demo 演示**，不再单列专项研究章节。四段式主演示涵盖动力学与守恒量诊断、速率约定对照、光谱模拟与峰定位、热力学与异常防护：

```bash
pip install pylab-science
python examples/pylab_demo.py
```

| 段落 | 模块 | 实测结果 |
| --- | --- | --- |
| ① 动力学 + 守恒量 | `kinetics.reactor` | 经典 Robertson（BDF）：`A(40)=0.715828, B=9.186e-06, C=0.284163`；守恒量 `A+B+C`，最大漂移 `4.44e-16` |
| ② 速率约定对照 | `kinetics.reactor` | 文献 Σν=0 口径与严格计量 `2B→C` 属不同体系；后者无线性守恒量，非空转漏检 |
| ③ 光谱模拟 | `spectroscopy` | 800 点双峰红外，`find_peaks` 定位 3319.4 / 3399.5 cm⁻¹ |
| ④ 热力学 | `thermo` | 水 373.15 K → 101336.5 Pa；ΔG°=237.13 kJ/mol → K=2.862e-42；超区间 `ValidationError` 拦截 |

原「专项研究」案例（H₂O 相平衡与权威数据验证、乙醇 / KCl / MnO₂ 多物质验证）作为 Demo 案例保留在 `examples/` 中，对应报告归档于 `docs/demos/`。完整运行方式与产物说明见 [`docs/DEMOS.md`](docs/DEMOS.md)。

0.7.0 新增三套专题 Demo，分别侧重化学数据库、物理数学基础与 0.7.0 数值方法：

| Demo 脚本 | 覆盖模块 | 实测要点 |
| --- | --- | --- |
| [`examples/demo_chem_db.py`](examples/demo_chem_db.py) | `thermo`、`spectroscopy`、`data` | 苯 / 甲苯 Antoine 沸点（80.7 / 111.4 °C）；甲烷燃烧热力学 `delta_H_kJ`（298.15 K：−802.30 kJ/mol，`log10_K`=140.29）；乙醇红外三峰 3350 / 2960 / 1100 cm⁻¹ 与参考表一致，拟合 R²=0.98703 |
| [`examples/demo_physics_math.py`](examples/demo_physics_math.py) | `linalg`、`ode`、`calculus`、`signal`、`pde` 前置 | 离散拉普拉斯本征谱、阻尼谐振子、Planck 黑体 Wien 峰 0.5011 μm、稀疏 CG 收敛 iters=17 误差 2.75e-10、SG 去噪 MAE 改善约 1.4× |
| [`examples/advanced_numerics_demo.py`](examples/advanced_numerics_demo.py) | `special`、`optimize`、`pde`、`calculus`、`core.uncertainty` | Bessel / Legendre 曲线；指数衰减 `curve_fit`（a=1.98581±0.01105，b=1.49298±0.01257，R²=0.998467）+ BFGS 极小化；热传导 CN 误差 2.133e-05；波动显式 4.115e-05 / CN 8.739e-05；`dblquad`=0.125、`tplquad`=1.0、Monte Carlo 估计 0.334006±0.001316；速度 `0.5±0.0134629 m/s`（相对 2.69%） |

## 教程与模块覆盖

规范化教程 [`docs/USER_GUIDE.md`](docs/USER_GUIDE.md) 按 24 个模块逐节覆盖全部公开 API：`core`（基础设施与不确定度传播）、`linalg`（稠密 / 稀疏 / 迭代）、`ode`、`calculus`（含多维积分与 Monte Carlo）、`signal`（FFT / 功率谱 / 降噪）、`structure`、`thermo`、`kinetics`、`spectroscopy`、`data`、`io`、`plotting`、`adapters`、`research`、`special`（特殊函数）、`optimize`（最小化与曲线拟合）、`pde`（一维热传导 / 波动有限差分）、`materials`（晶体结构与 XRD 模拟）、`echem`（EIS 等效电路拟合与电池数据分析）、`econometrics`（OLS / 稳健标准误 / IV / 面板）、`structbio`（PDB 解析与轨迹分析）、`sysbio`（代谢网络 FBA）、`compat`、`cli`。

---

## 功能总览

| 子包 | 主要能力 | 代表 API |
| --- | --- | --- |
| `core` | 物理常数、单位与量纲、配置、后端注册表、分级异常、带单位不确定度传播 | `Quantity`、`Uncertainty`、`exp_uncertainty`、`log_uncertainty`、`convert`、`set_option`、`option_context`、`require_backend` |
| `thermo` | 理想气体 / 范德华 / Peng-Robinson 状态方程、热化学、相平衡、Antoine 蒸气压、物性估算 | `ideal_gas_pressure`、`peng_robinson_pressure`、`reaction_thermochemistry`、`antoine_vapor_pressure`、`boiling_point_antoine` |
| `structure` | 元素与分子式解析（含括号）、键长 / 键角 / 二面角、质心、回转半径、Kabsch 对齐、RMSD | `Formula`、`molecular_weight`、`distance`、`dihedral`、`kabsch_align`、`rmsd` |
| `spectroscopy` | `Spectrum` 预处理与峰检测、高斯 / 洛伦兹 / Voigt 线型、红外与核磁模拟、Beer-Lambert、多峰拟合 | `Spectrum.find_peaks`、`voigt`、`simulate_ir_peaks`、`nmr_multiplet`、`fit_peaks` |
| `kinetics` | Arrhenius 方程、积分速率律、半衰期、多反应 ODE 反应器、化学平衡、酸碱滴定曲线 | `arrhenius_rate`、`arrhenius_fit`、`integrated_rate_law`、`solve_reactor`、`solve_equilibrium`、`titration_curve` |
| `linalg` | 稠密 / 稀疏 / 迭代线性代数：方程组、分解、最小二乘、Kronecker 与叉积、稀疏直接法与 CG（含对称性 / 正定性守门与真实残差复核）/ BICGSTAB / GMRES | `solve`、`inv`、`det`、`eig`、`eigh`、`svd`、`qr`、`cholesky`、`lstsq`、`kron`、`cross`、`trace`、`matrix_power`、`sparse_matrix`、`spsolve`、`cg` |
| `ode` | 通用 ODE 求解与固定步长积分器；`ODEResult.y` 形状 `(n_states, n_points)` | `solve`、`euler`、`rk4`、`ODEResult` |
| `calculus` | 数值微分、一维 / 二重 / 三重积分、Monte Carlo 积分、求根与插值 | `derivative`、`second_derivative`、`gradient`、`integrate`、`integrate_values`、`dblquad`、`tplquad`、`monte_carlo_integrate`、`find_root`、`newton_root`、`interpolate` |
| `special` | 特殊函数：Bessel J/Y、Legendre、Hermite、Laguerre、Gamma / Beta、误差函数 | `bessel_j`、`bessel_y`、`legendre_p`、`hermite_h`、`laguerre_l`、`gamma`、`beta`、`erf`、`erfc` |
| `optimize` | 数值最优化与实验数据拟合：Nelder-Mead / BFGS、非线性最小二乘、残差最小化 | `minimize`、`curve_fit`、`leastsq`、`OptimizeResult`、`CurveFitResult` |
| `pde` | 一维热传导与波动方程有限差分（显式 + Crank-Nicolson），回调边界条件 | `heat_equation`、`wave_equation`、`PDEResult` |
| `signal` | FFT / IFFT、实序列与二维变换、频率轴、单边功率谱、降噪滤波 | `fft`、`ifft`、`rfft`、`irfft`、`fft2`、`fftfreq`、`rfftfreq`、`fftshift`、`power_spectrum`、`next_fast_len`、`moving_average`、`savgol_denoise`、`median_filter`、`lowpass_filter` |
| `adapters` | 外部库适配器与能力发现，内置回退实现；已安装后端走真实调用 | `PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`CanteraAdapter` |
| `plotting` | 出版级样式、谱图 / 动力学 / 滴定 / 相曲线 / 反应能量图、图像导出 | `set_style`、`plot_spectrum`、`plot_titration`、`save_figure` |
| `data` | 内置元素表、Antoine 系数、标准热化学数据、红外基团表 | `get_element`、`get_antoine`、`get_thermo`、`IR_GROUPS` |
| `io` | CSV 谱图、XYZ 坐标、JSON 结果读写；CSV/JSON/Matplotlib 产物统一整理、清单与校验 | `load_spectrum_csv`、`load_xyz`、`save_results_json`、`write_csv`、`read_csv`、`write_json`、`read_json`、`export_bundle`、`validate_bundle`、`plot_csv_series`、`plot_artifact_summary` |
| `compat` | `matplotlib.pylab` 显式迁移入口 | `get_matplotlib_pylab` |
| `research` | 专题模型（统一以 Demo 案例收录，见 [Demo 演示](docs/DEMOS.md)） | `h2o.study`、`h2o_validation.validate_all`、`materials.crystal_density`、`substance_validation.validate_all` |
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
| [docs/DEMOS.md](docs/DEMOS.md) | Demo 总览与专项案例归档索引 |
| [docs/demos/H2O_STUDY.md](docs/demos/H2O_STUDY.md) | H₂O 模型研究 Demo 报告 |
| [docs/demos/H2O_VALIDATION.md](docs/demos/H2O_VALIDATION.md) | H₂O 权威数据验证 Demo 报告 |
| [docs/demos/SUBSTANCE_VALIDATION.md](docs/demos/SUBSTANCE_VALIDATION.md) | 乙醇 / KCl / MnO₂ 验证 Demo 报告 |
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
├── examples/pylab_demo.py  # 四段式综合演示（动力学+守恒量 / 光谱 / 热力学）
├── examples/advanced_numerics_demo.py  # 0.7.0 数值进阶演示（特殊函数 / 最优化 / PDE / 积分 / 不确定度）
├── examples/demo_chem_db.py            # 化学数据库 Demo（蒸气压 / 热化学 / 红外）
├── examples/demo_physics_math.py       # 物理与数学 Demo（本征谱 / 振动 / Planck / CG / 去噪）
├── examples/demo.py        # 全功能冒烟演示脚本
├── examples/h2o_study.py   # H₂O 研究 Demo 与图版导出
├── examples/h2o_validation.py  # H₂O 权威数据验证 Demo
├── examples/substance_validation.py  # 乙醇 / KCl / MnO2 多物质验证 Demo
├── examples/artifacts_integration.py  # CSV / JSON / Matplotlib 产物集成与整理演示
├── docs/demos/             # 专项研究 Demo 报告归档
├── outputs/                # 原始研究与验证产物（图版、CSV、JSON，保留不删除）
├── artifacts/              # 按主题整理后的统一产物、清单与汇总图版
├── tests/                  # 全量 pytest 测试程序
└── src/
    ├── pylab/              # 实现包
    │   ├── core/           # 常数、单位、校验、配置、注册表、异常、uncertainty 不确定度传播
    │   ├── thermo/         # 热力学与物性
    │   ├── structure/      # 分子结构与几何
    │   ├── spectroscopy/   # 光谱与波谱
    │   ├── kinetics/       # 动力学与反应
    │   ├── linalg/         # 通用矩阵求解与分解
    │   ├── special/        # 特殊函数（Bessel / Legendre / Hermite / Laguerre / Gamma / erf）
    │   ├── optimize/       # 最优化与曲线拟合（minimize / curve_fit / leastsq）
    │   ├── pde/            # 一维热传导与波动方程有限差分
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
pytest -q                                  # 300+ 用例，覆盖正常路径与错误抛出
pytest tests/test_cross_validation_080.py  # 跨库对标验证（Antoine vs thermo、Kabsch vs SciPy）
python examples/pylab_demo.py              # 四段式综合演示，导出 outputs/pylab_demo_figure.png
python examples/demo.py                    # 全功能冒烟，导出 outputs/pylab_demo.png
python examples/h2o_study.py               # H₂O 研究 Demo
python examples/h2o_validation.py          # H₂O 权威数据验证 Demo
python examples/substance_validation.py    # 乙醇 / KCl / MnO2 验证 Demo
python examples/artifacts_integration.py   # CSV / JSON / Matplotlib 产物集成与整理演示
python examples/demo_chem_db.py            # 化学数据库 Demo（蒸气压 / 燃烧热力学 / 红外峰识别）
python examples/demo_physics_math.py       # 物理与数学 Demo（本征谱 / 谐振子 / Planck / CG / 去噪）
python examples/advanced_numerics_demo.py  # 0.7.0 数值进阶 Demo（特殊函数 / 拟合 / PDE / 积分 / 不确定度）
pylab-check backends                       # 后端自检
```

质量约定：

- 全部源码逐行注释（仓库内 `python tools/check_comments.py` 可复现校验，CI 随测试套件运行）。
- 每个公开 API 均具备正常路径与异常路径断言，异常类型与错误消息可验证。
- 核心计算仅使用 SI 单位，输入 `Quantity` 自动完成量纲校验与换算。
- 数值精度容差在测试中显式声明，避免平台相关浮点误差导致误报。

---

## 对标验证

不承诺"与权威库一致"这类无法检验的话——下表每一行都固化为可重复运行的断言：`pytest tests/test_cross_validation_080.py`（`thermo` 为可选依赖，未安装时对应用例自动跳过；SciPy 用例始终运行）。

### Antoine 蒸气压：`thermo.antoine_vapor_pressure` vs `thermo` 库

在 pylab 内置 Antoine 系数标定区间内均匀取 10 个温度点，与 `thermo.Chemical.VaporPressure`（Wagner 等全程多模型关联式）对比（thermo 0.6.1）：

| 物质 | 温度区间（°C） | 最大相对差异 | 平均相对差异 |
| --- | --- | --- | --- |
| 苯 | [10, 200] | 1.02% | 0.23% |
| 甲苯 | [20, 200] | 0.26% | 0.10% |
| 乙醇 | [0, 78] | 1.69% | 0.55% |
| 水 | [1, 100] | 0.69% | 0.38% |
| 甲醇 | [15, 84] | 0.28% | 0.25% |
| 丙酮 | [0, 80] | 0.63% | 0.34% |

> 差异来源是**模型**而非实现：pylab 用 Antoine 三参数简化式，`thermo` 用 Wagner 等全程关联式。测试契约设定为相对差异 < 2%。

### Kabsch 叠合：`structure.kabsch_align` vs `scipy.spatial.transform.Rotation.align_vectors`

50 组随机刚体变换（30 点 + N(0, 0.15) 各向同性噪声）：

| 指标 | 实测 | 契约 |
| --- | --- | --- |
| 旋转矩阵逐元素最大差 `max\|ΔR\|` | **2.2e-15** | < 1e-10 |
| RMSD 最大偏差（换算口径后） | **6.9e-15** | < 1e-10 |

> 口径说明：`scipy.align_vectors` 返回的 `rmsd` 为 `√N × 标准 RMSD`（未除以点数 N），换算后与 pylab 的标准 RMSD 在机器精度一致。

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
2. `LICENSE` 中的版权年份与作者 `莫谨豪` 正确；
3. `README.md` 与 `docs/` 的示例均可实际运行；
4. `pytest -q` 全绿（含跨库对标验证用例；本地无可选依赖时相应用例自动跳过）；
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

Copyright (c) 2027 **莫谨豪**

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
