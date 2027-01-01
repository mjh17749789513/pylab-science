# 用户指南

> 作者：jinhao mo ｜ 版本：0.6.7 ｜ 配套示例：`examples/demo.py`

本指南按「单位 → 热力学 → 结构 → 光谱 → 动力学 → 绘图 → 数据 IO → 异常处理」的顺序介绍 `pylab-science` 的日常用法。所有示例均基于 `import pylab_science as pl`。

## 1. 单位与量纲

### 1.1 构造与换算

```python
import pylab_science as pl

T = pl.Quantity(298.15, "K")             # 开尔文
T_c = T.to("degC")                       # 25.0 degC
T_f = T.to("degF")                       # 77.0 degF
P = pl.Quantity(1.0, "atm").to("kPa")    # 101.325 kPa
C = pl.Quantity.from_string("0.1 mol/L") # 从字符串解析

print(f"{T:.2f} = {T_c:.2f}")
print(P.magnitude, P.unit)
```

内置单位涵盖：`m/cm/mm/um/nm/pm/angstrom/km`、`m^2/m^3/L/mL/cm^3`、`kg/g/mg/amu`、`s/ms/us/ns/min/h/day`、`K/degC/degF`、`Pa/kPa/MPa/bar/atm/mmHg/torr`、`J/kJ/cal/kcal/eV/cm^-1/W/C/V/Hz/kHz/MHz/GHz`、`J/mol/kJ/mol/kcal/mol/J/(mol*K)`、`mol/L/M/mM/g/mol`、`ppm`。复合单位如 `Pa*m^6/mol^2` 由乘除与幂运算动态构造。

### 1.2 量纲运算与校验

```python
q1 = pl.Quantity(2.0, "atm")
q2 = pl.Quantity(101.325, "kPa")
print(q1 + q2)          # 自动换算到左侧单位相加

volume = pl.Quantity(2.0, "m^3")
pressure = pl.Quantity(1.0e5, "Pa")
work = pressure * volume
print(work.to("kJ"))    # 200.0 kJ

try:
    pl.Quantity(1, "m") + pl.Quantity(1, "s")
except pl.DimensionalityError as exc:
    print("量纲错误:", exc)
```

### 1.3 显式换算与 pint 桥接

```python
pl.core.convert(1.0, "atm", "mmHg")      # 760.0
pl.core.dimensionality("J/mol")          # (2, 1, -2, 0, -1, 0)
pl.core.unit_registry()                  # 单位符号到量纲向量的映射副本

# 安装 pint 后可获取 pint.UnitRegistry 实例
# pip install 'pylab-science[units]'
ureg = pl.core.use_pint(True)
```

### 1.4 配置与上下文

```python
pl.set_option("style", "publication")
pl.set_option("precision", 6)

with pl.option_context(auto_backend=False):
    print(pl.core.get_config().auto_backend)  # False
print(pl.core.get_config().auto_backend)      # 恢复原值
```

可配置项：`style`、`precision`、`strict_units`、`auto_backend`、`cache_size`、`random_seed`、`log_level`、`extras`。可通过 `pl.core.register_option("my_key", 1)` 注册扩展项。

## 2. 热力学与物性

### 2.1 状态方程

```python
# 理想气体：n mol, V m^3, T K -> Pa
p_ig = pl.thermo.ideal_gas_pressure(1.0, 0.0244654, 298.15)
V_ig = pl.thermo.ideal_gas_volume(1.0, pl.Quantity(1.0, "atm"), 298.15)
Z = pl.thermo.compressibility_factor(pl.Quantity(1.0, "atm"), 0.0244654, 298.15)

# van der Waals（CO2 参数示例）
a, b = pl.thermo.van_der_waals_constants(304.1282, 7.3773e6)
p_vdw = pl.thermo.van_der_waals_pressure(1.0, 0.0244654, 298.15, a, b)

# Peng-Robinson（CO2: Tc=304.1282 K, Pc=7.3773 MPa, omega=0.22394）
p_pr = pl.thermo.peng_robinson_pressure(1.0, 0.0244654, 298.15, 304.1282, 7.3773e6, 0.22394)
```

### 2.2 相平衡与蒸气压

```python
T = pl.Quantity(298.15, "K")
P_sat = pl.thermo.antoine_vapor_pressure("water", T)
print(f"水蒸气压: {P_sat:.2f}")               # 带单位输出
print(P_sat.metadata)                        # 模型与数据来源

Tb = pl.thermo.boiling_point_antoine("water", pl.Quantity(1.0, "atm"))
print(f"水沸点: {Tb:.2f}")

meta = pl.thermo.antoine_metadata("water")   # A/B/C 与适用温区
dHvap = pl.thermo.clausius_clapeyron(P1, P2, T1, T2)  # 两点法求相变焓

# 通用入口：自动优先 thermo 后端，缺失时回退内置 Antoine
P_gen = pl.thermo.vapor_pressure("water", T)
```

若温度超出 Antoine 系数标定区间，会抛出 `ValidationError`；物质未收录会抛出 `DataNotFoundError`。

### 2.3 热化学与反应热力学

```python
dG = pl.thermo.gibbs_energy(-285.83e3, -163.2, 298.15)
dH = pl.thermo.enthalpy_change(33.58, 298.15, 373.15)   # 积分 Cp dT
dS = pl.thermo.entropy_change(33.58, 298.15, 373.15)    # 积分 Cp/T dT
K = pl.thermo.equilibrium_constant_from_gibbs(-2371.0, 298.15)

# 由标准生成焓/熵按化学计量数计算反应热力学
# stoich: {species: coefficient}，产物为正、反应物为负
result = pl.thermo.reaction_thermochemistry(
    {"H2O(l)": 1.0, "H2(g)": -1.0, "O2(g)": -0.5}, 298.15
)
print(result.delta_H, result.delta_S, result.delta_G, result.K, result.spontaneous)
```

### 2.4 物性估算

```python
a, b = pl.thermo.van_der_waals_constants(304.1282, 7.3773e6)
Tr, Pr = pl.thermo.reduced_properties(320.0, 5.0e6, 304.1282, 7.3773e6)
rho = pl.thermo.ideal_gas_density(pl.Quantity(1.0, "atm"), 0.02897, 298.15)
```

## 3. 分子结构与几何

### 3.1 分子式解析

```python
f = pl.structure.Formula("Ca(OH)2")
print(f.counts)               # {'Ca': 1, 'O': 2, 'H': 2}
print(f.molar_mass)           # 74.092 g/mol
print(f.mass_fraction("O"))   # 氧元素质量分数
print(pl.structure.molecular_weight("Fe2(SO4)3"))

e = pl.structure.Element.from_symbol("Fe")
print(e.symbol, e.atomic_number, e.mass, e.electronegativity, e.covalent_radius)
```

支持嵌套括号、显式元素大小写与倍数；非法分子式抛出 `ValidationError`，未知元素抛出 `DataNotFoundError`。

### 3.2 几何量

```python
O = [0.0, 0.0, 0.0]
H1 = [0.757, 0.586, 0.0]
H2 = [-0.757, 0.586, 0.0]

r = pl.structure.distance(O, H1)            # 键长，默认 Angstrom
theta = pl.structure.angle(H1, O, H2)       # 键角，单位度
phi = pl.structure.dihedral([1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1])

coords = [[0, 0, 0], [0.757, 0.586, 0], [-0.757, 0.586, 0]]
masses = [15.999, 1.008, 1.008]
com = pl.structure.center_of_mass(coords, masses)
rg = pl.structure.radius_of_gyration(coords, masses)
rotation, aligned, rmsd = pl.structure.kabsch_align(P, Q)
```

退化几何（重合点、共线二面角、空坐标）会抛出 `ValidationError`。

## 4. 光谱与波谱

### 4.1 谱图对象与预处理

```python
spec = pl.spectroscopy.simulate_ir_peaks(["C=O(ketone)", "C-H(sp3)"])
print(spec)                                   # Spectrum(n=..., x_unit='cm^-1', ...)
norm = spec.normalize(mode="max", target=1.0)
base = norm.baseline_correct(method="linear")
smooth = base.smooth(window=5, polyorder=2)
peaks = smooth.find_peaks(height=0.1, distance=10)
print([(p.position, p.intensity) for p in peaks])
```

`Spectrum` 在构造时校验横纵轴等长、一维、有限且横轴严格递增；`normalize` 支持 `max` 与 `area` 两种模式，`baseline_correct` 支持 `linear` 与 `constant`。

### 4.2 线型与模拟

```python
import numpy as np

x = np.linspace(1600.0, 1800.0, 1000)
g = pl.spectroscopy.gaussian(x, 1715.0, 20.0)
l = pl.spectroscopy.lorentzian(x, 1715.0, 20.0)
v = pl.spectroscopy.voigt(x, 1715.0, 20.0, gaussian_fraction=0.5)
broad = pl.spectroscopy.convolve_spectrum(x, v, 5.0)

ir = pl.spectroscopy.simulate_ir_peaks(["C=O(ketone)", "O-H(alcohol)", "C-H(sp3)"], x)
nmr = pl.spectroscopy.nmr_multiplet(7.2, [7.0], 1, (6.5, 7.9, 501), fwhm=0.05)
```

三种线型均按目标 FWHM 精确归一化，峰值恒为 1。Voigt 使用 Faddeeva 函数与 Olivero-Longbothum 宽度标定。

### 4.3 定量关系与换算

```python
A = pl.spectroscopy.beer_lambert(0.01, 1.0, 12000.0)      # 吸光度
T_trans = pl.spectroscopy.absorbance_to_transmittance(A)
A_back = pl.spectroscopy.transmittance_to_absorbance(T_trans)
wavelength_um = pl.spectroscopy.wavenumber_to_wavelength(1715.0)  # cm^-1 -> μm
energy_ev = pl.spectroscopy.wavelength_to_energy(500.0)           # nm -> eV
```

### 4.4 多峰拟合

```python
fit = pl.spectroscopy.fit_peaks(spec, 2, shape="voigt", fwhm_guess=25.0)
print(fit.params)     # [(center, intensity, fwhm), ...]
print(fit.r2)         # 决定系数
print(fit.fitted)     # 拟合重建 Spectrum
```

峰数限定 `[1, 10]`，线型支持 `gaussian`、`lorentzian`、`voigt`；拟合不收敛抛出 `ConvergenceError`。

## 5. 化学动力学与反应

### 5.1 速率方程

```python
k = pl.kinetics.arrhenius_rate(298.15, 1.0e10, 75_000.0)
A_fit, Ea_fit, r2 = pl.kinetics.arrhenius_fit([298.15, 318.15, 338.15], [k1, k2, k3])  # Ea 单位 J/mol（SI）
A_fit, Ea_q, r2 = pl.kinetics.arrhenius_fit([298.15, 318.15, 338.15], [k1, k2, k3], return_quantity=True)
print(Ea_q.to("kJ/mol"))  # 显式换算 kJ/mol，避免量级误读
rate = pl.kinetics.rate_of_reaction(0.1, 0.2, 2)             # 速率律 v = k c^n
c_t = pl.kinetics.integrated_rate_law(1.0, 0.2, 10.0, 1)     # 积分速率律
t_half = pl.kinetics.half_life(1.0, 0.2, 1)                  # 半衰期
```

### 5.2 多反应 ODE 反应器

```python
r1 = pl.kinetics.Reaction("A->B", {"A": -1.0, "B": 1.0}, 0.2)
r2 = pl.kinetics.Reaction("2B->C", {"B": -2.0, "C": 1.0}, 0.05, order={"B": 2.0})
sol = pl.kinetics.solve_reactor(
    ["A", "B", "C"], [r1, r2], {"A": 1.0, "B": 0.0, "C": 0.0}, (0, 20)
)
print(sol.t, sol.concentrations["A"], sol.success, sol.message)
```

`Reaction` 的 `order` 为 `None` 时按反应物计量数绝对值确定反应级数；**第 4 个位置参数是 `order`（级数）而非产物计量**，产物必须写在 `stoichiometry` 中或用 `products={"B": 1.0}` 传入（误传会在构造期抛 `ValidationError`）。`solve_reactor` 基于 `scipy.integrate.solve_ivp`，失败时抛出 `ConvergenceError`。

**守恒量判读**：`ReactorResult.conserved_quantities` 给出由化学计量矩阵推导的全部线性守恒量，`invariant_drift` 给出沿轨迹的最大相对漂移（超 `1e-5` 在 `message` 告警）。例如 `2B→C`（`{"B": -2, "C": 1}`）的守恒量是 `B + 2C`（原子数），摩尔总浓度 `B + C` 因两分子合成一分子而减半，属正常化学计量而非积分错误；若需摩尔总浓度恒定，可改用 `{"B": -1, "C": 1}` 配 `order={"B": 2}` 的有效速率律。

### 5.3 化学平衡与滴定

```python
Q = pl.kinetics.reaction_quotient({"A": 0.5, "B": 0.5}, {"A": -1.0, "B": 1.0})
eq = pl.kinetics.solve_equilibrium(4.0, {"A": -1.0, "B": 1.0}, {"A": 1.0, "B": 0.0})
print(eq.xi, eq.concentrations, eq.Q)

titr = pl.kinetics.titration_curve(1.8e-5, 0.1, 0.05, 0.1)
print(titr.equivalence_volume, titr.V_added, titr.pH)
```

## 6. 绘图与导出

```python
import numpy as np

pl.set_option("style", "publication")
ax1 = pl.plotting.plot_spectrum(spec, peak_labels=True)
ax2 = pl.plotting.plot_kinetics(sol, ["A", "B", "C"])
ax3 = pl.plotting.plot_titration(titr)
ax4 = pl.plotting.plot_phase_curve("water", np.linspace(275.15, 372.15, 50))
ax5 = pl.plotting.plot_reaction_energy(result)

pl.plotting.save_figure(ax1, "ir.png", dpi=300)
```

样式名可通过 `pl.plotting.STYLES` 查询。所有绘图函数返回 `matplotlib.axes.Axes`，由调用方决定是否 `plt.show()`，避免隐式全局状态。

## 7. 数据输入输出

```python
loaded = pl.io.load_spectrum_csv("data.csv", x_unit="cm^-1")
loaded.save_csv("copy.csv")

symbols, coords = pl.io.load_xyz("molecule.xyz")
pl.io.save_results_json({"molar_mass": 18.015, "coords": coords}, "result.json")
```

格式错误（列数不足、原子数不符、非数值、非字典输入）均抛出 `ValidationError`。

## 8. 线性代数与 FFT 频域分析

### 8.1 通用矩阵求解

```python
import pylab_science as pl

A = [[4.0, 1.0], [1.0, 3.0]]
x = pl.linalg.solve(A, [1.0, 2.0])             # 解线性方程组
print(pl.linalg.det(A), pl.linalg.cond(A))     # 行列式与条件数
sym = pl.linalg.eigh(A)                        # 对称特征分解（特征值升序）
U_svd = pl.linalg.svd(A)                       # SVDResult(U, s, Vh)
qr = pl.linalg.qr(A)                           # QRResult(Q, R)
L = pl.linalg.cholesky(A)                      # 正定矩阵 Cholesky 因子
fit = pl.linalg.lstsq([[1, 1], [1, 2], [1, 3]], [1.0, 2.0, 3.0])
print(fit.solution, fit.rank, fit.residuals)
```

奇异矩阵求解抛 `ConvergenceError`，非方阵/维度不符/非有限值抛 `ValidationError`。

### 8.1b 稀疏矩阵与迭代求解器

```python
import numpy as np
import pylab_science as pl

n = 200
rows, cols, vals = [], [], []
for i in range(n):                       # 构造三对角矩阵
    rows.append(i); cols.append(i); vals.append(4.0)
    if i > 0:  rows.append(i); cols.append(i - 1); vals.append(-1.0)
    if i < n - 1: rows.append(i); cols.append(i + 1); vals.append(-1.0)

A = pl.linalg.sparse_matrix(vals, rows, cols, (n, n))
print(pl.linalg.nnz(A))                          # 非零元个数
x = pl.linalg.spsolve(A, np.arange(1.0, n + 1))  # 直接法（SuperLU）
r = pl.linalg.cg(A, np.arange(1.0, n + 1))       # 共轭梯度迭代法
print(r.converged, r.residual)                   # True, < 1e-8
```

`spsolve` 的 `solver` 参数可选 `"direct"`、`"cg"`、`"gmres"`、`"bicgstab"`；迭代法返回 `SparseSolveResult`（含 solution、iterations、residual、converged）。`spmatmul` 支持稀疏×稀疏与稀疏×稠密，`to_sparse`/`to_dense` 支持稠密↔稀疏互转。

### 8.2 FFT 与功率谱

```python
import math
import pylab_science as pl

fs, n = 1000.0, 1000
signal = [1.2 * math.cos(2 * math.pi * 5.0 * i / fs) + 0.3 * math.cos(2 * math.pi * 40.0 * i / fs) for i in range(n)]

ps = pl.signal.power_spectrum(signal, fs=fs, window="hann")
top = max(range(len(ps.amplitude)), key=lambda i: ps.amplitude[i])
print(ps.frequencies[top], ps.amplitude[top])   # 5.0 Hz，约 1.2

spec = pl.signal.fft(signal)
restored = pl.signal.ifft(spec).real            # 往返复原
freqs = pl.signal.rfftfreq(n, d=pl.Quantity(1.0, "ms"))  # 0 … 500 Hz
```

`power_spectrum` 支持 `scaling="density"`（积分等于均方值）或 `"spectrum"`（求和等于均方值），窗函数可选 `hann`、`hamming`、`blackman`、`boxcar`/`none`。

## 9. 可选后端与异常管理

```python
# 查看后端状态
for name, status in pl.core.available_backends().items():
    print(name, status.available, status.extra, status.capabilities)

# 显式要求后端（缺失时给出安装命令）
try:
    pl.core.require_backend("cantera", feature="mechanism")
except pl.BackendNotFoundError as exc:
    print(exc)

# 统一捕获所有库异常
try:
    pl.thermo.antoine_vapor_pressure("unknown_substance", 298.15)
except pl.PylabError as exc:
    print(type(exc).__name__, exc)
```

适配器层提供 `PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`CanteraAdapter`，结果统一封装为 `AdapterResult(value, backend, capability, metadata)`，可用 `pl.adapters.find_backend_for_capability("elements")` 做能力发现。

## 10. 综合案例：乙酸乙酯皂化反应全程分析

```python
import pylab_science as pl

# 1. 单位检查与反应热力学
T = pl.Quantity(298.15, "K")
assert T.to("degC").magnitude == pl.core.convert(298.15, "K", "degC")

# 2. 分子式与摩尔质量
for formula in ["CH3COOC2H5", "NaOH", "CH3COONa", "C2H5OH"]:
    print(formula, pl.structure.molecular_weight(formula))

# 3. 二级反应动力学积分
k2 = 0.110  # L/(mol·s)
c0 = 0.05   # mol/L
c_t = pl.kinetics.integrated_rate_law(c0, k2, 60.0, 2)
print("60 s 后反应物浓度:", c_t)

# 4. 装配反应器并绘图
rxn = pl.kinetics.Reaction("A+B->C+D", {"A": -1.0, "B": -1.0, "C": 1.0, "D": 1.0}, k2)
sol = pl.kinetics.solve_reactor(
    ["A", "B", "C", "D"], [rxn], {"A": c0, "B": c0, "C": 0.0, "D": 0.0}, (0, 120)
)
ax = pl.plotting.plot_kinetics(sol, ["A", "B", "C", "D"])
pl.plotting.save_figure(ax, "saponification.png", dpi=200)
```
