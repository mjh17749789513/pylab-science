# pylab-science 规范化教程

> 作者：莫谨豪 ｜ 版本：0.8.0 ｜ 许可证：MIT ｜ 配套示例：[`examples/pylab_demo.py`](../examples/pylab_demo.py) 与 [`docs/DEMOS.md`](DEMOS.md)

本教程按 `pylab-science` 的 24 个模块逐节展开，覆盖全部公开 API 与核心契约。所有示例统一使用 `import pylab_science as pl`（库的实现包为 `pylab`，兼容入口为 `pylib`）。涉及 `research` 专题模型的案例统一归入 [Demo 演示](DEMOS.md)，本教程仅说明其调用入口。0.7.0 新增的 `special`（特殊函数）、`optimize`（最优化与拟合）、`pde`（偏微分方程有限差分）以及 `core.uncertainty`（不确定度传播）、`calculus` 多维积分见 §1.7、§4.1、§17–§19；0.8.0 新增的 `materials`、`echem`、`econometrics`、`structbio`、`sysbio` 见 §20–§24。

## 目录

1. [core — 基础设施](#1-core--基础设施)
2. [linalg — 线性代数](#2-linalg--线性代数)
3. [ode — 通用微分方程](#3-ode--通用微分方程)
4. [calculus — 数值微积分](#4-calculus--数值微积分)
5. [signal — 信号处理](#5-signal--信号处理)
6. [structure — 分子几何](#6-structure--分子几何)
7. [thermo — 热力学](#7-thermo--热力学)
8. [kinetics — 化学动力学](#8-kinetics--化学动力学)
9. [spectroscopy — 光谱](#9-spectroscopy--光谱)
10. [data — 内置数据库](#10-data--内置数据库)
11. [io — 产物与数据](#11-io--产物与数据)
12. [plotting — 作图](#12-plotting--作图)
13. [adapters — 第三方桥接](#13-adapters--第三方桥接)
14. [research — 专题研究入口](#14-research--专题研究入口)
15. [compat — 兼容层](#15-compat--兼容层)
16. [cli — 命令行入口](#16-cli--命令行入口)
17. [special — 特殊函数](#17-special--特殊函数)
18. [optimize — 最优化与拟合](#18-optimize--最优化与拟合)
19. [pde — 偏微分方程有限差分](#19-pde--偏微分方程有限差分)
20. [materials — 晶体材料](#20-materials--晶体材料)
21. [echem — 电化学](#21-echem--电化学)
22. [econometrics — 计量经济学](#22-econometrics--计量经济学)
23. [structbio — 结构生物学](#23-structbio--结构生物学)
24. [sysbio — 系统生物学](#24-sysbio--系统生物学)
25. [综合案例：乙酸乙酯皂化反应](#25-综合案例乙酸乙酯皂化反应)

---

## 1. core — 基础设施

### 1.1 单位与量纲

`Quantity(magnitude, unit)` 是库内的单位 carriers；属性为 `unit`（非 `units`），`convert` / `dimensionality` / `to_si_value` 提供显式换算与量纲检查。内置单位表使用 `um` 表示微米。

```python
import pylab_science as pl

T = pl.Quantity(298.15, "K")
print(T.to("degC"), T.magnitude, T.unit)                  # 25.0 degC  298.15 K
print(pl.core.convert(1.0, "atm", "mmHg"))                # 760.0
print(pl.core.dimensionality("J/mol"))                     # (2, 1, -2, 0, -1, 0)
print(pl.core.to_si_value(pl.Quantity(1.0, "atm"), "Pa")) # 101325.0

q1 = pl.Quantity(2.0, "atm")
q2 = pl.Quantity(101.325, "kPa")
print(q1 + q2)                                            # 自动换算到左侧单位
try:
    pl.Quantity(1, "m") + pl.Quantity(1, "s")
except pl.DimensionalityError as exc:
    print("量纲错误:", exc)
```

安装 `pint` 后可启用 pint 单位后端：`pl.core.use_pint(True)`；`pl.core.unit_registry()` 返回单位符号到量纲向量的映射副本。

### 1.2 物理常数

`pylab.core.constants` 提供 `R`、`N_A`、`k_B`、`h`、`c`、`e`、`F`、`u`、`atm`、`bar`、`CAL_TO_J`、`CM1_TO_J`、`EV_TO_J`（以及 `AMU_TO_KG`、`KCAL_TO_J`、`epsilon_0`、`g0`、`hbar`、`mmHg`、`mu_0`、`sigma`、`torr`）。SI 基准：能量 `J`、压强 `Pa`、温度 `K`。

```python
from pylab.core import constants as const
print(const.R, const.N_A, const.k_B, const.EV_TO_J)
```

### 1.3 异常层级

`PylabError` 为所有库异常基类，派生 `ValidationError`、`DimensionalityError`、`BackendNotFoundError`、`ConvergenceError`、`DataNotFoundError`。

### 1.4 参数校验

`as_array`、`as_float`、`require_positive`、`require_nonnegative`、`require_temperature` 统一处理 `Quantity`、标量与数组输入，失败时抛 `ValidationError`。

```python
print(pl.core.require_positive(pl.Quantity(1.0, "atm"), "P"))  # 101325.0（Pa）
print(pl.core.require_temperature(pl.Quantity(25.0, "degC")))  # 298.15（K）
```

### 1.5 配置与上下文

`get_config`、`set_option`、`option_context`、`register_option`、`reset_config` 管理全局配置；可选项为 `style`、`precision`、`strict_units`、`auto_backend`、`cache_size`、`random_seed`、`log_level`、`extras`。

```python
pl.set_option("style", "publication")
with pl.option_context(auto_backend=False):
    print(pl.core.get_config().auto_backend)  # False
print(pl.core.get_config().auto_backend)      # True（自动恢复）
```

### 1.6 后端注册机制

`available_backends`、`is_available`、`get_backend`、`require_backend`、`register_backend` 构成可选后端注册表；缺失时按 extras 分组给出安装提示。

```python
for name, status in pl.core.available_backends().items():
    print(name, status.available, status.extra)
pl.core.register_backend("my_backend", "my_pkg", "chem", ("elements",), loader=lambda: __import__("my_pkg"))
```

### 1.7 不确定度传播（`core.uncertainty`）

`Uncertainty(value, sigma=0.0, unit="1")` 表示「带单位的数值 ± 标准不确定度」，为不可变对象（frozen dataclass），与 `Quantity` / `pint` 层天然契合，顶层导出为 `pl.Uncertainty`、`pl.exp_uncertainty`、`pl.log_uncertainty`。

- 属性：`value`、`sigma`、`unit`、`dim`（量纲向量）、`relative`（`sigma / |value|`；零中心值且 `sigma > 0` 时为 `inf`）。
- 方法：`to(unit)` 按线性比例换算不确定度（温度偏移不改变 `sigma`）；`sqrt()` 仅对无量纲且中心值 `> 0` 的量给出 `sqrt(value) ± sigma / (2*sqrt(value))`。
- 传播规则（一阶高斯传播）：加减 `sigma = hypot(s1, s2)`（要求同量纲）；乘除按乘积 / 商的一阶偏导合成；支持整数次幂、取负、`abs`、`float()`、`format()`、`str()`。
- 互操作：标量 `Quantity` 可视为零不确定度参与运算；与纯数值运算按无量纲处理；量纲不匹配抛 `DimensionalityError`。
- `exp_uncertainty(u)` = `exp(value)`，`sigma = exp(value) * sigma`（要求无量纲）；`log_uncertainty(u)` = `ln(value)`，`sigma = sigma / |value|`（要求无量纲且 `value > 0`）。
- 校验：非有限 `value` / `sigma`、`sigma < 0`、未知单位、量纲不符分别抛 `ValidationError` / `DimensionalityError`。

```python
import pylab_science as pl

v = pl.Uncertainty(10.0, 0.3, "m") / pl.Uncertainty(2.0, 0.1, "s")
print(v, f"{v.relative:.2%}")                                  # 5 ± 0.291548 m/s  5.83%
print(pl.Uncertainty(1.0, 0.01, "km").to("m"))                # 1000 ± 10 m
print(pl.Uncertainty(25.0, 0.2, "degC").to("K"))              # 298.15 ± 0.2 K（sigma 不随零点偏移）
print((pl.Uncertainty(2.0, 0.1, "m")) ** 3)                   # 8 ± 1.2 (m)^3
print(pl.Quantity(3.0, "m") + pl.Uncertainty(1.0, 0.1, "m"))   # 4 ± 0.1 m
print(pl.Uncertainty(4.0, 0.2).sqrt())                        # 2 ± 0.05（仅无量纲）
print(pl.exp_uncertainty(pl.Uncertainty(0.693, 0.01)))        # 1.99971 ± 0.0199971
print(pl.log_uncertainty(pl.Uncertainty(10.0, 0.3)))          # 2.30259 ± 0.03
```

---

## 2. linalg — 线性代数

### 2.1 稠密矩阵

公开函数：`cholesky`、`qr`、`svd`、`eig`、`eigh`、`inv`、`det`、`cond`、`rank`、`norm`、`solve`、`lstsq`、`kron`、`cross`、`trace`、`matrix_power`、`matmul`。

```python
import numpy as np
import pylab_science as pl

A = np.array([[4.0, 1.0], [1.0, 3.0]])
x = pl.linalg.solve(A, [1.0, 2.0])            # 线性方程组
print(pl.linalg.det(A), pl.linalg.cond(A), pl.linalg.trace(A))
print(pl.linalg.inv(A) @ A)                   # 单位阵
print(pl.linalg.eigh(A).eigenvalues)          # 对称特征分解（升序）
print(pl.linalg.eig(A).eigenvectors)          # 一般特征分解
print(pl.linalg.qr(A).Q, pl.linalg.qr(A).R)   # QRResult(Q, R)
U, s, Vh = pl.linalg.svd(A)                   # SVDResult 可序列解包
L = pl.linalg.cholesky(A)                     # 正定矩阵下三角因子
fit = pl.linalg.lstsq([[1, 1], [1, 2], [1, 3]], [1.0, 2.0, 3.0])
print(fit.solution, fit.rank, fit.residuals)  # LeastSquaresResult
print(pl.linalg.matrix_power(A, 3), pl.linalg.matmul(A, A))
print(pl.linalg.kron(A, np.eye(2)), pl.linalg.cross([1, 0, 0], [0, 1, 0]))
print(pl.linalg.norm(A), pl.linalg.rank(A))
```

结果类 `EigenResult`、`QRResult`、`SVDResult`、`LeastSquaresResult`、`SparseSolveResult` 均支持属性访问；前四个支持序列解包。

### 2.2 稀疏矩阵与迭代求解器

`sparse_matrix`、`spmatmul`、`spsolve`、`to_sparse`、`to_dense`、`nnz`、`cg`、`bicgstab`、`gmres`。

```python
n = 200
rows, cols, vals = [], [], []
for i in range(n):
    rows.append(i); cols.append(i); vals.append(4.0)
    if i > 0:      rows.append(i); cols.append(i - 1); vals.append(-1.0)
    if i < n - 1:  rows.append(i); cols.append(i + 1); vals.append(-1.0)
S = pl.linalg.sparse_matrix(vals, rows, cols, (n, n))
b = np.arange(1.0, n + 1)
print(pl.linalg.nnz(S))
print(pl.linalg.spsolve(S, b).shape)          # solver='direct' | 'cg' | 'gmres' | 'bicgstab'
for fn in (pl.linalg.cg, pl.linalg.bicgstab, pl.linalg.gmres):
    r = fn(S, b)
    print(r.converged, r.residual)
print(pl.linalg.to_dense(pl.linalg.to_sparse(np.eye(3))).shape)
print(pl.linalg.spmatmul(S, S).shape)
```

奇异矩阵求解抛 `ConvergenceError`，维度不符与非有限值抛 `ValidationError`。

**0.7.0 迭代求解器契约**：

- `cg(A, b, *, tol=1e-10, maxiter=None)` 采用库内自带实现（不再直接透传 SciPy `cg` 的 `info`）：
  - 入口校验对称性：`max|A − Aᵀ| > 1e-10·max|A|` 直接抛 `ValidationError`；
  - 迭代中检测 `pᵀAp ≤ 0`：非正定或数值崩溃抛 `ConvergenceError`（附带迭代次数与真实残差）；
  - 收敛判据为真实残差 `‖b − Ax‖₂ ≤ tol·‖b‖₂`（递推残差达标后仍复核真实残差）；
  - `iterations` 为真实迭代次数，`residual` 为真实残差；`b` 为零向量时直接返回零解；多右端项抛 `ValidationError`。
- `gmres` / `bicgstab` 封装 SciPy，用回调统计真实迭代次数；收敛需 `info == 0` 且真实残差 `≤ tol·‖b‖₂·(1+1e-6)`。

---

## 3. ode — 通用微分方程

`solve(f, t_span, y0, method='rk45', *, t_eval=None, rtol=1e-6, atol=1e-9, max_step=inf)`、`euler(f, t_span, y0, n_steps)`、`rk4(f, t_span, y0, n_steps)` 均返回 `ODEResult(t, y, success, message, nfev)`。方法名大小写不敏感（`rk45` → SciPy `RK45`），同时支持 `rk23`、`dop853`、`radau`、`bdf`、`lsoda`。

```python
import numpy as np
import pylab_science as pl

f = lambda t, y: -0.3 * y                      # 指数衰减，解析解 e^{-0.3t}
res = pl.ode.solve(f, (0.0, 5.0), [1.0], method="rk45", rtol=1e-8, atol=1e-10)
print(res.y[-1, 0], np.exp(-1.5), res.success, res.nfev)
print(pl.ode.euler(f, (0.0, 5.0), [1.0], 500).y[-1, 0])
print(pl.ode.rk4(f, (0.0, 5.0), [1.0], 50).y[-1, 0])
```

> **形状约定（0.7.0 加粗提醒）**：`ODEResult.y` 的形状为 `(n_states, n_points)`，与 `scipy.integrate.solve_ivp` 一致，与 `scipy.integrate.odeint` 相反。取终值写 `res.y[:, -1]`，取第 `i` 个分量的整条轨迹写 `res.y[i, :]`；上例 `res.y[-1, 0]` 只是单状态单点的巧合可读写法，多状态体系请用前者。

---

## 4. calculus — 数值微积分

`derivative`、`second_derivative`、`gradient`、`integrate`、`integrate_values`、`dblquad`、`tplquad`、`monte_carlo_integrate`、`find_root`、`newton_root`、`interpolate`。

```python
import numpy as np
import pylab_science as pl

print(pl.calculus.derivative(np.sin, 0.0))                   # ≈ 1.0（中心差分）
print(pl.calculus.second_derivative(np.sin, 0.0))            # ≈ 0.0
x = np.linspace(0, np.pi, 101)
print(pl.calculus.gradient(np.sin(x), x, dx=1.0)[50])        # ≈ 1.0（edge_order=2）
print(pl.calculus.integrate(lambda t: t**2, 0.0, 1.0))       # ≈ 1/3（Simpson）
print(pl.calculus.integrate_values(np.sin(x), x))            # ≈ 2.0
print(pl.calculus.find_root(np.cos, 0.0, 3.0))               # ≈ π/2（Brent）
print(pl.calculus.newton_root(np.cos, 1.0))                  # ≈ π/2（Newton）
print(pl.calculus.interpolate(x, np.sin(x), [np.pi/4]))      # 三次样条插值
```

`integrate` 支持 `method='simpson' | 'trapezoid'`，`interpolate` 支持 `method='cubic' | 'linear'`。

### 4.1 多维积分与 Monte Carlo（0.7.0 新增）

- `dblquad(func, a, b, gfun, hfun, *, epsabs=1e-8, epsrel=1e-8) -> float`：`x ∈ [a, b]`，`y ∈ [gfun(x), hfun(x)]`，被积函数签名为 `func(y, x)`（与 SciPy 一致）；积分限可为常数或回调。
- `tplquad(func, a, b, gfun, hfun, qfun, rfun, *, epsabs=1e-8, epsrel=1e-8) -> float`：`x ∈ [a, b]`，`y ∈ [gfun(x), hfun(x)]`，`z ∈ [qfun(x, y), rfun(x, y)]`，被积函数签名为 `func(z, y, x)`。
- `monte_carlo_integrate(func, bounds, *, n=100_000, seed=None) -> MonteCarloResult(value, error, n, dim)`：`bounds` 为 `[(lo, hi), ...]`（一维可简写 `(lo, hi)`）；优先以向量化方式调用 `func(points)`（形状 `(k, dim)`），失败则逐点回退；`error = volume · sqrt(var / n)`（样本标准误）；固定 `seed` 可复现。`n` 必须为 `≥ 2` 的整数，否则抛 `ValidationError`。
- 数值警告（`IntegrationWarning`）、非有限积分结果统一转成 `ConvergenceError`；`epsabs` / `epsrel` 非法（非正或非有限）抛 `ValidationError`。

```python
import numpy as np
import pylab_science as pl

print(pl.calculus.dblquad(lambda y, x: x * y, 0, 1, 0, 1))                    # ≈ 0.25
print(pl.calculus.dblquad(lambda y, x: x * y, 0, 1, lambda x: 0, lambda x: x))  # 0.125（变上限）
print(pl.calculus.tplquad(lambda z, y, x: 1.0, 0, 1, 0, 1, 0, 1))             # 1.0
mc = pl.calculus.monte_carlo_integrate(lambda p: np.sin(p[0]), [(0.0, np.pi)], n=20000, seed=0)
print(mc.value, mc.error, mc.dim)                                             # ≈ 2.0078  0.00685  1
```

---

## 5. signal — 信号处理

### 5.1 FFT 与功率谱

`fft`、`ifft`、`rfft`、`irfft`、`fft2`、`ifft2`、`fftfreq`、`rfftfreq`、`fftshift`、`ifftshift`、`power_spectrum`、`next_fast_len`。

```python
import math
import pylab_science as pl

fs, n = 1000.0, 1000
y = [1.2 * math.cos(2 * math.pi * 5.0 * i / fs) + 0.3 * math.cos(2 * math.pi * 40.0 * i / fs) for i in range(n)]
ps = pl.signal.power_spectrum(y, fs=fs, window="hann")
top = int(np.argmax(ps.amplitude))
print(ps.frequencies[top], ps.amplitude[top])                 # 5.0 Hz，≈ 1.2
print(np.allclose(pl.signal.ifft(pl.signal.fft(y)).real, y)) # True
print(pl.signal.rfftfreq(n, d=1.0 / fs)[-1])                 # 500.0 Hz
print(pl.signal.fftshift(pl.signal.fftfreq(8)).tolist())
print(pl.signal.next_fast_len(1000), pl.signal.fft2(np.eye(4)).shape)
```

### 5.2 降噪

`moving_average`、`savgol_denoise`、`median_filter`、`lowpass_filter`。

```python
import numpy as np
import pylab_science as pl

t = np.linspace(0, 1, 500)
clean = np.sin(2 * np.pi * 3 * t)
noisy = clean + np.random.default_rng(0).normal(0, 0.15, t.size)
for denoise in (pl.signal.moving_average(noisy, 9),
                pl.signal.savgol_denoise(noisy, 11, 3),
                pl.signal.median_filter(noisy, 5),
                pl.signal.lowpass_filter(noisy, fs=500.0, cutoff=10.0)):
    print(np.corrcoef(clean, denoise)[0, 1])
```

---

## 6. structure — 分子几何

`Element`、`Formula`、`element_mass`、`molecular_weight`、`distance`、`angle`、`vector_angle`、`dihedral`、`center_of_mass`、`radius_of_gyration`、`kabsch_align`、`rmsd`。

```python
import pylab_science as pl

f = pl.structure.Formula("Ca(OH)2")
print(f.counts, f.molar_mass, f.mass_fraction("O"))
e = pl.structure.Element.from_symbol("Fe")
print(e.symbol, e.atomic_number, e.mass, pl.structure.element_mass("O"))
print(pl.structure.molecular_weight("Fe2(SO4)3"))

O, H1, H2 = [0, 0, 0], [0.757, 0.586, 0], [-0.757, 0.586, 0]
print(pl.structure.distance(O, H1))                        # 键长（Å）
print(pl.structure.angle(H1, O, H2))                       # 以中间点 O 为顶点的键角（度）
print(pl.structure.vector_angle(H1, O, H2))                # angle 的三参别名（以 O 为顶点）
print(pl.structure.dihedral([1, 0, 0], [0, 0, 0], [0, 1, 0], [0, 1, 1]))
coords = np.array([O, H1, H2]); masses = [15.999, 1.008, 1.008]
print(pl.structure.center_of_mass(coords, masses), pl.structure.radius_of_gyration(coords, masses))
R, aligned, _ = pl.structure.kabsch_align(coords, coords + np.array([1.0, 2.0, 3.0]))
print(pl.structure.rmsd(coords, coords + np.array([1.0, 2.0, 3.0])))
```

**角度语义**：`angle(a, b, c)`（及其三参别名 `vector_angle`）以中间点 `b` 为顶点，内部计算两向量 `a-b` 与 `c-b` 的夹角；如需苯环内部 C–C–C 键角 120°，应令顶点 `b` 为环上碳原子；以环心为顶点得到的中心角为 60°，两者并不矛盾。

---

## 7. thermo — 热力学

### 7.1 理想气体与真实气体

`ideal_gas_pressure`、`ideal_gas_volume`、`ideal_gas_density`、`compressibility_factor`、`van_der_waals_pressure`、`peng_robinson_pressure`、`van_der_waals_constants`、`reduced_properties`。

```python
import pylab_science as pl

print(pl.thermo.ideal_gas_pressure(1.0, 0.0244654, 298.15))
print(pl.thermo.ideal_gas_volume(1.0, pl.Quantity(1.0, "atm"), 298.15))
print(pl.thermo.compressibility_factor(pl.Quantity(1.0, "atm"), 0.0244654, 298.15))
print(pl.thermo.ideal_gas_density(pl.Quantity(1.0, "atm"), 0.02897, 298.15))
a, b = pl.thermo.van_der_waals_constants(304.1282, 7.3773e6)
print(pl.thermo.van_der_waals_pressure(1.0, 0.0244654, 298.15, a, b))
print(pl.thermo.peng_robinson_pressure(1.0, 0.0244654, 298.15, 304.1282, 7.3773e6, 0.22394))
print(pl.thermo.reduced_properties(320.0, 5.0e6, 304.1282, 7.3773e6))
```

### 7.2 热化学

`gibbs_energy`、`enthalpy_change`、`entropy_change`、`reaction_thermochemistry`、`equilibrium_constant_from_gibbs`、`register_species`。

```python
print(pl.thermo.gibbs_energy(-285.83e3, -163.2, 298.15))
print(pl.thermo.enthalpy_change(33.58, 298.15, 373.15))
print(pl.thermo.entropy_change(33.58, 298.15, 373.15))
res = pl.thermo.reaction_thermochemistry({"H2O(l)": 1.0, "H2(g)": -1.0, "O2(g)": -0.5}, 298.15)
print(res.delta_H, res.delta_S, res.delta_G, res.K, res.spontaneous)
print(pl.thermo.equilibrium_constant_from_gibbs(237.13e3, 298.15))  # ≈ 2.86e-42
pl.thermo.register_species("my_species", -120.5, 180.2)            # 写入标准热化学数据
```

### 7.3 相变与蒸气压

`antoine_vapor_pressure`、`boiling_point_antoine`、`antoine_metadata`、`clausius_clapeyron`。

```python
P_sat = pl.thermo.antoine_vapor_pressure("water", pl.Quantity(373.15, "K"))
print(f"{P_sat:.1f}")                             # 101336.5 Pa（≈ 1 atm）
print(pl.thermo.boiling_point_antoine("water", pl.Quantity(1.0, "atm")))
print(pl.thermo.antoine_metadata("water"))        # A/B/C 与标定温区
```

超出 Antoine 标定区间（如向 `ethanol` 传 78.35 K）抛 `ValidationError`；未收录物质抛 `DataNotFoundError`。

---

## 8. kinetics — 化学动力学

### 8.1 速率

`arrhenius_rate`、`arrhenius_fit`（支持 `return_quantity`）、`rate_of_reaction`、`integrated_rate_law`、`half_life`。

```python
Ts = [298.15, 318.15, 338.15]
ks = [pl.kinetics.arrhenius_rate(T, 1.0e10, 75_000.0) for T in Ts]
A_fit, Ea_fit, r2 = pl.kinetics.arrhenius_fit(Ts, ks)
A_fit, Ea_q, r2 = pl.kinetics.arrhenius_fit(Ts, ks, return_quantity=True)
print(Ea_fit, "J/mol", Ea_q.to("kJ/mol"))        # 契约固定 SI J/mol
print(pl.kinetics.rate_of_reaction(0.1, 0.2, 2))
print(pl.kinetics.integrated_rate_law(1.0, 0.2, 10.0, 1))
print(pl.kinetics.half_life(1.0, 0.2, 1), pl.kinetics.half_life(None, 0.2, 1))
```

### 8.2 反应器

`Reaction(name, stoichiometry, rate_constant, order=None, *, products=None)`、`ReactorResult`、`solve_reactor(species, reactions, y0, t_span, *, method='RK45', rtol=1e-6, atol=1e-9, n_points=100, max_step=None, max_steps=1_000_000, clip_negative=True)`。

速率口径为**反应进度速率** `r = k·∏ c_i^{n_i}`，物种变化率 `dc_i/dt = ν_i·r`。第 4 个位置参数是 `order`（级数）而非产物计量；产物写在 `stoichiometry` 或用 `products={"B": 1}` 关键字传入，误传会在构造期抛 `ValidationError`。无反应物的零级生成反应必须显式 `order={}`。

```python
r1 = pl.kinetics.Reaction("A->B", {"A": -1.0}, 0.2, products={"B": 1.0})
r2 = pl.kinetics.Reaction("2B->C", {"B": -2.0, "C": 1.0}, 0.05, order={"B": 2.0})
sol = pl.kinetics.solve_reactor(
    ["A", "B", "C"], [r1, r2], {"A": 1.0, "B": 0.0, "C": 0.0}, (0, 20),
    method="BDF", atol={"A": 1e-9, "B": 1e-11, "C": 1e-9}, n_points=200,
)
print(sol.concentrations["A"][-1], sol.success, sol.message)
print(sol.conserved_quantities, sol.invariant_drift)
```

`n_points` 仅控制输出网格密度，不控制积分精度（内部步长自适应，可用 `max_step` 限制）；`atol` 支持按物种字典以缓解量级悬殊体系的误差标尺问题；`max_steps` 超限抛 `ConvergenceError` 并建议使用 `BDF`/`LSODA`/`Radau`；`clip_negative=False` 可关闭负浓度截断做轨迹诊断（全负向量是截断右端的不动点，存在伪解风险）。

**守恒量判读（0.6.7–0.6.9）**：`conserved_quantities` 由计量矩阵左零空间经精确有理数高斯-约当消元得出，`invariant_drift` 为沿轨迹最大相对漂移（超 `1e-5` 抛告警）。若每个反应的计量列和 `Σ_i ν_i,j = 0`，则 `Σ_i c_i` 必为守恒量且必被检出；若列和存在非零项（如严格计量 `2B→C` 配 `ν_B=-2, ν_C=+1`），总摩尔不守恒，结果可能无线性守恒量，此时 `message` 显式告知「无计量线性守恒量（漂移检查不适用）」，`drift=0.0` 不代表检查已通过。

### 8.3 平衡与滴定

`reaction_quotient`、`solve_equilibrium`、`EquilibriumResult`、`titration_curve`、`TitrationResult`。

```python
Q = pl.kinetics.reaction_quotient({"A": 0.5, "B": 0.5}, {"A": -1.0, "B": 1.0})
eq = pl.kinetics.solve_equilibrium(4.0, {"A": -1.0, "B": 1.0}, {"A": 1.0, "B": 0.0})
print(eq.xi, eq.concentrations, eq.Q)
titr = pl.kinetics.titration_curve(1.8e-5, 0.1, 0.05, 0.1)
print(titr.equivalence_volume, titr.V_added, titr.pH)
```

---

## 9. spectroscopy — 光谱

### 9.1 线型与模拟

`gaussian`、`lorentzian`、`voigt`、`convolve_spectrum`、`simulate_spectrum`、`simulate_ir_peaks`、`nmr_multiplet`、`fit_peaks`。

```python
import numpy as np
import pylab_science as pl

x = np.linspace(1600.0, 1800.0, 1000)
print(pl.spectroscopy.gaussian(x, 1715.0, 20.0).max())
print(pl.spectroscopy.lorentzian(x, 1715.0, 20.0).max())
print(pl.spectroscopy.voigt(x, 1715.0, 20.0, gaussian_fraction=0.5).max())
print(pl.spectroscopy.convolve_spectrum(x, pl.spectroscopy.voigt(x, 1715.0, 20.0), 5.0).shape)
spec = pl.spectroscopy.simulate_spectrum([(3400, 1.0), (3320, 0.55)], x=np.linspace(2800, 3800, 800), fwhm=35)
print(spec.find_peaks())                                   # 自动识别双峰
ir = pl.spectroscopy.simulate_ir_peaks(["C=O(ketone)", "O-H(alcohol)"])
nmr = pl.spectroscopy.nmr_multiplet(7.2, [7.0], 1, (6.5, 7.9, 501))
fit = pl.spectroscopy.fit_peaks(ir, 2, shape="voigt", fwhm_guess=25.0)
print(fit.params, fit.r2)
```

### 9.2 光度与单位换算

`beer_lambert`、`absorbance_to_transmittance`、`transmittance_to_absorbance`、`wavenumber_to_wavelength`、`wavelength_to_energy`。后两者提供 `return_quantity=True`，返回 `Quantity(result, 'um')` / `Quantity(result, 'eV')`。

```python
A = pl.spectroscopy.beer_lambert(0.01, 1.0, 12000.0)
T = pl.spectroscopy.absorbance_to_transmittance(A)
print(pl.spectroscopy.transmittance_to_absorbance(T))               # 还原 A
print(pl.spectroscopy.wavenumber_to_wavelength(1715.0, return_quantity=True))
print(pl.spectroscopy.wavelength_to_energy(500.0, return_quantity=True))
```

---

## 10. data — 内置数据库

常量 `ELEMENTS`、`ANTOINE_COEFFICIENTS`、`STANDARD_THERMO`、`IR_GROUPS`；查询接口 `get_element`、`get_antoine`、`get_thermo`、`register_species`。

```python
print(len(pl.data.ELEMENTS), len(pl.data.ANTOINE_COEFFICIENTS), len(pl.data.STANDARD_THERMO), len(pl.data.IR_GROUPS))
print(pl.data.get_element("Fe"))        # (Z, mass, electronegativity, covalent_radius)
print(pl.data.get_antoine("water"))     # A/B/C 与温区
print(pl.data.get_thermo("H2O(l)"))     # (dHf_kJ, S_molar)
pl.data.register_species("custom", -120.5, 180.2)
```

---

## 11. io — 产物与数据

### 11.1 读写

`read_csv`、`read_json`、`write_csv`、`write_json`、`load_spectrum_csv`、`load_xyz`、`save_results_json`。

```python
import pylab_science as pl

rows = [{"t": 0.0, "c": 1.0}, {"t": 1.0, "c": 0.37}]
pl.io.write_csv("kinetics.csv", rows)
print(pl.io.read_csv("kinetics.csv"))
pl.io.write_json({"model": "first-order"}, "meta.json")
print(pl.io.read_json("meta.json"))
pl.io.write_csv("ir.csv", [{"wavenumber": 3390.0, "absorbance": 0.5},
                           {"wavenumber": 3400.0, "absorbance": 1.0}])
spec = pl.io.load_spectrum_csv("ir.csv", x_unit="cm^-1")
from pathlib import Path
Path("molecule.xyz").write_text("1\nwater\nO 0.0 0.0 0.0\n", encoding="utf-8")
symbols, coords = pl.io.load_xyz("molecule.xyz")
pl.io.save_results_json({"symbols": symbols}, "result.json")
```

### 11.2 产物管理

数据类 `Artifact`、`ArtifactBundle`、`ArtifactManifest`；函数 `classify_artifact`、`collect_artifacts`、`describe_file`、`export_bundle`、`validate_bundle`、`organize_outputs`、`sha256_file`、`plot_artifact_summary`、`plot_csv_series`、`plot_grade_overview`。

```python
from pathlib import Path
Path("outputs").mkdir(exist_ok=True)            # 模拟 Demo 产物目录
pl.io.write_csv("outputs/h2o_saturation.csv", [{"T": 300.0, "P": 3536.0}, {"T": 373.15, "P": 101325.0}])
pl.io.write_csv("outputs/h2o_validation_summary.csv", [{"metric": "p_sat", "grade": "A"}])
bundle = pl.io.export_bundle("outputs", "artifacts")
bundle.validate()
print(len(bundle.manifest.artifacts))
print(pl.io.sha256_file("outputs/h2o_saturation.csv"))
pl.io.plot_csv_series("artifacts/h2o/h2o_saturation.csv", log_y=True)
pl.io.plot_grade_overview("artifacts/h2o_validation/h2o_validation_summary.csv")
pl.io.plot_artifact_summary(bundle, "artifacts_overview.png")
```

同一套产物接口亦可通过兼容入口 `import pylib as pl` 使用。详见 [`ARTIFACTS.md`](ARTIFACTS.md)。

---

## 12. plotting — 作图

`plot_spectrum`、`plot_kinetics`、`plot_titration`、`plot_phase_curve`、`plot_reaction_energy`、`set_style`、`get_style`、`save_figure`。

```python
import numpy as np
import pylab_science as pl

pl.set_option("style", "publication")
ax1 = pl.plotting.plot_spectrum(spec, peak_labels=True)
ax2 = pl.plotting.plot_kinetics(sol, ["A", "B", "C"])
ax3 = pl.plotting.plot_titration(titr)
ax4 = pl.plotting.plot_phase_curve("water", np.linspace(275.15, 372.15, 50))
ax5 = pl.plotting.plot_reaction_energy(res)
print(pl.plotting.get_style())
pl.plotting.save_figure(ax1, "ir.png", dpi=300)
```

所有绘图函数返回 `matplotlib.axes.Axes`，不隐式调用 `plt.show()`；样式名可通过 `pl.plotting.STYLES` 查询。

---

## 13. adapters — 第三方桥接

`ChempyAdapter`、`PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`PymatgenAdapter`、`CanteraAdapter`、`find_backend_for_capability`，结果统一封装为 `AdapterResult(value, backend, capability, metadata)`。后端缺失时自动回退内置实现（或按 `require_backend` 抛出 `BackendNotFoundError`）。

```python
import pylab_science as pl

print(pl.adapters.find_backend_for_capability("elements"))
out = pl.adapters.PeriodicTableAdapter().compute("Fe")  # AdapterResult
print(out.value, out.backend, out.capability)
for cls in (pl.adapters.ChempyAdapter, pl.adapters.ThermoPropertyAdapter,
            pl.adapters.SmilesAdapter, pl.adapters.ASEAdapter,
            pl.adapters.PymatgenAdapter, pl.adapters.CanteraAdapter):
    print(cls.__name__)
```

---

## 14. research — 专题研究入口

`pylab.research` 下的 `h2o`、`h2o_validation`、`materials`、`substance_validation` 提供面向具体物质的研究模型（如 `h2o.study`、`saturation_pressure`、`liquid_properties`、`ionization`、`formation_thermodynamics`、`eos_comparison`、`ir_spectrum`）。本教程不单列专项研究章节；全部可运行案例（含 H₂O、乙醇、KCl、MnO₂ 与乙酸乙酯）统一归入 [Demo 演示](DEMOS.md)。

```python
import pylab_science as pl
print(pl.research.h2o.saturation_pressure(373.124).to("kPa"))  # ≈ 101.325 kPa
```

---

## 15. compat — 兼容层

`get_matplotlib_pylab()` 提供 `matplotlib.pylab` 的显式迁移入口，避免在库中隐式污染全局 `pylab` 命名空间。

```python
import pylab_science as pl
mpl_pylab = pl.compat.get_matplotlib_pylab()
```

---

## 16. cli — 命令行入口

安装后提供 `pylab-check` 与兼容别名 `pylib-check`，对应 `pylab_science.cli_main`：

```bash
pylab-check version     # 显示版本号
pylab-check backends    # 列出已注册后端状态与 extras 分组
pylab-check data        # 列出内置参考数据集规模
pylib-check version     # 与 pylab-check 完全一致
```

---

## 17. special — 特殊函数（0.7.0 新增）

`bessel_j(n, x)`、`bessel_y(n, x)`、`legendre_p(n, x, m=0)`、`hermite_h(n, x)`、`laguerre_l(n, x, alpha=0.0)`、`gamma(x)`、`beta(a, b)`、`erf(x)`、`erfc(x)`。全部委托 `scipy.special`，并在入口统一做定义域与参数校验：标量输入返回 `float`，数组输入返回 `ndarray`。

| 函数 | 数学定义 | 额外契约 / 异常 |
| --- | --- | --- |
| `bessel_j(n, x)` | 第一类 Bessel 函数 `J_n(x)` | `n` 为非负整数，否则 `ValidationError` |
| `bessel_y(n, x)` | 第二类 Bessel 函数 `Y_n(x)` | `n` 非负整数；要求 `x > 0`，否则 `ValidationError` |
| `legendre_p(n, x, m=0)` | 连带 Legendre 函数 `P_n^m(x)` | `n, m` 非负整数；`m > 0` 时要求 `m ≤ n` 且 `|x| ≤ 1` |
| `hermite_h(n, x)` | Hermite 多项式（物理学家约定） | `n` 非负整数 |
| `laguerre_l(n, x, alpha=0.0)` | 广义 Laguerre 多项式 `L_n^{(α)}(x)` | `n` 非负整数；`alpha > -1` |
| `gamma(x)` | Gamma 函数 | 非正整数极点、`±inf`、NaN 抛 `ValidationError`；结果溢出抛 `ValidationError` |
| `beta(a, b)` | Beta 函数 `B(a, b) = Γ(a)Γ(b)/Γ(a+b)` | 要求 `a > 0, b > 0` |
| `erf(x)` / `erfc(x)` | 误差函数 / 互补误差函数 | 输入有限，否则 `ValidationError` |

```python
import numpy as np
import pylab_science as pl

print(pl.special.bessel_j(0, 1.0), pl.special.bessel_y(0, 1.0))   # 0.76519769  0.08825696
print(pl.special.legendre_p(2, 0.5), pl.special.legendre_p(1, np.array([-1.0, 0.0, 1.0])))
print(pl.special.hermite_h(3, 1.0), pl.special.laguerre_l(2, 1.0))  # -4.0  -0.5
print(pl.special.gamma(0.5), pl.special.beta(2, 3))                 # 1.77245385  0.08333333
print(pl.special.erf(1.0), pl.special.erfc(1.0))                    # 0.84270079  0.15729921
pl.special.bessel_y(0, -1.0)   # ValidationError: x 必须 > 0
pl.special.gamma(-2.0)         # ValidationError: 非正整数极点
```

---

## 18. optimize — 最优化与拟合（0.7.0 新增）

- `minimize(fun, x0, *, method="bfgs", jac=None, tol=1e-8, maxiter=None) -> OptimizeResult`：`method` 支持 `"bfgs"`、`"nelder-mead"`（别名 `"simplex"`）；`jac` 可显式给出梯度。BFGS 因机器精度报 `precision loss` 时，若返回点梯度无穷范数 `≤ max(10·tol, 1e-12)·max(1, |fun|)` 视为收敛；其余未收敛情形抛 `ConvergenceError`。
- `curve_fit(f, xdata, ydata, p0=None, *, sigma=None, maxfev=None) -> CurveFitResult`：基于 SciPy `curve_fit`（`absolute_sigma=False` 口径）做非线性最小二乘；`p0=None` 时用函数签名推断参数个数（默认全 1 初值）；参数个数多于数据点数抛 `ValidationError`；协方差非有限（参数不可辨识）抛 `ConvergenceError`；支持 `params, cov = curve_fit(...)` 解包。
- `leastsq(func, x0, *, jac=None, tol=1e-8, maxiter=None) -> OptimizeResult`：最小化残差平方和 `0.5·Σrᵢ²`；`fun` 为 cost 口径，`residual` 保存残差向量。

```python
import numpy as np
import pylab_science as pl

res = pl.optimize.minimize(lambda v: (v[0] - 1) ** 2 + (v[1] + 2) ** 2, [0.0, 0.0])
print(res.x, res.fun, res.success, res.nit)                       # ≈ [1, -2]  ~0  True

xs = np.linspace(0.0, 4.0, 9)
ys = 2.0 * np.exp(-0.5 * xs) + 0.02 * np.array([1, -1, 1, 1, -1, 1, -1, -1, 1])
fit = pl.optimize.curve_fit(lambda x, a, k: a * np.exp(-k * x), xs, ys)
print(fit.params, fit.stderr, fit.r2)                             # [2.01159 0.50275] [0.01809 0.00802] 0.9988
params, cov = fit                                                # 支持序列解包

ls = pl.optimize.leastsq(lambda v: [v[0] - 1.0, 2 * v[1] - 4.0], [0.0, 0.0])
print(ls.x, ls.fun, ls.success)                                   # ≈ [1, 2]  ~0  True
```

结果对象（不可变，`__slots__`）：

- `OptimizeResult(x, fun, success, message, nit, nfev, jac=None, residual=None)`
- `CurveFitResult(params, cov, stderr, residuals, r2, success, message, nfev)`：`r2 = 1 − ss_res / ss_tot`。

---

## 19. pde — 偏微分方程有限差分（0.7.0 新增）

一维热传导方程 `∂u/∂t = α ∂²u/∂x²` 与波动方程 `∂²u/∂t² = c² ∂²u/∂x²` 的有限差分求解器，空间网格要求均匀递增。

- `heat_equation(u0, x, t_span, alpha, *, n_t=100, bc_left=None, bc_right=None, method="crank-nicolson") -> PDEResult`：`method` 支持 `"crank-nicolson"`（简写 `"cn"`，无条件稳定）与 `"explicit"`（要求 `r = α·dt/dx² ≤ 0.5`，否则 `ValidationError`）。
- `wave_equation(u0, v0, x, t_span, c, *, n_t=100, bc_left=None, bc_right=None, method="explicit") -> PDEResult`：`method` 支持 `"explicit"`（蛙跳格式，要求 Courant 数 `c·dt/dx ≤ 1`）与 `"crank-nicolson"`；首层由 Taylor 展开 `u¹ = u⁰ + dt·v⁰ + ½·ν²·L u⁰` 生成。
- 边界条件 `bc_left` / `bc_right` 统一写法：
  - `None` → 齐次 Dirichlet `u = 0`；
  - 常数 → 常数 Dirichlet；
  - 回调 `f(t)` → 时变 Dirichlet；
  - `("dirichlet", 值或回调)` → 显式 Dirichlet；
  - `("neumann", 值或回调)` → Neumann `∂u/∂x = g(t)`（内部用虚节点消元，保持二阶精度）。
- 返回 `PDEResult(x, t, u, method, message)`，其中 `u` 形状为 `(n_t + 1, n_x)`，`u[n, j] = u(x[j], t[n])`；取末时刻写 `res.u[-1, :]`。三对角方程组由 `scipy.linalg.solve_banded` 求解。

```python
import numpy as np
import pylab_science as pl

x = np.linspace(0.0, np.pi, 21)
heat = pl.pde.heat_equation(np.sin(x), x, (0.0, 0.1), alpha=0.1, n_t=20)
print(heat.u.shape, heat.method, heat.u[-1, 10])       # (21, 21) crank-nicolson 0.99007017...
print(np.exp(-0.1 * 0.1) * np.sin(np.pi * 0.5))        # 解析解 0.99005002...（误差 ~2e-5）

x2 = np.linspace(0.0, 1.0, 21)
steady = pl.pde.heat_equation(np.zeros_like(x2), x2, (0.0, 0.1), 0.1,
                              n_t=20, bc_left=lambda t: 1.0, bc_right=0.0)
print(steady.u[-1, 0], steady.u[-1, -1])               # 1.0 0.0（时变 Dirichlet 边界生效）

wave = pl.pde.wave_equation(np.sin(np.pi * x2), np.zeros_like(x2), x2, (0.0, 0.2), c=1.0,
                            n_t=40, method="crank-nicolson")
print(wave.u[-1, 10])                                  # ≈ 0.8094（解析解 sin(π/2)·cos(0.2π) ≈ 0.8090）
```

边界语法示例：`bc_left=("neumann", 0.0)`（绝热 / 自由端）、`bc_right=("dirichlet", lambda t: np.sin(t))`（周期驱动）。输入校验：非均匀或递减的空间网格、`u0` / `v0` 与 `x` 不等长、反向时间区间、`alpha ≤ 0`、`c ≤ 0`、`n_t < 1`、网格过小（`n_x < 3`）均抛 `ValidationError`。

---

## 20. materials — 晶体材料（0.8.0 新增）

`Lattice` 用六个晶格参数（a、b、c，α、β、γ）描述三维晶格，`Structure` 由晶格 + 物种列表 + 分数坐标组成晶体结构；`xrd_pattern` 按 Bragg 条件模拟粉末衍射峰位。

```python
import numpy as np
import pylab_science as pl

lat = pl.materials.Lattice.cubic(4.21)                     # 立方晶格 a = b = c = 4.21 Å
mgo = pl.materials.Structure(lat, ["Mg", "O", "Mg", "O"],   # 结构 = 晶格 + 物种 + 分数坐标
                             [[0, 0, 0], [0.5, 0, 0], [0.5, 0.5, 0.5], [0, 0.5, 0.5]])
print(mgo.formula(), f"{mgo.density:.3f}", f"{mgo.volume:.3f}")   # MgO 1.794 74.618
print(f"{lat.d_hkl(2, 0, 0):.4f}")                          # d(200) = 2.1050 Å
print(f"{mgo.distance(0, 1):.4f}")                          # 最小镜像 Mg–O = 2.1050 Å
print(mgo.neighbors(0, 2.5))                                # 截断半径内近邻 (索引, 元素, 距离)

mgo.to("MgO.cif")                                           # 导出 CIF（P1 设置）
mgo2 = pl.materials.Structure.from_file("MgO.cif")          # 读回
assert np.allclose(mgo2.frac_coords, mgo.frac_coords, atol=1e-6)

xrd = pl.materials.xrd_pattern(mgo, two_theta_range=(10, 90))   # CuKa 默认波长 1.5406 Å
for tt, inten, hkl in xrd.peak_table()[:3]:                  # 按强度降序峰表
    print(f"2theta={tt:.2f}  I={inten:.1f}  {hkl}")
```

> **近似声明（加粗）**：`xrd_pattern` 的峰位由 Bragg 条件精确给出，强度按 |F|²·Lorentz-偏振近似（散射因子取原子序数、逐等价晶面求和），**仅适用于峰位判定与教学演示，不适用于定量精修**（未含 Debye-Waller 因子、择优取向与实际散射因子表）。

`Lattice` 另提供 `tetragonal` / `orthorhombic` / `hexagonal` 快捷构造、`from_parameters` 六参数构造、`reciprocal` 倒晶格与 `matrix` 基矢矩阵；退化夹角（线性相关）与负晶格常数在构造期抛 `ValidationError`。`Structure` 分数坐标自动折叠到 [0, 1)，`select`-式过滤请用 `composition()` / `formula()`。

## 21. echem — 电化学（0.8.0 新增）

等效电路用字符串描述：串联用 `-`，并联组写 `p(元件,元件)`（组内用逗号）；元件 `R`（电阻）、`C`（电容）、`CPE`（常相位元件，参数 Q 与 alpha）、`W`（半无限 Warburg）。

```python
import numpy as np
import pylab_science as pl

# EIS：先按真值合成谱，再从偏移初值拟合回来
f = np.logspace(-2, 4, 60)                                   # 频率 0.01 Hz ~ 10 kHz
Z = pl.echem.simulate_eis(f, "R_0-p(R_1,C_1)-W_1", [0.01, 0.005, 0.1, 0.005])
fit = pl.echem.fit_eis(f, Z, "R_0-p(R_1,C_1)-W_1", [0.02, 0.01, 0.05, 0.01])
print(np.round(fit.params, 5), f"chi2={fit.chi_square:.2e}")  # [0.01 0.005 0.1 0.005] 3.98e-34
print(fit.param_names)                                       # ('r_0', 'r_1', 'c_1', 'w_1')
Z_pred = fit.predict(f)                                      # 用拟合参数重构阻抗

# 电池循环分析：库仑效率、保持率、衰减率
cyc = pl.echem.cycle_analysis([1.0, 1.02, 1.04, 1.03],       # 充电容量
                              [0.99, 1.00, 1.01, 0.95])      # 放电容量
print(np.round(cyc.coulombic_efficiency, 2),                  # [99. 98.04 97.12 92.23]
      f"fade={cyc.fade_rate_per_cycle:.3f}%/cycle",           # 平均每循环衰减
      f"mean_ce={cyc.mean_ce:.2f}%")                          # 96.60%

# 微分容量 dQ/dV 与基线校正
v = np.linspace(3.0, 4.5, 100)
q = 0.5 * np.log(v - 2.9) + 0.01 * np.sin(50 * v)
vv, dd = pl.echem.dqdv(v, q, window=7)                       # 返回 (V 中点, 平滑 dQ/dV)
y = np.sin(np.linspace(0, 10, 200)) + np.linspace(0, 3, 200)  # 峰 + 漂移
baseline, corrected = pl.echem.baseline_als(y, lam=1e6, p=0.01)  # AsLS
_baseline2, corrected2 = pl.echem.baseline_arpls(y, lam=1e6)     # arPLS 自适应
```

`fit_eis` 收敛失败抛 `ConvergenceError`；CPE 的 alpha 必须在 (0, 1]；`cycle_analysis` 检测到库仑效率 > 110% 时抛 `ValidationError`（提示充放电容量可能颠倒）。基线校正适用于 CV、拉曼、XRD、FTIR 等一维谱线。

## 22. econometrics — 计量经济学（0.8.0 新增）

公式语法与 R/statsmodels 一致：`y ~ x1 + x2`（默认含截距），`I(x**2)` 原样数学表达式，`np.log(x)` 函数变换，`- 1` 或 `0 +` 去截距；数据支持 dict 或 pandas DataFrame。

```python
import numpy as np
import pylab_science as pl

rng = np.random.default_rng(0)
n = 200
edu, abil = rng.normal(12, 2, n), rng.normal(0, 1, n)
wage = 5 + 0.8 * edu + 2.0 * abil + rng.normal(0, 1, n)
d = {"wage": wage, "edu": edu, "abil": abil, "exp": rng.uniform(0.5, 10.0, n)}

res = pl.econometrics.ols("wage ~ edu + abil + I(edu**2)", d, cov_type="HC3")
print(res.names)                                             # ('Intercept', 'edu', 'abil', 'I(edu**2)')
print(np.round(res.params, 3), np.round(res.pvalues, 4))     # 系数与 p 值
print(res.summary())                                         # R 风格文本回归表

# 工具变量 2SLS：能力不可观测且与教育相关时，用 [内生 ~ 工具] 方括号语法
rng = np.random.default_rng(2)
n = 500
abil, dist = rng.normal(0, 1, n), rng.normal(0, 1, n)
edu = 12 + 0.5 * abil - 1.2 * dist + rng.normal(0, 1.0, n)   # 教育内生
wage = 5 + 0.8 * edu + 2.0 * abil + rng.normal(0, 1, n)
biased = pl.econometrics.ols("wage ~ edu", {"wage": wage, "edu": edu})
iv = pl.econometrics.iv_2sls("wage ~ [edu ~ dist]", {"wage": wage, "edu": edu, "dist": dist})
print(round(float(biased.params[1]), 3), "->", round(float(iv.params[1]), 3))   # 1.185 -> 0.81（真值 0.8）

# 面板固定效应：按实体组内去均值消除个体效应
ent = np.repeat(np.arange(20), 5)                            # 20 个个体 × 5 期
x = rng.normal(0, 1, 100)
alpha = np.repeat(rng.normal(0, 2, 20), 5)                   # 个体固定效应（不可观测）
y = 3 + 1.5 * x + alpha + rng.normal(0, 0.5, 100)
fe = pl.econometrics.panel_fe("y ~ x", {"y": y, "x": x}, entity=ent)
print("FE x =", round(float(fe.params[0]), 3), "R2w =", round(fe.r2_within, 3))  # ≈1.5
```

`cov_type` 支持 `"nonrobust"` 与 `"HC0"`–`"HC3"`（异方差稳健，HC1 为 HC0 的自由度缩放，HC2/HC3 用杠杆值修正）；`iv_2sls` 默认 `robust=True`，工具数不足时抛 `ValidationError`（不可识别）；`panel_fe` 可传 `time=` 加入时间固定效应，自由度扣除实体个数。公式求值在受限内建白名单下进行（不含 `__import__`/`eval`/`exec`），结果含 NaN（如对负数取对数）时抛 `ValidationError`。**注意：因果推断的前沿方法（异质性稳健 DID、合成控制增强等）本包未覆盖，需 R/Stata 或 rpy2。**

## 23. structbio — 结构生物学（0.8.0 新增）

`parse_pdb` 按 PDB 列格式解析 ATOM/HETATM 记录（多 MODEL 文件取第一帧）；`Trajectory` 解析多 MODEL 轨迹并做 RMSD / 回旋半径序列分析。

```python
import numpy as np
import pylab_science as pl

pdb_text = """
ATOM      1  N   ALA A   1       1.000   1.000   1.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.500   1.000   1.000  1.00 20.00           C
ATOM      3  CA  GLY A   2       4.000   1.000   1.000  1.00 22.00           C
ATOM      4  CA  SER A   3       7.000   1.000   1.000  1.00 24.00           C
ATOM      5  CA  LYS B   4       7.000   5.000   1.000  1.00 26.00           C
HETATM    6  O   HOH A  99      10.000  10.000  10.000  1.00 30.00           O
END
"""
st = pl.structbio.parse_pdb(pdb_text)                        # 也接受文件路径
print(len(st), len(st.residues()))                           # 6 原子、5 残基（含 HOH）
ca = st.select(name="CA")                                    # 按原子名选择
print(st.ca_coords().shape)                                  # (4, 3) Cα 坐标
print(f"{st.distance(0, 1):.3f}")                            # 0.500 Å
print(len(st.contacts(cutoff=4.5, chains=("A", "B"))))       # 链间界面接触对

# 轨迹分析：多 MODEL 帧的 RMSD 与回旋半径序列
rng = np.random.default_rng(4)
base = rng.normal(0, 1, (10, 3))
traj = pl.structbio.Trajectory([base,
                                base + rng.normal(0, 0.05, (10, 3)),
                                base + rng.normal(0, 0.20, (10, 3))])
print(np.round(traj.rmsd_series(), 4))                       # [0. 0.0615 0.3674] 首帧参考
print(np.round(traj.radius_of_gyration_series(), 4))         # 各帧回旋半径
rmsd2 = traj.rmsd_series(reference="average")                # 平均构象参考
sub = traj.rmsd_series(selection=[0, 2, 4])                  # 原子子集

# 刚体叠合：返回 (rmsd, 旋转矩阵, 平移向量)
r, rot, trans = pl.structbio.superpose_rmsd(base, base @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]]).T + 2.0)
print(f"{r:.2e}")                                            # 1.07e-15（刚体变换 RMSD = 0）
```

`parse_pdb` 无原子记录或坐标非法抛 `ValidationError`；选择无匹配时给出完整条件摘要的错误；`Trajectory` 各帧原子数必须一致。`superpose_rmsd` 内部复用 `structure.geometry.kabsch_align`（Kabsch 算法 + 手性修正），返回的平移已含质心修正，可直接用 `P @ rot.T + trans` 复现叠合。

## 24. sysbio — 系统生物学（0.8.0 新增）

`MetabolicModel` 用化学计量矩阵 S（行 = 代谢物，列 = 反应）描述代谢网络；`fba` 在稳态约束 S·v = 0 与通量界内最大化目标反应（HiGHS 线性规划）。

```python
import pylab_science as pl

model = pl.sysbio.MetabolicModel(
    ["A", "B", "X"],                                         # 代谢物
    {"EX_A": {"stoich": {"A": -1}, "lb": -10, "ub": 0},      # 底物摄取（负通量 = 摄取）
     "v1": {"stoich": {"A": -1, "B": 1}},                    # A → B
     "BIOMASS": {"stoich": {"B": -1, "X": 1}},               # B → 生物质 X
     "EX_X": {"stoich": {"X": -1}, "lb": 0}})                # 产物分泌

sol = pl.sysbio.fba(model, "BIOMASS")                        # 最大化生长
print(sol.objective_value)                                   # 10.0（受 EX_A 下界限制）
print(sol.flux_table())                                      # {反应名: 通量}
print(sol.flux("v1"), sol.flux("EX_A"))                      # 10.0 -10.0
print(sol.active_reactions)                                  # 通量非零的反应

ko = pl.sysbio.knockout(model, "v1", "BIOMASS")              # 敲除 v1
print(ko.objective_value)                                    # 0.0（致死表型）

fv = pl.sysbio.flux_variability(model, "BIOMASS", fraction=0.9)   # 90% 最优生长约束下的通量范围
print({k: (round(lo, 2), round(hi, 2)) for k, (lo, hi) in fv.items()})
```

反应定义中底物系数为负、产物为正；`lb`/`ub` 缺省为 0/1000（cobrapy 惯例）。LP 不可行（强制失衡）抛 `ConvergenceError`；`with_bounds` 返回修改界后的新模型（原模型不可变）。`flux_variability` 的 `fraction` 必须在 (0, 1] 内，`direction="min"` 时阈值语义为目标通量 ≤ optimum + (1−fraction)·|optimum|。

## 25. 综合案例：乙酸乙酯皂化反应

```python
import pylab_science as pl

T = pl.Quantity(298.15, "K")
assert T.to("degC").magnitude == pl.core.convert(298.15, "K", "degC")
for formula in ["CH3COOC2H5", "NaOH", "CH3COONa", "C2H5OH"]:
    print(formula, pl.structure.molecular_weight(formula))

k2, c0 = 0.110, 0.05  # L/(mol·s), mol/L
print("60 s 后浓度:", pl.kinetics.integrated_rate_law(c0, k2, 60.0, 2))

rxn = pl.kinetics.Reaction("A+B->C+D", {"A": -1.0, "B": -1.0, "C": 1.0, "D": 1.0}, k2)
sol = pl.kinetics.solve_reactor(
    ["A", "B", "C", "D"], [rxn], {"A": c0, "B": c0, "C": 0.0, "D": 0.0}, (0, 120)
)
ax = pl.plotting.plot_kinetics(sol, ["A", "B", "C", "D"])
pl.plotting.save_figure(ax, "saponification.png", dpi=200)
print(sol.conserved_quantities, sol.invariant_drift)
```

更多开箱即用的四段式与专题演示见 [`docs/DEMOS.md`](DEMOS.md) 与 [`examples/`](../examples/)。
