# API 参考手册

> 项目：`pylab-science` 0.7.0 ｜ 作者：莫谨豪 ｜ 许可证：MIT

本文列出全部 19 个子包（含 0.7.0 新增的 `special`、`optimize`、`pde` 与 `core.uncertainty`）的公开 API 签名、参数语义、返回值与异常。除非特别说明：

- 纯数值输入按 SI 单位解释（温度 `K`、压强 `Pa`、体积 `m^3`、能量 `J`、浓度 `mol/L`）；
- 传入 `Quantity` 时自动执行量纲校验与单位换算；
- 所有参数非法、非有限数值或数据缺失均抛出 `PylabError` 的对应子类。

## 顶层导出

```python
import pylab_science as pl
```

`__all__`：`__version__`、`adapters`、`calculus`、`cli`、`compat`、`core`、`data`、`io`、`kinetics`、`linalg`、`ode`、`optimize`、`pde`、`plotting`、`research`、`signal`、`special`、`spectroscopy`、`structure`、`thermo`、`PylabError`、`ValidationError`、`DimensionalityError`、`BackendNotFoundError`、`ConvergenceError`、`DataNotFoundError`、`Quantity`、`Uncertainty`、`set_option`、`option_context`、`exp_uncertainty`、`log_uncertainty`。

---

## 1. `core` — 核心层

### 1.1 异常类（`core.exceptions`）

| 异常 | 继承 | 触发条件 |
| --- | --- | --- |
| `PylabError(Exception)` | `Exception` | 所有库异常的基类 |
| `ValidationError` | `PylabError` | 参数类型/范围/格式非法、空数组、NaN/Inf、文件解析失败 |
| `DimensionalityError` | `PylabError` | 单位未知、单位换算量纲不兼容、Quantity 加减量纲不一致 |
| `BackendNotFoundError` | `PylabError` | 可选后端未安装、未注册或自动探测关闭 |
| `ConvergenceError` | `PylabError` | 谱峰拟合、ODE 积分或平衡求根未收敛 |
| `DataNotFoundError` | `PylabError` | 元素、物质、Antoine 系数或热化学数据不存在 |

### 1.2 物理常数（`core.constants`）

| 常数 | 含义 | 单位 |
| --- | --- | --- |
| `R` | 摩尔气体常数 | J/(mol·K) |
| `N_A` | 阿伏伽德罗常数 | 1/mol |
| `k_B` | 玻尔兹曼常数 | J/K |
| `h`、`hbar` | 普朗克常数与约化普朗克常数 | J·s |
| `c` | 真空光速 | m/s |
| `e` | 基本电荷 | C |
| `F` | 法拉第常数 | C/mol |
| `u` | 原子质量单位 | kg |
| `g0` | 标准重力加速度 | m/s² |
| `epsilon_0`、`mu_0` | 真空介电常数与磁导率 | — |
| `sigma` | 斯特藩-玻尔兹曼常数 | W/(m²·K⁴) |
| `atm`、`bar`、`mmHg`、`torr` | 压强换算因子 | Pa |
| `CAL_TO_J`、`KCAL_TO_J`、`EV_TO_J`、`CM1_TO_J`、`AMU_TO_KG` | 单位换算因子 | — |

### 1.3 单位与量纲（`core.units`）

| API | 签名 | 返回 | 主要异常 |
| --- | --- | --- | --- |
| `Quantity` | `Quantity(magnitude, unit)` | 带单位物理量数据类 | `DimensionalityError`、`ValidationError` |
| `convert` | `convert(value, src: str, dst: str)` | float 或 ndarray | `DimensionalityError` |
| `dimensionality` | `dimensionality(unit: str)` | `tuple[int, ...]`（m, kg, s, K, mol, A） | `DimensionalityError` |
| `to_si_value` | `to_si_value(value, expected_unit: str \| None = None)` | 数值或 ndarray | `DimensionalityError` |
| `use_pint` | `use_pint(enabled: bool = True)` | `pint.UnitRegistry` 或 `None` | `BackendNotFoundError` |
| `unit_registry` | `unit_registry()` | `dict[str, tuple[int, ...]]` 副本 | — |

`to_si_value` 同时从 `pylab.core` 顶层导出（`pl.core.to_si_value`）。内置单位表包含长度 `pm`（皮米）与无量纲 `ppm`（百万分之一），可直接用于 `Quantity(786.5, "pm")` 等写法；频率 `Hz/kHz/MHz/GHz` 与时间 `s/ms/us/ns/min/h/day` 均已收录，可直接用于 `Quantity(1.0, "ms")`、`Quantity(1.0, "kHz")`。

`Quantity` 成员：

| 成员 | 说明 |
| --- | --- |
| `.magnitude`、`.unit`、`.dim`、`.shape` | 数值、单位符号、量纲向量、数组形状 |
| `.to(unit)`、`.to_si()` | 换算到指定单位 / SI 基准单位，返回新对象 |
| `.from_string(text)` | 类方法，解析 `"298.15 K"`、`"1.5 bar"` 等字符串 |
| `+`、`-` | 同量纲相加减，先换算至左侧单位，量纲不符抛 `DimensionalityError` |
| `*`、`/`、`**` | 与标量或 Quantity 组合量纲，动态注册复合单位 |
| `__format__(spec)` | 按数字格式输出并附单位，如 `f"{P:.2f}"` |

### 1.4 参数校验（`core.validate`）

| API | 签名 | 说明 |
| --- | --- | --- |
| `as_array` | `as_array(value, name="value", *, unit=None, ndim=None)` | 转为有限 `float64` 数组，必要时按 `unit` 换算到 SI |
| `as_float` | `as_float(value, name="value", *, unit=None)` | 单元素输入转为有限 float |
| `require_positive` | `require_positive(value, name="value", *, unit=None)` | 严格大于 0 |
| `require_nonnegative` | `require_nonnegative(value, name="value", *, unit=None)` | 大于等于 0 |
| `require_temperature` | `require_temperature(T, name="T")` | 绝对温度 > 0 K，支持 Quantity、数值、带单位字符串 |

### 1.5 配置（`core.config`）

| API | 签名 | 说明 |
| --- | --- | --- |
| `PylabConfig` | 不可变配置对象 | 字段：`style`、`precision`、`strict_units`、`auto_backend`、`cache_size`、`random_seed`、`log_level`、`extras` |
| `get_config` | `get_config()` | 返回当前配置快照 |
| `set_option` | `set_option(key: str, value: Any)` | 设置全局选项，未知键抛 `KeyError` |
| `register_option` | `register_option(key: str, default: Any = None)` | 注册自定义配置项 |
| `reset_config` | `reset_config()` | 恢复默认配置 |
| `option_context` | `option_context(**kwargs)` | 上下文临时覆盖，退出自动恢复 |

顶层别名：`pl.set_option`、`pl.option_context`。

### 1.6 后端注册表（`core.registry`）

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `BackendSpec` | `(name, import_name, extra, capabilities, loader)` | 后端声明数据类 |
| `BackendStatus` | `(name, available, loaded, extra, capabilities)` | 后端状态快照数据类 |
| `BACKENDS` | `dict[str, BackendSpec]` | 全局注册表 |
| `register_backend` | `(name, import_name, extra, capabilities, loader=None)` | 注册新后端 |
| `get_backend` | `get_backend(name: str)` | 惰性加载模块；缺失抛 `BackendNotFoundError` |
| `is_available` | `is_available(name: str) -> bool` | 不抛异常的可导入性检查 |
| `require_backend` | `require_backend(name: str, *, feature=None)` | 要求 `auto_backend=True` 并返回模块 |
| `available_backends` | `available_backends()` | `dict[str, BackendStatus]` |

### 1.7 不确定度传播（`core.uncertainty`）

带单位的数值 ± 标准不确定度，一阶高斯传播；顶层导出 `pl.Uncertainty`、`pl.exp_uncertainty`、`pl.log_uncertainty`。

| API | 签名 | 返回 / 说明 |
| --- | --- | --- |
| `Uncertainty` | `Uncertainty(value, sigma=0.0, unit="1")` | 不可变 dataclass（frozen）；校验 `value`/`sigma` 有限、`sigma ≥ 0`、单位存在（未知单位抛 `DimensionalityError`） |
| 属性 | `.value`、`.sigma`、`.unit`、`.dim`、`.relative` | `.relative = sigma / abs(value)`；零中心值且 `sigma > 0` 时为 `inf` |
| `.to(unit)` | `u.to(unit)` | 线性换算，`sigma` 同比例缩放；温度偏移不改变 `sigma` |
| `.sqrt()` | `u.sqrt()` | 仅允许无量纲且 `value > 0`，`sqrt(value) ± sigma/(2·sqrt(value))` |
| `+`、`-` | 同量纲 | `sigma = hypot(sigma1, sigma2)`；量纲不符抛 `DimensionalityError` |
| `*`、`/`、`**` | 乘法 / 除法 / 整数次幂 | 一阶偏导合成；`** n` 为 `|n|·value^(n-1)·sigma`；`n` 须为整数 |
| `-u`、`+u`、`abs(u)`、`float(u)`、`format(u, spec)`、`str(u)` | — | 取负 / 取正 / 绝对值 / 中心值转 float / 格式化输出（如 `"5.000e+00 ± 2.915e-01 m/s"`） |
| 与 `Quantity` / 纯数值互操作 | 标量 `Quantity` 视为零不确定度；纯数值按无量纲 | 量纲不符抛 `DimensionalityError` |
| `exp_uncertainty` | `exp_uncertainty(u: Uncertainty) -> Uncertainty` | 要求无量纲；`exp(value) ± exp(value)·sigma`（相对不确定度不变） |
| `log_uncertainty` | `log_uncertainty(u: Uncertainty) -> Uncertainty` | 要求无量纲且 `value > 0`；`ln(value) ± sigma/|value|` |

---

## 2. `thermo` — 热力学与物性

### 2.1 状态方程（`thermo.gas`）

| API | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `ideal_gas_pressure` | `ideal_gas_pressure(n, V, T)` | `Pa` | `ValidationError`、`DimensionalityError` |
| `ideal_gas_volume` | `ideal_gas_volume(n, P, T)` | `m^3` | 同上 |
| `compressibility_factor` | `compressibility_factor(P, V_m, T)` | 无量纲 `Z` | 同上 |
| `van_der_waals_pressure` | `van_der_waals_pressure(n, V, T, a, b)` | `Pa` | 同上（含 `V <= n b` 保护） |
| `peng_robinson_pressure` | `peng_robinson_pressure(n, V, T, Tc, Pc, omega=0.0)` | `Pa` | 同上 |

### 2.2 热化学（`thermo.thermochemistry`）

| API | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `gibbs_energy` | `gibbs_energy(H, S, T)` | `J/mol` | `ValidationError` |
| `enthalpy_change` | `enthalpy_change(Cp, T1, T2)` | `J/mol`（`∫Cp dT`） | 同上 |
| `entropy_change` | `entropy_change(Cp, T1, T2)` | `J/(mol·K)`（`∫Cp/T dT`） | 同上 |
| `equilibrium_constant_from_gibbs` | `equilibrium_constant_from_gibbs(delta_G, T)` | 无量纲 `K` | 同上 |
| `reaction_thermochemistry` | `reaction_thermochemistry(stoich, T=298.15, *, Hf=None, S=None)` | `ReactionResult` | `DataNotFoundError`、`ValidationError` |
| `clausius_clapeyron` | `clausius_clapeyron(P1, P2, T1, T2)` | 相变焓 `J/mol`（两点法，无插值参数） | `ValidationError`（`T1 == T2` 等） |

`ReactionResult` 字段：

| 字段 | 单位 | 说明 |
| --- | --- | --- |
| `delta_H` | **J/mol**（SI） | 标准反应焓；不是 kJ/mol |
| `delta_G` | **J/mol**（SI） | 标准反应 Gibbs 能；不是 kJ/mol |
| `delta_S` | J/(mol·K) | 标准反应熵 |
| `K` | 无量纲 | 平衡常数（由 `delta_G` 与 `T` 推出） |
| `log10_K` | 无量纲 | `log10(K)` |
| `spontaneous` | bool | `delta_G < 0` |
| `delta_H_kJ` | kJ/mol | 便捷属性，`delta_H / 1000`（0.7.0 新增） |
| `delta_G_kJ` | kJ/mol | 便捷属性，`delta_G / 1000`（0.7.0 新增） |

> **单位契约**：`delta_H` / `delta_G` 为 SI 的 J/mol，而内置 `STANDARD_THERMO` 表以 kJ/mol 存储生成焓、`reaction_thermochemistry` 内部乘 1000 换算。打印报告用 `res.delta_H_kJ` / `res.delta_G_kJ` 即可避免手写 `/1000` 的漏除；`equilibrium_constant_from_gibbs` 接收的 `delta_G` 同样为 J/mol。

### 2.3 相平衡（`thermo.phase`）

| API | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `antoine_metadata` | `antoine_metadata(name: str)` | 系数与适用温区字典 | `DataNotFoundError` |
| `antoine_vapor_pressure` | `antoine_vapor_pressure(name: str, T)` | `Quantity(Pa)`，含 `.metadata` | `DataNotFoundError`、`ValidationError` |
| `boiling_point_antoine` | `boiling_point_antoine(name: str, P)` | `Quantity(K)` | 同上 |
| `vapor_pressure` | `vapor_pressure(name: str, T, *, backend=None)` | `Quantity(Pa)` | `BackendNotFoundError`、`DataNotFoundError` |
| `clausius_clapeyron` | 由 `thermochemistry` 重导出 | 见 2.2 | — |

`vapor_pressure` 在 `thermo` 后端可用时优先采用 `thermo.Chemical.Psat`（按传入温度 `T` 求值，返回 Pa），否则回退内置 Antoine；`backend="thermo"` 可强制外部后端（缺失则抛 `BackendNotFoundError`），`backend="builtin"` 可强制内置 Antoine 便于离线复现。

### 2.4 物性估算（`thermo.properties`）

| API | 签名 | 返回 |
| --- | --- | --- |
| `van_der_waals_constants` | `van_der_waals_constants(Tc, Pc)` | `(a, b)` SI 参数 |
| `reduced_properties` | `reduced_properties(T, P, Tc, Pc)` | `(Tr, Pr)` |
| `ideal_gas_density` | `ideal_gas_density(P, M, T)` | `kg/m^3`（`M` 为 kg/mol） |

---

## 3. `structure` — 分子结构与几何

### 3.1 分子式（`structure.formula`）

| API | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `Element` | `Element(symbol, atomic_number, mass, electronegativity, covalent_radius)`；`Element.from_symbol(symbol)` | 不可变元素数据类 | `DataNotFoundError` |
| `element_mass` | `element_mass(symbol: str)` | 相对原子质量 `u` | `DataNotFoundError` |
| `Formula` | `Formula(text: str)`；属性 `.counts`、`.molar_mass`；方法 `.atoms()`（返回原子符号列表）、`.mass_fraction(symbol)` | 分子式对象 | `ValidationError`、`DataNotFoundError` |
| `molecular_weight` | `molecular_weight(text: str)` | `g/mol` | 同上 |

分子式支持嵌套括号与倍数，如 `Ca(OH)2`、`Fe2(SO4)3`、`K4[Fe(CN)6]` 形式中的圆括号部分。

### 3.2 几何（`structure.geometry`）

| API | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `distance` | `distance(a, b)` | 欧氏距离 | `ValidationError` |
| `angle` / `vector_angle` | `angle(a, b, c)` | 以 b 为顶点的键角，度 `[0, 180]`（苯环三连续碳 120°，环心为顶点 60°）；`vector_angle` 为三参别名 | 同上（重合点保护） |
| `dihedral` | `dihedral(a, b, c, d)` | 二面角，度 `(-180, 180]` | 同上（共线保护） |
| `center_of_mass` | `center_of_mass(coords, masses=None)` | 质心 `ndarray(3,)` | 同上 |
| `radius_of_gyration` | `radius_of_gyration(coords, masses=None)` | 回转半径 | 同上 |
| `kabsch_align` | `kabsch_align(P, Q)` | `(R, aligned, rmsd)` 最优旋转矩阵、对齐后坐标与均方根偏差 | 同上 |
| `rmsd` | `rmsd(P, Q, *, align=True)` | 均方根偏差 | 同上 |

坐标默认单位为 Å，也可统一使用任何其他长度单位（结果同单位）；质量默认与 `masses` 使用相同单位制。

---

## 4. `spectroscopy` — 光谱与波谱

### 4.1 谱图模型（`spectroscopy.spectrum`）

`Peak(position: float, intensity: float, index: int)`（不可变）。

`Spectrum(x, y, x_unit="cm^-1", y_unit="a.u.", metadata=None)`：

| 方法 | 签名 | 返回 | 异常 |
| --- | --- | --- | --- |
| `normalize` | `normalize(*, mode="max", target=1.0)` | 新 `Spectrum`（`mode`: `max`/`area`） | `ValidationError` |
| `baseline_correct` | `baseline_correct(*, method="linear")` | 新 `Spectrum`（`linear`/`constant`） | 同上 |
| `smooth` | `smooth(window=5, polyorder=2)` | 新 `Spectrum`（Savitzky-Golay） | 同上 |
| `find_peaks` | `find_peaks(*, height=None, distance=1, prominence=None)` | `list[Peak]` | 同上 |
| `save_csv` | `save_csv(path)` | 写带表头两列 CSV | `OSError` |
| `from_csv` | `Spectrum.from_csv(path, x_unit="cm^-1", y_unit="a.u.")` | `Spectrum` | `ValidationError` |

构造校验：一维等长、至少 2 点、全有限、横轴严格递增。

### 4.2 线型（`spectroscopy.shapes`）

| API | 签名 | 返回 |
| --- | --- | --- |
| `gaussian` | `gaussian(x, center: float, fwhm: float)` | 峰值为 1 的高斯线型数组 |
| `lorentzian` | `lorentzian(x, center: float, fwhm: float)` | 峰值为 1 的洛伦兹线型数组 |
| `voigt` | `voigt(x, center, fwhm, *, gaussian_fraction=0.5)` | 峰值为 1 的 Voigt 线型数组（Faddeeva 函数 + FWHM 精确标定） |
| `convolve_spectrum` | `convolve_spectrum(x, y, kernel_fwhm, *, shape="gaussian")` | 仪器展宽后的强度数组 |

### 4.3 模拟与定量换算（`spectroscopy.simulate`）

| API | 签名 | 返回 / 单位 |
| --- | --- | --- |
| `simulate_spectrum` | `simulate_spectrum(peaks, x, *, shape="gaussian", fwhm=10.0, normalize=False, x_unit="cm^-1")` | `Spectrum` |
| `simulate_ir_peaks` | `simulate_ir_peaks(groups, x=(600.0, 4000.0, 1700), *, shape="voigt", fwhm=25.0)` | `Spectrum`；`groups` 为内置基团名（`C=O(ketone)`、`O-H(alcohol)`、`C-H(sp3)`、`C≡N`、`N-H(amine)`、`C=C(alkene)`、`C=C(aromatic)`、`C-O(ether)`）或 `(波数, 强度)` 序列 |
| `nmr_multiplet` | `nmr_multiplet(center, couplings, n_neighbors, x, *, fwhm=0.5, shape="lorentzian", spectrometer_mhz=400.0)` | `Spectrum`；`couplings` 为各邻氢偶合常数（Hz），长度须等于 `n_neighbors`（0–12） |
| `beer_lambert` | `beer_lambert(concentration, path_length, molar_absorptivity)` | 吸光度 `A = εbc` |
| `absorbance_to_transmittance` | `absorbance_to_transmittance(A)` | 透射率 `T = 10^(-A)` |
| `transmittance_to_absorbance` | `transmittance_to_absorbance(T)` | 吸光度 `A = -log10(T)` |
| `wavenumber_to_wavelength` | `wavenumber_to_wavelength(wavenumber)` | 波长 `μm` |
| `wavelength_to_energy` | `wavelength_to_energy(wavelength_nm)` | 光子能量 `eV` |

### 4.4 多峰拟合（`spectroscopy.fit`）

`fit_peaks(spectrum: Spectrum, n_peaks: int, *, shape="gaussian", fwhm_guess=10.0) -> FitResult`

- `n_peaks` 范围 `[1, 10]`，`shape` 支持 `gaussian`、`lorentzian`、`voigt`；
- `FitResult(params: list[tuple[float, float, float]], fitted: Spectrum, r2: float)`，`params` 每项为 `(中心, 强度, FWHM)`；
- 异常：`ValidationError`（输入非法）、`ConvergenceError`（拟合未收敛）。

---

## 5. `kinetics` — 动力学与反应

### 5.1 速率（`kinetics.rate`）

| API | 签名 | 返回 |
| --- | --- | --- |
| `arrhenius_rate` | `arrhenius_rate(T, A, Ea)` | `k = A·exp(-Ea/(RT))`，支持数组广播 |
| `arrhenius_fit` | `arrhenius_fit(T, k, *, return_quantity=False)` | `(A, Ea [J/mol] 或 Quantity("J/mol"), r2)` |
| `rate_of_reaction` | `rate_of_reaction(concentration, k, order=1.0)` | `r = k·c^n` |
| `integrated_rate_law` | `integrated_rate_law(c0, k, t, order=1.0)` | `c(t)`，支持 0 级、1 级与一般级数 |
| `half_life` | `half_life(c0, k, order=1.0)` | 半衰期 |

### 5.2 反应器（`kinetics.reactor`）

- `Reaction(name: str, stoichiometry: dict[str, float], rate_constant: float, order: dict[str, float] | None = None, *, products: dict[str, float] | None = None)`：产物系数为正、反应物为负；`products` 可按"反应物/产物"分栏传入并自动合并进 `stoichiometry`；`order` 为各物种反应级数字典（**第 4 参不是产物计量**，误传会抛 `ValidationError`），`None` 时按反应物计量数绝对值确定（如 `2B->C` 默认对 B 为二级）。反应速率为 `r = k·∏ c_i^{n_i}`，支持 `.rate(concentrations)` 方法。
- `ReactorResult(t: ndarray, concentrations: dict[str, ndarray], success: bool, message: str)`。
- `solve_reactor(species, reactions, y0, t_span, *, method="RK45", rtol=1e-6, atol=1e-9 | dict[str, float], n_points=100, max_step=None, max_steps=1_000_000, clip_negative=True) -> ReactorResult`；积分失败抛 `ConvergenceError`，物种/参数非法抛 `ValidationError`；初速非零却全程平线时 `message` 附诊断告警。`ReactorResult` 另含 `conserved_quantities`（由化学计量矩阵经精确有理数消元导出的全部独立整数线性守恒量，如 `2B→C, ν=(-2,+1)` 为 `{'B': 1, 'C': 2}`）与 `invariant_drift`（沿轨迹最大相对漂移，超 1e-5 在 `message` 告警）。

### 5.3 平衡与滴定（`kinetics.equilibrium`）

| API | 签名 | 返回 |
| --- | --- | --- |
| `reaction_quotient` | `reaction_quotient(concentrations, stoichiometry)` | `Q = ∏ c_i^{ν_i}` |
| `solve_equilibrium` | `solve_equilibrium(K, stoichiometry, c0)` | `EquilibriumResult(xi, concentrations, Q)`；无解抛 `ConvergenceError` |
| `titration_curve` | `titration_curve(Ka, C_acid, V_acid, C_base, *, V_max=None, n_points=100)` | `TitrationResult(V_added, pH, equivalence_volume)` |

---

## 6. `adapters` — 可选后端适配器

| API | 签名 | 说明 |
| --- | --- | --- |
| `AdapterResult` | `(value, backend, capability, metadata)` | 统一结果封装，保留后端来源与元数据 |
| `BaseAdapter` | `.capability`、`.backend_name` | 适配器抽象基类 |
| `find_backend_for_capability` | `find_backend_for_capability(capability: str) -> str \| None` | 能力发现 |
| `PeriodicTableAdapter` | 元素质量 / 周期表查询 | 优先 periodictable，回退内置元素表 |
| `ThermoPropertyAdapter` | `compute(name, T=298.15)` | 优先 thermo（按 T 返回 `Quantity(Pa)`），回退 Antoine |
| `SmilesAdapter` | `compute(smiles)` | 返回 `{"formula", "exact_mass", "molar_mass"}`；需要 RDKit（`quantum`） |
| `ASEAdapter` | `compute(atoms)` | 接受 `ASE.Atoms` 对象或 XYZ 文件路径，返回 symbols/positions/masses；需要 ASE（`quantum`） |
| `ChempyAdapter` | `compute(reactants, products)` | 用 chempy 配平化学方程式，返回反应物/产物系数字典；需要 chempy（`chem`） |
| `PymatgenAdapter` | `compute(a, b, c, *, alpha=90.0, beta=90.0, gamma=90.0, cif=None)` | 返回晶胞体积（Å³）；给定 `cif` 时另含晶体密度（g/cm³）与组成；需要 pymatgen（`quantum`） |
| `CanteraAdapter` | `compute(mechanism, *, T=298.15, P=101325.0, equilibrate=False, composition=None)` | 加载机理并查询平衡状态；`composition` 为摩尔分数字典（自动归一化）；需要 Cantera（`process`） |

外部后端缺失且无内置回退时抛出 `BackendNotFoundError`，消息包含 `pip install 'pylab-science[<extra>]'`。已安装的后端走真实调用路径：`thermo` 按指定温度返回 Pa 蒸气压、`RDKit` 解析 SMILES、`ASE` 读取结构、`chempy` 配平方程式、`pymatgen` 计算晶胞、`Cantera` 加载 `gri30.yaml` 等机理并求平衡组成；`pint` 通过 `pl.core.use_pint()` 启用；`periodictable` 提供按符号查询的元素质量；`pandas` / `xarray` 经注册表加载用于表格与标注数组。`tests/test_backends_real.py` 对全部后端的真实路径逐项断言（缺失时自动跳过）。

---

## 7. `plotting` — 绘图与导出

| API | 签名 | 返回 |
| --- | --- | --- |
| `STYLES` / `get_style()` | 样式预设字典（`default`、`publication`、`presentation`、`dark`） | `dict` 副本 |
| `set_style(name)` | `set_style(name: str)` | 应用到 Matplotlib rcParams；未知样式抛 `ValidationError` |
| `plot_spectrum` | `(spectrum, ax=None, *, label=None, color=None, peak_labels=False)` | `Axes` |
| `plot_kinetics` | `(result, species=None, ax=None)` | `Axes` |
| `plot_titration` | `(result, ax=None)` | `Axes` |
| `plot_phase_curve` | `(name, T_range, ax=None, *, backend=None)` | `Axes`（对数纵轴）；`T_range` 至少 2 个 K 温度点且须落在 Antoine 有效区间内 |
| `plot_reaction_energy` | `(result, ax=None)` | `Axes`（ΔH / -TΔS / ΔG 柱状图） |
| `save_figure` | `(fig_or_ax, path, *, dpi=300, transparent=False, bbox_inches="tight")` | 输出文件路径 `Path` |

---

## 8. `data` — 内置参考数据

| 对象 / API | 内容 |
| --- | --- |
| `ELEMENTS` | 元素符号 → `(原子序数, 相对原子质量, 电负性, 共价半径)` |
| `ANTOINE_COEFFICIENTS` | 物质 → Antoine 系数 `A/B/C` 与 `Tmin_C/Tmax_C/source` |
| `STANDARD_THERMO` | 物种（含相态，如 `H2O(l)`、`H2(g)`、`O2(g)`）→ `(标准生成焓 kJ/mol, 标准摩尔熵 J/(mol·K))` |
| `IR_GROUPS` | 红外特征基团 → 峰位与相对强度 |
| `get_element(symbol)` | 查询元素，缺失抛 `DataNotFoundError` |
| `get_antoine(name)` | 查询 Antoine 系数，缺失抛 `DataNotFoundError` |
| `get_thermo(species)` | 查询标准热化学数据，缺失抛 `DataNotFoundError` |

---

## 9. `io` — 数据交换

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `load_spectrum_csv` | `load_spectrum_csv(path, *, x_unit="cm^-1", y_unit="a.u.")` | `Spectrum`；格式错抛 `ValidationError` |
| `load_xyz` | `load_xyz(path)` | `(list[str], ndarray(N, 3))`；格式错抛 `ValidationError` |
| `save_results_json` | `save_results_json(data: dict, path)` | `Path`；支持 NumPy 标量/数组与 `Path` 序列化，非字典抛 `ValidationError` |

### 9.1 `io.artifacts` — CSV / JSON / Matplotlib 产物集成（0.5.0）

兼容入口：`import pylib as pl; pl.artifacts` 与 `pl.io.artifacts` 指向同一模块；详细用法与整理目录见 [ARTIFACTS.md](ARTIFACTS.md)。

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `write_csv` | `write_csv(path, rows, *, fieldnames=None, encoding="utf-8")` | `Path`；空数据、键集合或列宽不一致抛 `ValidationError` |
| `read_csv` | `read_csv(path, *, encoding="utf-8")` | `list[dict[str, str]]`；文件缺失抛 `DataNotFoundError`，无表头抛 `ValidationError` |
| `write_json` | `write_json(data, path, *, encoding="utf-8")` | `Path`；支持 NumPy 类型、`Path` 与数据类，不可序列化抛 `ValidationError` |
| `read_json` | `read_json(path, *, encoding="utf-8")` | 任意 JSON 对象；文件缺失抛 `DataNotFoundError`，语法错误抛 `ValidationError` |
| `sha256_file` | `sha256_file(path)` | SHA-256 十六进制摘要；文件缺失抛 `DataNotFoundError` |
| `classify_artifact` | `classify_artifact(path)` | `csv` / `json` / `figure` / `document`；未知扩展名抛 `ValidationError` |
| `describe_file` | `describe_file(path, *, group=None, root=None)` | `Artifact`；格式解析或图像解码失败抛 `ValidationError` |
| `guess_group` | `guess_group(filename)` | 按文件名前缀推断的主题分组名 |
| `collect_artifacts` | `collect_artifacts(source_dir, *, recursive=True)` | `list[Artifact]` |
| `organize_outputs` | `organize_outputs(source_dir, target_dir, *, copy=True, save_manifest=True)` | `ArtifactBundle`；源/目标相同抛 `ValidationError` |
| `export_bundle` | `export_bundle(source_dir, target_dir, *, title=...)` | 含汇总图版的完整 `ArtifactBundle` |
| `validate_bundle` | `validate_bundle(directory, *, manifest_name="manifest.json")` | `ArtifactManifest`；缺文件或摘要不匹配抛 `ValidationError` |
| `plot_csv_series` | `plot_csv_series(csv_path, *, x_col=None, y_cols=None, log_y=False, title=None, ax=None)` | `Axes`；数值列不足或列不存在抛 `ValidationError` |
| `plot_grade_overview` | `plot_grade_overview(csv_path, *, grade_col="grade", title=None, ax=None)` | 向 `Axes` 绘制 A/B/C/D 评级分布；缺列抛 `ValidationError` |
| `plot_artifact_summary` | `plot_artifact_summary(manifest_or_bundle, path, *, title=...)` | 保存分组×类型堆叠柱与类型占比图版，返回 `Path`；空清单抛 `ValidationError` |
| `Artifact` / `ArtifactManifest` / `ArtifactBundle` | 数据类 | `ArtifactManifest.save` 同步写出 `manifest.json` 与 `manifest.csv`；`validate(directory)` 返回错误列表，`ArtifactBundle.validate()` 失败抛 `ValidationError` |

---

## 10. `compat` 与 `cli`

| API | 说明 |
| --- | --- |
| `compat.get_matplotlib_pylab()` | 返回 `matplotlib.pylab` 并发出 `DeprecationWarning`，仅用于迁移过渡 |
| `cli.main(argv=None)` | `pylab-check` 入口，支持 `version`、`backends`、`data` 三个子命令 |

---

## 11. `research.h2o` — Demo 案例：H₂O 模型

特征常数：`H2O_MOLAR_MASS`（18.01528e-3 kg/mol）、`H2O_TRIPLE_POINT`（273.16 K, 611.657 Pa）、`H2O_NORMAL_BOILING_POINT`（373.124 K）、`H2O_MELTING_POINT`（273.15 K）、`H2O_DENSITY_MAX_T`（277.13 K）、`H2O_CRITICAL_POINT`（647.096 K, 22.064 MPa）、`H2O_IR_PEAKS`（3400 / 1640 / 700 cm⁻¹）。

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `validate_temperature` | `validate_temperature(T, *, lo=273.15, hi=647.096, name="T")` | `float`（K）；支持 Quantity、数值、带单位字符串；越界/数组抛 `ValidationError` |
| `saturation_pressure` | `saturation_pressure(T)` | `Quantity(Pa)`，IAPWS-IF97 Wagner 饱和线，273.15–647.096 K（允许外推至 273.15 K） |
| `enthalpy_of_vaporization` | `enthalpy_of_vaporization(T)` | `Quantity(J/mol)`，Watson 关联式，273.15–647.096 K，临界点归零 |
| `saturation_curve` | `saturation_curve(T_range=None, *, n_points=60)` | `dict[str, ndarray]`（`T`、`P`、`dHvap`） |
| `liquid_properties` | `liquid_properties(T)` | `WaterProperties`（273.15–373.15 K，常压） |
| `ionization` | `ionization(T)` | `WaterIonization`（`pKw`、`Kw`、`pH_neutral`） |
| `formation_thermodynamics` | `formation_thermodynamics(T=298.15, *, phase="l")` | `ReactionResult`；`phase` 仅支持 `'l'`/`'g'` |
| `eos_comparison` | `eos_comparison(T, V_m)` | `dict[str, float]`（`ideal_gas`/`van_der_waals`/`peng_robinson` 压强 Pa） |
| `ir_spectrum` | `ir_spectrum(x=None, *, fwhm=180.0)` | `Spectrum`；横轴单位 `cm^-1` |
| `study` | `study(T=298.15, *, n_points=60)` | `H2OStudyResult`，含 `.to_dict()` 与 8 条结论 |

`WaterProperties` 字段：`T`、`density`（kg/m³）、`viscosity`（Pa·s）、`surface_tension`（N/m）、`dielectric_constant`、`heat_capacity`（J/(kg·K)）、`molar_volume`（m³/mol）、`source`。

`WaterIonization` 字段：`T`、`pKw`、`Kw`、`pH_neutral`、`source`。

`H2OStudyResult` 字段：`T`、`properties`、`formation`、`ionization`、`saturation`、`eos`、`spectrum`、`conclusions`。

详细公式、适用范围与实测结论见 [demos/H2O_STUDY.md](demos/H2O_STUDY.md)。

---

## 12. `research.h2o_validation` — Demo 案例：H₂O 权威数据验证

内嵌 11 组权威参考数据集，提供逐点误差统计、A/B/C/D 精度分级与自动结论。详细误差表、成因与参考链接见 [demos/H2O_VALIDATION.md](demos/H2O_VALIDATION.md)。

### 数据模型

| 类型 | 字段 / 方法 |
| --- | --- |
| `ReferenceData` | `name`、`unit`、`source`、`points: tuple[tuple[float, float], ...]`、`x_label="T_K"` |
| `ValidationRow` | `x`、`calculated`、`reference`、`abs_error`、`rel_error`（%）、`within_tolerance` |
| `SeriesReport` | `name`、`unit`、`source`、`x_label`、`rows`、`mae`、`rmse`、`mape`、`max_abs_error`、`max_rel_error`、`tolerance`、`grade`、`.to_dict()` |
| `H2OValidationReport` | `series`、`point_checks`、`conclusions`、`tolerance`、`.summary_table()`、`.to_dict()` |

### 参考数据集常量

`IF97_SATURATION_PRESSURE`、`IF97_SATURATION_CHECKPOINTS`、`IF97_VAPORIZATION_ENTHALPY`、`IF97_SATURATED_VAPOR_MOLAR_VOLUME`、`CRC_LIQUID_DENSITY`、`IAPWS95_VISCOSITY`、`IAPWS_SURFACE_TENSION`、`NIST_DIELECTRIC_CONSTANT`、`IAPWS95_HEAT_CAPACITY`、`CRC_PKW_SATURATION`、`IR_LIQUID_BANDS`、`IR_GAS_FUNDAMENTALS`、`NIST_THERMOCHEMISTRY`、`IF97_EOS_REFERENCE`。

### 公开函数

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `get_reference` | `get_reference(name: str)` | `ReferenceData`；未注册名称抛 `DataNotFoundError` |
| `available_references` | `available_references()` | `tuple[str, ...]`（11 个键名） |
| `compare_series` | `compare_series(name, xs, calculator, reference, *, tolerance=2.0)` | `SeriesReport`；容差非正、空/长度不匹配/横坐标未对齐/非有限值抛 `ValidationError` |
| `compare_saturation_pressure` | `compare_saturation_pressure(*, tolerance=2.0)` | `SeriesReport`，IF97 0–100 °C 饱和表 |
| `compare_if97_checkpoints` | `compare_if97_checkpoints(*, tolerance=2.0)` | `SeriesReport`，IF97 Table 35 的 300/500/600 K |
| `compare_enthalpy_of_vaporization` | `compare_enthalpy_of_vaporization(*, tolerance=2.0)` | `SeriesReport`，IF97 潜热换算 |
| `compare_density` | `compare_density(*, tolerance=2.0)` | `SeriesReport`，CRC/Kell 密度 |
| `compare_viscosity` | `compare_viscosity(*, tolerance=2.0)` | `SeriesReport`，CRC/IAPWS-95 黏度 |
| `compare_surface_tension` | `compare_surface_tension(*, tolerance=2.0)` | `SeriesReport`，IAPWS R1-76 实验值 |
| `compare_dielectric_constant` | `compare_dielectric_constant(*, tolerance=2.0)` | `SeriesReport`，NIST JRES 测量拟合 |
| `compare_heat_capacity` | `compare_heat_capacity(*, tolerance=2.0)` | `SeriesReport`，CRC/NIST-JANAF 比热容 |
| `compare_pKw` | `compare_pKw(*, tolerance=2.0)` | `SeriesReport`，CRC/IAPWS-2024 饱和线 pKw |
| `compare_thermochemistry` | `compare_thermochemistry(*, tolerance=2.0)` | `dict[str, SeriesReport]`（5 项 NIST 298.15 K 基准） |
| `compare_eos` | `compare_eos(*, tolerance=2.0)` | `dict[str, SeriesReport]`（3 种 EOS 对 IF97 101.418 kPa） |
| `compare_ir_bands` | `compare_ir_bands(*, tolerance=2.0)` | `SeriesReport`（内置峰表与实验宽峰自洽性校验） |
| `validate_all` | `validate_all(*, tolerance=2.0)` | `H2OValidationReport`；容差非正抛 `ValidationError` |

精度等级：`A`（MAPE ≤ 0.5% 且最大 ≤ 1.0%）、`B`（≤ 1.0% / ≤ 2.0%）、`C`（≤ 2.0% / ≤ 4.0%）、`D`（其余）。

---

## 13. `research.materials` 与 `research.substance_validation`

`materials` 提供与具体物质解耦的通用物性估算模型，全部返回 SI 单位；`substance_validation` 内嵌 17 组 NIST / CRC / Lange's / Perry / JANAF 权威基准，复用 `h2o_validation.compare_series` 对乙醇、KCl、MnO₂ 执行逐点误差统计与分级。详细误差表与物理解读见 [demos/SUBSTANCE_VALIDATION.md](demos/SUBSTANCE_VALIDATION.md)。

### `research.materials` 公开函数

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `crystal_density` | `crystal_density(molar_mass, a=None, c=None, Z=1.0, *, b=None, alpha=90.0, beta=90.0, gamma=90.0, cell_volume=None)` | `float`（kg/m³）；支持立方（`a`）、四方/六方（`a`,`c`）、一般晶系（`a`,`b`,`c`,`alpha`,`beta`,`gamma`，角度单位度）与显式 `cell_volume`（m³）；`cell_volume` 与轴长互斥；非法角度或非正体积因子抛 `ValidationError` |
| `born_lande_lattice_energy` | `born_lande_lattice_energy(z_plus, z_minus, r0, madelung=1.747565, born_exponent=9.0)` | `float`（J/mol，负值）；`born_exponent <= 1` 抛 `ValidationError` |
| `kapustinskii_lattice_energy` | `kapustinskii_lattice_energy(n_ions, z_plus, z_minus, r_sum, madelung_const=1.202e5)` | `float`（J/mol，负值）；`r_sum <= 34.5 pm` 抛 `ValidationError` |
| `rackett_liquid_density` | `rackett_liquid_density(T, Tc, Pc, Z_ra, M)` | `float`（kg/m³）；`Z_ra >= 1` 或 `T >= Tc` 抛 `ValidationError` |
| `calibrate_vant_hoff` | `calibrate_vant_hoff(T1, s1, T2, s2)` | `float`（表观溶解焓 J/mol）；`T1 == T2` 抛 `ValidationError` |
| `vant_hoff_solubility` | `vant_hoff_solubility(T, T_ref, s_ref, delta_H_sol)` | `float`，单位与 `s_ref` 一致 |
| `arrhenius_viscosity` | `arrhenius_viscosity(T, A, Ea)` | `float`（Pa·s） |
| `calibrate_arrhenius_viscosity` | `calibrate_arrhenius_viscosity(T1, eta1, T2, eta2)` | `(A, Ea)`，Ea 单位 J/mol；`T1 == T2` 抛 `ValidationError` |
| `dulong_petit_heat_capacity` | `dulong_petit_heat_capacity(n_atoms)` | `float`（J/(mol·K)）；高温经典极限，仅适用于重原子离子晶体；含氢化合物、分子固体/液体与过渡金属氧化物室温下会显著高估 |
| `reaction_enthalpy_entropy` | `reaction_enthalpy_entropy(stoich, Hf_kJ, S)` | `(ΔrH J/mol, ΔrS J/(mol·K))`；避免极负 ΔG 的 K 溢出 |
| `thermal_decomposition_temperature` | `thermal_decomposition_temperature(stoich, Hf_kJ, S)` | `float`（K）；`ΔrH <= 0` 或 `ΔrS <= 0` 抛 `ValidationError` |
| `ideal_solution_density` | `ideal_solution_density(w_percent, rho_solute, rho_solvent)` | `float`（kg/m³）；`w_percent > 100` 抛 `ValidationError` |
| `oxidation_number` | `oxidation_number(counts, cation, anion=None, anion_ox=-1.0, *, known_ox=None)` | `float`（待求元素平均氧化数）；二元体系用 `anion`+`anion_ox`，多元素体系用 `known_ox={元素: 氧化数}`；缺元素或缺少价态映射抛 `DataNotFoundError`，`known_ox` 含待求元素或类型非法抛 `ValidationError` |

```python
# 一般晶系晶胞（正交 BaCl2、单斜 NaHCO3）与显式体积
mat.crystal_density(0.208233, Quantity(786.5, "pm"), Quantity(942.1, "pm"), Z=4,
                    b=Quantity(473.1, "pm"))
mat.crystal_density(0.084007, Quantity(3.51, "angstrom"), Quantity(8.05, "angstrom"), Z=4,
                    b=Quantity(9.71, "angstrom"), beta=111.85)
mat.crystal_density(0.074551, cell_volume=2.490e-28, Z=4)

# 多元素价态映射：HCO3- 中 C 的氧化数
mat.oxidation_number({"Na": 1, "H": 1, "C": 1, "O": 3}, "C",
                     known_ox={"Na": 1, "H": 1, "O": -2})  # → 4.0
```

`crystal_density` 的 `alpha`/`beta`/`gamma` 默认 90°，按度解释；`a`、`b`、`c` 默认按 m 解释，也可传 `Quantity`（支持 `pm`、`nm`、`angstrom`、`cm`）。`dulong_petit_heat_capacity` 的适用边界已写入函数文档：仅重原子离子晶体（如 KCl、BaCl₂）室温可用，NaHCO₃、乙酸乙酯、MnO₂ 等体系不适用。

### `research.substance_validation` 数据模型与函数

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `SubstanceValidationReport` | `by_substance`、`conclusions`、`tolerance`、`all_reports`、`.summary_table()`、`.to_dict()` | 按物质分组的全量报告 |
| `SUBSTANCES` / `REFERENCE_REGISTRY` | `("ethanol", "kcl", "mno2")` / 17 组 `ReferenceData` 字典 | 常量 |
| `get_reference` / `available_references` | `get_reference(key)` / `available_references()` | `ReferenceData` / 键名元组；未注册抛 `DataNotFoundError` |
| `calculate` | `calculate(key: str, x: float)` | 模型预测值；未知指标键抛 `DataNotFoundError` |
| `compare_molar_mass` | `compare_molar_mass(substance, *, tolerance=2.0)` | `SeriesReport`；不支持的物质抛 `DataNotFoundError` |
| `compare_ethanol_*` | `vapor_pressure`、`vaporization_enthalpy`、`combustion_enthalpy`、`density`、`viscosity` | `SeriesReport` |
| `compare_kcl_*` | `crystal_density`、`lattice_energy`、`solubility`、`solution_density`、`heat_capacity` | `SeriesReport` |
| `compare_mno2_*` | `crystal_density`、`decomposition_temperature`、`heat_capacity`、`oxidation_state` | `SeriesReport` |
| `validate_substance` | `validate_substance(substance, *, tolerance=2.0)` | `dict[str, SeriesReport]`；非法物质抛 `DataNotFoundError`，非法容差抛 `ValidationError` |
| `validate_all` | `validate_all(*, tolerance=2.0)` | `SubstanceValidationReport`（17 组、50 点、9 条自动结论） |

---

## 14. `linalg` — 通用矩阵求解与分解

通用稠密二维数值矩阵按 `float64` 处理，输入可为嵌套列表或 ndarray。非有限值、空数组、维度不符或参数非法抛 `ValidationError`；奇异矩阵、非正定矩阵或分解不收敛抛 `ConvergenceError`。

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `solve` | `solve(A, b)` | `ndarray` | 求解 `A x = b`；`A` 为方阵，`b` 可为一维向量或二维多右端项；返回前验证相对残差 ≤ 1e-6 |
| `inv` | `inv(A)` | `ndarray` | 方阵逆矩阵；奇异抛 `ConvergenceError` |
| `det` | `det(A)` | `float` | 方阵行列式 |
| `norm` | `norm(x, ord=None, axis=None, *, keepdims=False)` | `float` 或 `ndarray` | 向量/矩阵范数，`ord` 语义与 NumPy 一致 |
| `rank` | `rank(A, *, tol=None)` | `int` | 基于 SVD 的数值秩，可显式给出奇异值阈值 |
| `cond` | `cond(A, p=None)` | `float` | 条件数（2-范数为 σ_max/σ_min） |
| `eig` | `eig(A)` | `EigenResult` | 一般方阵特征值与右特征向量（可能为复数） |
| `eigh` | `eigh(A)` | `EigenResult` | 实对称矩阵特征值（升序）与正交特征向量；非对称抛 `ValidationError` |
| `svd` | `svd(A, *, full_matrices=True)` | `SVDResult` | `A = U·diag(s)·Vh`，奇异值降序 |
| `qr` | `qr(A, *, mode="reduced")` | `QRResult` | `A = Q·R`，`mode` 为 `"reduced"` 或 `"complete"` |
| `cholesky` | `cholesky(A)` | `ndarray` | 对称正定矩阵的下三角因子 `L`（`A = L·Lᵀ`） |
| `lstsq` | `lstsq(A, b, *, rcond=None)` | `LeastSquaresResult` | 最小二乘解 `x`、残差平方和、秩与奇异值 |
| `matmul` | `matmul(A, B)` | `ndarray` | 矩阵乘法，支持矩阵-矩阵、矩阵-向量与向量内积 |
| `trace` / `kron` / `cross` / `matrix_power` | `trace(A)`、`kron(A, B)`、`cross(a, b)`、`matrix_power(A, n)` | `float` / `ndarray` | 迹、Kronecker 积、三维向量叉积、整数次矩阵幂 |

**稀疏矩阵与迭代求解器（`linalg.sparse`，0.6.0 新增）**：

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `sparse_matrix` | `sparse_matrix(data, rows, cols, shape=None, *, fmt="csr")` | scipy 稀疏矩阵 | 由 COO 三元组构造；`fmt` 支持 `"csr"`、`"csc"`、`"coo"`、`"lil"`、`"dia"`、`"bsr"`；未给 `shape` 时按最大索引推断；索引越界或数据非有限抛 `ValidationError` |
| `to_sparse` / `to_dense` | `to_sparse(A, *, fmt="csr")` / `to_dense(A)` | 稀疏矩阵 / `ndarray` | 稠密↔稀疏互转；输入含 NaN/Inf 抛 `ValidationError` |
| `nnz` | `nnz(A)` | `int` | 显式存储的非零元个数 |
| `spsolve` | `spsolve(A, b, *, solver="direct", tol=1e-10, maxiter=None)` | `ndarray` 或 `SparseSolveResult` | 稀疏线性方程组；`solver` 取 `"direct"`（SuperLU，校验相对残差 ≤ 1e-6）、`"cg"`、`"gmres"`、`"bicgstab"`（返回 `SparseSolveResult`，未收敛抛 `ConvergenceError`） |
| `cg` | `cg(A, b, *, tol=1e-10, maxiter=None)` | `SparseSolveResult` | 0.7.0 起为库内自带共轭梯度实现：入口校验对称性（`max|A−Aᵀ| > 1e-10·max|A|` 抛 `ValidationError`）；迭代中 `pᵀAp ≤ 0` 抛 `ConvergenceError`；以真实残差 `‖b−Ax‖₂ ≤ tol·‖b‖₂` 判收敛；`iterations` / `residual` 为真实值；零右端项直接返回零解；多右端项抛 `ValidationError` |
| `gmres` / `bicgstab` | `gmres(A, b, *, tol=1e-10, maxiter=None)` | `SparseSolveResult` | SciPy Krylov 封装；以回调统计真实迭代次数；收敛需 `info == 0` 且真实残差 `≤ tol·‖b‖₂·(1+1e-6)`；`tol` 必须在 (0, 1)，`maxiter` 为正整数 |
| `spmatmul` | `spmatmul(A, B)` | 稀疏矩阵或 `ndarray` | 稀疏×稀疏返回 CSR 稀疏矩阵，稀疏×稠密返回 `ndarray`；内维不匹配抛 `ValidationError` |

稀疏模块结果数据类：`SparseSolveResult(solution, iterations, residual, converged)`。

结果数据类（均为不可变 dataclass）：

| 数据类 | 字段 |
| --- | --- |
| `EigenResult` | `eigenvalues`、`eigenvectors`（按列）、`is_hermitian` |
| `SVDResult` | `U`、`s`、`Vh` |
| `QRResult` | `Q`、`R` |
| `LeastSquaresResult` | `solution`、`residuals`、`rank`、`singular_values` |

```python
import pylab_science as pl

A = [[4.0, 1.0], [1.0, 3.0]]
x = pl.linalg.solve(A, [1.0, 2.0])          # 线性方程组
sym = pl.linalg.eigh(A)                     # 对称特征分解（升序）
U, s, Vh = pl.linalg.svd(A).U, pl.linalg.svd(A).s, pl.linalg.svd(A).Vh
fit = pl.linalg.lstsq([[1, 1], [1, 2], [1, 3]], [1.0, 2.0, 3.0])
print(x, sym.eigenvalues, s, fit.solution)
```

---

## 15. `signal` — FFT 与频域分析

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `fft` / `ifft` | `fft(x, *, n=None, axis=-1, norm=None)` | 复数 `ndarray` | 一维或多维离散傅里叶变换及其逆变换；`norm` 支持 `None`、`"backward"`、`"ortho"`、`"forward"` |
| `rfft` / `irfft` | `rfft(x, *, n=None, axis=-1, norm=None)` | 复数 / 实数 `ndarray` | 实序列 FFT（长度 `n//2 + 1`）与逆变换；`rfft` 拒绝非零虚部输入 |
| `fft2` / `ifft2` | `fft2(a, *, s=None, axes=(-2, -1), norm=None)` | 复数 `ndarray` | 二维（或更高维）FFT 及逆变换 |
| `fftfreq` / `rfftfreq` | `fftfreq(n, d=1.0)` | `ndarray` | 双边 / 单边频率轴；`d` 为采样间隔，可传 `Quantity`（按秒换算），返回 Hz |
| `fftshift` / `ifftshift` | `fftshift(x, axes=None)` | `ndarray` | 零频移至中心及其逆操作 |
| `next_fast_len` | `next_fast_len(target)` | `int` | 不小于 target 的最小 2/3/5 平滑 FFT 长度 |
| `power_spectrum` | `power_spectrum(x, *, fs=1.0, window="hann", detrend=False, scaling="density")` | `PowerSpectrum` | 一维实序列的单边功率谱/功率谱密度与谱振幅；`window` 支持 `"hann"`、`"hamming"`、`"blackman"`、`"boxcar"`/`"none"`；`scaling` 为 `"density"`（积分=均方值）或 `"spectrum"`（求和=均方值）；`fs` 可传 `Quantity`（Hz） |

`PowerSpectrum` 字段：`frequencies`（Hz）、`power`、`amplitude`（正弦分量峰值，已按窗相干增益归一）、`sampling_rate`、`n_samples`、`scaling`、`window`。

```python
import math
import pylab_science as pl

fs, n = 1000.0, 1000
signal = [1.2 * math.cos(2.0 * math.pi * 5.0 * i / fs) for i in range(n)]
ps = pl.signal.power_spectrum(signal, fs=fs, window="hann")
top = max(range(len(ps.amplitude)), key=lambda i: ps.amplitude[i])
print(ps.frequencies[top], ps.amplitude[top])            # 5.0 Hz，约 1.2

spec = pl.signal.rfft(signal)                            # 长度 501 的复数谱
back = pl.signal.irfft(spec, n=n)                        # 逆变换复原
```

**降噪滤波（`signal.denoise`，0.6.3 新增）**：

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `moving_average` | `moving_average(y, window)` | `ndarray` | 滑动平均，窗口为正奇数或正整数，端点长度保持 |
| `savgol_denoise` | `savgol_denoise(y, window_length, polyorder=2)` | `ndarray` | Savitzky-Golay 平滑，要求 `window_length > polyorder` 且为奇数 |
| `median_filter` | `median_filter(y, kernel_size=3)` | `ndarray` | 中值滤波，抑制脉冲噪声 |
| `lowpass_filter` | `lowpass_filter(y, fs, cutoff, order=4)` | `ndarray` | Butterworth 低通（零相位 `filtfilt`），要求 `0 < cutoff < fs/2` |

异常语义：空序列、NaN/Inf、非一维输入（`power_spectrum`）、`rfft` 接收复数、非法 `window`/`scaling`/`norm`/`n` 均抛 `ValidationError`。

---

## 16. `ode` — 通用微分方程

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `solve` | `solve(f, t_span, y0, method="rk45", *, t_eval=None, rtol=1e-6, atol=1e-9, max_step=inf)` | `ODEResult` | 封装 `scipy.integrate.solve_ivp`，方法名大小写不敏感（`rk45`/`rk23`/`dop853`/`radau`/`bdf`/`lsoda`），失败抛 `ConvergenceError` |
| `euler` | `euler(f, t_span, y0, n_steps)` | `ODEResult` | 显式欧拉固定步长积分，`n_steps >= 1` |
| `rk4` | `rk4(f, t_span, y0, n_steps)` | `ODEResult` | 经典四阶 Runge-Kutta 固定步长积分 |

`ODEResult(t, y, success, message, nfev)` 中 `t` 为 1 维时间数组，**`y` 形状为 `(n_states, n_points)`**（状态维在前）。

> **加粗提醒（0.7.0）**：该形状与 `scipy.integrate.solve_ivp` 一致，与 `scipy.integrate.odeint`（`(n_points, n_states)`）相反。取终值写 `res.y[:, -1]`，取第 `i` 个分量整条轨迹写 `res.y[i, :]`，不要写 `res.y[-1]`。

---

## 17. `calculus` — 数值微积分

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `derivative` | `derivative(f, x, *, dx=1e-6)` | `float` | 中心差分一阶导数 |
| `second_derivative` | `second_derivative(f, x, *, dx=1e-4)` | `float` | 中心差分二阶导数 |
| `gradient` | `gradient(y, x=None, *, dx=1.0)` | `ndarray` | `np.gradient(..., edge_order=2)` 数值梯度 |
| `integrate` | `integrate(f, a, b, *, n=1000, method="simpson")` | `float` | Simpson / 梯形数值积分 |
| `integrate_values` | `integrate_values(y, x=None, *, dx=1.0, method="simpson")` | `float` | 离散采样点积分 |
| `find_root` | `find_root(f, a, b, *, xtol=2e-12)` | `float` | `scipy.optimize.brentq` 括号求根 |
| `newton_root` | `newton_root(f, x0, fprime=None, *, tol=1e-10, maxiter=100)` | `float` | Newton 求根，不收敛抛 `ConvergenceError` |
| `interpolate` | `interpolate(x, y, x_new, method="cubic")` | `ndarray` | `CubicSpline` 或线性插值 |
| `dblquad` | `dblquad(func, a, b, gfun, hfun, *, epsabs=1e-8, epsrel=1e-8)` | `float` | 二重积分，`func(y, x)`，`x ∈ [a,b]`、`y ∈ [gfun(x), hfun(x)]`；积分限可为常数或回调（0.7.0） |
| `tplquad` | `tplquad(func, a, b, gfun, hfun, qfun, rfun, *, epsabs=1e-8, epsrel=1e-8)` | `float` | 三重积分，`func(z, y, x)`，`y ∈ [gfun(x), hfun(x)]`、`z ∈ [qfun(x,y), rfun(x,y)]`（0.7.0） |
| `monte_carlo_integrate` | `monte_carlo_integrate(func, bounds, *, n=100_000, seed=None)` | `MonteCarloResult` | 矩形区域 Monte Carlo 积分；`bounds=[(lo, hi), ...]`（一维可写 `(lo, hi)`）；优先向量化 `func(points)`，失败逐点回退；`error = volume·sqrt(var/n)`；`seed` 固定可复现（0.7.0） |
| `MonteCarloResult` | `(value, error, n, dim)` | 不可变 dataclass | `n` 必须为 `≥ 2` 的整数，否则 `ValidationError` |

多维积分异常：`epsabs` / `epsrel` 非正或非有限、`bounds` 格式非法 / `hi ≤ lo`、`n < 2` 抛 `ValidationError`；SciPy `IntegrationWarning`（未收敛）或积分结果非有限转抛 `ConvergenceError`。

---

## 18. `special` — 特殊函数（0.7.0 新增）

| API | 签名 | 返回 | 定义域 / 校验 |
| --- | --- | --- | --- |
| `bessel_j` | `bessel_j(n: int, x)` | `float` 或 `ndarray` | 第一类 Bessel `J_n(x)`；`n` 非负整数 |
| `bessel_y` | `bessel_y(n: int, x)` | `float` 或 `ndarray` | 第二类 Bessel `Y_n(x)`；`n` 非负整数；要求 `x > 0` |
| `legendre_p` | `legendre_p(n: int, x, m: int = 0)` | `float` 或 `ndarray` | 连带 Legendre `P_n^m(x)`；`n, m` 非负整数；`m > 0` 时 `m ≤ n` 且 `|x| ≤ 1` |
| `hermite_h` | `hermite_h(n: int, x)` | `float` 或 `ndarray` | Hermite 多项式（物理学家约定）；`n` 非负整数 |
| `laguerre_l` | `laguerre_l(n: int, x, alpha: float = 0.0)` | `float` 或 `ndarray` | 广义 Laguerre `L_n^{(α)}(x)`；`n` 非负整数；`alpha > -1` |
| `gamma` | `gamma(x)` | `float` 或 `ndarray` | Gamma 函数；非正整数极点 / 非有限输入 / 结果溢出抛 `ValidationError` |
| `beta` | `beta(a: float, b: float) -> float` | `float` | Beta 函数；要求 `a > 0, b > 0` |
| `erf` / `erfc` | `erf(x)` / `erfc(x)` | `float` 或 `ndarray` | 误差函数 / 互补误差函数；输入有限 |

全部委托 `scipy.special`，标量输入返回 Python `float`，数组输入返回 `ndarray`；定义域或阶数非法统一抛 `ValidationError`。

---

## 19. `optimize` — 最优化与拟合（0.7.0 新增）

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `minimize` | `minimize(fun, x0, *, method="bfgs", jac=None, tol=1e-8, maxiter=None)` | `OptimizeResult` | `method` 取 `"bfgs"`、`"nelder-mead"`（别名 `"simplex"`）；BFGS 因机器精度报 precision loss 且返回点梯度无穷范数 `≤ max(10·tol, 1e-12)·max(1, |fun|)` 视为收敛；未收敛抛 `ConvergenceError` |
| `curve_fit` | `curve_fit(f, xdata, ydata, p0=None, *, sigma=None, maxfev=None)` | `CurveFitResult` | 非线性最小二乘（`absolute_sigma=False` 口径）；`p0=None` 按函数签名推断参数个数；参数数 > 数据点数抛 `ValidationError`；协方差非有限抛 `ConvergenceError` |
| `leastsq` | `leastsq(func, x0, *, jac=None, tol=1e-8, maxiter=None)` | `OptimizeResult` | 残差向量平方和最小化；`fun = 0.5·Σr²`，`residual` 为残差向量；`jac=None` 时使用 SciPy 默认 2-point 差分 |

结果类（均不可变、`__slots__`）：

- `OptimizeResult(x, fun, success, message, nit, nfev, jac=None, residual=None)`。
- `CurveFitResult(params, cov, stderr, residuals, r2, success, message, nfev)`，支持 `params, cov = curve_fit(...)` 序列解包；`r2 = 1 − ss_res / ss_tot`。

---

## 20. `pde` — 一维偏微分方程有限差分（0.7.0 新增）

| API | 签名 | 返回 | 说明 |
| --- | --- | --- | --- |
| `heat_equation` | `heat_equation(u0, x, t_span, alpha, *, n_t=100, bc_left=None, bc_right=None, method="crank-nicolson")` | `PDEResult` | `∂u/∂t = α ∂²u/∂x²`；`method` 取 `"crank-nicolson"`（简写 `"cn"`，无条件稳定）或 `"explicit"`（要求 `α·dt/dx² ≤ 0.5`，否则 `ValidationError`） |
| `wave_equation` | `wave_equation(u0, v0, x, t_span, c, *, n_t=100, bc_left=None, bc_right=None, method="explicit")` | `PDEResult` | `∂²u/∂t² = c² ∂²u/∂x²`；`method` 取 `"explicit"`（蛙跳，要求 `c·dt/dx ≤ 1`）或 `"crank-nicolson"`；首层 Taylor 展开 `u¹ = u⁰ + dt·v⁰ + ½·ν²·L u⁰` |

边界条件 `bc_left` / `bc_right` 语法：

| 写法 | 含义 |
| --- | --- |
| `None` | 齐次 Dirichlet `u = 0` |
| `c`（常数） | 常数 Dirichlet `u = c` |
| `f(t)`（回调） | 时变 Dirichlet `u = f(t)` |
| `("dirichlet", c_or_f)` | 显式 Dirichlet |
| `("neumann", c_or_f)` | Neumann `∂u/∂x = g(t)`（虚节点消元，保持二阶精度） |

`PDEResult(x, t, u, method, message)`：`x` 长度 `n_x`，`t` 长度 `n_t + 1`，`u` 形状 `(n_t + 1, n_x)` 且 `u[n, j] = u(x[j], t[n])`。空间网格必须均匀递增；`u0` / `v0` 与 `x` 等长；反向时间区间、`alpha ≤ 0`、`c ≤ 0`、`n_t < 1`、`n_x < 3` 均抛 `ValidationError`。

---

## 21. `materials` — 晶体材料（0.8.0 新增）

| API | 签名 | 说明 |
| --- | --- | --- |
| `Lattice` | `Lattice(a, b, c, alpha=90, beta=90, gamma=90)` | 不可变六参数晶格；退化组合抛 `ValidationError` |
| `Lattice.cubic / tetragonal / orthorhombic / hexagonal` | 快捷构造 | 六方 γ=120° |
| `Lattice.from_parameters` | `(六参数序列)` | 长度 6 数组构造 |
| `Lattice.matrix / volume / reciprocal` | 属性 | 3×3 基矢矩阵（Å）/ 体积（Å³）/ 倒晶格对象 |
| `Lattice.d_hkl` | `(h, k, l) -> float` | 晶面间距 d（Å）；(0,0,0) 非法 |
| `Structure` | `Structure(lattice, species, frac_coords)` | 不可变晶体结构；分数坐标折叠到 [0,1) |
| `Structure.density / cart_coords / composition / formula` | 属性与方法 | 理论密度 g/cm³、笛卡尔坐标、组成、约简化学式 |
| `Structure.distance / neighbors` | 最小镜像距离与近邻查询 | `(i, j)` / `(center, radius)` |
| `Structure.to / from_file` | CIF 写 / 读 | 仅支持 P1 设置；缺晶胞参数抛 `ValidationError` |
| `xrd_pattern` | `(structure, wavelength="CuKa", two_theta_range=(10, 90))` | 粉末 XRD 近似模拟；峰位精确、强度为 \|F\|²·LP 近似（教学演示级） |
| `XRDResult` | `.two_theta / .intensity / .hkl / .peak_table()` | 峰位（度）、归一化强度（0–100）、晶面指数与峰表 |

## 22. `echem` — 电化学（0.8.0 新增）

| API | 签名 | 说明 |
| --- | --- | --- |
| `CircuitParser` | `CircuitParser(circuit)` | 解析 `"R_0-p(R_1,C_1)-W_1"` 语法；`n_params` / `param_names` |
| `simulate_eis` | `(frequencies, circuit, params)` | 由参数生成复阻抗谱（无噪声） |
| `fit_eis` | `(frequencies, Z, circuit, initial_guess)` | EIS 等效电路拟合 → `EISFitResult`；未收敛抛 `ConvergenceError` |
| `EISFitResult` | `.params / .stderr / .chi_square / .predict(f)` | 拟合参数、标准误、卡方与阻抗重构 |
| `cycle_analysis` | `(capacity_charge, capacity_discharge)` | 电池循环分析 → `CycleResult`（CE、保持率、衰减率、最优/最差循环） |
| `dqdv` | `(voltage, capacity, window=5)` | 微分容量曲线 `(V, dQ/dV)`；电压须严格递增 |
| `baseline_als` | `(y, lam=1e5, p=0.01, niter=10)` | AsLS 基线校正 → `(baseline, corrected)` |
| `baseline_arpls` | `(y, lam=1e5, ratio=1e-6, nmax=50)` | arPLS 自适应基线校正 |

## 23. `econometrics` — 计量经济学（0.8.0 新增）

| API | 签名 | 说明 |
| --- | --- | --- |
| `ols` | `(formula, data, cov_type="nonrobust")` | R 风格公式 OLS；`cov_type` ∈ nonrobust / HC0–HC3；完全共线抛 `ValidationError` |
| `iv_2sls` | `(formula, data, robust=True)` | 2SLS：`"y ~ x + [内生 ~ 工具]"`；工具不足抛不可识别异常 |
| `panel_fe` | `(formula, data, entity, time=None)` | 个体固定效应（组内估计）；可选时间虚拟变量；`.r2_within` |
| `OLSResult` | `.params / .bse / .tvalues / .pvalues / .conf_int / .r2 / .adj_r2 / .aic / .bic / .fvalue / .summary()` | 统一推断输出；不可变 |
| 公式语法 | `I(x**2)`、`np.log(x)`、`- 1` / `0 +` | 变换与去截距；受限内建求值；结果含 NaN 抛 `ValidationError` |

## 24. `structbio` — 结构生物学（0.8.0 新增）

| API | 签名 | 说明 |
| --- | --- | --- |
| `parse_pdb` | `(路径或 PDB 文本)` | 解析 ATOM/HETATM（多 MODEL 取首帧）→ `PDBStructure` |
| `PDBStructure.select` | `(chain, resname, resid, element, name)` | 原子选择；无匹配抛带条件摘要的 `ValidationError` |
| `PDBStructure.ca_coords / distance / contacts / residues` | 几何查询 | Cα 坐标、原子间距、链间接触（`chains=("A","B")`）、残基列表 |
| `parse_trajectory / Trajectory` | 多 MODEL 轨迹 | 帧数一致校验；不可变 |
| `Trajectory.rmsd_series` | `(reference="first"/"average", selection=None)` | 各帧叠合 RMSD 序列（Å） |
| `Trajectory.radius_of_gyration_series` | `(selection=None)` | 各帧回旋半径序列（Å） |
| `superpose_rmsd` | `(P, Q) -> (rmsd, rot, trans)` | Kabsch 刚体叠合；`P @ rot.T + trans` 复现叠合 |

## 25. `sysbio` — 系统生物学（0.8.0 新增）

| API | 签名 | 说明 |
| --- | --- | --- |
| `MetabolicModel` | `MetabolicModel(metabolites, reactions)` | 化学计量矩阵模型；反应 = `{"stoich": {底物: 负, 产物: 正}, "lb": 0, "ub": 1000}` |
| `MetabolicModel.with_bounds` | `(name, lb, ub)` | 返回修改界后的派生模型（原模型不可变） |
| `fba` | `(model, objective, direction="max")` | 通量平衡分析（稳态 S·v=0，HiGHS）→ `FBAResult`；不可行抛 `ConvergenceError` |
| `FBAResult` | `.objective_value / .fluxes / .flux(r) / .flux_table() / .active_reactions` | 最优目标值、通量分布与活性反应 |
| `knockout` | `(model, reaction, objective)` | 反应敲除（界置零重优化）→ 敲除后 `FBAResult` |
| `flux_variability` | `(model, objective, fraction=0.9)` | 通量变异性分析 → `{反应: (min, max)}`；fraction ∈ (0, 1] |

## 26. 错误码与诊断约定

本库不使用数字错误码，而通过异常类型 + 消息文本表达错误语义。典型消息格式：

| 异常 | 消息示例 | 建议处理 |
| --- | --- | --- |
| `ValidationError` | `T 必须大于 0 K` | 检查输入范围与单位 |
| `DimensionalityError` | `量纲不兼容: 'm' -> 's'` | 核对物理量与单位符号 |
| `BackendNotFoundError` | `后端 'cantera' 不可用，请执行: pip install 'pylab-science[process]'` | 按提示安装对应 extras |
| `ConvergenceError` | `谱峰拟合未收敛: ...` | 调整初值、峰数或容差 |
| `DataNotFoundError` | `未找到 Antoine 系数: 'xxx'` | 换用收录物质或扩展数据表 |

需要统一捕获时使用 `except pl.PylabError as exc:`。
