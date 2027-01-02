# pylab-science 文档导航

> 作者：莫谨豪 ｜ 版本：0.7.0 ｜ 许可证：MIT

本目录包含 `pylab-science` 的规范化文档体系。教程按 19 个模块完整覆盖公开 API；全部可运行示例（含原专项研究案例）统一归入 Demo 演示。

## 阅读路径

| 读者 | 推荐顺序 |
| --- | --- |
| 首次使用者 | [安装](INSTALLATION.md) → [规范化教程](USER_GUIDE.md) → [Demo 演示](DEMOS.md) → [快速开始](../README.md#快速开始) |
| 科研人员 / 教学 | [规范化教程](USER_GUIDE.md) → [Demo 演示](DEMOS.md) → [Demo 案例报告](demos/H2O_STUDY.md) → [API 参考](API_REFERENCE.md) |
| 二次开发 / 插件作者 | [架构设计](ARCHITECTURE.md) → [开发规范](DEVELOPMENT.md) → [API 参考](API_REFERENCE.md) |
| 发布与维护者 | [开发规范](DEVELOPMENT.md#构建与发布) → [贡献指南](CONTRIBUTING.md) → [变更记录](CHANGELOG.md) |

## 文档清单

| 文件 | 定位 | 核心内容 |
| --- | --- | --- |
| [INSTALLATION.md](INSTALLATION.md) | 安装手册 | 环境要求、安装方式、extras 分组、自检与故障排查 |
| [ARCHITECTURE.md](ARCHITECTURE.md) | 架构设计 | 五层架构、包布局、单位契约、后端降级、插件机制、命名隔离 |
| [USER_GUIDE.md](USER_GUIDE.md) | 规范化教程 | 19 个模块全部公开 API 的逐节讲解与可运行示例 |
| [API_REFERENCE.md](API_REFERENCE.md) | API 手册 | 全部公开 API 的签名、参数、返回值与异常 |
| [DEMOS.md](DEMOS.md) | Demo 演示 | 四段式主演示、0.7.0 三套专题 Demo、原专项研究 Demo 案例归档、产物与守恒量判读 |
| [demos/H2O_STUDY.md](demos/H2O_STUDY.md) | Demo 案例报告 | H₂O 相平衡、物性、热化学、解离与光谱模型 |
| [demos/H2O_VALIDATION.md](demos/H2O_VALIDATION.md) | Demo 案例报告 | H₂O 18 组指标 / 94 个 IAPWS / NIST / CRC 参考点误差统计 |
| [demos/SUBSTANCE_VALIDATION.md](demos/SUBSTANCE_VALIDATION.md) | Demo 案例报告 | 乙醇 / KCl / MnO₂ 17 组指标 / 50 个参考点误差分析 |
| [ARTIFACTS.md](ARTIFACTS.md) | 产物集成与整理 | CSV / JSON / Matplotlib 产物统一读写、清单与 SHA-256 校验、`pylib` 兼容入口 |
| [DEVELOPMENT.md](DEVELOPMENT.md) | 开发手册 | 代码规范、逐行注释约定、测试门禁、构建与发布流程 |
| [DEFECT_REPORTS.md](DEFECT_REPORTS.md) | 缺陷核实档案 | 逐轮社区缺陷报告的实测、归因与处理结论 |
| [CONTRIBUTING.md](CONTRIBUTING.md) | 贡献指南 | Issue/PR 流程、提交规范、行为准则 |
| [SECURITY.md](SECURITY.md) | 安全策略 | 支持版本、漏洞报告、安全设计边界 |
| [CHANGELOG.md](CHANGELOG.md) | 变更记录 | 版本历史与兼容性说明 |
| [CITATION.cff](../CITATION.cff) | 引用元数据 | 学术引用标准格式 |

## 快速索引（按教程模块）

- `core`：`Quantity`、`convert`、`dimensionality`、`to_si_value`、`PylabError`、`ValidationError`、`as_array`、`require_temperature`、`get_config`、`option_context`、`register_backend`、`Uncertainty`、`exp_uncertainty`、`log_uncertainty`
- `linalg`：`solve`、`lstsq`、`cholesky`、`qr`、`svd`、`eig`、`eigh`、`kron`、`cross`、`trace`、`matrix_power`、`sparse_matrix`、`spsolve`、`cg`（自带实现，含对称性 / 正定性守门）、`bicgstab`、`gmres`
- `ode`：`solve`、`euler`、`rk4`、`ODEResult`（`y` 形状 `(n_states, n_points)`，与 `solve_ivp` 一致）
- `special`：`bessel_j`、`bessel_y`、`legendre_p`、`hermite_h`、`laguerre_l`、`gamma`、`beta`、`erf`、`erfc`
- `optimize`：`minimize`、`curve_fit`、`leastsq`、`OptimizeResult`、`CurveFitResult`
- `pde`：`heat_equation`、`wave_equation`、`PDEResult`
- `calculus`：`derivative`、`second_derivative`、`gradient`、`integrate`、`integrate_values`、`dblquad`、`tplquad`、`monte_carlo_integrate`、`MonteCarloResult`、`find_root`、`newton_root`、`interpolate`
- `signal`：`fft`、`ifft`、`rfft`、`irfft`、`fft2`、`fftfreq`、`rfftfreq`、`fftshift`、`power_spectrum`、`next_fast_len`、`moving_average`、`savgol_denoise`、`median_filter`、`lowpass_filter`
- `structure`：`Element`、`Formula`、`element_mass`、`molecular_weight`、`distance`、`angle`、`vector_angle`、`dihedral`、`center_of_mass`、`radius_of_gyration`、`kabsch_align`、`rmsd`
- `thermo`：`ideal_gas_pressure`、`ideal_gas_volume`、`ideal_gas_density`、`compressibility_factor`、`van_der_waals_pressure`、`peng_robinson_pressure`、`gibbs_energy`、`enthalpy_change`、`entropy_change`、`reaction_thermochemistry`（`delta_H`/`delta_G` 为 J/mol，`delta_H_kJ`/`delta_G_kJ` 为 kJ/mol）、`equilibrium_constant_from_gibbs`、`antoine_vapor_pressure`、`boiling_point_antoine`、`antoine_metadata`、`clausius_clapeyron`、`van_der_waals_constants`、`reduced_properties`、`register_species`
- `kinetics`：`arrhenius_rate`、`arrhenius_fit`、`rate_of_reaction`、`integrated_rate_law`、`half_life`、`Reaction`、`ReactorResult`、`solve_reactor`、`reaction_quotient`、`solve_equilibrium`、`EquilibriumResult`、`titration_curve`、`TitrationResult`
- `spectroscopy`：`gaussian`、`lorentzian`、`voigt`、`convolve_spectrum`、`simulate_spectrum`、`simulate_ir_peaks`、`nmr_multiplet`、`fit_peaks`、`beer_lambert`、`absorbance_to_transmittance`、`transmittance_to_absorbance`、`wavenumber_to_wavelength`、`wavelength_to_energy`
- `data`：`ELEMENTS`、`ANTOINE_COEFFICIENTS`、`STANDARD_THERMO`、`IR_GROUPS`、`get_element`、`get_antoine`、`get_thermo`、`register_species`
- `io`：`read_csv`、`read_json`、`write_csv`、`write_json`、`load_spectrum_csv`、`load_xyz`、`save_results_json`、`Artifact`、`ArtifactBundle`、`ArtifactManifest`、`classify_artifact`、`collect_artifacts`、`describe_file`、`export_bundle`、`validate_bundle`、`organize_outputs`、`sha256_file`、`plot_artifact_summary`、`plot_csv_series`、`plot_grade_overview`
- `plotting`：`plot_spectrum`、`plot_kinetics`、`plot_titration`、`plot_phase_curve`、`plot_reaction_energy`、`set_style`、`get_style`、`save_figure`
- `adapters`：`ChempyAdapter`、`PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`PymatgenAdapter`、`CanteraAdapter`、`find_backend_for_capability`
- `research`（Demo 案例入口）：`h2o.study`、`h2o.saturation_pressure`、`h2o.liquid_properties`、`h2o.ionization`、`h2o.formation_thermodynamics`、`h2o.eos_comparison`、`h2o.ir_spectrum`、`h2o_validation.validate_all`、`materials.crystal_density`、`substance_validation.validate_all`
- `compat`：`get_matplotlib_pylab`
- `cli`：`pylab-check version | backends | data`（兼容别名 `pylib-check`）

## 文档约定

- 所有能量与焓的 SI 基准单位为 `J`、`J/mol`；文档示例中为便于阅读常换算为 `kJ/mol`。
- 所有温度为热力学温度 `K`；输入 `degC`、`degF` 时由 `Quantity` 自动换算。
- 所有压强 SI 基准单位为 `Pa`；支持 `kPa`、`MPa`、`bar`、`atm`、`mmHg`、`torr`。
- 标注"可选后端"的接口在后端缺失时会自动回退到内置实现，或抛出 `BackendNotFoundError` 并给出安装命令。
