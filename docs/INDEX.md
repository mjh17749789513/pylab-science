# pylab-science 文档导航

> 作者：jinhao mo ｜ 版本：0.6.1 ｜ 许可证：MIT

本目录包含 `pylab-science` 的完整文档体系。建议按下列路径阅读。

## 阅读路径

| 读者 | 推荐顺序 |
| --- | --- |
| 首次使用者 | [安装](INSTALLATION.md) → [用户指南](USER_GUIDE.md) → [快速开始](../README.md#快速开始) |
| 科研人员 / 教学 | [用户指南](USER_GUIDE.md) → [H₂O 专项研究](H2O_STUDY.md) → [H₂O 真实数据验证](H2O_VALIDATION.md) → [多物质验证](SUBSTANCE_VALIDATION.md) → [API 参考](API_REFERENCE.md) |
| 二次开发 / 插件作者 | [架构设计](ARCHITECTURE.md) → [开发规范](DEVELOPMENT.md) → [API 参考](API_REFERENCE.md) |
| 发布与维护者 | [开发规范](DEVELOPMENT.md#构建与发布) → [贡献指南](CONTRIBUTING.md) → [变更记录](CHANGELOG.md) |

## 文档清单

| 文件 | 定位 | 核心内容 |
| --- | --- | --- |
| [INSTALLATION.md](INSTALLATION.md) | 安装手册 | 环境要求、安装方式、extras 分组、自检与故障排查 |
| [ARCHITECTURE.md](ARCHITECTURE.md) | 架构设计 | 五层架构、包布局、单位契约、后端降级、插件机制、命名隔离 |
| [USER_GUIDE.md](USER_GUIDE.md) | 使用教程 | 单位、热力学、结构、光谱、动力学、绘图、IO、异常处理的完整示例 |
| [API_REFERENCE.md](API_REFERENCE.md) | API 手册 | 全部 14 个子包的公开 API 签名、参数、返回值与异常 |
| [H2O_STUDY.md](H2O_STUDY.md) | H₂O 专项研究 | 水的相平衡、物性、热化学、解离与光谱模型、结论与图版 |
| [H2O_VALIDATION.md](H2O_VALIDATION.md) | H₂O 真实数据验证 | 18 组指标 / 94 个 IAPWS / NIST / CRC 参考点的误差统计、成因与改进建议 |
| [SUBSTANCE_VALIDATION.md](SUBSTANCE_VALIDATION.md) | 多物质真实数据验证 | 乙醇 / KCl / MnO₂ 的通用材料模型、17 组指标 / 50 个权威参考点误差分析与改进建议 |
| [ARTIFACTS.md](ARTIFACTS.md) | 产物集成与整理 | CSV / JSON / Matplotlib 产物统一读写、按主题整理、清单与 SHA-256 校验、`pylib` 兼容入口 |
| [DEVELOPMENT.md](DEVELOPMENT.md) | 开发手册 | 代码规范、逐行注释约定、测试门禁、构建与发布流程 |
| [CONTRIBUTING.md](CONTRIBUTING.md) | 贡献指南 | Issue/PR 流程、提交规范、行为准则 |
| [SECURITY.md](SECURITY.md) | 安全策略 | 支持版本、漏洞报告、安全设计边界 |
| [CHANGELOG.md](CHANGELOG.md) | 变更记录 | 版本历史与兼容性说明 |
| [CITATION.cff](../CITATION.cff) | 引用元数据 | 学术引用标准格式 |

## 快速索引

- 单位与量纲：`pl.Quantity`、`pl.core.convert`、`pl.core.dimensionality`
- 状态方程：`pl.thermo.ideal_gas_pressure`、`pl.thermo.van_der_waals_pressure`、`pl.thermo.peng_robinson_pressure`
- 相平衡：`pl.thermo.antoine_vapor_pressure`、`pl.thermo.boiling_point_antoine`、`pl.thermo.clausius_clapeyron`
- 分子式：`pl.structure.Formula`、`pl.structure.molecular_weight`
- 分子几何：`pl.structure.distance`、`pl.structure.angle`、`pl.structure.dihedral`、`pl.structure.rmsd`
- 光谱：`pl.spectroscopy.Spectrum`、`pl.spectroscopy.voigt`、`pl.spectroscopy.fit_peaks`
- 动力学：`pl.kinetics.Reaction`、`pl.kinetics.solve_reactor`、`pl.kinetics.solve_equilibrium`
- 线性代数：`pl.linalg.solve`、`inv`、`det`、`eig`、`eigh`、`svd`、`qr`、`cholesky`、`lstsq`、`norm`、`rank`、`cond`
- FFT 频域：`pl.signal.fft`、`ifft`、`rfft`、`irfft`、`fftfreq`、`fftshift`、`power_spectrum`、`next_fast_len`
- 绘图：`pl.plotting.set_style`、`pl.plotting.plot_spectrum`、`pl.plotting.save_figure`
- H₂O 研究：`pl.research.h2o.study`、`saturation_pressure`、`liquid_properties`、`ionization`、`formation_thermodynamics`、`eos_comparison`、`ir_spectrum`
- H₂O 真实数据对比：`pl.research.h2o_validation.validate_all`、`compare_series`、`compare_viscosity`、`summary_table`
- 通用材料模型：`pl.research.materials.crystal_density`、`born_lande_lattice_energy`、`rackett_liquid_density`、`vant_hoff_solubility`、`thermal_decomposition_temperature`
- 多物质真实数据对比：`pl.research.substance_validation.validate_all`、`validate_substance`、`calculate`、`compare_kcl_lattice_energy`、`compare_mno2_decomposition_temperature`
- 产物集成与整理：`pl.io.artifacts.write_csv`、`read_csv`、`write_json`、`read_json`、`export_bundle`、`validate_bundle`、`plot_csv_series`、`plot_grade_overview`、`plot_artifact_summary`（亦可 `import pylib as pl`）
- 自检命令：`pylab-check version | backends | data`、`pylib-check version | backends | data`

## 文档约定

- 所有能量与焓的 SI 基准单位为 `J`、`J/mol`；文档示例中为便于阅读常换算为 `kJ/mol`。
- 所有温度为热力学温度 `K`；输入 `degC`、`degF` 时由 `Quantity` 自动换算。
- 所有压强 SI 基准单位为 `Pa`；支持 `kPa`、`MPa`、`bar`、`atm`、`mmHg`、`torr`。
- 标注"可选后端"的接口在后端缺失时会自动回退到内置实现，或抛出 `BackendNotFoundError` 并给出安装命令。
