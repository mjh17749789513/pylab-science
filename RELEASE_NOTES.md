# pylab-science 发布说明

发布日期：2027-01-02 ｜ 许可证：MIT（版权持有人：莫谨豪）｜ Python ≥ 3.10 ｜ 核心依赖：NumPy / SciPy / Matplotlib

## 0.8.0 — 跨学科扩展五大模块（2027-01-02）

**新增模块（19 → 24）**
- `materials`：`Lattice` 六参数晶格（体积、基矢矩阵、倒晶格、`d_hkl` 面间距、cubic/tetragonal/orthorhombic/hexagonal 快捷构造）、`Structure`（分数坐标折叠、最小镜像距离、近邻查询、理论密度、化学式约简、CIF 读写回环）、`xrd_pattern` 粉末 XRD 近似模拟（Bragg 峰位精确、|F|²·Lorentz-偏振、简并晶面按 2θ 合并；教学演示级近似）
- `echem`：等效电路字符串解析（`R`/`C`/`CPE`/`W`，串联 `-`、并联 `p(...)`）、`simulate_eis` / `fit_eis`（归一化最小二乘、标准误、卡方、`predict`）、`cycle_analysis`（库仑效率/保持率/衰减率，CE>110% 拦截）、`dqdv` 微分容量、`baseline_als`（AsLS）与 `baseline_arpls` 基线校正
- `econometrics`：R 风格公式 OLS（`I(...)`、`np.log(...)`、`- 1` 去截距、共线检测、受限内建求值）、HC0–HC3 异方差稳健协方差、`iv_2sls`（方括号内生 ~ 工具语法、阶识别检查）、`panel_fe`（组内估计、可选时间效应、组内 R²）；`OLSResult` 输出完整推断表与 R 风格 `summary()`；支持 dict / pandas DataFrame
- `structbio`：PDB 列格式解析（ATOM/HETATM、多模型取首帧）、原子选择与 Cα 提取、原子间距与链间接触、`Trajectory` 多 MODEL 轨迹 RMSD / 回旋半径序列、`superpose_rmsd` Kabsch 刚体叠合（返回补全平移）
- `sysbio`：`MetabolicModel` 化学计量矩阵模型（通量界、不可变、`with_bounds` 派生）、`fba` 通量平衡分析（稳态约束 + HiGHS、max/min）、`knockout` 反应敲除、`flux_variability` 通量变异性分析

**测试与文档**
- 新增 5 个测试文件 43 项（materials 10 / echem 8 / econometrics 9 / structbio 8 / sysbio 8），全量测试套件与 doctest 回归通过
- `README.md`、`USER_GUIDE.md`（24 模块，新增 §20–§24）、`API_REFERENCE.md`（新增 §21–§25，错误码顺延 §26）、`DEMOS.md`、`INDEX.md`、`ARCHITECTURE.md`、`CHANGELOG.md`、`CITATION.cff`、`pyproject.toml` 同步 0.8.0

## 0.7.0 — 数值方法五大模块、迭代求解器重写与契约澄清（2027-01-02）

**新增模块（16 → 19）**
- `special`：Bessel J/Y、连带 Legendre、Hermite、广义 Laguerre、Gamma / Beta、erf / erfc，统一阶数与定义域校验，标量返回 float / 数组返回 ndarray
- `optimize`：`minimize`（BFGS / Nelder-Mead）、`curve_fit`（参数自动推断、`sigma` 加权、支持 `params, cov` 解包）、`leastsq`；`OptimizeResult` / `CurveFitResult`
- `pde`：一维热传导与波动方程，显式 + Crank-Nicolson；边界条件 `None` / 常数 / `f(t)` / `("dirichlet", …)` / `("neumann", …)`；`PDEResult.u` 形状 `(n_t + 1, n_x)`
- `calculus` 扩展：`dblquad`、`tplquad`、`monte_carlo_integrate`（`MonteCarloResult(value, error, n, dim)`，固定 seed 可复现）
- `core.uncertainty`：`Uncertainty(value, sigma, unit)` 一阶高斯传播、`exp_uncertainty` / `log_uncertainty`、与 `Quantity` 互操作；顶层导出 `pl.Uncertainty`

**修复与核实（0.6.9 缺陷报告 3 项）**
- **P0 `cg` 谎报收敛（属实，已重写）**：`diag(-1,1,1,1,1)`、不定、奇异不相容系统原本返回 `converged=True, iterations=0`。`linalg.cg` 改为自带共轭梯度：非对称入口抛 `ValidationError`、`pᵀAp ≤ 0` 抛 `ConvergenceError`、真实残差复核、真实迭代计数；`gmres` / `bicgstab` 回调统计迭代并用真实残差复核
- **P1 热化学单位（原实现正确，文档与便利性补强）**：`ReactionResult.delta_H` / `delta_G` 为 SI 的 J/mol（字段注释与 API 参考原已写明）；新增 `delta_H_kJ` / `delta_G_kJ` 便捷属性，文档加粗单位契约
- **`ode.solve` 的 `y` 形状（实测与 `solve_ivp` 一致，文档加粗）**：`(n_states, n_points)`；取终值写 `y[:, -1]`、取分量写 `y[i, :]`，与 `odeint` 相反

**测试与文档**
- 新增 6 个测试文件 38 项（迭代守卫 9、special 5、optimize 7、pde 7、积分/不确定度 6、契约 4），全量 **261** 项全部通过；新增 doctest 全部通过
- 新增 `examples/advanced_numerics_demo.py`（2×3 图版 `outputs/advanced_numerics_demo.png`）；归档 `examples/demo_chem_db.py`、`examples/demo_physics_math.py`
- `README.md`、`USER_GUIDE.md`（19 模块，新增 §1.7 / §4.1 / §17–§19）、`API_REFERENCE.md`（新增 §1.7、§18–§20，修正错误码章节编号）、`DEMOS.md`、`INDEX.md`、`ARCHITECTURE.md`、`CHANGELOG.md`、`DEFECT_REPORTS.md` 同步 0.7.0

## 0.6.9 — 文档规范化、Demo 统一化与空守恒集诊断（2027-01-02）

**核实与改进**
- 用户 Demo 报告「Robertson 体系守恒量返回空列表」：逐条核实确认**非 0.6.8 漏检**。Demo 中 `2B→C` 与 `B+C→A` 的计量列和为 `-1/-1/0`，计量矩阵 3×3 满秩（det=-2），`A+B+C` 沿轨迹从 1.0 降至 0.377349，不存在任何线性守恒量；改用经典 Robertson（C 作催化剂，列和全零）后 0.6.8 即给出 `A+B+C` 守恒量，漂移 `4.44e-16`
- 空守恒集显式告知：`ReactorResult.message` 在无守恒量时写明「无计量线性守恒量（漂移检查不适用）」，避免 `drift=0.00` 被误读为保险已接上；`_conservation_laws` 文档补充「Σν 列和为零 ⟹ 必存在总摩尔守恒量」充要判据
- 新增 5 项回归（经典 Robertson 守恒量、严格计量空守恒集、500 例随机列和为零张成属性测试、单反应守恒基），测试总数 **217**，全部通过

**文档与 Demo**
- 新增四段式主演示 `examples/pylab_demo.py`（动力学与守恒量 / 速率约定对照 / 光谱双峰定位 / 热力学与异常防护）
- 原「专项研究」统一归入 Demo 体系：脚本保留在 `examples/`，报告迁至 `docs/demos/`，新增 `docs/DEMOS.md`；README 与文档索引移除独立专项研究入口
- 重写 `docs/USER_GUIDE.md` 为覆盖 16 个模块全部公开 API 的规范化教程（28 段代码块全部实测可运行）；同步 `docs/API_REFERENCE.md`、`docs/INDEX.md`；统一作者署名「莫谨豪」与版本号 `0.6.9`

## 0.6.8 — 多反应守恒量漏检修复（2027-01-01）

**修复**
- 0.6.7 的 SVD 零空间基 + ±2 整数组合搜索在多反应体系下漏检守恒量（5000 例随机扫描 149 例漏检，典型 `A+B→C, C→A+B, A→D, D→A` 仅返回浮点系数）
- 改为精确有理数高斯-约当消元（`Fraction` + 清分母约分 + L1 格基简化），直接产出完整整数守恒基；同一扫描漏检 **0**
- 新增 9 项多反应回归（含 300 例随机完整性/正交性/整数性属性测试），测试总数 **214**，全部通过

## 0.6.7 — 化学计量守恒量自动诊断（2027-01-01）

**新增与澄清**
- `solve_reactor` 由化学计量矩阵左零空间自动推导全部独立线性守恒量 `s·c = const`，结果新增 `ReactorResult.conserved_quantities` 与 `invariant_drift`；漂移超过 `1e-5` 时在 `message` 告警，并在 `message` 中列明实际守恒关系
- 澄清 `2B→C`（`ν=(-2,+1)`）的守恒量是 `B+2C=1`（原子数），摩尔总浓度 `B+C` 因 2→1 合成而减半属化学计量结果；最小复现 `B(40)=4.48102334e-10, C(40)=0.5` 逐位命中，与同方程 scipy 直调相对误差 ≤ 4×10⁻¹⁶，截断零次触发
- 不引入单步 `r·dt` 反应进度钳制（会改写 ODE 方程本身）；刚性体系继续使用 `BDF`/`LSODA`/`Radau`
- 新增 13 项守恒量与解析解回归测试，测试总数 **205**，全部通过

## 0.6.6 — 计量契约静默错误修复（2027-01-01）

**修复（0.6.5 实测归因）**
- 拦截"产物计量误传第 4 个参数 `order`"：`Reaction(name, stoichiometry, k, order)` 的第 4 参为速率级数而非产物计量；误传会令速率依赖产物浓度、生成平线或发散且 `success=True`。现构造期即抛 `ValidationError`，附原因与正确写法示例
- 新增 `products` 关键字：支持 `Reaction("A->B", {"A": -1}, 1.0, products={"B": 1})` 分栏书写并合并进 `stoichiometry`
- `solve_reactor` 新增平线轨迹诊断：初始反应速率非零而浓度全程恒初值时，在 `message` 中告警
- 新增 5 项数值正确性回归（A→B 解析解 A=e^-kt、可逆平衡 0.2/0.8、误传拦截、products 关键字、平线告警），测试总数 **192**，全部通过

## 0.6.5 — 形状防御、导入遮蔽防护与单位语义透明化（2027-01-01）

**修复与加固（社区全 API 扫描报告 4 项，逐条实测核实）**
- **`solve_reactor` 形状防御（P0，官方 wheel 未复现崩溃）**：开发树与干净 PyPI 环境 6 种组合全部正常；仍对 `y_init` / `rhs` 输入 / `sol.y` / `sol.t` 全面 `atleast_1d`/`atleast_2d` 归一，0 维状态按物种数广播，杜绝 0 维索引崩溃
- **导入遮蔽防护**：`pylab_science` 校验加载的 `pylab` 实现包路径必须属于本发行版，否则清缓存重导或抛出带路径诊断的 `ImportError`，防止外部旧版同名模块静默接管 API
- **`arrhenius_fit` 单位契约透明化**：Ea 原本即 SI 单位 J/mol（85227.5 J/mol = 85.23 kJ/mol，与 `arrhenius_rate` 输入一致）；docstring 明确约定，新增 `return_quantity=True` 返回 `Quantity(Ea, "J/mol")` 可 `.to("kJ/mol")`
- **`structure.angle` 苯环用法澄清**：以 b 为顶点，`angle(C6, C1, C2)` 给 120° 化学键角；以环心为顶点给 60° 中心角（等边三角形），非补角错误；docstring 增苯环示例与双断言回归；`vector_angle` 为三参别名
- 新增 `tests/test_shape_and_smoke_065.py`（10 项，含 `examples/demo.py` 动力学算例出数冒烟），测试总数 177 → **187**，全部通过

## 0.6.4 — 反应器 ODE 可靠性修复（2027-01-01）

**修复（社区缺陷报告 4 项，实测核实后处理）**
- **#1 无反应物反应静默零级（严重）**：纯生成/湮灭反应（计量全为正）此前静默按零级处理、浓度线性无界增长且无警告；现构造期即抛 `ValidationError`，要求显式 `order={}` 声明零级意图（附注：报告的量级数字未复现，实测为线性而非指数爆炸）
- **#2 速率约定歧义 + 容差标尺（严重，报告原称"进程崩溃"，实测未复现崩溃）**：docstring 全面写明 k 为反应进度速率口径（r = k·∏cⁿ，物种速率 = νᵢ·r）及文献 k 值换算方法；`atol` 新增按物种字典形式；新增 `max_steps` 上限（默认 100 万，超限抛 `ConvergenceError` 并建议刚性求解器）；nfev > 50 万附耗时告警；右端函数预编译为整数索引序列提速约 3 倍；非有限值包装为带诊断信息的异常
- **#3 `n_points` 语义澄清（中）**：docstring 明确其只控制输出网格密度、不影响精度；新增 `max_step` 参数控制内部步长
- **#4 负浓度截断透明化（升级发现）**：实测发现**全负不动点伪解风险**（隐式求解器迭代点整体落入负卦限时可静默收敛到全负伪解）；现截断调用占比 >5% 时 message 自动告警并提示 `clip_negative=False` 复核，新增 `clip_negative` 参数
- 测试总数 163 → **177**，全部通过；新增 `max_step` / `max_steps` / `clip_negative` / atol 字典均为带默认值关键字参数，既有调用完全兼容

## 0.6.3 — 通用 ODE 与数值分析扩展（2027-01-01）

**新增**
- **`pylab.ode`**：通用 ODE 求解——自适应 `solve`（RK45/RK23/DOP853/Radau/BDF/LSODA，刚性方程支持）与固定步长 `euler` / `rk4`，统一返回 `ODEResult`
- **`pylab.calculus`**：数值分析——`derivative` / `second_derivative` / `gradient`（求导）、`integrate` / `integrate_values`（Simpson/梯形积分）、`find_root` / `newton_root`（求根）、`interpolate`（三次样条/线性插值）
- **`pylab.signal.denoise`**：降噪——`moving_average`、`savgol_denoise`、`median_filter`、`lowpass_filter`（零相位巴特沃斯）
- **linalg 扩充**：`trace`、`matrix_power`、`kron`、`cross`

**修复（社区缺陷报告 5 项，实测核实后处理）**
- `structure.angle` 文档明确「b 为顶点原子」语义 + 新增 `vector_angle` 别名（实现经水分子 104.52° 验证，本就正确）
- `wavenumber_to_wavelength` / `wavelength_to_energy` 新增 `return_quantity=True` 量纲返回（默认行为不变）
- `SVDResult` / `QRResult` / `EigenResult` / `LeastSquaresResult` 支持 numpy 风格解包（`u, s, vh = svd(A)`）
- `half_life(None, k)` 一级反应免传 c0（实测发现原版此处实际抛异常，现已真正可用）
- 测试总数 133 → **163**，全部通过（含 13 个可选后端真实调用总检）；既有数值算法零改动

## 0.6.2 元数据修正（2027-01-01）

- `pyproject.toml` 的 `project_urls`（Homepage / Documentation / Repository / Issues / Changelog）修正为 `github.com/mjh17749789513/pylab-science`（0.6.1 误随 0.6.0 元数据带出死链）。**代码与 0.6.1 完全一致**，PyPI 侧栏链接自本版起生效。

## 0.6.1 修复与增强（2027-01-01）

- **对数域平衡常数**：`ReactionResult` 新增 `log10_K` 字段。强放热/强吸热反应（|ΔG| 超出 exp 线性域）不再抛出 `ConvergenceError`，`K` 记为 `inf` / `0.0`，`log10_K` 始终给出精确有限值，`delta_H` / `delta_S` / `delta_G` 完整返回。
- **自定义物种注册接口**：`pylab.data.reference.register_species(name, dHf_kJ, S_molar)` 支持运行时注册自定义热化学物种（含重复注册保护与负熵校验）；内置表新增液态苯、甲苯、乙醇、甲醇、丙酮 5 个有机物（NIST / CRC 数据）。
- **温度入参一致性**：`antoine_vapor_pressure` / `boiling_point_antoine` 等热力学接口的温度参数现支持带单位字符串（如 `"80.1 degC"`），与压力参数行为一致。
- **README 首屏辨析**：明确本库与 `matplotlib.pylab` 无任何关系，补充命名隔离说明。
- **许可**：LICENSE 版权持有人署名更新为「莫谨豪」。
- 新增 8 项回归测试，测试总数 125 → **133**（全部通过，含 13 个可选后端真实调用总检）。

## 0.6.0（2027-01-01）

- **稀疏矩阵与迭代求解器（`pylab.linalg.sparse`）**：`sparse_matrix`（COO 三元组构造，支持 csr / csc / coo / lil / dia / bsr 六种存储格式）、`to_sparse` / `to_dense` / `nnz`、直接法 `spsolve`（相对残差校验 + 奇异矩阵检测）、Krylov 迭代法 `cg` / `gmres` / `bicgstab`（返回 `SparseSolveResult`：solution / iterations / residual / converged）与 `spmatmul`（稀疏×稀疏、稀疏×稠密）。
- **新增适配器**：`ChempyAdapter`（chempy 化学方程式配平，能力标签 `equilibrium`）、`PymatgenAdapter`（pymatgen 晶胞体积 / CIF 晶体密度，能力标签 `crystals`）。
- **13 个可选后端全部实测通过**：pint 0.26.2、thermo 0.6.1、rdkit 2026.9.3、ase 3.30.0、cantera 3.2.0、periodictable 2.1.0、chempy 0.10.2、pymatgen 2026.10.24、pandas 3.0.2、xarray 2026.12.0。

## 0.6.0 修复

- `PeriodicTableAdapter` 真实路径失效（`pt.elements["Fe"]` 按原子序数索引抛 KeyError 并静默回退）→ 改为 `pt.elements.symbol("Fe")`。
- 继承 0.5.0 系列修复：示例脚本跨平台路径、thermo `Psat` 单位与温度语义、RDKit / ASE 子模块导入、Cantera `composition` 参数、文档与实现一致性等，详见 `docs/CHANGELOG.md`。

## 测试

- 开发期间 `pytest` **125 项全部通过**（测试仅保留在开发仓库；发布包与 PyPI 分发不包含测试）。
- `twine check dist/*` 全部 PASSED。

## 发布内容

- `pylab_science-0.6.0-py3-none-any.whl`（wheel，63 文件，不含测试）
- `pylab_science-0.6.0.tar.gz`（sdist，109 文件，不含测试与生成产物）

## 安装

```bash
# 本地发布件：
pip install dist/pylab_science-0.6.0-py3-none-any.whl

# PyPI 发布后：
pip install pylab-science            # 核心版（NumPy / SciPy / Matplotlib）
pip install "pylab-science[all]"     # 含全部可选后端
```
