# 变更记录

本项目遵循 [语义化版本 2.0.0](https://semver.org/lang/zh-CN/)。

## [0.8.0] - 2027-01-02

### 新增（跨学科扩展五大模块，模块数 19 → 24）

- **`materials` 晶体材料**：`Lattice`（六参数晶格、基矢矩阵、体积、倒晶格、`d_hkl` 面间距、cubic/tetragonal/orthorhombic/hexagonal 快捷构造）、`Structure`（分数坐标折叠、最小镜像距离、近邻查询、理论密度、化学式约简、CIF 读写回环）、`xrd_pattern` 粉末 XRD 近似模拟（Bragg 峰位精确、结构因子 |F|²·Lorentz-偏振、按 2θ 桶合并简并晶面、峰位判定级精度——散射因子按原子序数简化，未含 Debye-Waller，不适用于定量精修）。
- **`echem` 电化学**：等效电路字符串解析器 `CircuitParser`（`R`/`C`/`CPE`/`W`，串联 `-`、并联 `p(...)`，组内逗号分隔）、`simulate_eis` / `fit_eis`（实部虚部堆叠归一化最小二乘、参数标准误、卡方、`predict` 重构）、电池循环 `cycle_analysis`（库仑效率、容量保持率、线性衰减率、最优/最差循环、CE>110% 拦截）、微分容量 `dqdv`（排序、中心差分、滑动平均平滑）、基线校正 `baseline_als`（AsLS）与 `baseline_arpls`（自适应权重、指数截断防溢出）。
- **`econometrics` 计量经济学**：R 风格公式 OLS `ols`（`I(...)`、`np.log(...)` 变换、`- 1` / `0 +` 去截距、完全共线检测、受限内建白名单 + 警告静默求值）、异方差稳健协方差 `HC0`–`HC3`（杠杆值夹心公式）、工具变量 `iv_2sls`（`y ~ x + [内生 ~ 工具]` 方括号语法、阶识别检查、两阶段三明治协方差）、面板固定效应 `panel_fe`（按实体组内去均值、可选时间虚拟变量、自由度扣除实体数、组内 R²）；`OLSResult` 统一输出系数/标准误/t/p/95% CI/R²/AIC/BIC/F 与 R 风格 `summary()` 文本表，支持 dict 与 pandas DataFrame 输入。
- **`structbio` 结构生物学**：PDB 列格式解析 `parse_pdb`（ATOM/HETATM、多模型取首帧、缺元素列启发式补全）、`PDBStructure`（链/残基名/残基号/元素/原子名选择、Cα 提取、原子间距、链间界面接触）、`Trajectory`（多 MODEL 轨迹解析、`rmsd_series` 首帧/平均构象参考、`radius_of_gyration_series`、原子子集选择）、`superpose_rmsd`（复用 `structure.geometry.kabsch_align`，返回补全平移后的完整刚体变换）。
- **`sysbio` 系统生物学**：`MetabolicModel` 化学计量矩阵模型（反应字典、通量界、不可变、`with_bounds` 派生）、通量平衡分析 `fba`（稳态 S·v=0、HiGHS 线性规划、max/min 双向）、反应敲除 `knockout`（界置零后重优化、不可行转 `ConvergenceError`）、通量变异性分析 `flux_variability`（目标值保持 fraction 比例内逐反应求 min/max 范围）。

### 文档同步

- `README.md`、`docs/USER_GUIDE.md`（24 模块，新增 §20–§24 五个跨学科模块章节，综合案例与错误码顺延为 §25/§26）、`docs/API_REFERENCE.md`（新增 §21–§25，错误码顺延为 §26）、`docs/INDEX.md`、`docs/ARCHITECTURE.md`、`CITATION.cff`、`pyproject.toml`。
- 新增测试 5 个文件 43 项用例（materials 10 / echem 8 / econometrics 9 / structbio 8 / sysbio 8），全量测试套件与 doctest 回归通过。


## [0.7.0] - 2027-01-02

### 新增（数值方法五大模块，模块数 16 → 19）

- **`special` 特殊函数**：`bessel_j`、`bessel_y`、`legendre_p`（含连带 `m`）、`hermite_h`、`laguerre_l`（广义 `alpha`）、`gamma`、`beta`、`erf`、`erfc`；委托 `scipy.special`，统一阶数与定义域校验（`Y_n` 要求 `x > 0`、`P_n^m` 要求 `m ≤ n` 且 `|x| ≤ 1`、`L_n^{(α)}` 要求 `α > -1`、`gamma` 拦截非正整数极点与溢出）；标量返回 `float`、数组返回 `ndarray`。
- **`optimize` 最优化与拟合**：`minimize(fun, x0, *, method="bfgs"|"nelder-mead"|"simplex", jac=None, tol=1e-8, maxiter=None)`、`curve_fit(f, xdata, ydata, p0=None, *, sigma=None, maxfev=None)`、`leastsq(func, x0, ...)`；结果类 `OptimizeResult` 与 `CurveFitResult`（不可变、`__slots__`，后者支持 `params, cov` 解包，`r2 = 1 − ss_res/ss_tot`）；BFGS 遇 SciPy `precision loss` 且返回点梯度已达 `max(10·tol, 1e-12)·max(1, |fun|)` 时判为收敛，其余未收敛抛 `ConvergenceError`。
- **`pde` 有限差分**：`heat_equation` 与 `wave_equation`，格式 `crank-nicolson`（`cn`）与 `explicit`；边界条件 `None` / 常数 / `f(t)` 回调 / `("dirichlet", …)` / `("neumann", …)`（虚节点消元）；显式越稳定界（`α·dt/dx² > 0.5`、`c·dt/dx > 1`）入口抛 `ValidationError`；三对角由 `solve_banded` 求解，`PDEResult.u` 形状 `(n_t + 1, n_x)`。热传导正弦模态与波动解析解误差均为 1e-5 量级。
- **多维积分**：`calculus.dblquad` / `tplquad`（`func(y, x)` / `func(z, y, x)`，积分限常数或回调）与 `monte_carlo_integrate`（优先向量化采样、`MonteCarloResult(value, error, n, dim)`、`error = volume·sqrt(var/n)`、固定 `seed` 复现）；`IntegrationWarning` / 非有限结果转 `ConvergenceError`。
- **`core.uncertainty` 不确定度传播**：不可变 `Uncertainty(value, sigma=0.0, unit="1")`（frozen dataclass），一阶高斯传播（加减 `hypot`、乘除偏导合成、整数次幂、`sqrt`、`to` 线性换算）、`exp_uncertainty` / `log_uncertainty`、与标量 `Quantity` 互操作；顶层导出 `pl.Uncertainty`、`pl.exp_uncertainty`、`pl.log_uncertainty`。

### 修复（0.6.9 缺陷报告核实后的处理）

- **P0 `cg` 对奇异 / 非正定矩阵谎报收敛 — 属实，已重写**：实测 `diag(-1,1,1,1,1)`、`[[2,1],[1,-1]]`、奇异不相容与对称奇异矩阵均返回 `converged=True, iterations=0, residual≈1e-9`；根因是 SciPy `cg` 的 `info` 只报迭代次数、不校验矩阵性质，而旧 `_iterative_solve` 把 `info=0` 当收敛并把迭代次数写死。0.7.0 `linalg.cg` 改为自带共轭梯度：入口校验对称性（`max|A−Aᵀ| > 1e-10·max|A|` 抛 `ValidationError`）、迭代中 `pᵀAp ≤ 0` 抛 `ConvergenceError`、收敛以真实残差 `‖b−Ax‖₂ ≤ tol·‖b‖₂` 复核、`iterations` 为真实迭代数、零右端项短路、多右端项 `ValidationError`；`gmres` / `bicgstab` 用回调统计真实迭代数并复核真实残差。`linalg/sparse.py` 迭代求解器整体重构。
- **P1 `reaction_thermochemistry` 单位契约 — 原实现正确，文档与便利性补强**：`delta_H` / `delta_G` 本就按 SI 的 J/mol 返回（字段注释与 API 参考第 137 行原已写明），甲烷燃烧 `delta_H=-802300 J/mol`、`delta_S=-5.08 J/(mol·K)`、`log10_K=140.29` 自洽；用户 demo 手动 `/1000` 打印才是 kJ。0.7.0 新增 `delta_H_kJ` / `delta_G_kJ` 便捷属性，并在 docstring、API 参考、教程中加粗写明单位契约。
- **`ode.solve` 的 `y` 形状 — 实测与 `solve_ivp` 一致，文档加粗**：`ODEResult.y` 形状为 `(n_states, n_points)`，与 `scipy.integrate.odeint` 的 `(n_points, n_states)` 相反；在 `ODEResult` / `solve` docstring 与 API 参考中加粗提醒取终值写 `y[:, -1]`、取分量写 `y[i, :]`，并修正旧 doctest 两处期望值。

### 测试与文档

- 新增 6 个测试文件共 38 项：`test_iterative_guards_070.py`（9 项，cg 对称性 / 正定性 / 奇异 / 迭代计数 / 多右端项）、`test_special_070.py`（5 项）、`test_optimize_070.py`（7 项）、`test_pde_070.py`（7 项）、`test_integral_uncertainty_070.py`（6 项）、`test_contracts_070.py`（4 项）；全量 **261** 项全部通过。
- 新增 Demo：`examples/advanced_numerics_demo.py`（2×3 图版导出 `outputs/advanced_numerics_demo.png`）；归档 `examples/demo_chem_db.py`、`examples/demo_physics_math.py`（来自用户附件，规范化路径、单位与 mathtext 字体）。
- 文档同步 0.7.0：`README.md`、`docs/USER_GUIDE.md`（19 模块，新增 §1.7 不确定度、§4.1 多维积分、§17–§19 special/optimize/pde）、`docs/API_REFERENCE.md`（新增 §1.7、§18–§20，修正重复的错误码章节编号为 §21，补充 ODE 形状与热化学单位契约）、`docs/DEMOS.md`、`docs/INDEX.md`、`docs/ARCHITECTURE.md`、`docs/CHANGELOG.md`、`docs/DEFECT_REPORTS.md`、发布树 `RELEASE_NOTES.md`、`CITATION.cff`、`pyproject.toml`。

## [0.6.9] - 2027-01-02

### 修复（空守恒集诊断）与文档规范化

- **空守恒集显式告知**：0.6.8 精确有理数消元在 `conserved_quantities=[]` 时 `invariant_drift=0.0`，容易被误读为"漂移检查已通过"。0.6.9 起在 `ReactorResult.message` 中明确写入「无计量线性守恒量（计量矩阵列和存在非零项；守恒量漂移检查不适用）」，并在 `_conservation_laws` docstring 中补充总摩尔守恒充要判据（每列 `Σ_i ν_i,j = 0` ⟹ `Σ_i c_i` 必在左零空间且必被检出）。
- **守恒量判据回归**：新增 `tests/test_conservation_laws_069.py`（5 项：经典 Robertson 守恒量 `A+B+C` 与漂移 `4.44e-16`、严格计量 `2B→C` 空守恒集与显式提示、500 例随机列和为零矩阵的总摩尔守恒张成属性测试、单反应守恒基精确性）；测试总数 **217**，全部通过。
- **Demo 统一化**：新增四段式演示 `examples/pylab_demo.py`（动力学与守恒量诊断 / 速率约定对照 / 光谱双峰定位 / 热力学与异常防护，导出 `outputs/pylab_demo_figure.png`）；原「专项研究」案例统一归入 Demo 体系，三份报告迁至 `docs/demos/`，新增 `docs/DEMOS.md` 索引。
- **教程规范化**：重写 `docs/USER_GUIDE.md`，按 16 个模块逐节覆盖 `core`、`linalg`、`ode`、`calculus`、`signal`、`structure`、`thermo`、`kinetics`、`spectroscopy`、`data`、`io`、`plotting`、`adapters`、`research`、`compat`、`cli` 全部公开 API；同步 `docs/INDEX.md`、`README.md`、`docs/API_REFERENCE.md`（补 `ode`、`calculus`、`signal.denoise`、`linalg` 新函数），并统一作者署名为「莫谨豪」、版本号为 `0.6.9`。
- **Demo 计量口径说明**：用户 Demo 中 `"r1": {"B": -2, "C": 1}` 与 `"r2": {"B": -1, "A": 1, "C": -1}` 的列和为 `-1/-1/0`，故 `A+B+C` 并非该体系守恒量、`conserved_quantities=[]` 属数学正确而非 0.6.8 漏检；若要复现经典 Robertson 总摩尔守恒，应使用 `C` 作催化剂的 `{"B": -1, "A": 1}` + `order={"B": 1, "C": 1}` 与 `{"B": -1, "C": 1}` + `order={"B": 2}`。

## [0.6.8] - 2027-01-01

### 修复（多反应守恒量漏检）

- **重写守恒量推导算法**：0.6.7 采用浮点 SVD 零空间基 + 小整数组合搜索（±2 倍、1..12 约分），在多反应体系下因零空间基被任意正交旋转、所需组合系数超出搜索范围而漏检（随机 5000 例扫描漏检 149 例，典型如 `A+B→C, C→A+B, A→D, D→A` 返回浮点系数）。0.6.8 改为**精确有理数高斯-约当消元**（`Fraction.limit_denominator(10**6)` + 清分母约分 + L1 格基简化），直接产出完整、精确、整洁的整数守恒基；同一 5000 例扫描漏检 **0**。
- **回归测试**：新增 `tests/test_conservation_laws_068.py`（9 项：耦合四反应整数守恒基、6 组历史漏检矩阵、300 例固定种子随机完整性/正交性/整数性属性测试、多反应 `solve_reactor` 守恒报告）；测试总数 **212**，全部通过。

## [0.6.7] - 2027-01-01

### 新增（化学计量守恒量自动诊断）

- **守恒量自动推导**：`solve_reactor` 由化学计量矩阵左零空间（SVD）推导全部独立线性守恒量 `s·c = const`，写入 `ReactorResult.conserved_quantities`，并在 `message` 中以可读形式列出（如 `2B→C, ν=(-2,+1)` 导出 `B + 2·C`，经典 Robertson 导出 `A + B + 2·C`）。新增 `ReactorResult.invariant_drift` 报告沿轨迹的最大相对漂移，超过 `1e-5` 时在 `message` 中告警，用以识别真实的数值失真。
- **守恒量语义澄清**：`2B→C`（`ν_B=-2, ν_C=+1`）的摩尔总浓度 `B+C` 从 1 降至 0.5 是**化学计量决定的**（2 分子合成 1 分子），守恒量是原子数 `B+2C=1`；显式传 `order={'B':2}` 结果逐位相同，证明与级数推断无关。若需摩尔总浓度恒定，应使用 `ν_B=-1, ν_C=+1` 配 `order={'B':2}` 的有效速率律。docstring 明确说明不应按单步反应进度截断 `r·dt`（会改变原 ODE 的解）。
- **实测归因**：最小复现 `B(40)=4.48102334e-10, C(40)=0.5, Σc=0.5` 逐位命中报告；pylab 与同方程 scipy 直调相对误差 ≤ 4×10⁻¹⁶，截断零次触发；解析解 `B=1/(1+2kt)`、`C=(1-B)/2` 完全吻合，无反应进度越界或数值积分失真。
- **回归测试**：新增 `tests/test_conservation_laws_067.py`（13 项：2B→C 解析解、显式 order 等价性、两种计量表示、Robertson 守恒量与 scipy 对照、多求解器/容差漂移稳定性、纯生成无守恒量、辅助函数边界）；测试总数 **203**，全部通过。

## [0.6.6] - 2027-01-01

### 修复（计量契约静默错误，0.6.5 实测归因）

- **拦截"产物计量误传第 4 参 `order`"**：`Reaction(name, stoichiometry, rate_constant, order)` 的第 4 参是速率级数而非产物计量。把产物字典误传为第 4 参时，`order` 键不含任何反应物 → 速率依赖产物浓度、初始为零，导致浓度曲线恒为初值（A→B, k=1, t=10 得 A=1.0/B=0.0）或可逆体系发散；过去无校验、`success=True` 静默返回。现 `Reaction.__post_init__` 构造期即抛 `ValidationError`，明确指出原因并给出正确写法示例。
- **新增 `products` 关键字参数**：允许按"反应物/产物"分栏书写，`Reaction("A->B", {"A": -1}, 1.0, products={"B": 1})` 自动合并进 `stoichiometry`，数值与单字典写法完全一致。
- **平线轨迹诊断**：`solve_reactor` 在"初始反应速率非零但全部物种浓度全程恒等于初值"时，于 `ReactorResult.message` 追加告警，提示检查 `stoichiometry` 产物计量与 `order` 级数设定，避免静默错误结果。
- **数值正确性回归**：新增 `tests/test_stoichiometry_contract_066.py`（5 项：产物误传拦截与诊断、`products` 关键字、线性 A→B 解析解 A=e^-kt、可逆 A⇌B 平衡 0.2/0.8、平线告警）；测试总数 **192**，全部通过。

### 说明

- 本轮问题源于调用约定误读，而非 ODE 积分内核错误；正确写法下 0.6.5 的 A→B / Robertson / 可逆体系数值均与解析解吻合。0.6.6 将这类误用从"静默错误"升级为"构造期显式报错"，并补充安全写法与结果诊断。

## [0.6.5] - 2027-01-01

### 修复与加固

- **`solve_reactor` 形状防御（社区报告 P0，实测未复现但已彻底加固）**：官方 0.6.4 wheel 在开发树与干净 PyPI 安装环境中 6 种调用组合均正常返回数值，未复现"0 维数组索引崩溃"；为杜绝此类风险仍统一加固：`y_init`、`rhs` 输入 `y`、结果矩阵 `sol.y` 与时间轴 `sol.t` 全部经 `np.atleast_1d` / `np.atleast_2d` 归一，0 维状态按物种数广播，行数不足时补零；新增 1 反应 / 2 反应可逆 / 3 反应刚性 / 单物种 / 0 维右端注入共 5 项形状回归。
- **导入遮蔽防护（`pylab_science/__init__.py`）**：校验加载到的 `pylab` 实现包真实路径必须位于本发行版 `src` 目录内，否则清除模块缓存重导；仍不匹配时抛出带路径诊断的 `ImportError`，防止环境中残留的旧版同名 `pylab` 模块静默接管 API（这是外部环境中"函数行为与官方 wheel 不符"的可能诱因）。
- **`arrhenius_fit` 单位语义透明化**：契约原本即为 SI 单位 J/mol（docstring、API 参考与 `arrhenius_rate` 的 `Ea` 默认单位一致），并非单位换算错误；为消除"85227.5 是 J 还是 kJ"的误读，重写 docstring 明确 SI 约定与示例，并新增 `return_quantity: bool = False`（为 True 时返回 `Quantity(Ea, "J/mol")`，可 `.to("kJ/mol")` 显式换算）。
- **`structure.angle` 苯环用法澄清（#A 补强）**：`angle(a, b, c)` 以 b 为顶点，`angle(C6, C1, C2)` 对苯环给 120° 化学键角；若把环中心作为 b，`angle(C1, 环心, C2)` 构成等边三角形，返回 60° 中心角而非补角错误。docstring 增加苯环对照示例，新增 120°/60° 双断言回归；`vector_angle` 为 `angle` 的三参别名（非两参向量函数）。

### 测试

- 新增 `tests/test_shape_and_smoke_065.py`（10 项：形状回归、0 维防御、苯环键角对照、Arrhenius 量纲、平衡/滴定/H2O 研究冒烟、`examples/demo.py` 演示算例出数冒烟）；修复 `test_top_level_isolation` 中硬编码版本号断言，改为与 `pyproject.toml` 一致；测试总数 **187**，全部通过。

## [0.6.4] - 2027-01-01

### 修复（依据社区缺陷报告 0.6.4 四项 Issue，经实测核实后修复）

- **#1 无反应物反应静默退化为零级（严重）**：实测确认——`Reaction("X生成", {"X": 1}, k)` 这类纯生成/湮灭反应（计量系数全为正）此前静默按零级处理（r = k 常数，dc/dt = k 线性无界增长），无任何校验或警告。现 `Reaction.__post_init__` 在**构造期**即抛 `ValidationError`，要求显式传 `order={}` 声明零级意图或提供含反应物的级数字典；速率常数非负校验同步前移到构造期。附注：报告中的量级数字（t=1 时 2.9×10⁷）未复现——实测为零级线性增长（t=1 时 X=1.5），缺陷本质属实但非指数爆炸。
- **#2 速率约定歧义 + 容差标尺导致刚性体系不可解（严重，报告原称"进程崩溃"）**：实测未复现进程静默死亡——BDF/LSODA/Radau 对该体系均秒级完成且结果正确。真正的根因有二：① **速率常数口径歧义**：本库 k 为反应进度速率口径（r = k·∏cⁿ，物种速率 = νᵢ·r），文献的 3×10⁷ 直接作为物种消耗系数使用会构造出速率快一倍的体系，导致结果与文献参考值"对不上"；② **混合容差标尺**：scipy 的 rtol/atol 为混合误差控制（max(rtol·|y|, atol)），速率常数书写量级与物种量级悬殊时（中间体 ~1e-7、主物种 ~1）容差标尺被无意收紧，显式法（RK45）计算时间不可行，表现为"永远跑不完"。修复：docstring 全面写明速率口径与换算方法（含 Robertson 2B→C 项的 `order={"B": 2}` 单计量表达法）；`atol` 新增**按物种字典**形式（`{"A": 1e-9, "B": 1e-12}`，必须覆盖全部物种）；新增 `max_steps` 右端调用次数上限（默认 100 万，超限抛 `ConvergenceError` 并建议刚性求解器）；nfev 超过 50 万时 message 附耗时与调参建议；右端函数预编译为整数索引序列（消除逐调用的字典构造与 `list.index` 查找，rhs 提速约 3 倍）；右端出现非有限值时包装为带诊断信息的 `ConvergenceError`（不再裸抛 ValueError）。
- **#3 `n_points` 语义误导（中）**：docstring 明确 `n_points` **只控制输出网格密度**（t_eval），不影响积分精度；精度由 rtol/atol 与求解器自适应步长决定。新增 `max_step` 参数（传给 solve_ivp）供需要控制内部步长的场景。
- **#4 负浓度强制截断掩盖失败（低→中，实测升级）**：实测确认截断本身危害有限（正常体系截断极少发生且不改变结果），但发现**全负不动点伪解风险**：数学上全负状态向量是截断右端的不动点（max(y,0)=0 ⟹ dc/dt=0），隐式求解器迭代点整体落入负卦限时可能收敛到全负伪解（C→B 强反馈变体体系实测可触发，且 success=True 静默返回）。修复：新增 `clip_negative` 参数（默认 True 保持保险行为）；截断调用占比超过 5% 时 message 自动告警"结果可能不可信（全负不动点伪解风险）"并提示 `clip_negative=False` 复核轨迹；结果含负值数据点时 message 附注数量与说明。

### 测试

- 新增 `tests/test_reactor_fixes_064.py`（14 项回归：零级校验与显式零级线性、负速率构造期拒绝、经典 Robertson BDF 权威值 0.017866 与总量守恒、RK45 刚性防护异常、max_step 内部精度、按物种 atol 与缺失/非正值校验、容差标尺 1e-3↔1e-9 一致性、n_points 输出网格语义、clip_negative=False 原始轨迹、截断频繁伪解告警触发、反应进度速率约定解析解对照、结果类字段兼容）；测试总数增至 **177**，全部通过。

### 说明

- `solve_reactor` 新增的 `max_step` / `max_steps` / `clip_negative` / `atol` 字典形式均为带默认值的关键字参数，既有调用完全兼容；`Reaction` 构造期校验仅影响原本就会产生静默错误结果的用法（无反应物且未声明级数、负速率常数），带反应物的既有代码不受影响。

## [0.6.3] - 2027-01-01

### 新增

- **通用 ODE 求解模块（`pylab.ode`）**：自适应求解 `solve`（RK45 / RK23 / DOP853 / Radau / BDF / LSODA，方法名大小写不敏感，支持 `t_eval` / `rtol` / `atol` / `max_step`）与固定步长 `euler`（O(h)）、`rk4`（O(h⁴)）；统一返回 `ODEResult(t, y, success, message, nfev)`，支持标量方程与向量系统，右端函数含形状校验与发散检测。
- **数值分析模块（`pylab.calculus`）**：`derivative` / `second_derivative`（中心差分 O(dx²)）、`gradient`（端点二阶精度）、`integrate` / `integrate_values`（Simpson / 梯形，支持反向区间）、`find_root`（Brentq，变号校验）、`newton_root`（牛顿/割线）、`interpolate`（三次样条 / 线性）。
- **信号降噪（`pylab.signal.denoise`）**：`moving_average`（边缘缩窗）、`savgol_denoise`（Savitzky-Golay 保形平滑）、`median_filter`（脉冲尖峰滤除）、`lowpass_filter`（零相位巴特沃斯 filtfilt）。
- **线性代数扩充**：`trace`、`matrix_power`、`kron`、`cross`（含维度校验与收敛检测）。

### 修复（依据社区缺陷报告 0.6.3 合并 Issue，经实测核实）

- **#A `structure.angle` 语义澄清**：实测确认实现正确（顶点为 b，水分子 H-O-H 104.52° 验证通过）；重写 docstring 明确「b 为顶点原子」并给出直角示例与误用提示，新增别名 `vector_angle`（纯向量夹角语义）。
- **#B `spectroscopy` 换算函数量纲返回**：`wavenumber_to_wavelength` / `wavelength_to_energy` 新增 `return_quantity=True` 选项返回 `Quantity("um")` / `Quantity("eV")`；默认行为不变（向后兼容），Returns 段写明单位。
- **#C 分解结果类支持 numpy 风格解包**：`SVDResult(U, s, Vh)` / `QRResult(Q, R)` / `EigenResult(w, v)` / `LeastSquaresResult(解, 残差, 秩, 奇异值)` 实现 `__iter__`，`u, s, vh = svd(A)` 等 numpy 迁移写法可直接使用。
- **#D `half_life` 一级反应免传 c0**：实测发现报告声称的 `half_life(None, k)` 此前**实际抛 ValidationError**（报告描述与事实不符）；现一级反应 `c0=None` 合法（返回 ln2/k），非一级反应仍强制要求 `c0` 并给出清晰文档。
- **#E 配套回归测试**：新增 30 项测试（ODE 解析解/刚性系统/收敛阶、求导积分求根插值解析对照、降噪信噪比/频谱验证、NIST/IUPAC 真实数据回归）。

### 说明

- 本版本不改动 0.6.2 已有数值算法，既有计算结果完全一致；`pylab.ode` 与 `pylab.calculus` 为新增命名空间，不影响向后兼容。

## [0.6.2] - 2027-01-01

### 元数据

- **仓库链接修正**：`pyproject.toml` 的 `project_urls`（Homepage / Documentation / Repository / Issues / Changelog）原指向 `github.com/jinhao-mo/pylab-science`（不存在的仓库，随 0.6.1 带出），现全部修正为 `github.com/mjh17749789513/pylab-science`；README 与贡献指南中的克隆地址同步修正。0.6.2 的代码与 0.6.1 完全一致，仅为修正 PyPI 侧栏元数据而发布。

## [0.6.1] - 2027-01-01

### 修复（依据社区缺陷报告，经实测核实后修复）

- **`reaction_thermochemistry` 强放热反应崩溃**（原报告 Issue 3 的实测确认部分）：|ΔG| 超出 `exp` 线性浮点域（燃烧类反应 log10K 可达 10²~10³）时，原实现在平衡常数一步抛出 `ConvergenceError`，导致 ΔH/ΔS/ΔG 一并丢失。现改为**对数域计算**：`ReactionResult` 新增 `log10_K` 字段（任何量级下精确），`K` 超出线性域时记为 `inf`（正向）或 `0.0`（逆向），ΔH/ΔS/ΔG 始终完整返回；线性域内的常规反应行为不变。
- **`antoine_vapor_pressure` / `vapor_pressure` 温度不支持带单位字符串**：压力侧 `boiling_point_antoine` 早已支持 `"101325 Pa"` 字符串入参，温度侧却不支持 `"80.1 degC"`，行为不一致。现温度入参同样支持 Quantity、K 数值与带单位字符串三种形式。
- **`LICENSE` 版权署名**：版权持有人署名更正为「莫谨豪」（中英文两处）。

### 新增

- **自定义热化学物种注册接口（原报告 Issue 4）**：`pylab.thermo.register_species(name, dHf_kJ, S_molar, *, overwrite=False)`，支持运行时向内置表注册自定义物种（含重复注册保护与负熵校验），注册后可直接用于 `reaction_thermochemistry`。
- **内置热化学表扩充**：新增液态苯、甲苯、乙醇、甲醇、丙酮 5 个常用有机物的标准生成焓与标准摩尔熵（NIST/CRC，298.15 K）。

### 文档（原报告 Issue 5）

- README 首屏新增与 `matplotlib.pylab` 的辨析说明；`keywords` 已含 `physical-chemistry` / `thermodynamics`（0.6.0 已满足，予以确认）。

### 缺陷报告核实说明（原报告 Issue 1 / Issue 2 未复现）

- Issue 1（声称 mmHg→Pa 换算系数为 1.333）：经实测 `antoine_vapor_pressure("benzene", 80.1 °C) = 101325.04 Pa`（偏差 0.04 Pa），源码使用 `133.322387415`，**未复现**；报告所述 `(A, B, C, T)` 签名在库中不存在。
- Issue 2（声称数值压强被当作 mmHg）：经实测 `boiling_point_antoine("benzene", 101325) = 353.25 K`，与 `"101325 Pa"` 字符串入参完全一致，**未复现**；已补充文档与回归测试固化 SI 契约。

### 测试

- 新增 `tests/test_thermo_061.py`（8 项回归：Antoine 沸点换算、SI 契约一致性、字符串温度、燃烧量级对数域、符号约定、常规反应兼容、物种注册、注册物种参与反应）；测试总数增至 **163**，全部通过。

## [0.6.0] - 2027-01-01

### 新增

- **稀疏矩阵与迭代求解器（`pylab.linalg.sparse`）**：`sparse_matrix`（COO 三元组构造，支持 csr / csc / coo / lil / dia / bsr 六种存储格式）、`to_sparse` / `to_dense` / `nnz`、直接法 `spsolve`（含相对残差校验与奇异矩阵检测）、Krylov 迭代法 `cg` / `gmres` / `bicgstab`（返回 `SparseSolveResult`：solution / iterations / residual / converged）与 `spmatmul`（稀疏×稀疏与稀疏×稠密）。
- **新增适配器**：`ChempyAdapter`（chempy 化学方程式配平，能力标签 `equilibrium`）与 `PymatgenAdapter`（pymatgen 晶胞体积 / CIF 晶体密度，能力标签 `crystals`）。
- **可选后端全量验证**：periodictable 2.1.0、chempy 0.10.2、pymatgen 2026.10.24、pandas 3.0.2、xarray 2026.12.0 与此前 pint / thermo / RDKit / ASE / Cantera 共 **13 个注册后端**全部实测通过；`tests/test_backends_real.py` 增至 11 项，新增 13 后端可用性总检。

### 修复

- **`PeriodicTableAdapter` 真实路径失效**：`pt.elements["Fe"]` 按原子序数索引会抛 `KeyError` 并静默回退内置表；改为 `pt.elements.symbol("Fe")` 按符号查询，真实 periodictable 路径生效。

### 测试

- 新增 `tests/test_linalg_sparse.py`（4 项：构造与格式转换、直接法、三种迭代法、乘法与转换）；测试总数增至 **163**，全部通过。

## [0.5.0] - 2027-01-01

### 新增

- `io.artifacts` CSV / JSON / Matplotlib 产物统一集成模块：提供 `write_csv`、`read_csv`、`write_json`、`read_json`、`sha256_file`、`describe_file`、`Artifact`、`ArtifactManifest`、`ArtifactBundle`、`collect_artifacts`、`organize_outputs`、`export_bundle`、`validate_bundle`、`plot_csv_series`、`plot_grade_overview`、`plot_artifact_summary`，覆盖产物读写、按主题整理、SHA-256 完整性校验、清单 JSON/CSV 双格式导出与汇总图版生成。
- `pylib` 兼容导入入口（`import pylib as pl`、`pylib.artifacts`）与 `pylib-check` 命令行入口，与 `pylab_science` 完全等价。
- 统一产物目录 `artifacts/`：将 `outputs/` 中 14 件 CSV/JSON/PNG 产物按 `h2o`、`h2o_validation`、`substance_validation` 分组整理，并新增 `manifest.json`、`manifest.csv` 与 `artifacts_overview.png`（共 15 件，CSV 6、JSON 3、图版 6）；原始 `outputs/` 保留不变。
- 配套示例 `examples/artifacts_integration.py`、文档 `docs/ARTIFACTS.md` 与 `tests/test_artifacts.py`。

### 增补：可选后端真实调用与数值接口

- **安装并验证可选后端**：pint 0.26.2、thermo 0.6.1、rdkit 2026.9.3、ase 3.30.0、cantera 3.2.0 安装后逐一验证真实调用路径，修复三处真实后端缺陷：
  - `thermo` 的 `Psat` 本身为 Pa，旧实现多除 1000 且忽略传入温度 `T`；现按 `Chemical(name, T=t_k)` 求值并直接以 Pa 返回（`thermo.vapor_pressure` 与 `ThermoPropertyAdapter` 同步修复），`vapor_pressure` 新增 `backend="builtin"` 强制内置 Antoine。
  - `RDKit` 顶层包不暴露 `Chem`，改为显式 `from rdkit import Chem`；`SmilesAdapter` 增补 `molar_mass` 字段并拒绝空字符串/空分子。
  - `ASE` 顶层包不暴露 `io`，改为显式 `from ase import io`；`CanteraAdapter` 新增 `composition` 摩尔分数字典参数与 `Quantity` 温压输入。
- **通用矩阵求解子包 `pylab.linalg`**：`solve`、`inv`、`det`、`norm`、`rank`、`cond`、`eig`、`eigh`、`svd`、`qr`、`cholesky`、`lstsq`、`matmul` 与 `EigenResult`/`SVDResult`/`QRResult`/`LeastSquaresResult`，统一 `ValidationError`/`ConvergenceError` 语义并对线性方程组做残差校验。
- **FFT 频域子包 `pylab.signal`**：`fft`/`ifft`、`rfft`/`irfft`、`fft2`/`ifft2`、`fftfreq`/`rfftfreq`、`fftshift`/`ifftshift`、`next_fast_len`、`power_spectrum` 与 `PowerSpectrum` 数据类（Hann/Hamming/Blackman/矩形窗、去均值、density/spectrum 标度、单边谱振幅与频率轴）。
- **单位表补全**：新增时间 `ms/us/ns` 与频率 `kHz/MHz/GHz`。
- **测试**：新增 `tests/test_linalg_signal.py`（8 个用例）与 `tests/test_backends_real.py`（5 个用例，按后端可用性跳过）；测试总数增至 115。

### 修复

- **示例脚本跨平台可移植**：`examples/` 全部 5 个脚本移除硬编码的 `/workspace/pylab/outputs` 与 `/tmp/...`，改为基于 `Path(__file__).resolve().parents[1]` 的仓库相对 `outputs/` 目录，并在写出前 `mkdir(parents=True, exist_ok=True)`；三份研究示例的中文字体改为按本机已安装字体动态选择（Windows 使用 Microsoft YaHei / SimHei，Linux 使用 Noto Sans CJK，缺失时回退 DejaVu Sans）。
- **写出接口自动建目录**：`plotting.save_figure` 与 `Spectrum.save_csv` 在保存前自动创建缺失的父目录，与 `io.artifacts.write_csv` / `write_json` 行为一致。
- **补齐单位表**：`core.units` 新增长度单位 `pm`（皮米）与无量纲浓度单位 `ppm`，修复 `Quantity(786.5, "pm")`、`Quantity(1, "ppm")` 被判定为未知单位的问题；`to_si_value` 同步从 `pylab.core` 顶层导出。
- **`materials.crystal_density` 支持任意晶系**：新增关键字参数 `b`、`alpha`、`beta`、`gamma`（度）与 `cell_volume`，可直接处理正交（BaCl₂）、单斜（NaHCO₃）与三斜晶胞，原有立方/四方调用保持兼容。
- **`materials.oxidation_number` 支持多元素价态映射**：新增关键字参数 `known_ox={元素: 氧化数}`，可求 HCO₃⁻ 中 C(+4)、KMnO₄ 中 Mn(+7) 等中心元素氧化数；同时补充计数与参数校验。
- **文档与实现对齐**：修正 `clausius_clapeyron` 签名描述（去掉不存在的 `n_points`）、`Formula.atoms()` 的方法标注；`API_REFERENCE.md` 等全部文档与 `CITATION.cff` 的版本号统一为 0.5.0；`Dulong-Petit` 适用边界写入函数文档与 API 参考。
- **新增回归测试**：`tests/test_core.py`（pm/ppm 与 `core.to_si_value`）、`tests/test_materials.py`（一般晶系、`known_ox`、模型边界文档）、`tests/test_examples.py`（禁止示例硬编码绝对路径并校验可编译）、`tests/test_adapters_io_plotting.py`（嵌套目录自动创建）。

### 验证结论

- 全部产物通过 `validate_bundle` 存在性与 SHA-256 校验；测试总数增至 115，全部通过；5 个示例脚本在 Windows 下无需改路径即可直接运行；pint/thermo/RDKit/ASE/Cantera 五个可选后端的真实调用路径全部验证通过。

[0.5.0]: https://github.com/mjh17749789513/pylab-science/releases/tag/v0.5.0

## [0.4.0] - 2027-01-01

### 新增

- `research.materials` 通用物理化学估算模型：晶胞 X 射线密度（`crystal_density`）、Born-Landé 与 Kapustinskii 晶格能、Rackett 饱和液体密度、van't Hoff 溶解度标定与外推、Arrhenius 黏度标定与计算、Dulong-Petit 热容、不计算平衡常数的反应焓熵（`reaction_enthalpy_entropy`）、一阶热分解平衡温度、体积加和溶液密度与电中性氧化数。
- `research.substance_validation` 多物质真实数据对比模块：内嵌 17 组 NIST / CRC / Lange's / Perry / JANAF / ChemLin 权威参考数据集，对乙醇（CH₃CH₂OH）、氯化钾（KCl）、二氧化锰（β-MnO₂）共 17 组指标、50 个参考点执行逐点误差统计与 A/B/C/D 分级，输出 9 条自动定量结论。
- 配套示例 `examples/substance_validation.py`（2×4 模型-实测对比图版、17 组误差汇总图、50 点 CSV 明细、摘要 CSV 与结构化 JSON）与文档 `docs/SUBSTANCE_VALIDATION.md`。
- `tests/test_materials.py`（9 个用例）与 `tests/test_substance_validation.py`（7 个用例），测试总数增至 80。

### 修复

- `research.materials.thermal_decomposition_temperature` 增加 `ΔrH > 0` 校验，避免放热反应返回负平衡温度。
- `substance_validation._molar_mass_kg` 显式将 `Formula.molar_mass`（g/mol）换算为 kg/mol，规避 `core.units.to_si_value` 单位表未覆盖摩尔质量换算导致的 1000 倍误差。

### 验证结论

- 等级分布 A=7、B=0、C=3、D=7；KCl 晶胞密度偏差 0.396%（A 级）、乙醇汽化焓 0.060%（A 级）、乙醇燃烧焓 0.031%（A 级）、KCl 溶解度 MAPE 0.997%（C 级）；MnO₂ 热容 Dulong-Petit 高估 38.32%（D 级），已如实记录模型局限与改进建议。

[0.4.0]: https://github.com/mjh17749789513/pylab-science/releases/tag/v0.4.0

## [0.3.0] - 2027-01-01

### 新增

- `research.h2o_validation` 真实数据对比验证模块：内嵌 11 组 IAPWS-IF97 / IAPWS-95 / IAPWS-2024 / IAPWS R1-76 / NIST-JANAF / NIST JRES / CRC 权威参考数据集，提供 18 组指标、94 个参考点的逐点误差统计（MAE/RMSE/MAPE/最大相对误差）、A/B/C/D 精度分级、自动定量结论与 JSON/CSV 导出。
- 配套示例 `examples/h2o_validation.py`（2×4 模型-实测对比图版、误差汇总条形图、逐点明细 CSV、摘要 CSV、结构化 JSON）与文档 `docs/H2O_VALIDATION.md`。
- `tests/test_h2o_validation.py`：11 个用例覆盖全部公开 API、误差统计与异常抛出，测试总数增至 65。

### 修复

- `research.h2o.saturation_pressure` 与 `enthalpy_of_vaporization` 温度下限从三相点 273.16 K 放宽至 273.15 K，与 IAPWS-IF97 允许外推至 0 °C 的规范一致；修复真实数据对比中 0 °C 参考点被拒绝的问题。

### 验证结论

- A 级 13 项、B 级 2 项、C 级 3 项、D 级 0 项；饱和蒸气压 MAPE 0.0042%、密度 0.0056%、表面张力 0.0360%、pKw 0.0630%、标准生成焓 0.0000%。
- 已如实记录 Vogel 黏度在 80 °C 偏差 −3.44%、Watson 汽化焓在 0 °C 偏差 +1.57%、pKw 误差对 Kw 的指数放大（约 4.6%）及改进建议。

[0.3.0]: https://github.com/mjh17749789513/pylab-science/releases/tag/v0.3.0

## [0.2.0] - 2027-01-01

### 新增

- `research.h2o` H₂O 专项研究模块：IAPWS-IF97 Wagner 饱和蒸气压、Watson 汽化焓、Kell 密度与 Vogel 黏度等液态常压物性、pKw 三次拟合与中性 pH、H₂/O₂ 生成反应热化学、三种状态方程对比、液态水红外模拟谱、一站式 `study()` 与结论摘要。
- 配套示例 `examples/h2o_study.py`（2×3 研究图版、饱和曲线 CSV、红外谱 CSV、结构化 JSON）与文档 `docs/H2O_STUDY.md`。
- `tests/test_h2o.py`：11 个用例覆盖全部新 API 正常路径与异常抛出，测试总数增至 54。

### 修复

- `validate_temperature` 增加带单位字符串解析；`ir_spectrum` 与 `saturation_curve` 修正 `Quantity` 输入先换算后数组化的顺序。

[0.2.0]: https://github.com/mjh17749789513/pylab-science/releases/tag/v0.2.0

## [0.1.0] - 2027-01-01

### 新增

- 工程与分发：PEP 621 / PEP 639 元数据、MIT 许可证（作者 `jinhao mo`）、`MANIFEST.in`、`CITATION.cff`、规范化 `README.md` 与完整文档体系。
- `core` 层：CODATA 常数、`Quantity` 与 SI 量纲校验、复合单位解析、`degC/degF` 仿射换算、可选 pint 桥接、全局配置与上下文、13 个可选后端注册表、分级异常。
- `thermo`：理想气体、van der Waals、Peng-Robinson 状态方程；Gibbs/焓/熵、反应热力学；Antoine 蒸气压与沸点反解、Clausius-Clapeyron；vdW 参数、对比参数、理想气体密度。
- `structure`：支持嵌套括号的分子式解析、元素数据、摩尔质量与质量分数；距离、键角、二面角、质心、回转半径、Kabsch 对齐、RMSD。
- `spectroscopy`：`Spectrum`/`Peak` 模型与预处理、峰检测、高斯/洛伦兹/Voigt 线型与仪器展宽卷积、IR 与 NMR 多重峰模拟、Beer-Lambert 与单位换算、多峰拟合。
- `kinetics`：Arrhenius 速率与拟合、积分速率律与半衰期、多反应 ODE 反应器、反应商、化学平衡与酸碱滴定曲线。
- `adapters`：`PeriodicTableAdapter`、`ThermoPropertyAdapter`、`SmilesAdapter`、`ASEAdapter`、`CanteraAdapter` 与能力发现。
- `plotting`、`io`、`compat`、`cli`：出版级绘图与导出、CSV/XYZ/JSON 读写、`matplotlib.pylab` 迁移入口、`pylab-check` 自检命令。
- 规范导入入口 `pylab_science`，规避历史 `pylab.py` 遮蔽问题。
- 全量测试：6 个测试文件、43 个用例，覆盖正常路径与错误抛出；全部源码逐行注释。

### 修复（开发期）

- 压力单位量纲向量符号与复合单位解析。
- Voigt 线型 FWHM 精确标定。
- 括号分子式解析位置推进。
- Antoine 沸点反解默认压强单位（Pa）。
- Arrhenius 数组广播与零级反应物耗尽检测。
- `degF` 仿射换算与 `Quantity.__format__` 标量格式化。

### 已知说明

- 分发名 `pylab-science`，规范导入名 `pylab_science`；干净环境可直接 `import pylab`。
- `project.urls` 中的 GitHub 地址为建议仓库路径，正式发布前可按实际托管地址调整。

[0.1.0]: https://github.com/mjh17749789513/pylab-science/releases/tag/v0.1.0
