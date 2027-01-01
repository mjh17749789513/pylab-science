# pylab-science 发布说明

发布日期：2027-01-01 ｜ 许可证：MIT（版权持有人：莫谨豪）｜ Python ≥ 3.10 ｜ 核心依赖：NumPy / SciPy / Matplotlib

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
