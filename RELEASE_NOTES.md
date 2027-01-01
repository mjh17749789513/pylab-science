# pylab-science 0.6.0 发布说明

发布日期：2027-01-01 ｜ 许可证：MIT ｜ Python ≥ 3.10 ｜ 核心依赖：NumPy / SciPy / Matplotlib

## 0.6.0 新增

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
