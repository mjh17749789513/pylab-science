# 架构设计说明书

> 项目：`pylab-science` ｜ 作者：莫谨豪 ｜ 版本：0.8.0 ｜ 许可证：MIT

## 1. 设计目标与边界

`pylab-science` 是一个可 `pip install` 的第三方科学计算库，面向物理化学计算、教学与工程原型。其目标是把 NumPy、SciPy、Matplotlib 与物理化学专用库整合到同一套调用契约下，而不是重新实现底层数值算法。

边界约定：

- **不替代**：不重新实现线性代数、优化器、ODE 积分器或量子化学引擎，全部委托给 NumPy / SciPy / 可选后端。
- **不污染**：顶层仅导出受控符号与子包命名空间，不提供 `matplotlib.pylab` 式的全局绘图状态函数。
- **最小必需依赖**：只有 NumPy、SciPy、Matplotlib 三个必需依赖，其余全部可选。
- **统一契约**：所有领域函数接受数值或 `Quantity`，执行统一的校验、SI 归一化与异常语义。

## 2. 五层总体架构

依赖方向严格单向向下，上层可调用下层，下层不得反向依赖上层。

```text
┌──────────────────────────────────────────────────────────────┐
│ L4 接口与呈现层  __init__ / cli / plotting / io / compat      │
│  受控顶层导出、pylab-check、出版级绘图、CSV/XYZ/JSON、兼容入口 │
├──────────────────────────────────────────────────────────────┤
│ L3 适配器与扩展层  adapters/                                 │
│  BaseAdapter、AdapterResult、能力发现、外部库惰性加载与回退     │
├──────────────────────────────────────────────────────────────┤
│ L2 领域计算层  thermo / structure / spectroscopy / kinetics   │
│              linalg / signal（通用矩阵与频域数值接口）        │
│  状态方程、热化学、相平衡、分子式与几何、谱线模拟与拟合、反应网络 │
├──────────────────────────────────────────────────────────────┤
│ L1 核心层  core/ + data/                                     │
│  CODATA 常数、Quantity 与量纲、校验、配置、后端注册表、异常、参考数据 │
├──────────────────────────────────────────────────────────────┤
│ L0 依赖层  NumPy / SciPy / Matplotlib + 可选物理化学库生态      │
└──────────────────────────────────────────────────────────────┘
```

### 各层职责

| 层 | 包/模块 | 职责 | 允许依赖 |
| --- | --- | --- | --- |
| L0 | 外部库 | 提供数组、数值算法、绘图与专用物性/化学能力 | 无 |
| L1 | `core`、`data` | 常数、单位换算与量纲检查、参数校验、配置、后端注册、分级异常、内置参考数据 | L0 必需依赖 |
| L2 | `thermo`、`structure`、`spectroscopy`、`kinetics`、`linalg`、`signal`、`ode`、`calculus`、`special`、`optimize`、`pde`、`research` | 四大物理化学域的计算与数据模型、通用稠密 / 稀疏线性代数与 FFT 频域分析、ODE / 数值微积分 / 特殊函数 / 最优化 / 有限差分 PDE 数值方法，以及面向具体物质（H₂O）的专项研究 | L1、L2 其他领域子包、L0 必需依赖 |
| L3 | `adapters` | 把外部库的异构 API 归一化为 `AdapterResult`，探测能力并按需降级 | L1、L0 |
| L4 | `__init__`、`plotting`、`io`、`compat`、`cli` | 面向用户的受控入口、可视化、文件交换、迁移兼容与自检命令 | L1–L3、L0 |

## 3. 包布局

```text
src/
├── pylab/                       # 实现包
│   ├── __init__.py              # 受控顶层导出与版本号
│   ├── cli.py                   # pylab-check 命令行入口
│   ├── core/                    # L1 核心层
│   │   ├── constants.py         # CODATA 物理常数与单位换算因子
│   │   ├── units.py             # UnitDef、Quantity、convert、dimensionality、use_pint
│   │   ├── validate.py          # as_array、as_float、require_positive 等
│   │   ├── config.py            # PylabConfig、set_option、option_context、register_option
│   │   ├── registry.py          # BackendSpec、BackendStatus、BACKENDS、惰性加载
│   │   ├── uncertainty.py       # Uncertainty 带单位不确定度、一阶传播、exp/log
│   │   └── exceptions.py        # 六级异常层次
│   ├── data/reference.py        # 元素表、Antoine 系数、标准热化学、红外基团
│   ├── thermo/                  # gas / thermochemistry / phase / properties
│   ├── structure/               # formula / geometry
│   ├── spectroscopy/            # spectrum / shapes / simulate / fit
│   ├── kinetics/                # rate / reactor / equilibrium
│   ├── linalg/                  # matrix（solve/inv/det/eig/svd/qr/lstsq/cholesky）+ sparse（spsolve/cg/gmres/bicgstab）
│   ├── ode/                     # solve（solve_ivp 封装）、euler、rk4、ODEResult（y 形状 (n_states, n_points)）
│   ├── calculus/                # 数值微分 / 积分、dblquad / tplquad / monte_carlo_integrate、求根、插值
│   ├── special/                 # Bessel J/Y、Legendre、Hermite、Laguerre、Gamma/Beta、erf/erfc
│   ├── optimize/                # minimize（BFGS / Nelder-Mead）、curve_fit、leastsq 与结果类
│   ├── pde/                     # 一维热传导 / 波动方程显式与 Crank-Nicolson 有限差分
│   ├── signal/                  # fft（FFT/IFFT/rfft/power_spectrum/频率轴）
│   ├── adapters/                # base / chemistry / quantum / process
│   ├── plotting/                # style / plots / export
│   ├── io/readers.py            # CSV / XYZ / JSON
│   ├── research/h2o.py          # H₂O 专项研究与经验关联式
│   ├── research/h2o_validation.py  # IAPWS/NIST/CRC 基准数据与误差验证
│   ├── research/materials.py    # 通用材料模型（晶胞、晶格能、Rackett、van't Hoff 等）
│   ├── research/substance_validation.py  # 乙醇/KCl/MnO2 权威基准与误差验证
│   ├── compat/mpl_pylab.py      # matplotlib.pylab 显式迁移入口
│   └── py.typed                 # PEP 561 类型标记
└── pylab_science/__init__.py    # 规范导入入口（规避历史 pylab.py 遮蔽）
```

## 4. 核心层（L1）详细设计

### 4.1 常数体系

`core/constants.py` 以模块级只读浮点量提供 CODATA 2018 常数，数值与 `scipy.constants` 保持一致，包括 `R`、`N_A`、`k_B`、`h`、`hbar`、`c`、`e`、`F`、`u`、`g0`、`epsilon_0`、`mu_0`、`sigma`、`atm`、`bar`、`mmHg`、`torr` 以及 `CAL_TO_J`、`KCAL_TO_J`、`EV_TO_J`、`CM1_TO_J`、`AMU_TO_KG` 换算因子。领域层统一从此模块引用，禁止在计算公式中散落硬编码常数。

### 4.2 单位与量纲契约

- 内置 `UnitDef` 描述每个单位的 SI 换算因子 `factor`、仿射偏移 `offset` 和 SI 基本量纲向量 `dim = (m, kg, s, K, mol, A)`。
- `Quantity(magnitude, unit)` 是不可替换行为的数据类（数值转 `float64` 数组），支持加、减、乘、除、整数次幂、`to()`、`to_si()`、`from_string()` 与格式化输出。
- 加减法先做量纲向量一致性检查，不一致抛出 `DimensionalityError`；乘法/除法动态组合量纲并把组合单位注册进单位表，支持 `Pa*m^6/mol^2` 一类复合单位。
- 温度仿射单位（`degC`、`degF`）通过 `offset` 完成与 `K` 的双向换算。
- `use_pint()` 提供与 pint 的可选桥接；未安装 pint 时抛出带精确安装命令的 `BackendNotFoundError`。

**契约约定**：领域函数内部一律使用 SI 单位；当传入 `Quantity` 时先换算到函数声明的期望单位，再进入计算；无单位输入按该函数文档声明的默认单位解释。

### 4.3 参数校验与异常层次

```text
PylabError
├── ValidationError           # 类型/范围/格式/非有限数值/解析失败
├── DimensionalityError       # 单位未知、量纲不兼容
├── BackendNotFoundError      # 可选后端缺失或探测关闭
├── ConvergenceError          # 拟合、求根、ODE 积分不收敛
└── DataNotFoundError         # 参考数据不存在
```

全部异常继承 `PylabError`，便于上层统一捕获；异常消息包含参数名、期望范围或安装命令，保证可诊断性。

### 4.4 配置与后端注册表

`PylabConfig` 管理 `style`、`precision`、`strict_units`、`auto_backend`、`cache_size`、`random_seed`、`log_level`、`extras`。`set_option()` 支持配置项校验，`option_context()` 提供上下文临时覆盖并自动恢复。

`core/registry.py` 维护 13 个内置后端声明 `BackendSpec(name, import_name, extra, capabilities, loader)`：

| extra | 后端 | 能力标签 |
| --- | --- | --- |
| `core` | numpy、scipy、matplotlib | `array`、`linalg`、`optimize`、`integrate`、`signal`、`plotting` 等 |
| `units` | pint | `units` |
| `chem` | periodictable、thermo、chempy | `elements`、`isotopes`、`properties`、`vapor_pressure`、`equilibrium` |
| `quantum` | ase、rdkit、pymatgen | `atoms`、`geometry`、`smiles`、`descriptors`、`crystals` |
| `process` | cantera | `mechanism`、`reactor`、`combustion` |
| `data` | pandas、xarray | `tabular`、`io`、`labeled_array` |

后端采用惰性导入：`is_available()` 使用 `importlib.util.find_spec` 做低开销探测，`get_backend()` 在首次使用时导入并缓存，缺失时抛出带 `pip install 'pylab-science[<extra>]'` 的 `BackendNotFoundError`。用户可通过 `register_backend()` 注册自定义后端。

### 4.5 内置参考数据

`data/reference.py` 提供 `ELEMENTS`（元素符号、原子序数、原子量、电负性、共价半径）、`ANTOINE_COEFFICIENTS`（Antoine 系数与适用温区）、`STANDARD_THERMO`（标准生成焓/熵/热容）、`IR_GROUPS`（特征红外基团峰位）。查询接口 `get_element`、`get_antoine`、`get_thermo` 在缺失时抛出 `DataNotFoundError`。

## 5. 领域层（L2）设计

| 子包 | 模块划分 | 核心模型与算法 |
| --- | --- | --- |
| `thermo` | `gas`、`thermochemistry`、`phase`、`properties` | 理想气体、van der Waals、Peng-Robinson 状态方程；Gibbs/焓/熵与反应热力学；Clausius-Clapeyron、Antoine 蒸气压与沸点反解；vdW 常数、对比参数、理想气体密度 |
| `structure` | `formula`、`geometry` | 递归下降分子式解析（支持括号与嵌套）、元素质量；距离、键角、二面角、质心、回转半径、Kabsch 对齐与 RMSD |
| `spectroscopy` | `spectrum`、`shapes`、`simulate`、`fit` | `Peak`/`Spectrum` 数据模型与峰检测、平滑、基线扣除、归一化；高斯/洛伦兹/Voigt 线型（FWHM 精确标定）与卷积；IR 与 NMR 多重峰模拟；Beer-Lambert 与单位换算；多峰非线性最小二乘拟合 |
| `kinetics` | `rate`、`reactor`、`equilibrium` | Arrhenius 拟合与速率常数、积分速率律与半衰期；`Reaction` 与多反应 ODE 反应器（`solve_ivp`）；反应商、化学平衡求根与酸碱滴定曲线 |
| `linalg` | `matrix`、`sparse` | 通用稠密矩阵：线性方程组（含残差校验）、逆与行列式、范数/秩/条件数、一般与对称特征分解、SVD、QR、Cholesky、最小二乘与矩阵乘法；稀疏矩阵：COO 三元组构造与格式转换、直接法 `spsolve`、Krylov 迭代法 `cg`/`gmres`/`bicgstab` 与稀疏乘法 |
| `signal` | `fft` | FFT/IFFT、实序列 `rfft`/`irfft`、二维 FFT、频率轴（支持 `Quantity` 采样间隔）、频谱移位、平滑长度与单边功率谱/谱振幅（窗函数、去均值、density/spectrum 两种标度） |
| `research` | `h2o`、`h2o_validation`、`materials`、`substance_validation` | 面向 H₂O 的专项研究（IAPWS-IF97 饱和线、Watson 汽化焓、液态物性、pKw、生成热力学、EOS 对比与红外模拟谱）；11 组 IAPWS/NIST/CRC 基准与 18 组指标误差验证；通用材料估算模型与乙醇/KCl/MnO₂ 的 17 组权威基准对比 |

所有领域函数都遵循同一模式：`校验输入 → 单位归一化 → 数值求解 → 返回不可变 dataclass 或 ndarray/Spectrum → 不收敛/缺失数据时抛出语义化异常`。

## 6. 适配器与降级策略（L3）

后端解析采用「能力标签 → 后端探测 → 回退/报错」流程：

1. 适配器通过 `capability` 声明所需能力（如 `elements`、`smiles`、`mechanism`）。
2. `find_backend_for_capability()` 在注册表中查找可用后端。
3. 若后端可用，调用其实现并把结果封装为 `AdapterResult(value, backend, capability, metadata)`，保留数据来源以便结果可追溯。
4. 若后端缺失：内置参考实现可覆盖的能力（如元素质量、Antoine 蒸气压）自动回退；必须依赖外部引擎的能力（如 `CanteraAdapter` 的反应机理）抛出 `BackendNotFoundError`，明确提示安装分组。
5. 若配置 `auto_backend=False`，则不进行自动探测，直接拒绝依赖可选后端的功能。

## 7. 接口与呈现层（L4）

- **受控顶层导出**：`__init__.py` 的 `__all__` 仅包含版本、子包命名空间、异常类、`Quantity`、`set_option`、`option_context`，避免符号发散。
- **绘图**：`plotting/style.py` 定义 `STYLES` 与 `set_style()`；`plots.py` 提供谱图、动力学、滴定、相曲线、反应能量图；`export.py` 统一处理 Figure/Axes 导出。
- **IO**：`io/readers.py` 提供 `load_spectrum_csv`、`load_xyz`、`save_results_json`，输入格式异常统一抛 `ValidationError`。
- **CLI**：`pylab-check version | backends | data` 用于部署自检。
- **兼容入口**：`compat.get_matplotlib_pylab()` 显式返回旧接口并发 `DeprecationWarning`。

## 8. 命名冲突机制

环境中若存在旧版 `pylab.py`，会遮蔽 `src/pylab/`。解决策略：

- 分发名为 `pylab-science`，同时提供 `src/pylab_science/__init__.py` 作为规范入口。
- 导入 `pylab_science` 时，把实现包所在的 `src` 目录插入 `sys.path[0]`；若 `sys.modules["pylab"]` 已被旧模块占用则清理缓存并重新导入；随后转发实现包的全部公开符号。
- 无冲突环境仍可直接 `import pylab as pl`。

## 9. 非功能设计

| 维度 | 措施 |
| --- | --- |
| 可复现性 | `AdapterResult.metadata` 与 `Spectrum.metadata` 记录数据来源与参数；`PylabConfig.random_seed` 控制随机性 |
| 数值稳健性 | 输入非有限值检查、除零与退化几何保护、显式收敛容差与最大迭代步数 |
| 性能 | 数组化计算优先；后端惰性导入；ODE 与拟合交由 SciPy 编译内核 |
| 安全性 | 不执行外部命令或任意代码；XRD/XYZ/CSV 仅做结构化解析；原子/分子元素符号受白名单校验 |
| 可维护性 | 100% 逐行注释、43 个测试用例、统一异常语义、文档与实现同仓维护 |

## 10. 扩展点

1. **注册新后端**：`pl.core.register_backend(name, import_name, extra, capabilities, loader)`，随后可在自定义适配器中按能力发现。
2. **扩展配置项**：`pl.core.register_option(key, default)`，与 `set_option` / `option_context` 自动集成。
3. **新增单位**：在 `core/units.py` 的 `_UNITS` 表增加 `UnitDef`，或利用乘除与幂运算动态构造复合单位。
4. **新增领域模块**：置于对应领域子包下，仅依赖 L1 与 L0，并在子包 `__init__.py` 中显式导出。
