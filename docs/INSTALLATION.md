# 安装手册

## 1. 环境要求

| 项目 | 要求 |
| --- | --- |
| Python | 3.10 及以上（推荐 3.11 / 3.12） |
| 操作系统 | Windows / macOS / Linux（纯 Python 实现，无平台强绑定） |
| 必需依赖 | `numpy>=1.24`、`scipy>=1.10`、`matplotlib>=3.7` |
| 构建后端 | `setuptools>=77`、`wheel`（由 PEP 517 自动拉取） |

## 2. 安装方式

### 2.1 从源码目录安装

```bash
cd pylab-science
pip install .
```

该方式会把 `pylab` 与 `pylab_science` 两个顶层包以及 `pylab-check` 命令安装到当前 Python 环境。

### 2.2 开发模式安装

```bash
pip install -e '.[dev]'
```

开发模式下源码修改即时生效，适合参与开发或调试。

### 2.3 从构建产物安装

```bash
python -m build
pip install dist/pylab_science-0.6.0-py3-none-any.whl
```

### 2.4 隔离环境建议

```bash
python -m venv .venv
source .venv/bin/activate      # Windows 使用 .venv\Scripts\activate
pip install -e '.[dev]'
```

## 3. 可选依赖（extras）

| 分组 | 安装命令 | 包含库 | 启用场景 |
| --- | --- | --- | --- |
| `units` | `pip install 'pylab-science[units]'` | pint | 调用 `pl.core.use_pint()` 获取 pint 单位注册表 |
| `chem` | `pip install 'pylab-science[chem]'` | periodictable、thermo、chempy | 元素同位素、物性数据库、化学平衡后端 |
| `quantum` | `pip install 'pylab-science[quantum]'` | ase、rdkit、pymatgen | 原子结构、SMILES、晶体与材料后端 |
| `process` | `pip install 'pylab-science[process]'` | cantera | 反应机理与反应器后端 |
| `data` | `pip install 'pylab-science[data]'` | pandas、xarray | 表格与标注数组 IO |
| `interactive` | `pip install 'pylab-science[interactive]'` | ipywidgets、jupyterlab | 交互式 Notebook |
| `dev` | `pip install 'pylab-science[dev]'` | pytest、ruff、mypy、build | 测试、静态检查与打包 |
| `all` | `pip install 'pylab-science[all]'` | 上述全部可选库 | 一次性启用全部能力 |

extras 可组合使用，例如：

```bash
pip install 'pylab-science[chem,quantum,process]'
```

## 4. 安装后自检

```bash
pylab-check version     # 应输出 0.6.0
pylab-check data        # 应输出内置元素、Antoine、热化学、红外基团数量
pylab-check backends    # 逐项显示 OK / MISSING 与 extra 分组
```

Python 侧自检：

```python
import pylab_science as pl
print(pl.__version__)
print([name for name, st in pl.core.available_backends().items() if st.available])
```

## 5. 导入名说明与冲突排查

由于 `matplotlib.pylab` 历史上广泛存在，某些环境会有一个独立的 `pylab.py` 模块（内容为 `from matplotlib.pylab import *`）。Python 的模块搜索顺序中，同名的单文件模块可能优先于包目录，从而遮蔽本库。

排查方式：

```python
import pylab
print(pylab.__file__)
print(hasattr(pylab, "thermo"))
```

若打印的路径指向旧版 `pylab.py` 或 `hasattr(pylab, "thermo")` 为 `False`，请统一使用规范入口：

```python
import pylab_science as pl
```

`pylab_science` 会在导入时把本包 `src` 目录置顶，并在检测到旧模块时主动清理缓存，确保拿到正确的实现包。

## 6. 常见问题

| 现象 | 原因 | 处理 |
| --- | --- | --- |
| `BackendNotFoundError: 后端 'cantera' 不可用` | 未安装对应可选库 | 按异常提示执行 `pip install 'pylab-science[process]'` |
| `BackendNotFoundError: pint 未安装` | 调用 `use_pint()` 但未装 pint | 执行 `pip install 'pylab-science[units]'` |
| `DimensionalityError: 未知单位` | 单位符号不在内置表中 | 使用内置支持的符号，或安装 pint 后使用 `use_pint()` |
| `import pylab` 后没有 `thermo` 属性 | 环境中旧版 `pylab.py` 遮蔽 | 改用 `import pylab_science as pl` |
| 绘图中文乱码 | Matplotlib 缺少中文字体 | 安装 Noto Sans CJK 或设置 `matplotlib.rcParams["font.sans-serif"]` |
| `pytest` 报找不到包 | 未安装且未设置 `PYTHONPATH` | 执行 `pip install -e '.[dev]'` 或 `PYTHONPATH=src pytest -q` |

## 7. 卸载

```bash
pip uninstall pylab-science
```
