# 开发规范与发布手册

> 维护者：jinhao mo ｜ 适用版本：0.6.7+

## 1. 开发环境搭建

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e '.[dev]'
pytest -q
python examples/demo.py
```

推荐工具链：Python 3.10–3.13、pytest 7.4+、ruff 0.5+、mypy 1.8+、build 1.2+。

## 2. 代码规范

### 2.1 逐行注释（强制）

本项目要求**全部 `.py` 文件的每一行代码都带注释**，包括：

- 模块首行文档字符串后附加 `# 模块文档字符串` 行尾注释；
- 类、函数、方法均具备文档字符串，并在定义行或文档字符串行附行尾注释；
- 每个 `import`、赋值、条件、循环、返回、异常抛出语句均带行尾 `# 说明`；
- 多行结构（列表、字典、推导式）的每一行均带说明；
- 空行与纯注释行不计入代码行。

校验方式（仓库质量门禁的一部分）：

```python
import ast
from pathlib import Path

root = Path("src")
total, missing = 0, []
for path in sorted(root.rglob("*.py")):
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    tree = ast.parse(text)
    doc_lines = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            if node.body and isinstance(node.body[0], ast.Expr) and isinstance(node.body[0].value, ast.Constant) and isinstance(node.body[0].value.value, str):
                d = node.body[0]
                doc_lines.update(range(d.lineno, (d.end_lineno or d.lineno) + 1))
    for idx, line in enumerate(lines, 1):
        s = line.strip()
        if not s or s.startswith("#") or idx in doc_lines or s.startswith(('"""', "'''")):
            continue
        total += 1
        prev = lines[idx - 2].strip() if idx >= 2 else ""
        if "#" not in line and not prev.startswith("#"):
            missing.append((str(path), idx, s))
print(f"code_lines={total} uncommented={len(missing)}")
```

要求输出 `uncommented=0`。新增或修改任何 `.py` 文件后必须重新执行该检查。

### 2.2 命名与结构

- 模块名、函数名、变量名使用 `snake_case`；类名使用 `PascalCase`；常数使用 `UPPER_CASE`。
- 每个模块显式声明 `__all__`，子包 `__init__.py` 只允许导入并转发 `__all__` 中的符号。
- 领域层仅可依赖 `core`、`data` 与 L0 必需依赖；不得反向依赖 `plotting`、`io` 或 `cli`。
- 禁止在计算公式中硬编码物理常数，统一引用 `core.constants`。
- 所有公开函数须有文档字符串，说明单位、返回类型与可能抛出的异常。

### 2.3 单位与异常约定

- 所有领域计算内部使用 SI 单位；输入 `Quantity` 时先做量纲校验与换算。
- 参数非法抛 `ValidationError`，量纲错误抛 `DimensionalityError`，后端缺失抛 `BackendNotFoundError`，迭代不收敛抛 `ConvergenceError`，数据不存在抛 `DataNotFoundError`。
- 异常消息须包含参数名与修复建议（范围或安装命令）。

## 3. 测试规范

```bash
pytest -q                                   # 全量运行
pytest -q tests/test_thermo.py              # 单模块
pytest -q -k dimensionality                 # 关键字筛选
```

当前测试规模：6 个测试文件、43 个用例，覆盖：

| 测试文件 | 覆盖范围 |
| --- | --- |
| `tests/test_core.py` | Quantity、单位换算、量纲错误、配置、异常、后端注册表 |
| `tests/test_thermo.py` | 状态方程、热化学、Antoine、沸点反解、物性、异常 |
| `tests/test_structure.py` | 分子式括号解析、元素、几何量、Kabsch/RMSD、异常 |
| `tests/test_spectroscopy.py` | 谱图预处理、线型 FWHM、IR/NMR 模拟、Beer-Lambert、拟合、异常 |
| `tests/test_kinetics.py` | Arrhenius、速率律、ODE 反应器、平衡、滴定、异常 |
| `tests/test_adapters_io_plotting.py` | 适配器、能力发现、CSV/XYZ/JSON、绘图与导出、异常 |

新增功能时须同时补充：正常路径断言、边界值断言、异常类型与消息断言；数值断言使用 `pytest.approx` 并声明合理容差。

注释校验、测试、示例运行三者全部通过方可合并。

## 4. 打包元数据规范

`pyproject.toml` 遵循 PEP 621 / PEP 639：

- `name = "pylab-science"`、`version` 采用语义化版本 `MAJOR.MINOR.PATCH`；
- `authors` 与 `maintainers` 为 `jinhao mo`；
- `license = "MIT"`、`license-files = ["LICENSE"]`；
- `readme = { file = "README.md", content-type = "text/markdown" }`；
- `dependencies` 只包含必需依赖；可选库放在 `[project.optional-dependencies]`；
- `project.scripts` 提供 `pylab-check = "pylab_science:cli_main"`；
- `MANIFEST.in` 确保 sdist 包含 `LICENSE`、`README.md`、`CITATION.cff`、`docs/`、`examples/`、`tests/`。

## 5. 构建与发布

```bash
pip install build twine
python -m build                 # 生成 dist/*.whl 与 dist/*.tar.gz
twine check dist/*              # 校验元数据与 README 渲染
twine upload --repository testpypi dist/*   # 测试源试发
twine upload dist/*             # 正式发布
```

发布步骤：

1. 更新 `pyproject.toml` 的 `version` 与 `docs/CHANGELOG.md`；
2. 确认 `LICENSE` 版权年份与作者信息；
3. 运行 `pytest -q` 与逐行注释校验；
4. 运行 `python examples/demo.py` 与 `pylab-check backends`；
5. 构建并用 `twine check` 校验；
6. 先在 TestPyPI 安装验证，再发布至正式源；
7. 打 Git 标签 `vX.Y.Z` 并推送。

## 6. 文档维护

- 新增或修改公开 API 时，必须同步更新 `docs/API_REFERENCE.md` 与 `docs/USER_GUIDE.md`；
- 架构或依赖分组变动时同步更新 `docs/ARCHITECTURE.md`、`docs/INSTALLATION.md` 与 `README.md`；
- 每个版本在 `docs/CHANGELOG.md` 记录新增、变更、修复与破坏性改动；
- 文档示例须与实际 API 保持一致，发布前抽查运行。
