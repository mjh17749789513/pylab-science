# CSV / JSON / Matplotlib 产物集成与整理说明

> 版本：0.5.0 ｜ 兼容导入名：`pylib` ｜ 规范导入名：`pylab_science`

本文档说明 `pylab-science` 0.5.0 起内置的统一产物体系：把研究过程中产生的 **CSV 表格**、**JSON 结构化报告**与 **Matplotlib 图版**纳入同一套读写、登记、整理、校验与可视化流程，并提供 `pylib` 兼容导入入口。

## 1. 两种导入方式

```python
import pylab_science as pl        # 规范入口（推荐）
import pylib as pl                # 0.5.0 新增兼容别名，API 完全一致
```

`pylib` 转发 `pylab_science` 的全部公开符号，并额外暴露 `pylib.artifacts` 作为产物集成模块的顶层快捷入口；`pl.io.artifacts` 与之指向同一模块。同时提供命令行 `pylib-check`（与 `pylab-check` 等价）。

## 2. 整理后的产物目录

所有历史产物从 `outputs/` 按主题归类复制到 `artifacts/`（**保留 `outputs/` 原文件不做删除**），并生成统一清单与汇总图版：

```text
artifacts/
├── manifest.json                    # 机器可读清单（含大小、SHA-256、分组、类型统计）
├── manifest.csv                     # 表格化清单（便于 Excel / 数据工具查看）
├── artifacts_overview.png           # Matplotlib 汇总图版（分组×类型堆叠柱 + 类型占比）
├── h2o/                             # H₂O 专项研究（4 件）
│   ├── h2o_ir_spectrum.csv
│   ├── h2o_research_panel.png
│   ├── h2o_saturation.csv
│   └── h2o_study_result.json
├── h2o_validation/                  # H₂O 权威数据对比（5 件）
│   ├── h2o_validation_details.csv
│   ├── h2o_validation_errors.png
│   ├── h2o_validation_panel.png
│   ├── h2o_validation_report.json
│   └── h2o_validation_summary.csv
└── substance_validation/            # CH₃CH₂OH / KCl / MnO₂ 验证（5 件）
    ├── substance_validation_details.csv
    ├── substance_validation_errors.png
    ├── substance_validation_panel.png
    ├── substance_validation_report.json
    └── substance_validation_summary.csv
```

统计：共 **15 件产物**，其中 CSV 6 件、JSON 3 件、Matplotlib 图版 6 件（含汇总图版）；总大小约 1.34 MB。清单中每件产物均记录 `path`、`kind`、`group`、`size_bytes`、`sha256`、`title` 与 `format_valid`。

## 3. 核心 API

### 3.1 CSV 与 JSON 读写

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `write_csv` | `write_csv(path, rows, *, fieldnames=None, encoding="utf-8")` | `Path`；空数据、键集合不一致、列宽不一致抛 `ValidationError` |
| `read_csv` | `read_csv(path, *, encoding="utf-8")` | `list[dict[str, str]]`；文件缺失抛 `DataNotFoundError`，无表头抛 `ValidationError` |
| `write_json` | `write_json(data, path, *, encoding="utf-8")` | `Path`；支持 NumPy 标量/数组、`Path`、数据类；不可序列化抛 `ValidationError` |
| `read_json` | `read_json(path, *, encoding="utf-8")` | 任意 JSON 对象；文件缺失抛 `DataNotFoundError`，语法错误抛 `ValidationError` |
| `sha256_file` | `sha256_file(path)` | 十六进制 SHA-256 摘要；文件缺失抛 `DataNotFoundError` |
| `classify_artifact` | `classify_artifact(path)` | `csv` / `json` / `figure` / `document`；未知扩展名抛 `ValidationError` |
| `describe_file` | `describe_file(path, *, group=None, root=None)` | `Artifact`；CSV/JSON 解析或位图解码失败抛 `ValidationError` |

### 3.2 产物整理、清单与校验

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `Artifact` | 数据类 | `path`、`kind`、`group`、`size_bytes`、`sha256`、`title`、`format_valid` |
| `ArtifactManifest` | 数据类 | `add`、`find(kind=, group=)`、`to_dict`、`save(path)`、`load(path)`、`validate(directory)` |
| `ArtifactBundle` | 数据类 | `from_directory(directory, *, recursive=True)`、`validate()`、`summary_figure(path=None)` |
| `collect_artifacts` | `collect_artifacts(source_dir, *, recursive=True)` | `list[Artifact]` |
| `organize_outputs` | `organize_outputs(source_dir, target_dir, *, copy=True, save_manifest=True)` | `ArtifactBundle`；源/目标相同抛 `ValidationError` |
| `export_bundle` | `export_bundle(source_dir, target_dir, *, title=...)` | 含汇总图版的完整 `ArtifactBundle` |
| `validate_bundle` | `validate_bundle(directory, *, manifest_name="manifest.json")` | 通过校验的 `ArtifactManifest`；缺文件/摘要不符抛 `ValidationError` |

默认分组规则按文件名前缀匹配（较长前缀优先）：`substance_validation` → `substance_validation`，`h2o_validation` → `h2o_validation`，`h2o_` → `h2o`，`artifacts_` / `manifest` → `overview`，其余 → `general`；若源文件位于子目录，则优先使用子目录名作为分组。

### 3.3 Matplotlib 集成绘图

| API | 签名 | 返回 / 异常 |
| --- | --- | --- |
| `plot_csv_series` | `plot_csv_series(csv_path, *, x_col=None, y_cols=None, log_y=False, title=None, ax=None)` | `Axes`；可绘制数值列少于 2 列或指定列不存在抛 `ValidationError` |
| `plot_grade_overview` | `plot_grade_overview(csv_path, *, grade_col="grade", title=None, ax=None)` | 向给定 `Axes` 绘制 A/B/C/D 分布；缺评级列抛 `ValidationError` |
| `plot_artifact_summary` | `plot_artifact_summary(manifest_or_bundle, path, *, title=...)` | 保存分组×类型堆叠柱与类型占比饼图，返回 `Path`；空清单抛 `ValidationError` |

## 4. 典型用法

```python
import pylib as pl

# 1) 一站式整理 outputs/ 到 artifacts/，并生成清单与 Matplotlib 汇总图版
bundle = pl.artifacts.export_bundle("outputs", "artifacts")
bundle.validate()

# 2) 读取已有 CSV 并用 Matplotlib 直接绘制曲线
ax = pl.artifacts.plot_csv_series("artifacts/h2o/h2o_saturation.csv", log_y=True)
ax.figure.savefig("saturation_from_csv.png", dpi=200)

# 3) 统计验证评级分布
pl.artifacts.plot_grade_overview("artifacts/h2o_validation/h2o_validation_summary.csv")

# 4) 写自定义 CSV/JSON 产物并纳入清单
pl.artifacts.write_csv("artifacts/custom/result.csv", [{"T_K": 298.15, "p_Pa": 3169.0}])
pl.artifacts.write_json({"T_K": 298.15, "p_Pa": 3169.0}, "artifacts/custom/result.json")
bundle = pl.artifacts.ArtifactBundle.from_directory("artifacts")
bundle.manifest.save("artifacts/manifest.json")
pl.artifacts.validate_bundle("artifacts")
```

完整可运行示例见 [`examples/artifacts_integration.py`](../examples/artifacts_integration.py)。

## 5. 完整性校验

清单中的 SHA-256 摘要可用于发布前后一致性核验：

```bash
python -c "import pylib; m = pylib.artifacts.validate_bundle('artifacts'); print('OK', m.to_dict()['count'])"
```

若任一文件缺失或内容被修改，`validate_bundle` 会抛出 `ValidationError` 并逐条列出 `缺失产物` 或 `摘要不匹配`。
