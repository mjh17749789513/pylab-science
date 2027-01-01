"""产物集成模块测试：覆盖 CSV/JSON 读写、Matplotlib 汇总、清单整理、校验与异常抛出。"""  # 模块文档字符串

import csv  # 导入 CSV 模块用于构造损坏文件
import matplotlib  # 导入 Matplotlib 配置无界面后端
matplotlib.use("Agg")  # 使用 Agg 后端避免显示依赖
import matplotlib.pyplot as plt  # 导入 pyplot 用于生成与检查测试图版
import numpy as np  # 导入 NumPy 用于序列化测试
import pytest  # 导入 pytest 测试框架

import pylib  # 导入 pylib 兼容入口
import pylab_science as pl  # 导入规范入口
from pylab.core.exceptions import DataNotFoundError, ValidationError  # 导入规范异常
from pylab.io import artifacts as art  # 导入产物集成模块

__all__ = []  # 测试模块无公开导出


def test_pylib_alias_and_artifacts_exports():  # 测试 pylib 兼容入口与产物模块导出
    """验证 pylib 转发规范入口并暴露同一 artifacts 模块。"""  # 测试文档字符串
    assert pylib.__version__ == pl.__version__  # 版本号一致
    assert pylib.artifacts is art  # artifacts 指向同一模块
    assert pylib.io.artifacts is art  # io 子包下亦一致
    assert pylib.cli_main is pl.cli_main  # CLI 入口一致
    assert "artifacts" in pylib.__all__  # 公开导出列表包含 artifacts


def test_write_and_read_csv_dict_rows(tmp_path):  # 测试字典行 CSV 读写
    """验证字典行按顺序写出并可完整读回。"""  # 测试文档字符串
    rows = [{"T_K": 298.15, "P_Pa": 3169.0}, {"T_K": 373.15, "P_Pa": 101325.0}]  # 构造两行记录
    path = art.write_csv(tmp_path / "nested" / "data.csv", rows)  # 写出到嵌套目录
    assert path.is_file()  # 确认父目录自动创建
    loaded = art.read_csv(path)  # 读回 CSV
    assert len(loaded) == 2  # 行数一致
    assert list(loaded[0].keys()) == ["T_K", "P_Pa"]  # 列顺序一致
    assert float(loaded[1]["P_Pa"]) == pytest.approx(101325.0)  # 浮点值一致


def test_write_csv_2d_rows_and_custom_fieldnames(tmp_path):  # 测试二维行与自定义列名
    """验证二维行写出以及字典行自定义字段顺序。"""  # 测试文档字符串
    path = art.write_csv(tmp_path / "grid.csv", [[1, 2], [3, 4]])  # 写出二维行
    assert [row["0"] for row in art.read_csv(path)] == ["1", "3"]  # 首列值正确
    named = art.write_csv(tmp_path / "named.csv", [{"a": 1, "b": 2}], fieldnames=["b", "a"])  # 按自定义列序写出
    assert list(art.read_csv(named)[0].keys()) == ["b", "a"]  # 自定义列序生效


def test_write_csv_validation_errors(tmp_path):  # 测试 CSV 写出的异常抛出
    """验证空数据、键不一致、列宽不一致与二维行指定列名均抛 ValidationError。"""  # 测试文档字符串
    with pytest.raises(ValidationError):  # 期望空数据异常
        art.write_csv(tmp_path / "empty.csv", [])  # 传入空列表
    with pytest.raises(ValidationError):  # 期望键集合不一致异常
        art.write_csv(tmp_path / "keys.csv", [{"a": 1}, {"b": 2}])  # 两行键不同
    with pytest.raises(ValidationError):  # 期望列宽不一致异常
        art.write_csv(tmp_path / "width.csv", [[1, 2], [3]])  # 列数不同
    with pytest.raises(ValidationError):  # 期望二维行不支持列名异常
        art.write_csv(tmp_path / "mix.csv", [[1, 2]], fieldnames=["x", "y"])  # 冲突参数
    with pytest.raises(ValidationError):  # 期望混用行类型异常
        art.write_csv(tmp_path / "mixed.csv", [{"a": 1}, [2, 3]])  # 首行字典次行列表


def test_read_csv_errors(tmp_path):  # 测试 CSV 读取的异常抛出
    """验证文件缺失与无表头时的异常类型。"""  # 测试文档字符串
    with pytest.raises(DataNotFoundError):  # 期望文件缺失异常
        art.read_csv(tmp_path / "missing.csv")  # 读取不存在文件
    empty = tmp_path / "blank.csv"  # 构造空文件
    empty.write_text("", encoding="utf-8")  # 写入空内容
    with pytest.raises(ValidationError):  # 期望无表头异常
        art.read_csv(empty)  # 读取空文件


def test_write_and_read_json_with_numpy(tmp_path):  # 测试含 NumPy 类型的 JSON 读写
    """验证 NumPy 数组、标量、Path 与数据类均可序列化并读回。"""  # 测试文档字符串
    payload = {"x": np.array([1.0, 2.0]), "T": np.float64(298.15), "p": tmp_path / "a.json", "meta": art.Artifact("a.csv", "csv", "h2o", 10, "abc")}  # 构造复杂对象
    path = art.write_json(payload, tmp_path / "sub" / "result.json")  # 写出 JSON
    loaded = art.read_json(path)  # 读回 JSON
    assert loaded["x"] == [1.0, 2.0]  # 数组转列表
    assert loaded["T"] == pytest.approx(298.15)  # 标量转浮点
    assert loaded["p"] == str(tmp_path / "a.json")  # 路径转字符串
    assert loaded["meta"]["group"] == "h2o"  # 数据类转字典


def test_write_and_read_json_errors(tmp_path):  # 测试 JSON 异常抛出
    """验证不可序列化对象、文件缺失与 JSON 语法错误。"""  # 测试文档字符串
    with pytest.raises(ValidationError):  # 期望序列化异常
        art.write_json({"bad": object()}, tmp_path / "bad.json")  # 写入不可序列化对象
    with pytest.raises(DataNotFoundError):  # 期望文件缺失异常
        art.read_json(tmp_path / "missing.json")  # 读取不存在文件
    broken = tmp_path / "broken.json"  # 构造损坏文件
    broken.write_text("{not json", encoding="utf-8")  # 写入非法 JSON
    with pytest.raises(ValidationError):  # 期望解析异常
        art.read_json(broken)  # 读取损坏文件


def test_sha256_classify_and_describe_file(tmp_path):  # 测试摘要、分类与单文件描述
    """验证哈希计算、类型判定、格式校验与相对路径描述。"""  # 测试文档字符串
    csv_path = art.write_csv(tmp_path / "h2o_demo.csv", [{"a": 1}])  # 写出测试 CSV
    digest = art.sha256_file(csv_path)  # 计算摘要
    assert len(digest) == 64  # SHA-256 摘要长度
    assert art.classify_artifact(csv_path) == "csv"  # 类型判定正确
    assert art.classify_artifact(tmp_path / "plot.PNG") == "figure"  # 扩展名大小写不敏感
    record = art.describe_file(csv_path, root=tmp_path)  # 描述文件
    assert record.path == "h2o_demo.csv"  # 相对路径正确
    assert record.group == "h2o"  # 分组按前缀推断
    assert record.sha256 == digest  # 摘要一致
    assert record.format_valid is True  # 格式校验通过
    with pytest.raises(ValidationError):  # 期望不支持扩展名异常
        art.classify_artifact(tmp_path / "data.xyz")  # 传入不支持扩展名
    with pytest.raises(DataNotFoundError):  # 期望文件缺失异常
        art.sha256_file(tmp_path / "none.csv")  # 计算不存在文件摘要
    bad = tmp_path / "bad.csv"  # 构造损坏 CSV
    bad.write_text("", encoding="utf-8")  # 写入空内容
    with pytest.raises(ValidationError):  # 期望格式校验异常
        art.describe_file(bad)  # 描述无表头 CSV


def test_manifest_add_find_save_load_and_validate(tmp_path):  # 测试清单增删查存与校验
    """验证清单登记、筛选、JSON/CSV 双格式持久化与完整性检查。"""  # 测试文档字符串
    a = art.Artifact("h2o/a.csv", "csv", "h2o", 12, "aa")  # 构造记录 A
    b = art.Artifact("h2o/b.png", "figure", "h2o", 34, "bb")  # 构造记录 B
    manifest = art.ArtifactManifest(version="1.0", created_at="2027-01-01T00:00:00+00:00", root="demo")  # 创建清单
    manifest.add(a)  # 登记 A
    manifest.add(b)  # 登记 B
    manifest.add(art.Artifact("h2o/a.csv", "csv", "h2o", 99, "new"))  # 覆盖同路径记录
    assert len(manifest.find(kind="csv")) == 1  # 去重后 CSV 仅一条
    assert manifest.find(kind="csv")[0].sha256 == "new"  # 覆盖生效
    assert len(manifest.find(group="h2o")) == 2  # 分组筛选正确
    assert manifest.to_dict()["total_bytes"] == 133  # 总字节数统计正确
    json_path, csv_path = manifest.save(tmp_path / "manifest.json")  # 写出双格式清单
    assert json_path.is_file() and csv_path.is_file()  # 两个清单均存在
    loaded = art.ArtifactManifest.load(json_path)  # 重新加载清单
    assert len(loaded.artifacts) == 2  # 记录数一致
    assert loaded.validate(tmp_path)  # 缺失文件被检出
    with pytest.raises(ValidationError):  # 期望清单结构异常
        art.ArtifactManifest.load(csv_path)  # 以 CSV 当作 JSON 清单加载


def test_organize_export_and_validate_bundle(tmp_path):  # 测试产物整理、汇总图版与校验
    """验证按主题整理、清单自动生成、汇总图版绘制与摘要篡改检测。"""  # 测试文档字符串
    source = tmp_path / "source"  # 源目录
    target = tmp_path / "bundle"  # 目标目录
    source.mkdir()  # 创建源目录
    art.write_csv(source / "h2o_saturation.csv", [{"T_K": 298.15, "P_Pa": 3169.0}])  # 写入 H2O CSV
    art.write_json({"T_K": 298.15}, source / "h2o_study_result.json")  # 写入 H2O JSON
    art.write_csv(source / "h2o_validation_summary.csv", [{"key": "psat", "grade": "A"}])  # 写入验证 CSV
    art.write_csv(source / "substance_validation_summary.csv", [{"key": "mw", "grade": "A"}])  # 写入多物质 CSV
    fig, ax = plt.subplots()  # 创建测试画布
    ax.plot([1, 2], [3, 4])  # 绘制测试线
    fig.savefig(source / "h2o_research_panel.png")  # 保存测试图版
    plt.close(fig)  # 关闭画布
    bundle = art.export_bundle(source, target)  # 一站式整理并生成汇总图版
    grouped = {item.group for item in bundle.manifest.artifacts}  # 查看分组集合
    assert grouped == {"h2o", "h2o_validation", "substance_validation", "overview"}  # 分组正确
    assert (target / "manifest.json").is_file() and (target / "manifest.csv").is_file()  # 清单存在
    assert (target / "artifacts_overview.png").is_file()  # 汇总图版存在
    assert art.validate_bundle(target).to_dict()["count"] == len(bundle.manifest.artifacts)  # 磁盘校验通过
    modified = target / "h2o" / "h2o_saturation.csv"  # 取一个产物用于篡改测试
    modified.write_text("T_K,P_Pa\n300.0,3500.0\n", encoding="utf-8")  # 修改内容
    with pytest.raises(ValidationError, match="摘要不匹配"):  # 期望摘要不匹配异常
        art.validate_bundle(target)  # 重新校验
    with pytest.raises(ValidationError):  # 期望源/目标相同异常
        art.organize_outputs(source, source)  # 原地整理
    with pytest.raises(DataNotFoundError):  # 期望源目录不存在异常
        art.organize_outputs(tmp_path / "none", target)  # 传入不存在源目录


def test_bundle_from_directory_and_summary_figure(tmp_path):  # 测试从目录扫描与独立汇总图版
    """验证 ArtifactBundle 扫描子目录并生成汇总图版。"""  # 测试文档字符串
    root = tmp_path / "collected"  # 构造产物根目录
    (root / "h2o").mkdir(parents=True)  # 创建子目录
    art.write_csv(root / "h2o" / "h2o_saturation.csv", [{"T_K": 300.0, "P_Pa": 3500.0}])  # 写出 CSV
    bundle = art.ArtifactBundle.from_directory(root)  # 扫描目录
    assert len(bundle.manifest.find(group="h2o")) == 1  # 子目录名作为分组
    assert len(art.collect_artifacts(root)) == 1  # collect_artifacts 等价
    figure = bundle.summary_figure(root / "artifacts_overview.png")  # 生成汇总图版
    assert figure.is_file() and figure.stat().st_size > 0  # 图版有效
    with pytest.raises(ValidationError):  # 期望空清单绘图异常
        art.plot_artifact_summary(art.ArtifactManifest("1.0", "", "empty"), root / "empty.png")  # 空清单绘图


def test_plot_csv_series_and_grade_overview(tmp_path):  # 测试 CSV 绘图与评级分布绘图
    """验证从 CSV 绘制数值曲线和 A/B/C/D 评级柱状图及错误抛出。"""  # 测试文档字符串
    curve = art.write_csv(tmp_path / "curve.csv", [{"T_K": 273.15, "P_Pa": 611.0}, {"T_K": 373.15, "P_Pa": 101325.0}])  # 写出曲线 CSV
    axes = art.plot_csv_series(curve, log_y=True, title="demo")  # 绘制对数纵轴曲线
    assert axes.get_yscale() == "log"  # 对数刻度生效
    plt.close(axes.figure)  # 关闭画布
    grades = art.write_csv(tmp_path / "grades.csv", [{"name": "a", "grade": "A"}, {"name": "b", "grade": "C"}])  # 写出评级 CSV
    art.plot_grade_overview(grades)  # 绘制评级分布
    plt.close("all")  # 关闭全部画布
    with pytest.raises(ValidationError):  # 期望数值列不足异常
        art.plot_csv_series(grades)  # 无数值列
    with pytest.raises(ValidationError):  # 期望列不存在异常
        art.plot_csv_series(curve, x_col="missing")  # 指定不存在横列
    with pytest.raises(ValidationError):  # 期望评级列缺失异常
        art.plot_grade_overview(curve)  # 传入无 grade 列的 CSV
