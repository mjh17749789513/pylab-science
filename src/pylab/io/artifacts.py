"""CSV、JSON 与 Matplotlib 产物统一集成、整理、校验与汇总模块。"""  # 模块文档字符串

from __future__ import annotations  # 启用延迟类型注解以支持前向引用

import csv  # 导入标准库 CSV 读写模块
import hashlib  # 导入哈希模块用于产物完整性校验
import json  # 导入标准库 JSON 读写模块
from dataclasses import asdict, dataclass, field  # 导入数据类与字典转换工具
from datetime import datetime, timezone  # 导入时间戳工具
from pathlib import Path  # 导入路径类
from typing import Any, Mapping, Sequence  # 导入通用类型注解

import matplotlib.pyplot as plt  # 导入 Matplotlib pyplot 用于汇总图版绘制
from matplotlib.image import imread  # 导入图像读取器用于校验位图产物
import numpy as np  # 导入 NumPy 用于数值列识别与序列化转换

from ..core.exceptions import DataNotFoundError, ValidationError  # 导入数据缺失与参数校验异常

__all__ = [  # 声明本模块公开导出列表
    "Artifact", "ArtifactManifest", "ArtifactBundle",  # 产物描述、清单与打包类
    "write_csv", "read_csv", "write_json", "read_json",  # CSV 与 JSON 读写函数
    "sha256_file", "classify_artifact", "describe_file",  # 哈希计算、分类与描述函数
    "collect_artifacts", "organize_outputs", "export_bundle", "validate_bundle",  # 产物整理与校验入口
    "plot_csv_series", "plot_grade_overview", "plot_artifact_summary",  # Matplotlib 集成绘图函数
]  # 导出列表结束

_KNOWN_EXTENSIONS = {  # 定义可纳入产物管理的扩展名映射表
    ".csv": "csv",  # 逗号分隔表格
    ".json": "json",  # 结构化结果文件
    ".png": "figure",  # 位图图版
    ".jpg": "figure",  # JPEG 位图
    ".jpeg": "figure",  # JPEG 位图别名
    ".svg": "figure",  # 矢量图
    ".pdf": "figure",  # 矢量或打印版图版
    ".md": "document",  # Markdown 说明文档
}  # 映射表结束

_DEFAULT_GROUPING = (  # 定义按文件名前缀归类的有序规则，较长前缀优先匹配
    ("substance_validation", "substance_validation"),  # 多物质验证产物
    ("h2o_validation", "h2o_validation"),  # H2O 权威数据对比产物
    ("h2o_", "h2o"),  # H2O 专项研究产物
    ("artifacts_", "overview"),  # 产物总览与清单产物
    ("manifest", "overview"),  # 清单文件自身
)  # 规则结束


def _json_default(obj: Any) -> Any:  # 定义 JSON 序列化回退转换
    """将 NumPy 类型、路径与数据类转换为原生 JSON 可序列化对象。"""  # 内部函数文档字符串
    if isinstance(obj, np.ndarray):  # 若为 NumPy 数组
        return obj.tolist()  # 转为嵌套列表
    if isinstance(obj, np.generic):  # 若为 NumPy 标量
        return obj.item()  # 转为 Python 原生标量
    if isinstance(obj, Path):  # 若为路径对象
        return str(obj)  # 转为字符串路径
    if hasattr(obj, "__dataclass_fields__"):  # 若为数据类实例
        return asdict(obj)  # 转为字典
    raise ValidationError(f"无法序列化为 JSON 的对象类型: {type(obj).__name__}")  # 抛出类型异常


def _scalar_text(value: Any) -> str:  # 将单元格值转为 CSV 文本
    """把 NumPy 标量、None 与路径规范化为 CSV 单元格字符串。"""  # 内部函数文档字符串
    if value is None:  # 若为空值
        return ""  # 写出空单元格
    if isinstance(value, np.generic):  # 若为 NumPy 标量
        value = value.item()  # 转为 Python 原生值
    if isinstance(value, Path):  # 若为路径对象
        return str(value)  # 转为字符串路径
    if isinstance(value, bool):  # 若为布尔值
        return "True" if value else "False"  # 保持与既有验证报告一致的文本
    return str(value)  # 其余对象转换为字符串


def write_csv(path: str | Path, rows: Sequence[Mapping[str, Any] | Sequence[Any]], *, fieldnames: Sequence[str] | None = None, encoding: str = "utf-8") -> Path:  # 写出结构化 CSV 文件
    """将字典行或二维行写入 CSV，自动创建父目录并校验列名一致性。"""  # 函数文档字符串
    if not rows:  # 检查行数据非空
        raise ValidationError("write_csv 需要至少一行数据")  # 抛出空数据异常
    target = Path(path)  # 转为路径对象
    target.parent.mkdir(parents=True, exist_ok=True)  # 确保父目录存在
    first = rows[0]  # 取首行推断列结构
    if isinstance(first, Mapping):  # 若首行为字典映射
        columns = list(fieldnames) if fieldnames is not None else list(first.keys())  # 确定列名顺序
        if not columns:  # 检查列名非空
            raise ValidationError("CSV 列名不能为空")  # 抛出列名异常
        if fieldnames is None:  # 若未显式指定列名
            for row in rows:  # 遍历全部行
                if not isinstance(row, Mapping):  # 检查行类型一致
                    raise ValidationError("write_csv 的行类型必须一致")  # 抛出类型异常
                if set(row.keys()) != set(columns):  # 检查键集合一致
                    raise ValidationError("CSV 字典行的键集合不一致")  # 抛出结构异常
        with target.open("w", encoding=encoding, newline="") as handle:  # 以文本模式打开目标文件
            writer = csv.DictWriter(handle, fieldnames=columns)  # 创建字典写入器
            writer.writeheader()  # 写入表头
            for row in rows:  # 逐行写出
                if not isinstance(row, Mapping):  # 检查行类型
                    raise ValidationError("write_csv 需要字典行或二维行")  # 抛出类型异常
                writer.writerow({key: _scalar_text(row.get(key)) for key in columns})  # 按列序写出单元格
        return target  # 返回输出路径
    if fieldnames is not None:  # 二维行不允许额外列名
        raise ValidationError("二维行数据不能同时指定 fieldnames")  # 抛出参数异常
    width = len(first)  # 记录首行宽度
    if width == 0:  # 检查行非空
        raise ValidationError("CSV 行不能为空")  # 抛出空行异常
    with target.open("w", encoding=encoding, newline="") as handle:  # 以文本模式打开目标文件
        writer = csv.writer(handle)  # 创建普通写入器
        writer.writerow([str(i) for i in range(width)])  # 自动生成数字列名以保证可由 read_csv 读回
        for row in rows:  # 逐行写出
            if isinstance(row, Mapping) or len(row) != width:  # 检查行类型与宽度一致
                raise ValidationError("CSV 二维行的列数必须一致")  # 抛出结构异常
            writer.writerow([_scalar_text(cell) for cell in row])  # 写出规范化单元格
    return target  # 返回输出路径


def read_csv(path: str | Path, *, encoding: str = "utf-8") -> list[dict[str, str]]:  # 读取 CSV 为字典列表
    """读取带表头的 CSV 文件，返回按列名索引的字符串字典行列表。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    if not target.is_file():  # 检查文件存在
        raise DataNotFoundError(f"CSV 文件不存在: {target}")  # 抛出文件缺失异常
    with target.open("r", encoding=encoding, newline="") as handle:  # 以文本模式读取文件
        reader = csv.DictReader(handle)  # 创建字典读取器
        if not reader.fieldnames:  # 检查表头存在
            raise ValidationError(f"CSV 缺少表头: {target}")  # 抛出格式异常
        return [dict(row) for row in reader]  # 转换为普通字典列表并返回


def write_json(data: Any, path: str | Path, *, encoding: str = "utf-8") -> Path:  # 写出结构化 JSON 文件
    """将可序列化对象以 UTF-8 缩进格式写入 JSON，并自动创建父目录。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    target.parent.mkdir(parents=True, exist_ok=True)  # 确保父目录存在
    try:  # 尝试序列化对象
        text = json.dumps(data, ensure_ascii=False, indent=2, default=_json_default)  # 生成格式化 JSON 文本
    except TypeError as exc:  # 捕获原生序列化失败
        raise ValidationError(f"JSON 序列化失败: {exc}") from exc  # 抛出参数异常
    target.write_text(text + "\n", encoding=encoding)  # 写入文件并补末尾换行
    return target  # 返回输出路径


def read_json(path: str | Path, *, encoding: str = "utf-8") -> Any:  # 读取 JSON 文件
    """读取 UTF-8 JSON 文件，解析失败时抛出规范异常。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    if not target.is_file():  # 检查文件存在
        raise DataNotFoundError(f"JSON 文件不存在: {target}")  # 抛出文件缺失异常
    try:  # 尝试解析文本
        return json.loads(target.read_text(encoding=encoding))  # 返回解析结果
    except json.JSONDecodeError as exc:  # 捕获 JSON 语法错误
        raise ValidationError(f"JSON 解析失败: {target}: {exc}") from exc  # 抛出格式异常


def sha256_file(path: str | Path) -> str:  # 计算文件 SHA-256 摘要
    """分块读取文件并返回十六进制 SHA-256 校验值。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    if not target.is_file():  # 检查文件存在
        raise DataNotFoundError(f"文件不存在，无法计算摘要: {target}")  # 抛出文件缺失异常
    digest = hashlib.sha256()  # 初始化哈希对象
    with target.open("rb") as handle:  # 以二进制模式打开文件
        for chunk in iter(lambda: handle.read(65536), b""):  # 分块读取直至文件末尾
            digest.update(chunk)  # 更新哈希状态
    return digest.hexdigest()  # 返回摘要字符串


def classify_artifact(path: str | Path) -> str:  # 按扩展名判定产物类型
    """根据文件扩展名返回 csv、json、figure 或 document 类型标签。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    kind = _KNOWN_EXTENSIONS.get(target.suffix.lower())  # 查找扩展名映射
    if kind is None:  # 若扩展名不受支持
        raise ValidationError(f"不支持的产物扩展名: {target.suffix!r}")  # 抛出类型异常
    return kind  # 返回类型标签


def describe_file(path: str | Path, *, group: str | None = None, root: str | Path | None = None) -> Artifact:  # 描述单个产物文件
    """校验文件内容可读性，并生成含大小、哈希与分组的 Artifact 记录。"""  # 函数文档字符串
    target = Path(path)  # 转为路径对象
    if not target.is_file():  # 检查文件存在
        raise DataNotFoundError(f"产物文件不存在: {target}")  # 抛出文件缺失异常
    kind = classify_artifact(target)  # 判定产物类型
    if kind == "csv":  # 若为 CSV 产物
        read_csv(target)  # 解析以校验格式
    elif kind == "json":  # 若为 JSON 产物
        read_json(target)  # 解析以校验格式
    elif kind == "figure" and target.suffix.lower() in {".png", ".jpg", ".jpeg"}:  # 若为位图产物
        try:  # 尝试读取图像像素
            imread(target)  # 由 Matplotlib 解码图像
        except Exception as exc:  # 捕获解码异常
            raise ValidationError(f"图像文件损坏或无法解码: {target}: {exc}") from exc  # 抛出格式异常
    relative = target.relative_to(Path(root)).as_posix() if root is not None else target.name  # 计算相对路径
    return Artifact(  # 构造产物描述对象
        path=relative,  # 相对路径
        kind=kind,  # 产物类型
        group=group or guess_group(target.name),  # 所属分组
        size_bytes=target.stat().st_size,  # 文件字节数
        sha256=sha256_file(target),  # 完整性摘要
        format_valid=True,  # 格式校验通过标记
    )  # 对象构造结束


def guess_group(filename: str) -> str:  # 根据文件名推断产物分组
    """按内置前缀规则推断产物所属研究主题分组。"""  # 函数文档字符串
    lower = filename.lower()  # 统一转为小写以便匹配
    for prefix, group in _DEFAULT_GROUPING:  # 按顺序遍历前缀规则
        if lower.startswith(prefix):  # 若命中前缀
            return group  # 返回推断分组
    return "general"  # 未命中时归入通用分组


@dataclass  # 定义单个产物记录数据类
class Artifact:  # 产物元数据与完整性信息
    """描述一个 CSV、JSON 或 Matplotlib 图版产物的元数据。"""  # 类文档字符串
    path: str  # 相对路径（相对清单根目录）
    kind: str  # 产物类型标签
    group: str  # 所属主题分组
    size_bytes: int  # 文件字节大小
    sha256: str  # 文件内容 SHA-256 摘要
    title: str = ""  # 可选的人类可读标题
    format_valid: bool = True  # 格式可读性校验标记


@dataclass  # 定义产物清单数据类
class ArtifactManifest:  # 产物清单及其持久化方法
    """记录一组产物的元信息，支持清单 JSON/CSV 导出与完整性校验。"""  # 类文档字符串
    version: str  # 清单格式版本
    created_at: str  # 清单生成时间（UTC ISO 格式）
    root: str  # 清单根目录名称
    artifacts: list[Artifact] = field(default_factory=list)  # 产物记录列表

    def add(self, artifact: Artifact) -> None:  # 追加单条产物记录
        """向清单登记一条产物记录，重复路径将覆盖旧记录。"""  # 方法文档字符串
        self.artifacts = [item for item in self.artifacts if item.path != artifact.path]  # 去除同路径旧记录
        self.artifacts.append(artifact)  # 追加新记录

    def find(self, *, kind: str | None = None, group: str | None = None) -> list[Artifact]:  # 按条件筛选产物
        """按产物类型与分组过滤清单记录。"""  # 方法文档字符串
        result = list(self.artifacts)  # 复制记录列表
        if kind is not None:  # 若指定类型
            result = [item for item in result if item.kind == kind]  # 过滤类型
        if group is not None:  # 若指定分组
            result = [item for item in result if item.group == group]  # 过滤分组
        return result  # 返回筛选结果

    def to_dict(self) -> dict[str, Any]:  # 转换为可序列化字典
        """把清单转换为包含统计摘要的字典。"""  # 方法文档字符串
        payload = asdict(self)  # 数据类转字典
        payload["count"] = len(self.artifacts)  # 追加产物总数
        payload["total_bytes"] = sum(item.size_bytes for item in self.artifacts)  # 追加总字节数
        payload["by_kind"] = {k: len(self.find(kind=k)) for k in ("csv", "json", "figure", "document")}  # 按类型统计
        return payload  # 返回字典

    def save(self, path: str | Path) -> tuple[Path, Path]:  # 同时写出 JSON 与 CSV 清单
        """将清单写为 manifest.json 与 manifest.csv 两个文件。"""  # 方法文档字符串
        target = Path(path)  # 转为路径对象
        json_path = target.with_name("manifest.json")  # 确定 JSON 清单路径
        csv_path = target.with_name("manifest.csv")  # 确定 CSV 清单路径
        write_json(self.to_dict(), json_path)  # 写出 JSON 清单
        rows = [asdict(item) for item in self.artifacts]  # 将产物记录展开为行字典
        write_csv(csv_path, rows)  # 写出 CSV 清单
        return json_path, csv_path  # 返回两个清单路径

    @classmethod  # 声明类方法
    def load(cls, path: str | Path) -> ArtifactManifest:  # 从 JSON 清单加载
        """读取 manifest.json 并重建 ArtifactManifest 对象。"""  # 类方法文档字符串
        payload = read_json(path)  # 读取清单字典
        if not isinstance(payload, dict) or "artifacts" not in payload:  # 检查清单结构
            raise ValidationError(f"无效的产物清单文件: {path}")  # 抛出格式异常
        artifacts = [Artifact(**item) for item in payload["artifacts"]]  # 重建产物记录列表
        return cls(version=payload.get("version", "1.0"), created_at=payload.get("created_at", ""), root=payload.get("root", ""), artifacts=artifacts)  # 返回清单对象

    def validate(self, directory: str | Path) -> list[str]:  # 校验清单所列文件完整性
        """检查所有登记文件是否存在且 SHA-256 与清单一致，返回错误列表。"""  # 方法文档字符串
        base = Path(directory)  # 转为路径对象
        errors: list[str] = []  # 初始化错误列表
        for item in self.artifacts:  # 逐条检查产物
            target = base / item.path  # 拼接产物绝对路径
            if not target.is_file():  # 检查文件存在
                errors.append(f"缺失产物: {item.path}")  # 记录缺失错误
                continue  # 跳过后续摘要校验
            if sha256_file(target) != item.sha256:  # 比对内容摘要
                errors.append(f"摘要不匹配: {item.path}")  # 记录篡改或损坏错误
        return errors  # 返回错误列表


@dataclass  # 定义产物包数据类
class ArtifactBundle:  # 目录与清单的组合抽象
    """表示一个已整理的产物目录及其对应的清单。"""  # 类文档字符串
    directory: Path  # 产物根目录
    manifest: ArtifactManifest  # 对应产物清单

    @classmethod  # 声明类方法
    def from_directory(cls, directory: str | Path, *, recursive: bool = True) -> ArtifactBundle:  # 扫描目录构造产物包
        """扫描目录内受支持的产物文件并生成内存清单。"""  # 类方法文档字符串
        base = Path(directory)  # 转为路径对象
        if not base.is_dir():  # 检查目录存在
            raise DataNotFoundError(f"产物目录不存在: {base}")  # 抛出目录缺失异常
        pattern = "**/*" if recursive else "*"  # 根据递归参数选择 glob 模式
        manifest = ArtifactManifest(version="1.0", created_at=datetime.now(timezone.utc).isoformat(), root=base.name)  # 创建空清单
        for target in sorted(base.glob(pattern)):  # 按路径排序遍历文件
            if not target.is_file() or target.suffix.lower() not in _KNOWN_EXTENSIONS:  # 跳过非产物文件
                continue  # 继续下一项
            if target.name in {"manifest.json", "manifest.csv"}:  # 跳过清单自身避免自引用
                continue  # 继续下一项
            relative = target.relative_to(base).as_posix()  # 计算相对路径
            group = target.parent.name if target.parent != base else guess_group(target.name)  # 子目录名优先作为分组
            manifest.add(describe_file(target, group=group, root=base))  # 登记并校验产物
        return cls(directory=base, manifest=manifest)  # 返回产物包对象

    def validate(self) -> None:  # 校验产物包完整性
        """校验清单中所有产物存在且内容未被修改，失败时抛出异常。"""  # 方法文档字符串
        errors = self.manifest.validate(self.directory)  # 调用清单校验
        if errors:  # 若存在错误
            raise ValidationError("产物包校验失败: " + "; ".join(errors))  # 抛出校验异常

    def summary_figure(self, path: str | Path | None = None) -> Path:  # 生成产物包汇总图版
        """根据清单绘制分组与类型分布图版并保存为 PNG。"""  # 方法文档字符串
        target = Path(path) if path is not None else self.directory / "artifacts_overview.png"  # 确定图版路径
        return plot_artifact_summary(self.manifest, target)  # 委托汇总绘图函数


def collect_artifacts(source_dir: str | Path, *, recursive: bool = True) -> list[Artifact]:  # 收集目录内全部产物
    """扫描源目录并返回经过格式校验的 Artifact 记录列表。"""  # 函数文档字符串
    return ArtifactBundle.from_directory(source_dir, recursive=recursive).manifest.artifacts  # 复用产物包扫描逻辑


def organize_outputs(source_dir: str | Path, target_dir: str | Path, *, copy: bool = True, save_manifest: bool = True) -> ArtifactBundle:  # 按主题整理产物
    """将源目录中的 CSV/JSON/图版按主题分组整理到目标目录并写出清单。"""  # 函数文档字符串
    source = Path(source_dir)  # 转为源路径对象
    target = Path(target_dir)  # 转为目标路径对象
    if not source.is_dir():  # 检查源目录存在
        raise DataNotFoundError(f"源产物目录不存在: {source}")  # 抛出目录缺失异常
    if source.resolve() == target.resolve():  # 禁止原地整理覆盖
        raise ValidationError("source_dir 与 target_dir 不能相同")  # 抛出参数异常
    target.mkdir(parents=True, exist_ok=True)  # 创建目标根目录
    manifest = ArtifactManifest(version="1.0", created_at=datetime.now(timezone.utc).isoformat(), root=target.name)  # 创建空清单
    for item in sorted(source.iterdir()):  # 遍历源目录顶层文件
        if not item.is_file() or item.suffix.lower() not in _KNOWN_EXTENSIONS:  # 跳过非产物文件
            continue  # 继续下一项
        group = guess_group(item.name)  # 推断主题分组
        group_dir = target / group  # 确定分组目录
        group_dir.mkdir(parents=True, exist_ok=True)  # 创建分组目录
        dest = group_dir / item.name  # 确定目标文件路径
        if copy:  # 若采用复制模式（默认保留源文件）
            dest.write_bytes(item.read_bytes())  # 复制文件内容
        else:  # 若采用移动模式
            item.replace(dest)  # 移动文件到目标目录
        manifest.add(describe_file(dest, group=group, root=target))  # 校验并登记产物
    if save_manifest:  # 若要求写出清单
        manifest.save(target / "manifest.json")  # 写出 JSON 与 CSV 清单
    return ArtifactBundle(directory=target, manifest=manifest)  # 返回整理后的产物包


def export_bundle(source_dir: str | Path, target_dir: str | Path, *, title: str = "pylab / pylib Artifacts Overview") -> ArtifactBundle:  # 一站式整理并生成图版
    """整理 CSV/JSON/图版产物，生成汇总图版并重建包含图版的完整清单。"""  # 函数文档字符串
    bundle = organize_outputs(source_dir, target_dir)  # 先按主题整理并写出初版清单
    figure_path = bundle.summary_figure(bundle.directory / "artifacts_overview.png")  # 绘制并保存汇总图版
    record = describe_file(figure_path, group="overview", root=bundle.directory)  # 描述汇总图版
    record.title = title  # 设置图版标题
    bundle.manifest.add(record)  # 将汇总图版登记入清单
    bundle.manifest.save(bundle.directory / "manifest.json")  # 重写包含图版的最终清单
    return bundle  # 返回完整产物包


def validate_bundle(directory: str | Path, *, manifest_name: str = "manifest.json") -> ArtifactManifest:  # 按清单校验产物目录
    """读取目录中的清单并校验每条产物的存在性与 SHA-256 摘要。"""  # 函数文档字符串
    base = Path(directory)  # 转为路径对象
    manifest_path = base / manifest_name  # 拼接清单路径
    manifest = ArtifactManifest.load(manifest_path)  # 加载清单
    errors = manifest.validate(base)  # 执行完整性校验
    if errors:  # 若有错误
        raise ValidationError("产物校验失败: " + "; ".join(errors))  # 抛出校验异常
    return manifest  # 返回通过校验的清单


def plot_csv_series(csv_path: str | Path, *, x_col: str | None = None, y_cols: Sequence[str] | None = None, log_y: bool = False, title: str | None = None, ax=None):  # 从 CSV 绘制数值曲线
    """读取两列或多列数值 CSV 并使用 Matplotlib 绘制曲线，返回 Axes。"""  # 函数文档字符串
    rows = read_csv(csv_path)  # 读取 CSV 行字典
    columns = list(rows[0].keys())  # 获取列名列表
    numeric: list[tuple[str, np.ndarray]] = []  # 初始化数值列列表
    for column in columns:  # 逐列尝试数值转换
        try:  # 尝试转换列数据
            values = np.array([float(row[column]) for row in rows], dtype=np.float64)  # 构造浮点数组
        except (TypeError, ValueError):  # 若列含非数值内容
            continue  # 跳过非数值列
        numeric.append((column, values))  # 记录数值列
    if len(numeric) < 2:  # 检查至少含一个横坐标与一个纵坐标
        raise ValidationError(f"CSV 中可绘制的数值列不足两列: {csv_path}")  # 抛出数据异常
    x_col = x_col or numeric[0][0]  # 默认首列数值作为横坐标
    x_map = dict(numeric)  # 构建列名到数组的映射
    if x_col not in x_map:  # 检查指定横列存在且为数值
        raise ValidationError(f"数值横列不存在: {x_col!r}")  # 抛出列异常
    targets = list(y_cols) if y_cols is not None else [name for name, _ in numeric if name != x_col]  # 确定纵列集合
    for name in targets:  # 逐列检查
        if name not in x_map:  # 若纵列不存在
            raise ValidationError(f"数值纵列不存在: {name!r}")  # 抛出列异常
    axes = ax if ax is not None else plt.subplots()[1]  # 获取或创建坐标轴
    for name in targets:  # 逐列绘制
        axes.plot(x_map[x_col], x_map[name], label=name)  # 绘制曲线并附标签
    if log_y:  # 若要求对数纵轴
        axes.set_yscale("log")  # 设置对数刻度
    axes.set_xlabel(x_col)  # 设置横轴标签
    axes.set_ylabel(", ".join(targets))  # 设置纵轴标签
    if title:  # 若提供标题
        axes.set_title(title)  # 设置图标题
    axes.legend()  # 显示图例
    return axes  # 返回坐标轴对象


def plot_grade_overview(csv_path: str | Path, *, grade_col: str = "grade", title: str | None = None, ax=None) -> None:  # 统计验证评级分布
    """从验证汇总 CSV 中统计 A/B/C/D 评级次数并绘制柱状图。"""  # 函数文档字符串
    rows = read_csv(csv_path)  # 读取汇总 CSV
    if not rows or grade_col not in rows[0]:  # 检查评级列存在
        raise ValidationError(f"CSV 不含评级列: {grade_col!r}")  # 抛出列异常
    grades = ["A", "B", "C", "D"]  # 定义固定评级顺序
    counts = [sum(1 for row in rows if str(row.get(grade_col, "")).strip().upper() == g) for g in grades]  # 统计各评级数量
    axes = ax if ax is not None else plt.subplots()[1]  # 获取或创建坐标轴
    axes.bar(grades, counts, color=["#2a9d8f", "#e9c46a", "#f4a261", "#e76f51"])  # 绘制评级柱状图
    for grade, count in zip(grades, counts):  # 遍历统计值
        axes.text(grade, count, str(count), ha="center", va="bottom")  # 标注柱顶数值
    axes.set_xlabel("Grade")  # 设置横轴标签
    axes.set_ylabel("Number of metrics")  # 设置纵轴标签
    axes.set_title(title or "Validation grade distribution")  # 设置图标题
    return None  # 此函数仅绘制到给定坐标轴


def plot_artifact_summary(manifest: ArtifactManifest | ArtifactBundle, path: str | Path, *, title: str = "pylab / pylib Artifacts Overview") -> Path:  # 绘制产物汇总图版
    """按分组与类型绘制堆叠柱状图与类型占比图，保存为高分辨率 PNG。"""  # 函数文档字符串
    data = manifest.manifest if isinstance(manifest, ArtifactBundle) else manifest  # 兼容清单与产物包输入
    if not data.artifacts:  # 检查清单非空
        raise ValidationError("产物清单为空，无法绘制汇总图版")  # 抛出空数据异常
    groups = sorted({item.group for item in data.artifacts})  # 获取排序后的分组名
    kinds = ["csv", "json", "figure", "document"]  # 定义产物类型顺序
    colors = {"csv": "#2a9d8f", "json": "#457b9d", "figure": "#e9c46a", "document": "#8d99ae"}  # 定义类型配色
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))  # 创建双子图画布
    active_kinds = [k for k in kinds if data.find(kind=k)]  # 仅保留清单中实际存在的类型
    bottom = np.zeros(len(groups), dtype=np.float64)  # 初始化堆叠基线
    for kind in active_kinds:  # 逐类型绘制堆叠柱
        counts = np.array([len(data.find(kind=kind, group=g)) for g in groups], dtype=np.float64)  # 统计各分组该类型数量
        axes[0].bar(groups, counts, bottom=bottom, label=kind, color=colors[kind])  # 绘制堆叠柱
        bottom += counts  # 更新堆叠基线
    axes[0].set_title("Artifacts by group and type")  # 设置左图标题
    axes[0].set_ylabel("Number of files")  # 设置左图纵轴标签
    axes[0].tick_params(axis="x", rotation=25)  # 旋转横轴标签防止重叠
    axes[0].legend()  # 显示类型图例
    total_counts = [len(data.find(kind=k)) for k in kinds]  # 统计各类型总数
    nonzero = [(k, c) for k, c in zip(kinds, total_counts) if c > 0]  # 过滤零值类型
    axes[1].pie([c for _, c in nonzero], labels=[k for k, _ in nonzero], autopct="%1.1f%%", colors=[colors[k] for k, _ in nonzero], startangle=90)  # 绘制类型占比饼图
    axes[1].set_title(f"Composition ({len(data.artifacts)} files)")  # 设置右图标题
    fig.suptitle(title)  # 设置总标题
    fig.tight_layout()  # 自动调整子图间距
    target = Path(path)  # 转为路径对象
    target.parent.mkdir(parents=True, exist_ok=True)  # 确保输出目录存在
    fig.savefig(target, dpi=200, bbox_inches="tight")  # 保存高分辨率 PNG 图版
    plt.close(fig)  # 关闭画布释放内存
    return target  # 返回图版路径
