"""数据导入导出与产物集成子包。"""  # 模块文档字符串

from . import artifacts  # 导入产物集成子模块
from .artifacts import (  # 导入产物集成 API
    Artifact, ArtifactBundle, ArtifactManifest, classify_artifact, collect_artifacts,  # 产物模型与收集函数
    describe_file, export_bundle, guess_group, organize_outputs,  # 描述、整理与导出函数
    plot_artifact_summary, plot_csv_series, plot_grade_overview,  # Matplotlib 集成绘图函数
    read_csv, read_json, sha256_file, validate_bundle, write_csv, write_json,  # CSV/JSON 读写与校验函数
)  # 导入结束
from .readers import load_spectrum_csv, load_xyz, save_results_json  # 导入既有读写函数

__all__ = [  # 声明公开导出列表
    "artifacts", "Artifact", "ArtifactBundle", "ArtifactManifest",  # 子模块与数据类
    "classify_artifact", "collect_artifacts", "describe_file", "export_bundle", "guess_group",  # 产物管理函数
    "organize_outputs", "plot_artifact_summary", "plot_csv_series", "plot_grade_overview",  # 整理与绘图函数
    "read_csv", "read_json", "sha256_file", "validate_bundle", "write_csv", "write_json",  # 读写与校验函数
    "load_spectrum_csv", "load_xyz", "save_results_json",  # 兼容既有接口
]  # 导出列表结束
