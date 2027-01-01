"""结构化数据 I/O：谱图 CSV、分子坐标 XYZ 与结果 JSON。"""  # 模块文档字符串

import json  # 导入 JSON 模块
from pathlib import Path  # 导入路径类

import numpy as np  # 导入 NumPy 用于坐标数组

from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..spectroscopy.spectrum import Spectrum  # 导入谱图类

__all__ = ["load_spectrum_csv", "load_xyz", "save_results_json"]  # 公开导出列表


def load_spectrum_csv(path: str | Path, *, x_unit: str = "cm^-1", y_unit: str = "a.u.") -> Spectrum:  # 读取谱图 CSV
    """读取两列 CSV 并构造 Spectrum 对象。"""  # 函数文档字符串
    return Spectrum.from_csv(path, x_unit=x_unit, y_unit=y_unit)  # 委托谱图类实现


def load_xyz(path: str | Path):  # 读取 XYZ 坐标文件
    """读取标准 XYZ 文件，返回 (元素符号列表, 坐标 ndarray)。"""  # 函数文档字符串
    lines = Path(path).read_text(encoding="utf-8").splitlines()  # 读取全部文本行
    if len(lines) < 3:  # 检查文件至少含原子数、注释与一个原子
        raise ValidationError("XYZ 文件内容不完整")  # 抛出格式异常
    try:  # 尝试解析原子数
        n_atoms = int(lines[0].strip())  # 首行为原子数
    except ValueError as exc:  # 解析失败
        raise ValidationError("XYZ 首行必须为整数原子数") from exc  # 抛出格式异常
    if n_atoms <= 0 or len(lines) < n_atoms + 2:  # 检查原子数与行数一致
        raise ValidationError("XYZ 声明的原子数与文件行数不符")  # 抛出格式异常
    symbols: list[str] = []  # 初始化元素符号列表
    coords: list[list[float]] = []  # 初始化坐标列表
    for line in lines[2:2 + n_atoms]:  # 逐行读取原子记录
        parts = line.split()  # 按空白切分
        if len(parts) < 4:  # 检查每行至少含符号与三个坐标
            raise ValidationError("XYZ 原子行格式错误")  # 抛出格式异常
        symbols.append(parts[0])  # 追加元素符号
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])  # 追加三维坐标
    return symbols, np.asarray(coords, dtype=np.float64)  # 返回符号列表与坐标数组


def save_results_json(data: dict, path: str | Path) -> Path:  # 保存计算结果为 JSON
    """将可序列化的计算结果字典写入 JSON 文件。"""  # 函数文档字符串
    if not isinstance(data, dict):  # 检查输入类型
        raise ValidationError("data 必须为字典")  # 抛出类型异常
    target = Path(path)  # 转换为路径对象

    def _default(obj):  # 定义 NumPy 类型序列化回退
        """把 NumPy 标量、数组与路径转换为原生 JSON 类型。"""  # 内部函数文档字符串
        if isinstance(obj, np.ndarray):  # 若为数组
            return obj.tolist()  # 转为列表
        if isinstance(obj, np.generic):  # 若为 NumPy 标量
            return obj.item()  # 转为 Python 原生值
        if isinstance(obj, Path):  # 若为路径
            return str(obj)  # 转为字符串
        raise TypeError(f"无法 JSON 序列化: {type(obj).__name__}")  # 抛出类型异常

    target.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=_default), encoding="utf-8")  # 写入 JSON 文本
    return target  # 返回输出路径
