"""谱图数据结构与预处理：归一化、基线校正、平滑与峰检测。"""  # 模块文档字符串

from dataclasses import dataclass, field  # 导入数据类装饰器与字段工厂
import csv  # 导入 CSV 读写模块
from pathlib import Path  # 导入路径处理类
from typing import Any  # 导入任意类型注解

import numpy as np  # 导入 NumPy 用于数组运算
from scipy.signal import find_peaks as _find_peaks, savgol_filter  # 导入峰检测与 Savitzky-Golay 平滑

from ..core.exceptions import ValidationError  # 导入参数校验异常

__all__ = ["Peak", "Spectrum"]  # 公开导出列表


@dataclass(frozen=True)  # 定义不可变峰对象
class Peak:  # 谱峰信息
    """谱峰位置、强度与数组索引。"""  # 类文档字符串

    position: float  # 峰横坐标
    intensity: float  # 峰纵坐标强度
    index: int  # 峰在数组中的索引


@dataclass  # 定义可变频谱数据类
class Spectrum:  # 谱图对象
    """统一谱图数据结构：坐标、强度、单位与元数据。"""  # 类文档字符串

    x: np.ndarray  # 横轴坐标数组
    y: np.ndarray  # 纵轴强度数组
    x_unit: str = "cm^-1"  # 横轴单位
    y_unit: str = "a.u."  # 纵轴单位
    metadata: dict[str, Any] = field(default_factory=dict)  # 来源与实验元数据

    def __post_init__(self) -> None:  # 初始化后校验数据一致性
        """校验横纵坐标等长、有限且横轴单调递增。"""  # 方法文档字符串
        self.x = np.asarray(self.x, dtype=np.float64)  # 横轴数组化
        self.y = np.asarray(self.y, dtype=np.float64)  # 纵轴数组化
        if self.x.ndim != 1 or self.y.ndim != 1 or self.x.shape != self.y.shape:  # 检查一维且等长
            raise ValidationError("Spectrum 的 x 与 y 必须为一维且长度相同")  # 抛出形状异常
        if self.x.size < 2:  # 检查至少两个采样点
            raise ValidationError("Spectrum 至少需要 2 个采样点")  # 抛出点数异常
        if not (np.all(np.isfinite(self.x)) and np.all(np.isfinite(self.y))):  # 检查有限性
            raise ValidationError("Spectrum 包含 NaN 或无穷大")  # 抛出数值异常
        if not np.all(np.diff(self.x) > 0):  # 检查横轴严格递增
            raise ValidationError("Spectrum 的 x 必须严格单调递增")  # 抛出单调性异常

    def normalize(self, *, mode: str = "max", target: float = 1.0) -> "Spectrum":  # 归一化谱图
        """按最大强度或曲线下面积归一化，返回新 Spectrum。"""  # 函数文档字符串
        if target <= 0:  # 检查目标值正性
            raise ValidationError("归一化目标值必须大于 0")  # 抛出参数异常
        if mode == "max":  # 按最大绝对值归一化
            scale = np.max(np.abs(self.y))  # 计算最大绝对强度
        elif mode == "area":  # 按积分面积归一化
            scale = float(np.trapezoid(np.abs(self.y), self.x))  # 计算绝对面积
        else:  # 其他模式非法
            raise ValidationError("normalize 的 mode 仅支持 'max' 或 'area'")  # 抛出模式异常
        if scale == 0:  # 检查全零谱图
            raise ValidationError("无法归一化全零谱图")  # 抛出退化异常
        return Spectrum(self.x.copy(), self.y * target / scale, self.x_unit, self.y_unit, dict(self.metadata))  # 返回归一化谱

    def baseline_correct(self, *, method: str = "linear") -> "Spectrum":  # 扣除基线
        """按端点线性插值或常数最小值扣除基线。"""  # 函数文档字符串
        if method == "linear":  # 线性基线：连接首尾两点
            baseline = np.linspace(self.y[0], self.y[-1], self.x.size)  # 构造线性基线
        elif method == "constant":  # 常数基线：取最小值
            baseline = np.full_like(self.y, np.min(self.y))  # 构造常数基线
        else:  # 其他方法非法
            raise ValidationError("baseline_correct 的 method 仅支持 'linear' 或 'constant'")  # 抛出方法异常
        return Spectrum(self.x.copy(), self.y - baseline, self.x_unit, self.y_unit, dict(self.metadata))  # 返回扣基线谱

    def smooth(self, window: int = 5, polyorder: int = 2) -> "Spectrum":  # Savitzky-Golay 平滑
        """使用 Savitzky-Golay 滤波器平滑谱图。"""  # 函数文档字符串
        if window < 3 or window % 2 == 0 or window > self.x.size:  # 检查窗口长度约束
            raise ValidationError("window 必须为不小于 3 且不超过采样点数的奇数")  # 抛出窗口异常
        if polyorder >= window:  # 检查多项式阶数
            raise ValidationError("polyorder 必须小于 window")  # 抛出阶数异常
        return Spectrum(self.x.copy(), savgol_filter(self.y, window, polyorder), self.x_unit, self.y_unit, dict(self.metadata))  # 返回平滑谱

    def find_peaks(self, *, height: float | None = None, distance: int = 1, prominence: float | None = None) -> list[Peak]:  # 检测谱峰
        """基于 scipy.signal.find_peaks 返回峰列表。"""  # 函数文档字符串
        if distance < 1:  # 检查峰间距
            raise ValidationError("distance 必须为正整数")  # 抛出参数异常
        idx, _ = _find_peaks(self.y, height=height, distance=distance, prominence=prominence)  # 调用峰检测
        return [Peak(float(self.x[i]), float(self.y[i]), int(i)) for i in idx]  # 构造峰对象列表

    def save_csv(self, path: str | Path) -> None:  # 导出为 CSV 文件
        """将横纵坐标写入带表头的 CSV 文件，自动创建父目录。"""  # 函数文档字符串
        Path(path).parent.mkdir(parents=True, exist_ok=True)  # 自动创建缺失的父目录
        with open(path, "w", newline="", encoding="utf-8") as fp:  # 打开输出文件
            writer = csv.writer(fp)  # 创建 CSV 写入器
            writer.writerow([f"x ({self.x_unit})", f"y ({self.y_unit})"])  # 写入表头
            writer.writerows(zip(self.x, self.y))  # 逐行写入坐标与强度

    @classmethod  # 定义为类方法
    def from_csv(cls, path: str | Path, x_unit: str = "cm^-1", y_unit: str = "a.u.") -> "Spectrum":  # 从 CSV 读取谱图
        """读取两列 CSV 数据并构造 Spectrum。"""  # 函数文档字符串
        xs: list[float] = []  # 初始化横轴列表
        ys: list[float] = []  # 初始化纵轴列表
        with open(path, "r", encoding="utf-8") as fp:  # 打开输入文件
            reader = csv.reader(fp)  # 创建 CSV 读取器
            next(reader, None)  # 跳过表头行
            for row in reader:  # 逐行读取数据
                if not row:  # 跳过空行
                    continue  # 继续下一行
                if len(row) < 2:  # 检查列数
                    raise ValidationError("CSV 每行至少需要两列数值")  # 抛出格式异常
                xs.append(float(row[0]))  # 解析横坐标
                ys.append(float(row[1]))  # 解析纵坐标
        return cls(np.asarray(xs), np.asarray(ys), x_unit, y_unit, {"source": str(path)})  # 构造谱图返回

    def __repr__(self) -> str:  # 返回开发者表示
        """返回包含点数与单位的谱图描述。"""  # 方法文档字符串
        return f"Spectrum(n={self.x.size}, x_unit={self.x_unit!r}, y_unit={self.y_unit!r})"  # 格式化输出摘要
