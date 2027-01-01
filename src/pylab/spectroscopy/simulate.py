"""谱图模拟与光谱物理换算：红外/核磁模拟、Beer-Lambert 与单位换算。"""  # 模块文档字符串

import itertools  # 导入笛卡尔积工具用于枚举自旋组合
import numpy as np  # 导入 NumPy 用于数组运算

from ..core.constants import c, h  # 导入光速与普朗克常数
from ..core.exceptions import ValidationError  # 导入参数校验异常
from ..core.units import Quantity  # 导入量纲数量类型
from ..core.validate import as_array, require_nonnegative, require_positive  # 导入校验函数
from .shapes import gaussian, lorentzian, voigt  # 导入谱线型函数
from .spectrum import Spectrum  # 导入谱图类

__all__ = [  # 声明公开导出列表
    "simulate_spectrum", "simulate_ir_peaks", "nmr_multiplet", "beer_lambert",  # 模拟与定律
    "absorbance_to_transmittance", "transmittance_to_absorbance",  # 吸光度换算
    "wavenumber_to_wavelength", "wavelength_to_energy",  # 光谱单位换算
]  # 导出列表结束

_SHAPES = {"gaussian": gaussian, "lorentzian": lorentzian, "voigt": voigt}  # 支持的线型字典


def _make_grid(x, n: int = 1000) -> np.ndarray:  # 构造或校验横轴网格
    """接受 (start, end, n) 元组或现成数组，返回升序横轴。"""  # 函数文档字符串
    if isinstance(x, (tuple, list)) and len(x) == 3:  # 若给定起点、终点与点数
        start, end, count = float(x[0]), float(x[1]), int(x[2])  # 解构网格参数
        if count < 2 or end <= start:  # 检查点数与区间
            raise ValidationError("网格要求 n >= 2 且 end > start")  # 抛出网格异常
        return np.linspace(start, end, count)  # 生成等距网格
    arr = as_array(x, "x")  # 否则校验自定义横轴
    if arr.ndim != 1 or arr.size < 2 or np.any(np.diff(arr) <= 0):  # 检查一维严格递增
        raise ValidationError("x 必须为严格递增的一维数组")  # 抛出横轴异常
    return arr  # 返回合法横轴


def simulate_spectrum(peaks, x, *, shape: str = "gaussian", fwhm: float = 10.0, normalize: bool = False, x_unit: str = "cm^-1") -> Spectrum:  # 叠加模拟谱图
    """按给定峰位与强度列表叠加线型，返回 Spectrum。"""  # 函数文档字符串
    if shape not in _SHAPES:  # 检查线型支持性
        raise ValidationError(f"不支持的线型: {shape!r}，可选 {list(_SHAPES)}")  # 抛出线型异常
    fwhm_value = require_positive(fwhm, "fwhm")  # 校验默认半高全宽
    if not peaks:  # 检查峰列表非空
        raise ValidationError("peaks 不能为空")  # 抛出空峰异常
    grid = _make_grid(x)  # 构造横轴网格
    y = np.zeros_like(grid)  # 初始化强度数组
    for item in peaks:  # 遍历每个峰规格
        if len(item) == 2:  # 若仅给出 (center, intensity)
            center, amp, peak_fwhm = float(item[0]), float(item[1]), fwhm_value  # 使用默认宽度
        elif len(item) == 3:  # 若给出 (center, intensity, fwhm)
            center, amp, peak_fwhm = float(item[0]), float(item[1]), require_positive(item[2], "peak fwhm")  # 读取单峰宽度
        else:  # 其他长度非法
            raise ValidationError("每个峰须为 (center, intensity) 或 (center, intensity, fwhm)")  # 抛出峰规格异常
        y += amp * _SHAPES[shape](grid, center, peak_fwhm)  # 叠加该峰线型
    result = Spectrum(grid, y, x_unit=x_unit)  # 构造谱图对象
    return result.normalize() if normalize else result  # 按需归一化后返回


def simulate_ir_peaks(groups, x=(600.0, 4000.0, 1700), *, shape: str = "voigt", fwhm: float = 25.0) -> Spectrum:  # 按基团模拟红外谱
    """根据基团名称或 (波数, 强度) 列表模拟红外吸收谱。"""  # 函数文档字符串
    from ..data.reference import IR_GROUPS  # 延迟导入内置红外基团频率表
    peak_list: list[tuple[float, float]] = []  # 初始化峰列表
    for item in groups:  # 遍历基团规格
        if isinstance(item, str):  # 若为基团名称
            if item not in IR_GROUPS:  # 检查基团是否存在
                raise ValidationError(f"未知红外基团: {item!r}")  # 抛出基团异常
            peak_list.append((IR_GROUPS[item][0], 1.0))  # 使用参考波数与默认强度
        elif isinstance(item, (tuple, list)) and len(item) == 2:  # 若为显式峰位与强度
            peak_list.append((float(item[0]), float(item[1])))  # 转换为浮点二元组
        else:  # 其他格式非法
            raise ValidationError("groups 元素须为基团名或 (波数, 强度)")  # 抛出格式异常
    return simulate_spectrum(peak_list, x, shape=shape, fwhm=fwhm, x_unit="cm^-1")  # 调用通用模拟函数


def nmr_multiplet(center: float, couplings: list[float], n_neighbors: int, x, *, fwhm: float = 0.5, shape: str = "lorentzian", spectrometer_mhz: float = 400.0) -> Spectrum:  # 模拟核磁多重峰
    """按 n+1 规律与二项式强度模拟核磁裂分多重峰，J 以 Hz 给出。"""  # 函数文档字符串
    if n_neighbors < 0 or n_neighbors > 12:  # 检查相邻氢数范围（避免组合爆炸）
        raise ValidationError("n_neighbors 须在 [0, 12] 内")  # 抛出范围异常
    if len(couplings) != n_neighbors:  # 检查耦合常数个数
        raise ValidationError("couplings 长度必须等于 n_neighbors")  # 抛出长度异常
    mhz = require_positive(spectrometer_mhz, "spectrometer_mhz")  # 校验谱仪频率(MHz)
    grid = _make_grid(x)  # 构造化学位移横轴
    lines: list[tuple[float, float]] = []  # 初始化谱线列表
    for bits in itertools.product((-0.5, 0.5), repeat=n_neighbors):  # 枚举每个邻氢自旋取向
        shift = center + sum(b * j for b, j in zip(bits, couplings)) / mhz  # 把 Hz 耦合常数换算为 ppm 化学位移
        lines.append((shift, 1.0))  # 追加一条等权谱线
    return simulate_spectrum(lines, grid, shape=shape, fwhm=fwhm, x_unit="ppm")  # 叠加返回多重峰谱


def beer_lambert(concentration, path_length, molar_absorptivity):  # 计算吸光度
    """按 Beer-Lambert 定律 A = ε·b·c 计算吸光度（无量纲）。"""  # 函数文档字符串
    c_a = as_array(concentration, "concentration")  # 校验浓度
    b = require_nonnegative(path_length, "path_length")  # 校验光程非负
    eps = require_nonnegative(molar_absorptivity, "molar_absorptivity")  # 校验摩尔吸光系数非负
    return eps * b * c_a  # 返回吸光度


def absorbance_to_transmittance(A):  # 吸光度转透射率
    """按 T = 10^(-A) 将吸光度转换为透射率(0~1)。"""  # 函数文档字符串
    a = as_array(A, "A")  # 校验吸光度
    if np.any(a < 0):  # 检查吸光度非负
        raise ValidationError("吸光度 A 不能为负")  # 抛出参数异常
    return np.power(10.0, -a)  # 返回透射率


def transmittance_to_absorbance(T):  # 透射率转吸光度
    """按 A = -log10(T) 将透射率转换为吸光度。"""  # 函数文档字符串
    t = as_array(T, "T")  # 校验透射率
    if np.any(t <= 0) or np.any(t > 1):  # 检查透射率范围
        raise ValidationError("透射率 T 必须处于 (0, 1]")  # 抛出范围异常
    return -np.log10(t)  # 返回吸光度


def wavenumber_to_wavelength(wavenumber, *, return_quantity: bool = False):  # 波数转波长
    """将波数(cm^-1)转换为波长(μm)。

    默认返回 float（数组输入返回 ndarray），单位为 μm；
    ``return_quantity=True`` 时返回带量纲的 ``Quantity("μm")``。
    """  # 函数文档字符串
    wn = require_positive(wavenumber, "wavenumber")  # 校验波数
    result = 1.0e4 / wn  # 计算微米波长
    return Quantity(result, "um") if return_quantity else result  # 按需包装量纲返回


def wavelength_to_energy(wavelength_nm, *, return_quantity: bool = False):  # 波长转光子能量
    """将波长(nm)转换为光子能量(eV)。

    默认返回 float，单位为 eV；``return_quantity=True`` 时返回
    带量纲的 ``Quantity("eV")``。
    """  # 函数文档字符串
    wl = require_positive(wavelength_nm, "wavelength_nm")  # 校验波长
    result = float(h * c / (wl * 1.0e-9) / 1.602176634e-19)  # 计算电子伏能量
    return Quantity(result, "eV") if return_quantity else result  # 按需包装量纲返回
