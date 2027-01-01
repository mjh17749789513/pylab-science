"""光谱与波谱子包：谱图对象、线型、模拟、换算与峰拟合。"""  # 模块文档字符串

from .fit import FitResult, fit_peaks  # 导入峰拟合接口
from .shapes import convolve_spectrum, gaussian, lorentzian, voigt  # 导入线型与卷积
from .simulate import (  # 导入模拟与换算接口
    absorbance_to_transmittance, beer_lambert, nmr_multiplet, simulate_ir_peaks,  # 吸光与模拟
    simulate_spectrum, transmittance_to_absorbance, wavelength_to_energy, wavenumber_to_wavelength,  # 通用与换算
)  # 导入结束
from .spectrum import Peak, Spectrum  # 导入谱图与峰类

__all__ = [  # 声明公开导出列表
    "Peak", "Spectrum", "gaussian", "lorentzian", "voigt", "convolve_spectrum",  # 数据结构与线型
    "simulate_spectrum", "simulate_ir_peaks", "nmr_multiplet", "fit_peaks", "FitResult",  # 模拟与拟合
    "beer_lambert", "absorbance_to_transmittance", "transmittance_to_absorbance",  # 光度定律
    "wavenumber_to_wavelength", "wavelength_to_energy",  # 光谱单位换算
]  # 导出列表结束
