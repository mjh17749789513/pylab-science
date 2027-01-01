"""光谱与波谱子包全功能测试：谱图、线型、模拟、换算与拟合。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入异常类
from pylab.spectroscopy import fit, shapes, simulate, spectrum  # 导入光谱子模块

__all__ = []  # 测试模块无公开导出


def test_spectrum_preprocessing(tmp_path):  # 测试谱图对象与预处理
    """验证归一化、基线校正、平滑、峰检测与 CSV 往返。"""  # 函数文档字符串
    x = np.linspace(1000.0, 2000.0, 501)  # 横轴网格
    y = 0.2 + shapes.gaussian(x, 1500.0, 40.0) + 0.5 * shapes.lorentzian(x, 1750.0, 30.0)  # 含基线的双峰
    sp = spectrum.Spectrum(x, y, x_unit="cm^-1", y_unit="a.u.")  # 构造谱图
    assert sp.normalize().y.max() == pytest.approx(1.0)  # 最大值归一化
    assert sp.normalize(mode="area").y.sum() > 0  # 面积归一化
    corrected = sp.baseline_correct(method="linear")  # 线性扣基线
    assert corrected.y[0] == pytest.approx(0.0, abs=1e-9)  # 首尾归零
    assert sp.baseline_correct(method="constant").y.min() == pytest.approx(0.0)  # 常数扣基线
    assert sp.smooth(5, 2).y.shape == y.shape  # 平滑保持形状
    peaks = sp.find_peaks()  # 检测峰
    assert len(peaks) == 2  # 两峰
    assert peaks[0].position == pytest.approx(1500.0, abs=1.0)  # 第一峰位
    assert isinstance(repr(sp), str)  # 表示字符串
    csv_path = tmp_path / "spec.csv"  # 临时 CSV 路径
    sp.save_csv(csv_path)  # 保存 CSV
    loaded = spectrum.Spectrum.from_csv(csv_path)  # 读取 CSV
    assert np.allclose(loaded.y, sp.y)  # 往返一致


def test_spectrum_errors():  # 测试谱图异常抛出
    """验证形状、单调性、模式与窗口参数错误。"""  # 函数文档字符串
    with pytest.raises(ValidationError):  # 期望形状异常
        spectrum.Spectrum([1, 2], [1, 2, 3])  # 长度不等
    with pytest.raises(ValidationError):  # 期望单调性异常
        spectrum.Spectrum([2, 1], [1, 2])  # 横轴递减
    sp = spectrum.Spectrum([1, 2, 3, 4], [1, 2, 1, 0])  # 合法谱图
    with pytest.raises(ValidationError):  # 期望模式异常
        sp.normalize(mode="bad")  # 非法归一化模式
    with pytest.raises(ValidationError):  # 期望基线异常
        sp.baseline_correct(method="bad")  # 非法基线方法
    with pytest.raises(ValidationError):  # 期望窗口异常
        sp.smooth(10, 2)  # 偶数窗口
    with pytest.raises(ValidationError):  # 期望间距异常
        sp.find_peaks(distance=0)  # 非法峰间距


def test_line_shapes_and_convolution():  # 测试谱线型与卷积
    """验证高斯、洛伦兹、Voigt 峰值与半高全宽及卷积展宽。"""  # 函数文档字符串
    x = np.linspace(-100, 100, 1001)  # 横轴
    for fn in (shapes.gaussian, shapes.lorentzian, shapes.voigt):  # 遍历三种线型
        y = fn(x, 0.0, 20.0)  # 计算线型
        assert y.max() == pytest.approx(1.0, rel=1e-6)  # 峰值为 1
        assert y[500] == pytest.approx(1.0)  # 中心处为峰值
        half = y[y >= 0.5]  # 取半高以上部分
        width = (x[y >= 0.5].max() - x[y >= 0.5].min())  # 半高宽度
        assert width == pytest.approx(20.0, abs=0.3)  # 接近设定 FWHM
        assert half.size > 0  # 半高点存在
    conv = shapes.convolve_spectrum(x, np.where(np.abs(x) < 1, 1.0, 0.0), 10.0)  # 方波展宽
    assert conv.max() < 1.0  # 展宽降低峰值
    with pytest.raises(ValidationError):  # 期望宽度异常
        shapes.gaussian(x, 0.0, 0.0)  # 零宽度
    with pytest.raises(ValidationError):  # 期望高斯权重异常
        shapes.voigt(x, 0.0, 20.0, gaussian_fraction=1.5)  # 越界权重
    with pytest.raises(ValidationError):  # 期望线型异常
        shapes.convolve_spectrum(x, np.ones_like(x), 10.0, shape="bad")  # 不支持线型


def test_simulations():  # 测试谱图模拟与光度换算
    """验证通用模拟、红外基团、核磁多重峰与 Beer-Lambert 换算。"""  # 函数文档字符串
    sp = simulate.simulate_spectrum([(1000, 1.0), (1500, 0.5)], (800, 1800, 501), fwhm=20.0)  # 双峰模拟
    assert len(sp.find_peaks()) == 2  # 两峰
    ir = simulate.simulate_ir_peaks(["C=O(ketone)", "C-H(sp3)"])  # 红外基团模拟
    assert ir.x_unit == "cm^-1"  # 横轴单位
    assert len(ir.find_peaks()) >= 2  # 至少两个峰
    nmr = simulate.nmr_multiplet(7.2, [7.0], 1, (7.1, 7.3, 1001), fwhm=0.002)  # 双重峰模拟
    assert len(nmr.find_peaks()) == 2  # n+1 规律
    assert simulate.beer_lambert(0.01, 1.0, 100.0) == pytest.approx(1.0)  # Beer-Lambert
    assert simulate.absorbance_to_transmittance(1.0) == pytest.approx(0.1)  # 吸光度转透射率
    assert simulate.transmittance_to_absorbance(0.1) == pytest.approx(1.0)  # 逆转换
    assert simulate.wavenumber_to_wavelength(1000.0) == pytest.approx(10.0)  # 波数转微米
    assert simulate.wavelength_to_energy(1240.0) == pytest.approx(1.0, rel=1e-3)  # 1240 nm 约 1 eV
    with pytest.raises(ValidationError):  # 期望峰规格异常
        simulate.simulate_spectrum([(1, 2, 3, 4)], (0, 10, 100))  # 错误峰元组
    with pytest.raises(ValidationError):  # 期望基团异常
        simulate.simulate_ir_peaks(["Unknown(group)"])  # 未知基团
    with pytest.raises(ValidationError):  # 期望耦合常数异常
        simulate.nmr_multiplet(7.0, [], 2, (6, 8, 100))  # 耦合常数不足
    with pytest.raises(ValidationError):  # 期望透射率异常
        simulate.transmittance_to_absorbance(1.5)  # 透射率大于 1


def test_peak_fitting():  # 测试非线性峰拟合
    """验证单峰与双峰拟合参数恢复及异常抛出。"""  # 函数文档字符串
    x = np.linspace(1000.0, 2000.0, 501)  # 横轴
    y = shapes.gaussian(x, 1400.0, 35.0) * 1.2 + shapes.gaussian(x, 1650.0, 28.0) * 0.8  # 双峰真值
    sp = spectrum.Spectrum(x, y)  # 构造谱图
    res = fit.fit_peaks(sp, 2, shape="gaussian", fwhm_guess=30.0)  # 双峰拟合
    assert res.r2 > 0.99  # 决定系数高
    assert sorted(p[0] for p in res.params) == pytest.approx([1400.0, 1650.0], abs=3.0)  # 峰位恢复
    assert res.fitted.y.shape == y.shape  # 重建谱形状一致
    with pytest.raises(ValidationError):  # 期望峰数异常
        fit.fit_peaks(sp, 0)  # 零峰
    with pytest.raises(ValidationError):  # 期望线型异常
        fit.fit_peaks(sp, 1, shape="bad")  # 非法线型
    with pytest.raises(ValidationError):  # 期望类型异常
        fit.fit_peaks("not-a-spectrum", 1)  # 非 Spectrum 对象
