"""核心层全功能测试：常数、单位、校验、配置、注册表与异常。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 用于数组断言
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core import config, exceptions, registry, units, validate  # 导入核心子模块

__all__ = []  # 测试模块无公开导出


def test_constants_values():  # 测试物理常数数值
    """验证 CODATA 常数与推导常数在合理范围内。"""  # 函数文档字符串
    assert pl.core.R == pytest.approx(8.31446261815324)  # 气体常数精确值
    assert pl.core.N_A == pytest.approx(6.02214076e23)  # 阿伏伽德罗常数
    assert pl.core.F == pytest.approx(96485.33212331001, rel=1e-9)  # 法拉第常数
    assert pl.core.CM1_TO_J > 0  # 波数换算系数为正


def test_quantity_conversion():  # 测试单位换算
    """验证温度、压力、能量的 SI 换算与格式化输出。"""  # 函数文档字符串
    assert pl.Quantity(25, "degC").to("K").magnitude == pytest.approx(298.15)  # 摄氏转开尔文
    assert pl.Quantity(1, "atm").to("Pa").magnitude == pytest.approx(101325.0)  # 大气压转帕
    assert pl.Quantity(1, "kcal").to("J").magnitude == pytest.approx(4184.0)  # 千卡转焦耳
    assert f"{pl.Quantity(1, 'bar').to('Pa'):.2f}" == "100000.00 Pa"  # 格式化输出


def test_quantity_arithmetic():  # 测试带单位量算术
    """验证同量纲加减、乘除组合量纲与幂运算。"""  # 函数文档字符串
    a = pl.Quantity(1, "bar")  # 构造 1 bar
    b = pl.Quantity(75000, "Pa")  # 构造 75000 Pa
    assert (a + b).to("Pa").magnitude == pytest.approx(175000.0)  # 加法后换算到 Pa 校验
    assert (a - b).to("Pa").magnitude == pytest.approx(25000.0)  # 减法后换算到 Pa 校验
    assert (a * pl.Quantity(2, "m^3")).to("J").magnitude == pytest.approx(2.0e5)  # 1 bar × 2 m³ = 2×10^5 J
    assert (a / b).to("1").magnitude == pytest.approx(1.3333333333, rel=1e-6)  # 同量纲相除归一化为无量纲
    assert (pl.Quantity(2, "m") ** 2).to("m^2").magnitude == pytest.approx(4.0)  # 幂运算


def test_quantity_dimensionality_errors():  # 测试量纲异常抛出
    """验证非法单位、量纲不匹配与字符串解析错误。"""  # 函数文档字符串
    with pytest.raises(exceptions.DimensionalityError):  # 期望量纲异常
        pl.Quantity(1, "unknown_unit")  # 未知单位
    with pytest.raises(exceptions.DimensionalityError):  # 期望量纲异常
        pl.Quantity(1, "m") + pl.Quantity(1, "s")  # 长度与时间相加
    with pytest.raises(exceptions.DimensionalityError):  # 期望量纲异常
        units.convert(1.0, "m", "kg")  # 不兼容单位换算
    with pytest.raises(exceptions.ValidationError):  # 期望校验异常
        pl.Quantity.from_string("not-a-number")  # 非法字符串


def test_units_helpers():  # 测试单位辅助函数
    """验证量纲查询、注册表与 pint 后端缺失异常。"""  # 函数文档字符串
    assert units.dimensionality("Pa") == units.dimensionality("bar")  # 压力量纲一致
    assert "kJ/mol" in units.unit_registry()  # 注册表包含常用单位
    assert pl.Quantity.from_string("1.5 bar").to("Pa").magnitude == pytest.approx(150000.0)  # 字符串解析
    if pl.core.is_available("pint"):  # 已安装 pint 时启用真实后端
        registry = units.use_pint()  # 切换至 pint 单位注册表
        assert registry is not None  # 返回 pint.UnitRegistry
        assert float(registry("1 bar").to("Pa").magnitude) == pytest.approx(100000.0)  # pint 换算自洽
        assert registry("25 degC").to("K").magnitude == pytest.approx(298.15)  # 仿射温度换算
    else:  # 未安装 pint 时要求给出安装提示
        with pytest.raises(exceptions.BackendNotFoundError):  # 期望后端缺失异常
            units.use_pint()  # 未安装 pint 时切换失败
    assert units.use_pint(False) is None  # 关闭 pint 后端返回 None


def test_units_pm_ppm_and_core_export():  # 测试新增单位与 to_si_value 顶层导出
    """验证 pm、ppm 单位可解析，且 to_si_value 已在 core 顶层导出。"""  # 函数文档字符串
    assert units.dimensionality("pm") == units.dimensionality("m")  # 皮米与米同为长度量纲
    assert units.convert(1.0, "pm", "m") == pytest.approx(1e-12)  # 皮米换算为米
    assert units.convert(1.0, "ppm", "1") == pytest.approx(1e-6)  # ppm 为百万分之一
    assert units.dimensionality("ppm") == units.dimensionality("1")  # ppm 无量纲
    assert pl.core.to_si_value(pl.Quantity(1.5, "kJ"), "J") == pytest.approx(1500.0)  # core 顶层可调用
    assert "to_si_value" in pl.core.__all__  # __all__ 声明导出
    assert units.to_si_value(2, "K") == 2  # 原始数值原样返回


def test_validate_functions():  # 测试输入校验函数
    """验证数组转换、标量校验、正性与温度约束。"""  # 函数文档字符串
    assert validate.as_array([1, 2, 3]).shape == (3,)  # 列表转数组
    assert validate.as_float(pl.Quantity(2, "kJ"), unit="J") == pytest.approx(2000.0)  # 单位换算为标量
    assert validate.require_positive(3) == 3.0  # 正数通过
    assert validate.require_nonnegative(0) == 0.0  # 零通过非负校验
    assert validate.require_temperature("25 degC") == pytest.approx(298.15)  # 温度字符串解析
    assert validate.require_temperature(pl.Quantity(300, "K")) == pytest.approx(300.0)  # 温度量解析


@pytest.mark.parametrize("bad", [0, -1, float("nan"), float("inf"), [], [1, None], [1, 2]])  # 参数化非法输入
def test_validate_errors(bad):  # 测试校验异常抛出
    """验证非法数值、非有限值与非标量均抛出 ValidationError。"""  # 函数文档字符串
    with pytest.raises(exceptions.ValidationError):  # 期望校验异常
        validate.require_positive(bad)  # 触发正性校验


def test_config_options_and_context():  # 测试全局配置与上下文
    """验证选项设置、上下文临时覆盖与恢复。"""  # 函数文档字符串
    config.reset_config()  # 重置配置
    assert config.get_config().style == "publication"  # 默认样式
    with config.option_context(style="dark", precision=6):  # 进入临时上下文
        assert config.get_config().style == "dark"  # 临时样式生效
        assert config.get_config().precision == 6  # 临时精度生效
    assert config.get_config().style == "publication"  # 退出后恢复
    config.register_option("custom_key", 0)  # 注册扩展配置项
    config.set_option("custom_key", 42)  # 设置扩展配置项
    assert config.get_config().as_dict()["custom_key"] == 42  # 扩展项可读
    with pytest.raises(KeyError):  # 期望键异常
        config.set_option("non_existing", 1)  # 未知配置项
    with pytest.raises(ValueError):  # 期望值异常
        config.set_option("style", "invalid")  # 非法样式


def test_registry_and_exceptions():  # 测试后端注册表与异常层次
    """验证后端状态、显式加载失败与异常继承关系。"""  # 函数文档字符串
    statuses = pl.core.available_backends()  # 查询全部后端状态
    assert "numpy" in statuses and statuses["numpy"].available  # NumPy 可用
    assert "cantera" in statuses  # Cantera 已注册
    assert issubclass(exceptions.ValidationError, exceptions.PylabError)  # 异常继承关系
    with pytest.raises(exceptions.BackendNotFoundError):  # 期望后端异常
        registry.get_backend("nonexistent_backend")  # 加载未注册后端
    with pytest.raises(exceptions.BackendNotFoundError):  # 期望后端异常
        registry.register_backend("broken", "no_such_module_xyz", "dev", ()) or registry.get_backend("broken")  # 注册并加载缺失模块
