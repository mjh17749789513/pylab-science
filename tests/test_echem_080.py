"""电化学子包测试（0.8.0）：EIS 等效电路拟合、电池循环分析、基线校正。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ConvergenceError, ValidationError  # 导入库内异常
from pylab.echem import (  # 导入被测接口
    CircuitParser, CycleResult, EISFitResult, baseline_als, baseline_arpls,  # 电路与基线
    cycle_analysis, dqdv, fit_eis, simulate_eis,  # 分析函数
)  # 导入结束

__all__ = []  # 测试模块无公开导出


def test_circuit_parser_counts_params():  # 电路解析参数计数
    p = CircuitParser("R_0-p(R_1,C_1)-W_1")  # Randles 型电路
    assert p.n_params == 4  # R_0、R_1、C_1、W 各计参数
    assert p.param_names == ("r_0", "r_1", "c_1", "w_1")  # 参数名顺序
    nested = CircuitParser("R_0-p(R_1,CPE_1)-p(R_2,C_2)")  # 嵌套并联
    assert nested.n_params == 6  # CPE 双参数共 6 个
    with pytest.raises(ValidationError):  # 括号不配对
        CircuitParser("R_0-p(R_1,C_1")  # 缺右括号应抛异常
    with pytest.raises(ValidationError):  # 未知元件
        CircuitParser("R_0-Z_9")  # Z 不在支持表应抛异常


def test_eis_roundtrip_recovery():  # EIS 拟合恢复真值
    f = np.logspace(-2, 4, 80)  # 频率 0.01 Hz ~ 10 kHz
    truth = [0.01, 0.005, 0.1, 0.005]  # 真实参数
    Z = simulate_eis(f, "R_0-p(R_1,C_1)-W_1", truth)  # 无噪声合成谱
    fit = fit_eis(f, Z, "R_0-p(R_1,C_1)-W_1", [0.02, 0.01, 0.05, 0.01])  # 从偏移初值拟合
    assert fit.success  # 收敛
    np.testing.assert_allclose(fit.params, truth, rtol=1e-4)  # 参数恢复真值
    assert fit.chi_square < 1e-12  # 无噪声时卡方近零
    Z_pred = fit.predict(f)  # 用拟合参数重构
    np.testing.assert_allclose(np.abs(Z_pred - Z), 0, atol=1e-10)  # 重构误差近零
    params, stderr = fit.params, fit.stderr  # 序列访问字段
    assert stderr is not None and np.all(stderr >= 0)  # 标准误非负


def test_eis_validation_errors():  # EIS 输入校验
    f = np.logspace(-2, 4, 40)  # 频率
    Z = simulate_eis(f, "R_0", [0.01])  # 简单电阻谱
    with pytest.raises(ValidationError):  # 参数个数不符
        fit_eis(f, Z, "R_0-p(R_1,C_1)", [0.01, 0.01])  # 少一个参数应抛异常
    with pytest.raises(ValidationError):  # 频率含非正数
        fit_eis(np.concatenate([[0.0], f[:-1]]), simulate_eis(np.concatenate([[1.0], f[:-1]]), "R_0", [0.01]), "R_0", [0.01])  # 0 Hz 非法
    with pytest.raises(ValidationError):  # 长度不匹配
        fit_eis(f[:-2], Z, "R_0", [0.01])  # 阻抗长度不符应抛异常


def test_eis_cpe_alpha_range_enforced():  # CPE alpha 范围校验
    f = np.array([1.0, 10.0, 100.0])  # 频率
    with pytest.raises(ValidationError):  # alpha > 1 非法
        simulate_eis(f, "CPE_1", [0.01, 1.5])  # 超范围应抛异常


def test_cycle_analysis_ce_and_fade():  # 循环分析库仑效率与衰减率
    qc = np.array([1.0, 1.02, 1.04, 1.03])  # 充电容量
    qd = np.array([0.99, 1.00, 1.01, 0.95])  # 放电容量
    r = cycle_analysis(qc, qd)  # 分析
    assert isinstance(r, CycleResult)  # 返回类型
    np.testing.assert_allclose(r.coulombic_efficiency, qd / qc * 100, rtol=1e-12)  # CE 公式
    np.testing.assert_allclose(r.capacity_retention[-1], qd[-1] / qd[0] * 100, rtol=1e-12)  # 保持率基准为首循环
    assert r.fade_rate_per_cycle > 0  # 容量在衰减
    assert r.mean_ce == pytest.approx(float(np.mean(r.coulombic_efficiency)))  # 平均 CE
    with pytest.raises(ValidationError):  # 长度不一致
        cycle_analysis(qc[:-1], qd)  # 应抛异常
    with pytest.raises(ValidationError):  # 容量颠倒（CE>110%）
        cycle_analysis(qd, qc * 2)  # 应抛异常


def test_dqdv_monotonic_and_shape():  # dQ/dV 形状与单调性
    v = np.linspace(3.0, 4.5, 100)  # 递增电压
    q = 0.5 * np.log(v - 2.9) + 0.01 * np.sin(50 * v)  # 平滑容量加小扰动
    vv, dd = dqdv(v, q, window=7)  # 计算微分容量
    assert vv.shape == dd.shape  # 输出形状一致
    assert vv.size == v.size - 1  # 差分后少一个点
    assert np.all(np.diff(vv) > 0)  # 电压保持递增
    with pytest.raises(ValidationError):  # 重复电压点
        dqdv(np.array([3.0, 3.0, 3.5]), np.array([0.1, 0.2, 0.3]))  # 非严格递增应抛异常


def test_baseline_als_removes_drift():  # AsLS 基线扣除漂移
    x = np.linspace(0, 10, 300)  # 横轴
    y = np.exp(-((x - 5) ** 2) / 0.5) + 2.0 * x / 10.0  # 高斯峰加线性漂移
    baseline, corrected = baseline_als(y, lam=1e6, p=0.01)  # 基线校正
    assert baseline.shape == y.shape  # 基线形状
    assert corrected.max() < y.max()  # 扣除后峰值降低
    assert baseline.max() < 2.2  # 基线贴近漂移下包络而非跟随峰
    _b2, c2 = baseline_arpls(y, lam=1e6)  # arPLS 亦可运行
    assert c2.shape == y.shape and np.all(np.isfinite(c2))  # 结果有限


def test_baseline_validation():  # 基线参数校验
    y = np.array([1.0, 2.0, 3.0])  # 最短合法输入
    with pytest.raises(ValidationError):  # p 越界
        baseline_als(y, p=1.5)  # p 必须在 (0,1) 内
    with pytest.raises(ValidationError):  # 输入过短
        baseline_als(np.array([1.0, 2.0]))  # 少于 3 点应抛异常
