"""计量经济学子包测试（0.8.0）：OLS、稳健标准误、2SLS、面板固定效应。"""  # 模块文档字符串

import numpy as np  # 导入 NumPy 构造数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from pylab.core.exceptions import ValidationError  # 导入库内异常
from pylab.econometrics import OLSResult, iv_2sls, ols, panel_fe  # 导入被测接口

__all__ = []  # 测试模块无公开导出


def _make_cross_section(seed=0, n=200):  # 构造截面数据
    """生成含真实系数 0.8（edu）与 2.0（abil）的工资截面。"""  # 辅助函数文档
    rng = np.random.default_rng(seed)  # 随机源
    edu = rng.normal(12, 2, n)  # 教育年限
    abil = rng.normal(0, 1, n)  # 能力（遗漏变量候选）
    wage = 5 + 0.8 * edu + 2.0 * abil + rng.normal(0, 1, n)  # 工资生成式
    return {"wage": wage, "edu": edu, "abil": abil, "exp": rng.uniform(0.5, 10.0, n)}  # 数据字典（exp 严格为正以保证 log 变换合法）


def test_ols_recovers_coefficients():  # OLS 恢复真实系数
    d = _make_cross_section()  # 构造数据
    r = ols("wage ~ edu + abil", d)  # 全变量回归
    assert isinstance(r, OLSResult)  # 返回类型
    assert r.names == ("Intercept", "edu", "abil")  # 系数名
    assert r.params[1] == pytest.approx(0.8, abs=0.1)  # edu 系数接近真值
    assert r.params[2] == pytest.approx(2.0, abs=0.15)  # abil 系数接近真值
    assert 0.0 <= r.pvalues.min() and r.pvalues.max() <= 1.0  # p 值在 [0,1]
    assert r.r2 > 0.7  # 拟合优度高
    assert r.n == 200 and r.k == 3  # 样本与参数数
    assert r.df_resid == 197  # 残差自由度


def test_ols_formula_transforms_and_intercept_removal():  # 公式变换与去截距
    d = _make_cross_section(n=100)  # 构造数据
    r1 = ols("wage ~ edu + I(edu**2) + np.log(exp)", d)  # 含 I() 与 np.log 变换
    assert r1.k == 4  # 截距 + 三项
    assert "I(edu**2)" in r1.names and "np.log(exp)" in r1.names  # 项名保留
    r2 = ols("wage ~ edu - 1", d)  # 去截距
    assert r2.names == ("edu",)  # 只有 edu
    x, y = np.asarray(d["edu"]), np.asarray(d["wage"])  # 取列
    expected = float(x @ y / (x @ x))  # 过原点回归解析解 Σxy/Σx²
    assert r2.params[0] == pytest.approx(expected, rel=1e-6)  # 无截距回归等于解析解
    r3 = ols("wage ~ 0 + edu", d)  # "0 +" 语法等价去截距
    assert r3.params == pytest.approx(r2.params, abs=1e-12)  # 两种写法结果一致


def test_ols_robust_cov_types():  # HC0-HC3 协方差类型
    d = _make_cross_section()  # 构造数据
    base = ols("wage ~ edu + abil", d)  # 经典协方差
    results = {hc: ols("wage ~ edu + abil", d, cov_type=hc) for hc in ("HC0", "HC1", "HC2", "HC3")}  # 四种稳健协方差
    for hc, r in results.items():  # 逐类型校验
        assert r.cov_type == hc  # 类型标签
        np.testing.assert_allclose(r.params, base.params, atol=1e-12)  # 系数不受协方差影响
        assert np.all(r.bse > 0)  # 标准误为正
    assert results["HC1"].bse[1] == pytest.approx(results["HC0"].bse[1] * np.sqrt(200 / 197), rel=1e-6)  # HC1 是 HC0 的自由度缩放
    with pytest.raises(ValidationError):  # 未知协方差类型
        ols("wage ~ edu", d, cov_type="HC9")  # 应抛异常


def test_ols_summary_and_confidence_interval():  # 摘要文本与置信区间
    d = _make_cross_section(n=60)  # 构造数据
    r = ols("wage ~ edu + abil", d, cov_type="HC3")  # 拟合
    text = r.summary()  # 生成摘要
    assert "edu" in text and "Intercept" in text  # 含系数名
    assert "HC3" in text  # 标注协方差类型
    lo, hi = r.conf_int[1]  # edu 系数置信区间
    assert lo < r.params[1] < hi  # 点估计落在区间内
    with pytest.raises(AttributeError):  # 结果不可变
        r.params = np.zeros(3)  # 应被拒绝


def test_ols_collinearity_rejected():  # 完全共线被拒绝
    d = _make_cross_section(n=50)  # 构造数据
    d["edu2"] = d["edu"] * 2.0  # 完全线性相关的列
    with pytest.raises(ValidationError):  # 应抛共线异常
        ols("wage ~ edu + edu2", d)  # 不满秩


def test_iv_2sls_under_endogeneity():  # 2SLS 修正内生性
    rng = np.random.default_rng(7)  # 随机源
    n = 300  # 样本量
    abil = rng.normal(0, 1, n)  # 遗漏能力变量
    dist = rng.normal(0, 1, n)  # 工具变量（到学校距离）
    edu = 12 - 0.6 * dist + rng.normal(0, 1.2, n)  # 教育与工具相关
    wage = 5 + 0.8 * edu + 2.0 * abil + rng.normal(0, 1, n)  # 工资（含内生性）
    d = {"wage": wage, "edu": edu, "dist": dist}  # 数据（abil 不可观测）
    biased = ols("wage ~ edu", d)  # OLS 混入能力偏差
    iv = iv_2sls("wage ~ [edu ~ dist]", d)  # 2SLS
    assert abs(float(iv.params[1]) - 0.8) < abs(float(biased.params[1]) - 0.8)  # 2SLS 更接近真值
    assert iv.params[1] == pytest.approx(0.8, abs=0.35)  # 2SLS 系数合理
    assert "2SLS" in iv.cov_type  # 协方差类型标注
    with pytest.raises(ValidationError):  # 缺内生块
        iv_2sls("wage ~ edu", d)  # 应抛语法异常
    with pytest.raises(ValidationError):  # 工具不足（不可识别）
        iv_2sls("wage ~ [edu ~ ]", d)  # 空工具应抛异常


def test_panel_fe_recovers_within_effect():  # 面板固定效应恢复组内效应
    rng = np.random.default_rng(3)  # 随机源
    n_ent, n_t = 30, 6  # 30 个个体 × 6 期
    ent = np.repeat(np.arange(n_ent), n_t)  # 实体标签
    x = rng.normal(0, 1, n_ent * n_t)  # 协变量
    alpha = np.repeat(rng.normal(0, 2, n_ent), n_t)  # 个体固定效应
    y = 3 + 1.5 * x + alpha + rng.normal(0, 0.3, n_ent * n_t)  # 生成式
    pooled = ols("y ~ x", {"y": y, "x": x})  # 混合 OLS 受 alpha 污染
    fe = panel_fe("y ~ x", {"y": y, "x": x}, entity=ent)  # 组内估计
    assert abs(float(fe.params[0]) - 1.5) < abs(float(pooled.params[0]) - 1.5)  # FE 更准
    assert fe.params[0] == pytest.approx(1.5, abs=0.1)  # 接近真值
    assert 0 < fe.r2_within <= 1.0  # 组内 R² 合理
    assert fe.cov_type == "within"  # 类型标注
    with pytest.raises(ValidationError):  # entity 长度不一致
        panel_fe("y ~ x", {"y": y, "x": x}, entity=ent[:-1])  # 应抛异常


def test_pandas_dataframe_input():  # pandas DataFrame 输入兼容
    pd = pytest.importorskip("pandas")  # 无 pandas 时跳过
    d = _make_cross_section(n=80)  # 构造数据
    df = pd.DataFrame(d)  # 转 DataFrame
    r1 = ols("wage ~ edu + abil", df)  # DataFrame 输入
    r2 = ols("wage ~ edu + abil", d)  # 字典输入
    np.testing.assert_allclose(r1.params, r2.params, atol=1e-12)  # 结果一致
