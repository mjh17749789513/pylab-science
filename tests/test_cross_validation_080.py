"""跨库对标验证测试（0.8.0）：pylab 结果与权威参考实现的定量对照。

本模块把 README「对标验证」表中的每一行固化为可重复运行的断言：
  - `thermo.antoine_vapor_pressure` vs `thermo` 库的 `Chemical.VaporPressure`
    （Antoine 简化式 vs thermo 全程多模型关联式，模型级相对差异 < 2%）
  - `structure.kabsch_align` vs `scipy.spatial.transform.Rotation.align_vectors`
    （旋转矩阵逐元素一致、RMSD 口径换算后一致，机器精度级）
`thermo` 为可选依赖，缺失时 Antoine 用例整体跳过；SciPy 用例始终运行。
"""  # 模块文档字符串

import re  # 导入正则用于解析 Antoine 有效区间

import numpy as np  # 导入 NumPy 构造随机对标数据
import pytest  # 导入 pytest 测试框架

import pylab_science as pl  # 通过规范入口导入被测包
from scipy.spatial.transform import Rotation  # 导入 SciPy 旋转（kabsch 对标参考）

__all__ = []  # 测试模块无公开导出


def _thermo_available() -> bool:  # 探测 thermo 可用性
    """thermo 为可选依赖：本机未安装时 Antoine 对标用例整体跳过。"""  # 函数文档字符串
    try:  # 尝试导入
        import thermo  # noqa: F401 - 仅探测可用性
        return True  # 可用
    except ImportError:  # 未安装
        return False  # 不可用


_antoine_marks = pytest.mark.skipif(not _thermo_available(), reason="thermo 未安装（可选依赖）")  # 条件跳过标记

# Antoine 对标物质表：(pylab 物种名, 中文名)。取 3 种以控制 CI 时长（thermo VaporPressure 较慢）。
_ANTOINE_SUBSTANCES = [("benzene", "苯"), ("toluene", "甲苯"), ("water", "水")]  # 物质表


def _antoine_valid_range(name: str) -> tuple:  # 探测 pylab Antoine 有效区间
    """用必然越界的温度探针从异常消息中解析 pylab 内置 Antoine 系数区间（°C）。"""  # 函数文档字符串
    try:  # 9999 K 必然超出任何物质的标定区间
        pl.thermo.antoine_vapor_pressure(name, 9999.0)  # 正常返回说明数据异常
        raise AssertionError("9999 K 探针未触发区间校验")  # 防御断言
    except pl.PylabError as exc:  # 捕获区间校验异常
        m = re.search(r"\[([0-9.]+), ([0-9.]+)\]", str(exc))  # 解析 [Tmin, Tmax] °C
        assert m is not None, f"无法从异常消息解析 Antoine 区间: {exc}"  # 解析必须成功
        return float(m.group(1)), float(m.group(2))  # 返回摄氏区间


@_antoine_marks
@pytest.mark.parametrize("name,cn", _ANTOINE_SUBSTANCES)  # 逐物质参数化
def test_antoine_vs_thermo_library(name, cn):  # 蒸气压对标 thermo 库
    """pylab Antoine 蒸气压与 `thermo.Chemical.VaporPressure`（Wagner 等全程关联式）
    在 pylab 标定区间内的相对差异应低于 2%（模型级差异，非实现误差）。

    实测（thermo 0.6.1，6 物质 × 10 温度点）：max 1.69%（乙醇）、mean ≤ 0.55%。"""  # 函数文档字符串
    from thermo import Chemical  # 局部导入参考库
    chem = Chemical(name)  # 参考物质对象
    lo, hi = _antoine_valid_range(name)  # pylab 内置系数的有效区间（°C）
    lo_k = lo + 273.15 + 5.0  # 下界内缩 5 K 避免边界数值敏感
    hi_k = min(hi + 273.15 - 5.0, float(chem.Tc) - 5.0)  # 上界同时受 pylab 区间与临界温度约束
    if hi_k <= lo_k:  # 区间退化（极少数物质）则跳过
        pytest.skip(f"{cn} 有效温度区间退化：[{lo}, {hi}] °C")  # 跳过
    for T in np.linspace(lo_k, hi_k, 3):  # 区间内取 3 个温度点（控制 CI 时长）
        p_pylab = float(pl.thermo.antoine_vapor_pressure(name, float(T)).magnitude)  # pylab Antoine（Pa）
        p_ref = chem.VaporPressure(float(T))  # thermo 参考值
        p_ref = float(p_ref.magnitude) if hasattr(p_ref, "magnitude") else float(p_ref)  # 兼容 Quantity 返回
        assert p_ref > 0.0  # 参考值须为正
        rel_err = abs(p_pylab - p_ref) / p_ref  # 相对差异
        assert rel_err < 0.02, (  # 契约：相对差异 < 2%（Antoine vs 全程关联式的模型差异上限）
            f"{cn} 在 {T:.1f} K 处 pylab={p_pylab:.1f} Pa vs thermo={p_ref:.1f} Pa，"
            f"相对差异 {rel_err:.3%} 超过 2% 模型差异契约"
        )  # 报错信息含两侧数值便于诊断


def test_kabsch_vs_scipy_align_vectors():  # Kabsch 叠合对标 SciPy
    """`structure.kabsch_align` 与 `Rotation.align_vectors` 在 50 组随机刚体变换
    （30 点 + N(0, 0.15) 噪声）下：
      - 旋转矩阵逐元素一致：max |ΔR| < 1e-10（实测 2.2e-15）
      - RMSD 经 scipy 口径换算（scipy 返回 √N·RMSD，未除以 N）后一致 < 1e-10（实测 6.9e-15）
    """  # 函数文档字符串
    max_rot_diff = 0.0  # 记录最大旋转矩阵元素差
    max_rmsd_diff = 0.0  # 记录最大 RMSD 偏差
    n_points = 30  # 每组点数（√N 口径换算用）
    for seed in range(50):  # 50 组独立随机对标
        rng = np.random.default_rng(seed)  # 独立随机源
        P = rng.normal(0, 1, (n_points, 3))  # 源点集
        A = rng.normal(size=(3, 3))  # 随机矩阵用于 QR 分解
        Qm, _ = np.linalg.qr(A)  # 随机正交矩阵
        if np.linalg.det(Qm) < 0:  # 修正为真旋转（det = +1）
            Qm[:, 0] *= -1.0  # 翻转一列
        noise = rng.normal(0, 0.15, (n_points, 3))  # 各向同性噪声
        Q = (Qm @ P.T).T + rng.normal(0, 5, 3) + noise  # 目标点集（真值旋转 + 平移 + 噪声）
        rot_pylab, aligned_pylab, rmsd_pylab = pl.structure.kabsch_align(P, Q)  # pylab Kabsch
        R_sp, rmsd_sp = Rotation.align_vectors(Q - Q.mean(0), P - P.mean(0))  # SciPy 对齐（质心化后）
        max_rot_diff = max(max_rot_diff, float(np.abs(R_sp.as_matrix() - rot_pylab).max()))  # 旋转逐元素差
        # scipy 返回的 rmsd 为 √N × 标准 RMSD（实现口径），换算后与 pylab 标准 RMSD 比较
        max_rmsd_diff = max(max_rmsd_diff, abs(rmsd_pylab - float(rmsd_sp) / np.sqrt(n_points)))  # RMSD 差
    assert max_rot_diff < 1e-10, f"旋转矩阵与 SciPy 最大偏差 {max_rot_diff:.3e}"  # 旋转一致契约
    assert max_rmsd_diff < 1e-10, f"RMSD（换算 scipy √N 口径后）最大偏差 {max_rmsd_diff:.3e}"  # RMSD 一致契约
    # 无噪声刚体变换的 RMSD 应为机器零（可完美对齐）
    rng = np.random.default_rng(100)  # 独立随机源
    P = rng.normal(0, 1, (20, 3))  # 源点集
    Q = (Qm @ P.T).T + 3.0  # 纯刚体变换（无噪声）
    _, _, rmsd_zero = pl.structure.kabsch_align(P, Q)  # 对齐
    assert rmsd_zero < 1e-8, f"无噪声刚体变换 RMSD 应为机器零，实际 {rmsd_zero:.3e}"  # 零残差契约
