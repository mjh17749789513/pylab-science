# H₂O 模型与真实数据对比验证报告

> 项目：`pylab-science` 0.6.8 ｜ 作者：jinhao mo ｜ 许可证：MIT
> 被测模块：`pylab.research.h2o` ｜ 验证模块：`pylab.research.h2o_validation`

## 1. 验证结论摘要

本次验证将 `pylab.research.h2o` 的全部计算模型与 **IAPWS-IF97、IAPWS-95、IAPWS-2024、IAPWS R1-76(2014)、NIST-JANAF/CODATA、NIST JRES、CRC** 等权威标准与实测数据逐点对照，共完成 **18 组指标、94 个参考点** 的定量误差统计。

| 精度等级 | 判定标准 | 指标数 |
| --- | --- | --- |
| A | MAPE ≤ 0.5% 且最大相对误差 ≤ 1.0% | 13 |
| B | MAPE ≤ 1.0% 且最大相对误差 ≤ 2.0% | 2 |
| C | MAPE ≤ 2.0% 且最大相对误差 ≤ 4.0% | 3 |
| D | 其余 | 0 |

**核心结论**：

- **基准级精度**：IAPWS-IF97 Wagner 饱和线在 0–100 °C 的 MAPE 为 **0.0042%**，官方程序验证点（300/500/600 K）MAPE 为 **0.0067%**；液态水密度 MAPE **0.0056%**；IAPWS 表面张力式与 8 个实验点 MAPE **0.0360%**；标准生成焓与 NIST 值完全一致（误差 0.0000%）。
- **工程可用精度**：比热容（0.1172%）、相对介电常数（0.2624%）、pKw（0.0630%）、汽化焓（0.9075%）、298.15 K 标准生成吉布斯自由能（0.0052%）。
- **需关注项**：Vogel 黏度式在 80 °C 出现 **−3.44%** 最大偏差（MAPE 1.3178%，C 级）；Watson 汽化焓在 0 °C 偏高 **+1.57%**（B 级）；理想气体方程在 373.15 K 饱和汽下相对 IF97 压强偏高 **1.57%**，而 Peng-Robinson 将误差降至 **0.68%**。
- **误差放大效应**：pKw 拟合最大绝对误差仅 **0.0197**，但 `Kw = 10^(-pKw)` 是指数关系，对应 Kw 相对偏差约 **4.6%**；涉及 Kw 的定量计算应直接使用 pKw 或对结果给出不确定度区间。

## 2. 权威数据来源

| 数据组 | 来源 | 覆盖范围 |
| --- | --- | --- |
| 饱和蒸气压、饱和汽比体积、汽化潜热 `r` | [IAPWS-IF97 R7-97(2012)](https://iapws.org/documents/release/IF97-Rev.download) 饱和水/蒸汽表与 Table 35 程序验证值 | 0–100 °C（每 10 °C）；300/500/600 K |
| 液态水密度 | CRC / OpenStax Water Properties（Kell 实测表） | 0–100 °C，12 点 |
| 动力黏度 | CRC Handbook / IAPWS-95 参考黏度数据 | 0–100 °C，8 点 |
| 表面张力实验值 | [IAPWS R1-76(2014)](http://iapws.org/relguide/Surf-H2O.html) Table 1 | 0–100 °C，8 点 |
| 相对介电常数 | [NIST JRES 56(1) pp.1-10](https://nvlpubs.nist.gov/nistpubs/jres/56/jresv56n1p1_a1b.pdf)，Malmberg & Maryott (1956) 测量拟合式（精度优于 0.1%） | 0–100 °C，7 点 |
| 比定压热容 | CRC / NIST-JANAF 液态水比热容表 | 0–100 °C，8 点 |
| pKw | CRC / OpenStax 与 [IAPWS-2024 Kw Release](https://iapws.org/public/documents/5pjeC/Kw-2024.pdf) 饱和线值 | 0–100 °C，15 点 |
| 标准热化学量 | [NIST Chemistry WebBook](https://webbook.nist.gov/cgi/inchi?ID=C7732185&Mask=2) / [NIST-JANAF 4th ed.](https://janaf.nist.gov/tables/H-063.html) / CODATA 1984 | 298.15 K，5 项 |
| 气态水基本振动频率 | NIST 分子光谱数据（ν1 = 3657.05、ν2 = 1594.75、ν3 = 3755.93 cm⁻¹） | 氢键位移分析 |

> 注：介电常数另有 CRC 常用表（25 °C 为 78.54），比 Malmberg & Maryott 原始测量拟合（25 °C 为 78.30）高约 0.3%。本验证统一采用 NIST JRES 原始测量拟合作为可复现基准，避免不同汇编版本混用。

## 3. 误差指标定义

对参考值 $x_{\mathrm{ref}}$ 与模型计算值 $x_{\mathrm{calc}}$，逐点定义：

- 绝对误差：$\Delta_i = x_{\mathrm{calc},i} - x_{\mathrm{ref},i}$
- 相对误差百分比：$\varepsilon_i = |\Delta_i| / |x_{\mathrm{ref},i}| \times 100\%$
- 平均绝对误差：$\mathrm{MAE} = \frac{1}{n}\sum_i |\Delta_i|$
- 均方根误差：$\mathrm{RMSE} = \sqrt{\frac{1}{n}\sum_i \Delta_i^2}$
- 平均绝对相对误差：$\mathrm{MAPE} = \frac{1}{n}\sum_i \varepsilon_i$
- 最大单点相对误差：$\varepsilon_{\max} = \max_i \varepsilon_i$

默认单点容差为 **±2%**，可在 `validate_all(tolerance=...)` 中调整。

## 4. 全量误差汇总

下表由 `H2OValidationReport.summary_table()` 直接生成，与 `outputs/h2o_validation_summary.csv` 完全一致。

| 报告键 | 指标 | 单位 | 点数 | MAPE (%) | 最大相对误差 (%) | 等级 |
| --- | --- | --- | ---: | ---: | ---: | :---: |
| `saturation_pressure` | 饱和蒸气压 | Pa | 11 | 0.0042 | 0.0095 | A |
| `if97_checkpoints` | 饱和蒸气压（IF97 验证点） | Pa | 3 | 0.0067 | 0.0123 | A |
| `enthalpy_of_vaporization` | 汽化焓 | J/mol | 11 | 0.9075 | 1.5708 | B |
| `density` | 液态水密度 | kg/m³ | 12 | 0.0056 | 0.0317 | A |
| `viscosity` | 液态水动力黏度 | Pa·s | 8 | 1.3178 | 3.4406 | C |
| `surface_tension` | 表面张力 | N/m | 8 | 0.0360 | 0.1004 | A |
| `dielectric_constant` | 相对介电常数 | 1 | 7 | 0.2624 | 0.6367 | A |
| `heat_capacity` | 比定压热容 | J/(kg·K) | 8 | 0.1172 | 0.3106 | A |
| `pKw` | pKw | 1 | 15 | 0.0630 | 0.1372 | A |
| `thermo_formation_enthalpy_liquid` | ΔfH°(H2O,l) | J/mol | 1 | 0.0000 | 0.0000 | A |
| `thermo_formation_gibbs_liquid` | ΔfG°(H2O,l) | J/mol | 1 | 0.0052 | 0.0052 | A |
| `thermo_entropy_liquid` | S°(H2O,l) | J/(mol·K) | 1 | 0.0558 | 0.0558 | A |
| `thermo_formation_enthalpy_gas` | ΔfH°(H2O,g) | J/mol | 1 | 0.0017 | 0.0017 | A |
| `thermo_vaporization_enthalpy_298` | ΔvapH°(298.15 K) | J/mol | 1 | 0.0364 | 0.0364 | A |
| `eos_ideal_gas` | EOS: ideal_gas | Pa | 1 | 1.5691 | 1.5691 | C |
| `eos_van_der_waals` | EOS: van_der_waals | Pa | 1 | 1.0704 | 1.0704 | C |
| `eos_peng_robinson` | EOS: peng_robinson | Pa | 1 | 0.6795 | 0.6795 | B |
| `ir_bands` | 液态水红外峰位 | cm⁻¹ | 3 | 0.0276 | 0.0497 | A |

## 5. 分项对比与成因分析

### 5.1 饱和蒸气压（A 级，MAPE 0.0042%）

模型采用 IAPWS-IF97 Wagner 饱和线方程，本身即为标准式，因此与 IF97 表及官方验证点高度一致。

| T (K) | 模型 (Pa) | IF97 参考 (Pa) | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 273.15 | 611.213 | 611.213 | 0.0000 |
| 303.15 | 4246.92 | 4246.69 | 0.0054 |
| 333.15 | 19947.4 | 19945.8 | 0.0079 |
| 353.15 | 47415.8 | 47414.7 | 0.0023 |
| 373.15 | 101418 | 101418 | 0.0000 |

残差来自 IF97 表的有限有效数字与浮点舍入，非模型缺陷。

### 5.2 汽化焓（B 级，MAPE 0.9075%）

Watson 关联式以 373.15 K 的 2257 kJ/kg 为基准、指数 0.38 外推，在沸点附近精确，低温端系统偏高：

| t (°C) | 模型 (kJ/mol) | IF97 参考 (kJ/mol) | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 0 | 45.763 | 45.055 | +1.5708 |
| 25 | 44.817 | 44.201 | +1.3922 |
| 50 | 43.834 | 43.345 | +1.1357 |
| 75 | 42.820 | 42.474 | +0.8141 |
| 100 | 40.659 | 40.651 | +0.0200 |

误差呈单调下降趋势，源于 Watson 指数在低温区偏大。若需 0–100 °C 全温区优于 0.3% 的精度，可将基准指数从 0.38 调整为约 0.330（由 0 °C 与 100 °C 两点定标），或直接采用 IAPWS-95 饱和液/汽焓差。

### 5.3 液态水密度（A 级，MAPE 0.0056%）

Kell 密度经验式与 CRC 实测表在 0–80 °C 内偏差稳定在 +0.003% 左右，100 °C 处为 −0.0317%，并准确复现 277.15 K 附近的密度极大值（模型 999.999999 kg/m³，实测 999.972 kg/m³）。

| t (°C) | 模型 (kg/m³) | CRC 参考 (kg/m³) | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 4 | 1000.000 | 999.972 | +0.0028 |
| 25 | 997.075 | 997.048 | +0.0027 |
| 60 | 983.211 | 983.200 | +0.0011 |
| 100 | 958.097 | 958.400 | −0.0317 |

### 5.4 动力黏度（C 级，MAPE 1.3178%）

Vogel 方程 $\mu = 2.414\times10^{-5}\cdot 10^{247.8/(T-140)}$ 在室温附近准确，但在 80 °C 偏低 3.44%，为全部物性中最大单点偏差。

| t (°C) | 模型 (mPa·s) | CRC/IAPWS95 参考 (mPa·s) | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 0 | 1.7531 | 1.7921 | −2.1786 |
| 25 | 0.8904 | 0.8937 | −0.3649 |
| 60 | 0.4631 | 0.4688 | −1.2151 |
| 80 | 0.3510 | 0.3635 | −3.4406 |
| 100 | 0.2790 | 0.2838 | −1.6985 |

改进方案：对 IAPWS-95 参考曲线重新最小二乘拟合 Vogel 参数，或接入 IAPWS 1998/2008 黏度标准式（`adapters` 层已预留 `thermo` / `iapws` 扩展点）。

### 5.5 表面张力（A 级，MAPE 0.0360%）

模型直接采用 IAPWS R1-76(2014) 推荐式 $\sigma = 235.8\tau^{1.256}(1-0.625\tau)$ mN/m，与同文件实验值表偏差不超过 0.1004%。

| t (°C) | 模型 (mN/m) | IAPWS 实验 (mN/m) | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 0 | 75.648 | 75.640 | +0.0101 |
| 25 | 71.972 | 71.970 | +0.0031 |
| 60 | 66.238 | 66.180 | +0.0880 |
| 100 | 58.912 | 58.920 | −0.0138 |

### 5.6 相对介电常数（A 级，MAPE 0.2624%）

指数经验式在 25 °C 附近与 NIST 原始测量吻合（78.350 vs 78.303），高温端逐渐偏高（100 °C +0.637%）。若改采 IAPWS 静态介电常数密度-温度公式，可在 238–873 K 全温区达到更高精度。

| t (°C) | 模型 | NIST JRES 参考 | 相对误差 (%) |
| ---: | ---: | ---: | ---: |
| 0 | 87.592 | 87.740 | −0.1690 |
| 25 | 78.350 | 78.303 | +0.0596 |
| 60 | 67.026 | 66.814 | +0.3180 |
| 100 | 56.075 | 55.720 | +0.6367 |

### 5.7 比定压热容（A 级，MAPE 0.1172%）

二次经验式在 10–100 °C 内偏差绝对值均小于 0.15%，仅 0 °C 偏低 0.3106%（模型 4204.5 vs 参考 4217.6 J/(kg·K)）。

### 5.8 pKw 与 Kw（pKw A 级，MAPE 0.0630%）

pKw 三次拟合在 0–100 °C 的最大绝对误差为 **0.0197**（15 °C，模型 14.3497 vs 参考 14.33），25 °C 为 13.9992 vs 14.0000。

**重要提醒**：$K_w = 10^{-\mathrm{p}K_w}$，故 $\Delta K_w / K_w \approx \ln 10 \cdot \Delta(\mathrm{p}K_w)$。0.0197 的 pKw 偏差会放大为约 **4.6%** 的 Kw 相对偏差；做酸碱平衡精确计算时，建议直接以 pKw 为输入量。

### 5.9 标准热化学（全部 A 级）

| 指标 | 模型 (298.15 K) | NIST 参考 | 绝对差 | 相对误差 (%) |
| --- | ---: | ---: | ---: | ---: |
| ΔfH°(H2O,l) | −285830.0 J/mol | −285830.0 J/mol | 0.0 | 0.0000 |
| ΔfG°(H2O,l) | −237128.69 J/mol | −237141.0 J/mol | +12.31 J/mol | 0.0052 |
| S°(H2O,l) | 69.911 J/(mol·K) | 69.950 J/(mol·K) | −0.039 | 0.0558 |
| ΔfH°(H2O,g) | −241830.0 J/mol | −241826.0 J/mol | −4.0 | 0.0017 |
| ΔvapH°(298.15 K) | 44000.0 J/mol | 44016.0 J/mol | −16.0 | 0.0364 |

标准熵由反应熵与 CODATA 的 $S^\circ(\mathrm{H_2,g})=130.680$、$S^\circ(\mathrm{O_2,g})=205.152$ J/(mol·K) 推导得到。

### 5.10 状态方程（373.15 K 饱和蒸汽）

参考点取 IF97 饱和蒸汽比体积 $v''=1.67186\ \mathrm{m^3/kg}$，换算摩尔体积 $V_m = 0.0301190\ \mathrm{m^3/mol}$，IF97 饱和压强 $p_{\mathrm{sat}}=101418\ \mathrm{Pa}$。

| 方程 | 模型压强 (kPa) | IF97 参考 (kPa) | 相对误差 (%) | 等级 |
| --- | ---: | ---: | ---: | :---: |
| 理想气体 | 103.009 | 101.418 | +1.5691 | C |
| van der Waals | 102.504 | 101.418 | +1.0704 | C |
| Peng-Robinson | 102.107 | 101.418 | +0.6795 | B |

三种方程均高估饱和蒸汽压强；Peng-Robinson 引入偏心因子 ω = 0.344 后偏差最小。

### 5.11 红外特征峰（A 级，自洽性校验）

| 谱带 | 模拟峰位 (cm⁻¹) | 液态实验宽峰 (cm⁻¹) | 相对误差 (%) |
| --- | ---: | ---: | ---: |
| O–H 伸缩 | 3399.57 | 3400.0 | 0.0126 |
| H–O–H 弯曲 | 1640.81 | 1640.0 | 0.0497 |
| 低频摇摆 | 700.14 | 700.0 | 0.0204 |

> 此项为内置峰表与实验峰位的**自洽性校验**，不属于独立预测精度验证。
> 物理机制校验：相对 NIST 气态水基本振动 $\nu_1=3657.05\ \mathrm{cm^{-1}}$，液态 O–H 伸缩峰红移约 **257.1 cm⁻¹**；弯曲振动相对 $\nu_2=1594.75\ \mathrm{cm^{-1}}$ 蓝移约 **45.3 cm⁻¹**，与液态水氢键网络导致的伸缩软化、弯曲硬化一致。

## 6. 对比过程中发现并修复的问题

1. **饱和线 0 °C 边界**：原 `saturation_pressure` / `enthalpy_of_vaporization` 下限为三相点 273.16 K，导致 0 °C（273.15 K）参考点抛出 `ValidationError`。IAPWS-IF97 明确允许饱和压强方程外推至 273.15 K（对应 611.213 Pa），故已将两者下限放宽至 273.15 K，与 IF97 饱和表 0 °C 行一致。
2. **验证模块开发期修正**：参考温度表统一转换至开尔文、IF97 Table 35 的 300 K 验证值按 `0.353658941×10⁻² MPa` 正确解读、红外峰对象按 `Peak.position` 访问，避免参照值与单位误读。

## 7. 复现命令与产物

```bash
cd pylab-science
pip install -e .
python examples/h2o_validation.py     # 生成对比图版、误差图、CSV 与 JSON
pytest -q                             # 163 passed
```

```python
import pylab_science as pl
v = pl.research.h2o_validation
report = v.validate_all(tolerance=2.0)
print(report.summary_table())         # 18 组误差摘要
print(report.conclusions)             # 自动定量结论
print(v.compare_viscosity().rows[3])  # 单点明细（25 °C 黏度）
```

| 产物 | 内容 |
| --- | --- |
| `outputs/h2o_validation_panel.png` | 2×4 模型 vs 权威真实数据对比图版 |
| `outputs/h2o_validation_errors.png` | 18 组 MAPE 与最大单点相对误差条形图 |
| `outputs/h2o_validation_summary.csv` | 18 组误差统计摘要 |
| `outputs/h2o_validation_details.csv` | 全部 94 个参考点逐点计算/实测/误差明细 |
| `outputs/h2o_validation_report.json` | 完整结构化验证报告 |

## 8. 参考链接

- IAPWS-IF97 工业公式：[iapws.org/documents/release/IF97-Rev.download](https://iapws.org/documents/release/IF97-Rev.download)
- IAPWS 表面张力释放 R1-76(2014)：[iapws.org/relguide/Surf-H2O.html](http://iapws.org/relguide/Surf-H2O.html)
- IAPWS 水解离常数释放 Kw-2024：[iapws.org/public/documents/5pjeC/Kw-2024.pdf](https://iapws.org/public/documents/5pjeC/Kw-2024.pdf)
- NIST Chemistry WebBook（水）：[webbook.nist.gov/cgi/inchi?ID=C7732185&Mask=2](https://webbook.nist.gov/cgi/inchi?ID=C7732185&Mask=2)
- NIST-JANAF 热化学表（液态水）：[janaf.nist.gov/tables/H-063.html](https://janaf.nist.gov/tables/H-063.html)
- Malmberg & Maryott (1956) 介电常数论文：[nvlpubs.nist.gov/nistpubs/jres/56/jresv56n1p1_a1b.pdf](https://nvlpubs.nist.gov/nistpubs/jres/56/jresv56n1p1_a1b.pdf)
- OpenStax / LibreTexts 水物性表：[chem.libretexts.org/.../11.12:_Water_Properties](https://chem.libretexts.org/Courses/City_College_of_San_Francisco/Chemistry_101B/11%3A_Appendices/11.12%3A_Water_Properties)
