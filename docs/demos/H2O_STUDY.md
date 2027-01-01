# H₂O 专项研究模块

> 模块：`pylab.research.h2o` ｜ 作者：莫谨豪 ｜ 许可证：MIT ｜ 配套脚本：`../examples/h2o_study.py`

本模块在 `pylab` 现有热力学、光谱与单位体系之上，提供面向水（H₂O）的专项研究能力，覆盖**相平衡、液态物性、生成热化学、自偶电离、状态方程对比与红外光谱**六大方向，并给出可复现的结构化结果与图版。

## 1. 快速开始

```python
import pylab_science as pl

h = pl.research.h2o
result = h.study(298.15)          # 一站式 H₂O 研究
for line in result.conclusions:   # 打印 8 条研究结论
    print(line)

print(h.liquid_properties(298.15).density)        # 997.08 kg/m^3
print(h.saturation_pressure(373.124).to("kPa"))   # 101.325 kPa
print(h.ionization(298.15).pKw)                   # 13.999 ≈ 14.000
```

运行完整研究并导出图版与数据：

```bash
python ../examples/h2o_study.py
# 输出：outputs/h2o_research_panel.png、h2o_saturation.csv、h2o_ir_spectrum.csv、h2o_study_result.json
```

## 2. 特征常数

| 常数 | 数值 | 说明 |
| --- | --- | --- |
| `H2O_MOLAR_MASS` | `18.01528e-3 kg/mol` | 水的摩尔质量 |
| `H2O_TRIPLE_POINT` | `273.16 K`, `611.657 Pa` | 三相点（IAPWS） |
| `H2O_NORMAL_BOILING_POINT` | `373.124 K` | 101.325 kPa 下沸点（ITS-90） |
| `H2O_MELTING_POINT` | `273.15 K` | 常压冰点 |
| `H2O_DENSITY_MAX_T` | `277.13 K` | 液态水密度极大温度（约 3.98 °C） |
| `H2O_CRITICAL_POINT` | `647.096 K`, `22.064 MPa` | 临界点（IAPWS-IF97） |
| `H2O_IR_PEAKS` | `3400 / 1640 / 700 cm^-1` | O-H 伸缩、H-O-H 弯曲、低频摇摆 |

## 3. 物理模型与适用范围

| 功能 | 模型 / 公式 | 适用范围 | 精度与来源 |
| --- | --- | --- | --- |
| `saturation_pressure` | IAPWS-IF97 Wagner 饱和线：`ln(P/Pc) = (Tc/T)·Σ a_i·τ^{e_i}`，`τ = 1 − T/Tc` | 273.16–647.096 K | 三相点 611.657 Pa；373.124 K 为 101.325 kPa；临界点 22.064 MPa |
| `enthalpy_of_vaporization` | Watson 关联式：`ΔH_vap = 2257 kJ/kg · ((Tc−T)/(Tc−373.15))^{0.38} × M` | 273.16–647.096 K | 373.15 K 为 40.66 kJ/mol（参考值 40.657），临界点归零 |
| `liquid_properties` 密度 | Kell 公式：`ρ = 1000·[1 − (t+288.9414)/(508929.2(t+68.12963))·(t−3.9863)^2]`，`t = T−273.15` | 273.15–373.15 K，常压 | 25 °C 为 997.08 kg/m³；277.13 K 达极大值 |
| `liquid_properties` 黏度 | Vogel 公式：`μ = 2.414e−5·10^{247.8/(T−140)}` | 273.15–373.15 K | 25 °C 为 0.890 mPa·s |
| `liquid_properties` 表面张力 | `γ = 0.2358·(1−T/Tc)^{1.256}·[1−0.625(1−T/Tc)]` | 273.15–647.096 K | 25 °C 为 71.97 mN/m，临界点归零 |
| `liquid_properties` 介电常数 | `ε_r = 78.35·exp[−0.00446(t−25)]` | 273.15–373.15 K | 25 °C 为 78.35，100 °C 约 56.1 |
| `liquid_properties` 比热容 | `Cp = 4204.5 − 1.081t + 0.0116t²` J/(kg·K) | 273.15–373.15 K | 25 °C 为 4184.7 J/(kg·K) |
| `ionization` | `pKw = 14.9432 − 0.04244t + 1.976e−4t² − 4.16e−7t³` | 273.15–373.15 K | 0–100 °C 标准 pKw 数据三次拟合，最大误差约 0.0012 |
| `formation_thermodynamics` | `H2(g) + ½O2(g) → H2O(l/g)`，调用 `thermo.reaction_thermochemistry` | 273.15–1000 K | 298.15 K 液态 ΔH = −285.83 kJ/mol，ΔG = −237.13 kJ/mol |
| `eos_comparison` | 理想气体 / van der Waals / Peng-Robinson（`ω=0.344`） | 273.16–647.096 K | 对比同温同摩尔体积下的压强偏差 |
| `ir_spectrum` | 三峰 Voigt 线型叠加 | 500–4000 cm⁻¹（可自定义） | O-H 伸缩 3400、弯曲 1640、摇摆 700 cm⁻¹ |

所有经验式均附适用范围校验，越界抛出 `ValidationError`；量纲错误抛出 `DimensionalityError`。

## 4. API 速查

| API | 返回 | 说明 |
| --- | --- | --- |
| `validate_temperature(T, *, lo, hi)` | `float` | 支持 `Quantity`、数值与带单位字符串，换算至 K 并校验区间 |
| `saturation_pressure(T)` | `Quantity(Pa)` | 含 `.metadata` 模型来源 |
| `enthalpy_of_vaporization(T)` | `Quantity(J/mol)` | Watson 关联式 |
| `saturation_curve(T_range=None, *, n_points=60)` | `dict[str, ndarray]` | 键 `T`、`P`、`dHvap` |
| `liquid_properties(T)` | `WaterProperties` | 密度、黏度、表面张力、介电常数、比热容、摩尔体积 |
| `ionization(T)` | `WaterIonization` | `pKw`、`Kw`、`pH_neutral` |
| `formation_thermodynamics(T=298.15, *, phase='l')` | `ReactionResult` | `phase` 仅支持 `'l'` 或 `'g'` |
| `eos_comparison(T, V_m)` | `dict[str, float]` | 三种状态方程压强（Pa） |
| `ir_spectrum(x=None, *, fwhm=180.0)` | `Spectrum` | 模拟液态水红外谱 |
| `study(T=298.15, *, n_points=60)` | `H2OStudyResult` | 一站式结果，含 `.to_dict()` 与 8 条结论 |

## 5. 298.15 K 研究结论摘要

由 `../examples/h2o_study.py` 实测输出：

1. 液态水密度 **997.08 kg/m³**，摩尔体积 **18.07 cm³/mol**；在 **277.13 K** 附近密度达到最大，体现氢键导致的反常膨胀。
2. 三相点 **273.16 K / 611.7 Pa**，常压沸点 **373.124 K**，临界点 **647.096 K / 22.064 MPa**。
3. 标准生成焓 **ΔH = −285.83 kJ/mol**，**ΔG = −237.13 kJ/mol**，平衡常数 **K = 3.49×10⁴¹**，标准状态下高度自发。
4. 液态与气态生成焓之差为 **44.00 kJ/mol**，对应 298.15 K 汽化焓。
5. **pKw = 13.999**，中性 **pH = 7.000**；升温至 100 °C 时 pKw 降至 **12.259**，中性 pH 降至 **6.129**（中性不等于 pH 7）。
6. 298.15 K 饱和蒸气压 **3.170 kPa**，汽化焓 **44.58 kJ/mol**。
7. 373.15 K、饱和蒸汽摩尔体积 `30.19 L/mol` 下：理想气体 **102.77 kPa**、vdW **102.26 kPa**、Peng-Robinson **101.87 kPa**，IF97 参考值 **101.32 kPa**，PR 误差约 **0.54%**，显著优于理想气体。
8. 红外谱呈现 **3400 cm⁻¹（O-H 伸缩）**、**1640 cm⁻¹（H-O-H 弯曲）**、**700 cm⁻¹（低频摇摆）** 三个特征带。

## 6. 测试与质量门禁

```bash
pytest -q                       # 115 passed（全量测试）
python ../examples/h2o_study.py    # 生成图版与数据
```

`tests/test_h2o.py` 覆盖每个公开 API 的正常路径、边界值、`ValidationError` 与 `DimensionalityError` 抛出断言。

## 7. 适用边界

- 液态物性经验式面向常压 0–100 °C，不用于高压液态水或超临界水；
- 汽化焓采用 Watson 关联式，为工程近似值，临界点附近精度下降；
- 该模块用于教学、科研与工程估算，不作为生命安全关键系统的唯一依据；高精度需求请使用 IAPWS-95 / IAPWS-IF97 完整实现交叉验证。
