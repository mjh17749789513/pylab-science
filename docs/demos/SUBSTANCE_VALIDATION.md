# 乙醇、氯化钾与二氧化锰真实数据验证报告

> 适用版本：`pylab-science 0.5.0` ｜ 模块：`pylab.research.materials`、`pylab.research.substance_validation`
> 验证范围：乙醇（CH₃CH₂OH / C₂H₆O）、氯化钾（KCl）、二氧化锰（β-MnO₂）

---

## 1. 验证目标与设计原则

本报告在 H₂O 专项验证（`h2o_validation`）之后，将"模型计算值 vs 权威真实数据"的定量框架扩展到**气/液/固三相、分子/离子/过渡金属氧化物三类典型物质**。设计遵循三条原则：

1. **模型与基准严格分离**：模型输入仅使用文献给定的临界参数、晶胞参数、标准热化学表与少数明确标注的标定两点；对比目标为独立发布的 NIST、CRC、Lange's、Perry、JANAF 与 ChemLin 实测/标准值。
2. **统一误差口径**：复用 `h2o_validation.compare_series`，逐点计算绝对误差、相对误差百分比、MAE、RMSE、MAPE、最大相对误差，并按 A（MAPE ≤ 0.5% 且最大 ≤ 1%）、B（≤ 1% / ≤ 2%）、C（≤ 2% / ≤ 4%）、D（其余）分级。
3. **自洽与独立预测区分**：摩尔质量、燃烧焓、氧化态属于基于权威输入的一致性校验；蒸气压、密度、黏度、溶解度、晶格能、分解温度属于具有独立预测性质的模型检验。

---

## 2. 权威数据来源

| 数据类别 | 权威来源 | 链接 |
|---|---|---|
| 摩尔质量、乙醇热化学 | NIST Chemistry WebBook（CAS 64-17-5 / 7447-40-7 / 1313-13-9） | https://webbook.nist.gov/ |
| KCl 凝聚相热化学与热容 | NIST-JANAF Thermochemical Tables Cl-038 | https://janaf.nist.gov/tables/Cl-038.html |
| 乙醇蒸气压 | CRC Handbook of Chemistry and Physics 44th ed. 蒸气压表 | https://www.chemeurope.com/en/encyclopedia/Ethanol_(data_page).html |
| 乙醇密度 | Lange's Handbook of Chemistry 10th ed. | https://www.chemeurope.com/en/encyclopedia/Ethanol_(data_page).html |
| 乙醇黏度与汽化焓 | CRC / Wikipedia Ethanol data page | https://en.wikipedia.org/wiki/Ethanol_(data_page) |
| KCl 晶格参数与溶液密度 | ChemLin 物性数据库 | https://chemlin.org/chemical-compound/Potassium%20chloride.php |
| KCl 溶解度 | Perry's Chemical Engineers' Handbook Table 6.7 / periodensystem-online | https://www.neu.periodensystem-online.de/index.php?el=19&formel=KCl&id=41 |
| KCl 晶格能 | Born-Haber 热化学循环，715 kJ/mol | https://baike.baidu.com/item/氯化钾/2696936 |
| MnO₂ 物性与晶体结构 | CRC Handbook / β-MnO₂ (pyrolusite) | https://en.wikipedia.org/wiki/Manganese_dioxide |

---

## 3. 模型与输入参数

| 模型 | 公式 | 输入参数（文献值） |
|---|---|---|
| 分子式摩尔质量 | `Σ n_i·M_i` | IUPAC 2021 原子量（内置 `ELEMENTS`），输出由 g/mol 换算为 kg/mol |
| Antoine 蒸气压 | `log10(P_mmHg) = A − B/(C + t_°C)` | `ANTOINE_COEFFICIENTS["ethanol"]`：A=8.20417、B=1642.89、C=230.300，0–78 °C |
| Clausius-Clapeyron | `ΔHvap = R·ln(P2/P1)/(1/T1 − 1/T2)` | 内置 Antoine 在 293.15 K 与 333.15 K 的两点饱和压强 |
| 燃烧焓 | `ΔcH° = Σ ν_i·ΔfH°_i` | ΔfH°(C₂H₅OH,l)=−277.38、CO₂(g)=−393.51、H₂O(l)=−285.83 kJ/mol |
| Rackett 液体密度 | `V_s=(RTc/Pc)·Z_RA^(1+(1−Tr)^(2/7))` | Tc=514.0 K、Pc=6.324 MPa、Z_RA=0.250（Cheméo） |
| Arrhenius 黏度 | `η = A·exp(Ea/(RT))` | 0 °C 1.720 mPa·s 与 75 °C 0.452 mPa·s 两点标定 → Ea=14.09 kJ/mol |
| 晶胞 X 射线密度 | `ρ = Z·M/(N_A·V_cell)` | KCl 立方 a=629.2 pm, Z=4；β-MnO₂ 四方 a=4.4008 Å, c=2.8745 Å, Z=2 |
| Born-Landé 晶格能 | `U = −N_A·M·|z+z−|e²/(4πε₀r₀)·(1−1/n)` | M=1.747565（NaCl 型）、r₀=314.6 pm、Born 指数 n=9 |
| van't Hoff 溶解度 | `ln(s₂/s₁) = −ΔHsol/R·(1/T₂−1/T₁)` | 20 °C 34.03 与 100 °C 56.37 g/100g H₂O 两点标定 → 表观 ΔHsol=5.74 kJ/mol |
| 体积加和溶液密度 | `1/ρ = w/ρ_s + (1−w)/ρ_w` | ρ(KCl)=1987.9 kg/m³、ρ(H₂O,20°C)=998.2 kg/m³ |
| Dulong-Petit 热容 | `C_V = 3·n·R` | n=2（KCl），n=3（MnO₂） |
| 一阶分解平衡温度 | `T_eq = ΔrH°/ΔrS°` | 4MnO₂→2Mn₂O₃+O₂：ΔfH°=−520.0 / −959.0 kJ/mol，S°=53.1 / 110.5 / 205.15 J/(mol·K) |

---

## 4. 全量误差汇总（17 组、50 个参考点，容差 ±2%）

| 物质 | 指标键 | 单位 | 点数 | MAPE (%) | 最大相对误差 (%) | 等级 |
|---|---|---|---:|---:|---:|:---:|
| 乙醇 CH3CH2OH | `molar_mass` | kg/mol | 1 | 0.0013 | 0.0013 | A |
| 乙醇 CH3CH2OH | `vapor_pressure` | Pa | 3 | 2.4557 | 2.8248 | D |
| 乙醇 CH3CH2OH | `vaporization_enthalpy` | J/mol | 1 | 0.0599 | 0.0599 | A |
| 乙醇 CH3CH2OH | `combustion_enthalpy` | J/mol | 1 | 0.0315 | 0.0315 | A |
| 乙醇 CH3CH2OH | `density` | kg/m³ | 6 | 2.5964 | 3.2787 | D |
| 乙醇 CH3CH2OH | `viscosity` | Pa·s | 12 | 1.0748 | 1.9224 | C |
| 氯化钾 KCl | `molar_mass` | kg/mol | 1 | 0.0036 | 0.0036 | A |
| 氯化钾 KCl | `crystal_density` | kg/m³ | 1 | 0.3958 | 0.3958 | A |
| 氯化钾 KCl | `lattice_energy` | J/mol | 1 | 4.0535 | 4.0535 | D |
| 氯化钾 KCl | `solubility` | g/100g H₂O | 12 | 0.9970 | 3.1032 | C |
| 氯化钾 KCl | `solution_density` | kg/m³ | 5 | 1.6513 | 2.5640 | C |
| 氯化钾 KCl | `heat_capacity` | J/(mol·K) | 1 | 2.7302 | 2.7302 | D |
| 二氧化锰 MnO2 | `molar_mass` | kg/mol | 1 | 0.0009 | 0.0009 | A |
| 二氧化锰 MnO2 | `crystal_density` | kg/m³ | 1 | 3.1884 | 3.1884 | D |
| 二氧化锰 MnO2 | `decomposition_temperature` | K | 1 | 6.2011 | 6.2011 | D |
| 二氧化锰 MnO2 | `heat_capacity` | J/(mol·K) | 1 | 38.3182 | 38.3182 | D |
| 二氧化锰 MnO2 | `oxidation_state` | 1 | 1 | 0.0000 | 0.0000 | A |

等级分布：**A = 7、B = 0、C = 3、D = 7**。

---

## 5. 分项物理解读

### 5.1 乙醇 CH₃CH₂OH

- **蒸气压**：内置 Antoine 系数在 19.0 / 34.9 / 63.5 °C 给出 5483.5 / 13619.6 / 54601.9 Pa，CRC 实测为 5332.9 / 13332.2 / 53329.0 Pa，系统偏高 **+2.16% ~ +2.82%**（MAPE 2.456%）。原因是不同 Antoine 数据源（NIST 拟合 vs CRC 44th 汇编）的适用区间与回归样本不同；作为工程估算可用，精确流程应使用 NIST 分段 Antoine 系数。
- **汽化焓与燃烧焓**：Clausius-Clapeyron 由 20/60 °C 蒸气压斜率反推 42.275 kJ/mol，与 NIST 42.3 kJ/mol 仅差 **−0.060%**；标准生成焓加和燃烧焓 −1367.13 kJ/mol，相对 NIST −1366.7 kJ/mol 偏差 **+0.031%**，说明库内热化学表与 NIST 高度一致。
- **液态密度**：Rackett 方程以 Z_RA=0.250 预测 20 °C 密度 810.25 kg/m³，Lange's 实测 789.45 kg/m³，系统偏高 **+2.63%**（0–38 °C MAPE 2.596%）。将 Z_RA 标定至约 **0.254** 可把全温区偏差压至 0.2% 以内，这也是工业流程软件为每种物质单独拟合 Rackett 参数的原因。
- **动力黏度**：两点标定的 Arrhenius 模型在 0–75 °C 12 点 MAPE 1.075%，最大偏差 1.922%（40 °C）；低温与高温端吻合更好，中段偏高反映流动活化能随温度非线性变化（Vogel-Fulcher-Tammann 可进一步改进）。

### 5.2 氯化钾 KCl

- **晶体密度**：NaCl 型面心立方晶胞（a=629.2 pm，Z=4）算得 1987.84 kg/m³，与实测 1980 kg/m³ 仅差 **+0.396%**（A 级），说明晶胞参数与宏观密度高度自洽。
- **晶格能**：Born-Landé 取 n=9 得 686.0 kJ/mol，相对 Born-Haber 循环 715 kJ/mol 偏低 **4.05%**。Born 指数反映电子云排斥硬度，取 n=10 得 694.6 kJ/mol（−2.85%），n=12 得 707.5 kJ/mol（−1.06%）；误差主要来自简化的排斥项与忽略零点能、色散能。
- **溶解度**：以 20 °C 与 100 °C 两点标定的 van't Hoff 方程给出表观溶解焓仅 **5.74 kJ/mol**（量热实测溶解焓约 17.2 kJ/mol），但全温区 12 点 MAPE 仅 **0.997%**，最大偏差 3.10%（0 °C）。这表明 KCl 的溶解度温度依赖关系不能由单一恒焓模型外推到更宽条件，但在 0–100 °C 内经验拟合仍可用；偏差源于离子活度系数与溶解热容 ΔCp 随温度变化。
- **溶液密度**：体积加和模型系统偏低 0.65%–2.56%（MAPE 1.651%），随浓度增大偏差递增，反映 K⁺/Cl⁻ 水合导致溶液体积收缩（负过量体积）。
- **标准摩尔热容**：Dulong-Petit 经典极限 6R = 49.887 J/(mol·K)，比 NIST-JANAF 298.15 K 的 51.287 J/(mol·K) 低 **2.73%**，源于离子晶格振动在室温下已有明显非谐贡献。

### 5.3 二氧化锰 MnO₂

- **晶体密度**：β-MnO₂ 金红石型晶胞（a=4.4008 Å，c=2.8745 Å，Z=2）X 射线密度 5186.25 kg/m³，高于实测体积密度 5026 kg/m³ **3.19%**。原因是 MnO₂ 显著非化学计量（氧缺位）、多晶孔隙与晶界，使宏观密度低于理想晶胞密度。
- **热分解温度**：4MnO₂(s) → 2Mn₂O₃(s) + O₂(g) 的 ΔrH°=162.0 kJ/mol、ΔrS°=213.75 J/(mol·K)，一阶热力学平衡温度 **757.9 K**，比实测分解温度 808 K（535 °C）低 **6.20%**。偏差来自忽略 ΔCp(T) 与氧分压（实验条件 pO₂ 影响平衡），以及分解反应的动力学滞后。
- **标准摩尔热容**：Dulong-Petit 9R = 74.83 J/(mol·K)，比实测 54.1 J/(mol·K) 高 **38.32%**。过渡金属 d 电子与强 Mn–O 共价性使晶格振动在 298 K 远未达经典高温极限，因此经典 Dulong-Petit 不适用于此类氧化物。
- **氧化态**：按 O = −2 与电中性求得 Mn 形式氧化态 **+4**，与 IUPAC 命名 manganese(IV) oxide 完全一致。

---

## 6. 验证过程中发现并修复的库内问题

| 序号 | 问题 | 处理 |
|---|---|---|
| 1 | `Formula.molar_mass` 返回 g/mol，而 `core.units.to_si_value` 的单位表未覆盖 `kg/mol`/`g/mol` 换算，直接作为 SI 输入会导致 1000 倍误差 | 在 `substance_validation._molar_mass_kg` 中显式除以 1000 转换为 kg/mol；后续版本宜扩展单位表 |
| 2 | `thermal_decomposition_temperature` 原先只校验 ΔrS > 0，对 ΔrH < 0 的输入会返回负温度 | 增加 ΔrH > 0 校验，新增异常用例 |
| 3 | `thermo.reaction_thermochemistry` 在强放热反应（如乙醇燃烧 ΔG ≈ −1325 kJ/mol，K 远超 e^700）时抛出 `ConvergenceError`，无法直接取得 ΔrH/ΔrS | 新增 `materials.reaction_enthalpy_entropy`，仅计算焓熵而不计算平衡常数，兼顾大 ΔG 场景 |

---

## 7. 改进建议

1. 为无水乙醇引入**分段或 Wagner 蒸气压方程**与 NIST 分段 Antoine 系数，将蒸气压 MAPE 降至 0.5% 以内。
2. 为常见液体建立**物质特定的 Rackett Z_RA 参数表**（乙醇约 0.254），替代统一经验取值。
3. 用 **Vogel-Fulcher-Tammann (VFT)** 替代 Arrhenius 黏度式，改善中温区拟合。
4. 晶格能采用 **Born-Haber 循环**或含色散修正的 Kapustinskii 方程，并允许按离子电子构型选择 Born 指数。
5. MnO₂ 分解温度引入 **ΔCp(T) 积分与氧分压项**（Ellingham 图模型），并明确区分热力学分解与实验起始分解温度。

---

## 8. 复现与 API 示例

```bash
cd pylab-science
pytest -q                              # 163 passed
python ../examples/substance_validation.py  # 生成图版、CSV 明细与 JSON 报告
```

```python
import pylab_science as pl

v = pl.research.substance_validation
report = v.validate_all(tolerance=2.0)
print(report.summary_table())
for conclusion in report.conclusions:
    print("-", conclusion)

# 单物质验证与单点预测
kcl = v.validate_substance("kcl")
print(kcl["crystal_density"].mape)
print(v.calculate("kcl_solubility", 298.15))  # 25 °C 溶解度 g/100g H2O
```

通用材料模型可独立调用：

```python
from pylab.research import materials as mat
print(mat.crystal_density(0.074551, 629.2e-12, Z=4.0))  # KCl 晶体密度 kg/m^3
print(mat.born_lande_lattice_energy(1, 1, 314.6e-12) / 1000.0)  # kJ/mol
```

### 产物清单

- `outputs/substance_validation_panel.png`：2×4 模型-实测对比图版
- `outputs/substance_validation_errors.png`：17 组指标误差汇总图（对数坐标）
- `outputs/substance_validation_summary.csv`：17 组误差摘要
- `outputs/substance_validation_details.csv`：50 个参考点逐点明细
- `outputs/substance_validation_report.json`：完整结构化验证报告
