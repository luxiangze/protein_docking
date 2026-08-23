# 中华按蚊活性化合物筛选模型方案 v2.1

## 文档信息

| 项目 | 内容 |
| --- | --- |
| 版本 | v2.1 · 2026-05（新增 SAP1 / SAP2 靶标） |
| 目标 | 面向中华按蚊（*Anopheles sinensis*）建立"数据—靶标—模型—实验"闭环筛选平台，把 10⁴–10⁶ 化合物库压缩到 50–100 个最值得湿实验验证的候选。 |
| 定位 | 模型不替代实验，而是降低试错成本，并通过 active learning 把湿实验数据回填模型、持续迭代。 |

## 摘要

- **第一阶段**：聚焦驱避剂 MVP，以中华按蚊 **OBP1 + SAP1 + SAP2** 为联合靶标；跨蚊种迁移学习作为冷启动，输出 50–100 个候选做 Y-tube + arm-in-cage 验证。
- **第二阶段**：扩展到 OBP4、ORco、关键 OR；同步建立杀虫靶标层（AChE、VGSC、GABA、nAChR）。
- **核心原则**：不同终点（ED50 / MED / LC50 / repellency%）必须分开建模；docking score 不能直接当活性；多任务输出 + 不确定性 + active learning。
- **现成资源**：`data/interim/receptors/Asi_obp1_qmean_in_B-factor.pdb`、`obp1_pocket2.sdf`、`references` 中冈比亚按蚊 / 伊蚊系列数据。

## 目录

1. [总体思路与平台架构](#1-总体思路与平台架构)
2. [数据层：文献与数据库抽取](#2-数据层文献与数据库抽取)
3. [靶标层 + 化合物来源策略](#3-靶标层--化合物来源策略)
4. [模型层：多模型集成](#4-模型层多模型集成)
5. [实验闭环与 active learning](#5-实验闭环与-active-learning)
6. [多任务输出与决策矩阵](#6-多任务输出与决策矩阵)
7. [落地路线与里程碑](#7-落地路线与里程碑)
8. [KPI 与数据质量门控](#8-kpi-与数据质量门控)
9. [风险与回退方案](#9-风险与回退方案)
10. [立即可执行的下一步](#10-立即可执行的下一步)
11. [附录：常用工具速查](#附录常用工具速查)
12. [修订记录](#修订记录)

---

## 1. 总体思路与平台架构

平台沿**数据抽取 → 结构筛选 → 多模型打分 → 候选选择 → 实验回填**路径推进。

```mermaid
flowchart LR
    A["文献 & 数据库<br/>ChEMBL / PubChem"] --> B["化合物 / 活性<br/>标准化"]
    B --> C["靶标层 docking +<br/>MD / MMGBSA"]
    C --> D["多模型 ensemble<br/>QSAR + GNN + 药效团"]
    D --> E["50–100 候选<br/>多样性 + 高分"]
    E --> F["中华按蚊湿实验<br/>Y-tube / AIC / LC50"]
    F --> G["数据回填 + 模型校准"]
    G -->|active learning| D
```

> **为什么跨蚊种冷启动**
>
> references 中直接针对中华按蚊的高质量活性数据 < 100 条，但冈比亚按蚊（*An. gambiae*）、埃及伊蚊（*Ae. aegypti*）、白纹伊蚊（*Ae. albopictus*）合计达 10³–10⁴ 条。第一阶段把它们作为迁移学习的源域，中华按蚊作为目标域。

## 2. 数据层：文献与数据库抽取

### 2.1 化合物表 `compounds.csv`

| 字段 | 说明 | 示例 |
| --- | --- | --- |
| compound_id | 内部唯一编号 | CMP000001 |
| name | 化合物名称 | DEET / citronellal / carvacrol |
| smiles | RDKit canonical SMILES | `CCN(CC)C(=O)c1cccc(C)c1` |
| inchikey | 去重标识，2D 层取前 14 字符 | MMOXZBCLCQITDF-UHFFFAOYSA-N |
| source | 来源 | literature / ZINC / PubChem / essential_oil |
| purchasable | 是否可购买 | yes / no |
| cas | CAS 号 | 134-62-3 |
| notes | 异构体 / 盐型 / 混合物等 | — |

**标准化规则**：SMILES 先用 RDKit `MolStandardize` 去盐、中性化、tautomer 标准化，再生成 InChIKey；同义名归一化到首选名。

### 2.2 生物活性表 `bioassays.csv`

| 字段 | 说明 | 示例 |
| --- | --- | --- |
| compound_id | 关联化合物表 | CMP000001 |
| species | 蚊种 | *An. sinensis / An. gambiae / Ae. aegypti* |
| strain | 品系 / 抗性背景 | susceptible / field |
| stage | 发育阶段 | larva / adult |
| sex | 性别 | female / male / mixed |
| assay_type | 实验方法 | Y-tube / arm-in-cage / warm-body / larval LC50 |
| endpoint | 活性终点 | ED50 / ED95 / MED / LC50 / repellency% |
| value / unit | 数值与单位 | 4.02 / nmol·cm⁻² |
| exposure_time / dose / solvent | 实验条件 | 15 min / 20 nmol·cm⁻² / ethanol |
| positive_control / target | 对照与靶标 | DEET / OBP1 / SAP2 / AChE |
| reference / confidence | 文献来源与可信度 | DOI / high·medium·low |

> **关键原则**
>
> 不同终点不能合并为同一标签。**ED50/ED95**（达到 50/95% 驱避剂量）、**MED**（最小有效剂量）、**LC50/LC90**（致死浓度）、**repellency%**（特定条件驱避百分比）——口径不同，不可跨条件混合训练。

### 2.3 数据质量门控

| 门控 | 规则 | 处理 |
| --- | --- | --- |
| 结构合法 | RDKit 能解析、原子数 ≤ 100、分子量 50–800 | 不通过：reject |
| 终点合法 | endpoint 在白名单、unit 归一化 | 不通过：`confidence=low` |
| 来源可信 | 同行评议期刊 / 公开数据库 | 二手转述：`confidence=medium` |

**起手数据集**：从 references 抽 100–300 条高质量样本（DEET、picaridin、IR3535、citronellal、linalool、geraniol、carvacrol、cumin alcohol、nepetalactone、cinnamate 系列）跑通 pipeline 再扩量。

## 3. 靶标层 + 化合物来源策略

### 3.1 第一阶段：中华按蚊驱避剂三联靶标

结合 references，第一阶段驱避剂筛选建议同时构建三个互补靶标，形成证据三角：

| 靶标 | 定位 | 结构来源 | 覆盖化合物类 | 优先级 |
| --- | --- | --- | --- | --- |
| **AsiOBP1** | 体液中气味结合蛋白，经典驱避剂靶标 | 已有同源模型 `data/interim/receptors/Asi_obp1_qmean_in_B-factor.pdb`（模板 AgamOBP1-Icaridin） | DEET、picaridin、IR3535、nepetalactone | 高 |
| **AsiSAP1**（新增） | 感觉附肢（触角 / 喙 / 跗节）表达的 SAP 家族成员，参与气味分子在外周的捕获 | 同源建模：AlphaFold2 / ESMFold；模板可用 AgamSAP1 或 AaegOBP22 同家族 | 较亲水驱避剂、酰胺类（DEET 类） | 高 |
| **AsiSAP2**（新增） | SAP 家族另一关键成员，文献中 AgamSAP2 已被多次报道结合 DEET、IR3535 与多种萜类 | 同源建模：以 AgamSAP2 或 CquiOBP1 为模板 | DEET、IR3535、citronellal、carvacrol、萜类 | 高 |

> **为什么把 SAP1 / SAP2 与 OBP1 并列**
>
> - **表达位置互补**：OBP1 主要在触角淋巴液；SAP1 / SAP2 富集在感觉附肢，直接面对外界化学信号。驱避剂在被嗅觉受体感知前必先穿过这一层。
> - **结合谱互补**：AgamSAP2 文献已显示对 DEET、IR3535 等合成驱避剂有 μM 级亲和；OBP1 对 picaridin / icaridin 一类亲和强。两者合用能减少 OBP1 单靶标的偏差。
> - **跨蚊种保守性**：SAP1 / SAP2 在按蚊属内序列保守度较高，AgamSAP2 → AsiSAP2 同源建模可信度通常高于 OR 类。
> - **降低 docking 假阳性**：三靶标共识打分（consensus score）可显著提升候选可靠性。

#### 结构准备清单：AsiSAP1 / AsiSAP2

| 步骤 | 工具 | 输出 / 质控指标 |
| --- | --- | --- |
| 序列获取 | NCBI / VectorBase（*An. sinensis* SAP1/SAP2 ortholog） | FASTA + 跨物种比对 |
| 同源建模 | AlphaFold2 / ColabFold / ESMFold；或 MODELLER + AgamSAP2 模板 | pLDDT > 70 的核心域 |
| 结构质控 | QMEAN / MolProbity / PROCHECK | Ramachandran 合格区 > 90% |
| 口袋识别 | fpocket / SiteMap / P2Rank | 口袋编号、体积、可药性评分 |
| 受体准备 | PDBFixer + AutoDock Tools / Meeko | `AsiSAP1.pdbqt` / `AsiSAP2.pdbqt` |
| 探针 docking 验证 | Vina：DEET / picaridin / IR3535 / citronellal 4 个探针 | 合理 pose + key residue 接触 |

### 3.2 化合物来源策略：两层 + 分阶段

三靶标 docking 的输入化合物 **不是二选一**，而是分两层、按阶段推进。文件夹内现有的 `obp1_pocket2.sdf` 与 references 抽取的化合物属于第一层；ZINC / PubChem 等外部库属于第二层，在第一层 pipeline 跑通之后再放大。

| 层级 | 来源 | 规模 | 用途 | 阶段 |
| --- | --- | --- | --- | --- |
| **第一层：核心 benchmark 库** | references 文献抽取 + 项目内 `obp1_pocket2.sdf` + 已知驱避剂模板 | 100–300 | 验证 pipeline、校准 docking 参数、提供阳性 / 阴性对照、训练冷启动模型 | 阶段 1（W4–W8） |
| **第二层：扩展虚筛库** | COCONUT / SuperNatural / ZINC22 in-stock / PubChem BioAssay / ChEMBL | 10⁴–10⁶ | 大规模发现新候选骨架 | 阶段 1 末 → 阶段 2 |

> **为什么不能跳过第一层直接上 ZINC / PubChem**
>
> 1. **没有 ground truth 就无法验证 pipeline**：DEET、picaridin、IR3535、citronellal、carvacrol 这些已知靶标命中 + 有湿实验数据的化合物，必须先在三靶标 docking 中"打中"——pose 合理、关键残基接触正确、打分排序与文献活性相关——才证明流程没问题。
> 2. **冷启动训练数据不足**：直接虚筛 10⁶ 数据库，没有标签去训练判别力，结果不可解释。
> 3. **算力浪费**：先用 100–300 化合物调好参数（盒大小、exhaustiveness、口袋选择、三靶标共识权重），再放大到百万级，能省 10×–100× 算力。

#### 第二层扩展虚筛库（按驱避剂适配度排序）

| 库 | 规模 | 特点 | 适用度 |
| --- | --- | --- | --- |
| COCONUT | ~70 万 | 天然产物（精油、萜类、生物碱），与驱避剂候选最贴近 | 高 |
| SuperNatural 3 | ~50 万 | 天然产物 + 商业可获取 | 高 |
| ZINC22 / ZINC15 in-stock | ~10⁷ 可购买子集 | 可立刻买到，便于后续湿实验 | 高 |
| ZINC fragments | ~10⁵ | MW 100–250，挥发性范围契合驱避剂 | 中高 |
| PubChem BioAssay 子集 | 视过滤而定 | 已有部分活性标签，可做半监督 | 中 |
| DrugBank / ChEMBL | ~10⁴ | 药物分子，多数 MW/logP 不符驱避剂；但可服务于杀虫靶标 | 低（驱避）/ 中（杀虫） |

#### 第二层 docking 前的瘦身过滤（先过筛再 docking）

直接对百万级库 docking 不现实，建议先做轻量级过滤，把规模压到 10⁴–10⁵ 量级再进 docking：

```mermaid
flowchart TD
    A["原始库<br/>10⁶"] --> B["物化过滤<br/>MW 100–350 · logP 1.5–5 · TPSA 10–80<br/>约 30%"]
    B --> C["挥发性过滤<br/>vapor pressure 10⁻⁵–10⁻¹ mmHg · bp 150–280 ℃<br/>约 10–20%"]
    C --> D["结构清洗<br/>去 PAINS · 去 reactive groups · 去重复<br/>约 95%"]
    D --> E["相似性粗筛<br/>Tanimoto > 0.3 vs 驱避剂模板（Morgan FP）<br/>约 5–15%"]
    E --> F["~5×10⁴ 化合物<br/>进入 OBP1 / SAP1 / SAP2 三靶标 docking"]
```

> **阶段化推进顺序**
>
> 1. **W4–W5（第一层）**：100–300 已知化合物 × 三靶标 docking → 验证 pose、关键残基、共识打分 → 与文献活性相关性检查（Spearman ρ）。
> 2. **W5–W6（参数固化）**：基于第一层结果固定 Vina 盒大小、exhaustiveness、共识权重、相似性阈值。
> 3. **W6–W7（第二层瘦身）**：拉取 COCONUT + ZINC in-stock + SuperNatural → 物化 / 挥发性 / PAINS / Tanimoto 过滤 → ~5×10⁴ 子集。
> 4. **W7–W8（第二层 docking）**：子集 × 三靶标批量 docking → consensus score 排序 → 进入 Ensemble 模型层。

### 3.3 OBP1 / SAP 三靶标 docking 流水线

| 步骤 | 工具 | 输出 |
| --- | --- | --- |
| 同源建模 / 结构修补 | AlphaFold2 / PDBFixer / Schrödinger Prep | 加氢、补 loop、去水 |
| 口袋识别 | fpocket / SiteMap / P2Rank | 口袋质心 + 体积 + 可药性 |
| 受体准备 | AutoDock Tools / Meeko | `.pdbqt` / `.maegz` |
| Docking | AutoDock Vina / Smina / Glide SP/XP / GNINA | docking score + pose |
| 后处理 | PLIP / ProLIF | 关键残基接触、氢键、π-stacking |
| MD 复检 | GROMACS / OpenMM / AMBER | 100–500 ns RMSD/RMSF、MM/GBSA |

**Vina 起手参数（参考）**：`exhaustiveness=16`、`num_modes=20`、`energy_range=4`，盒中心覆盖口袋质心 ±12 Å。

### 3.4 第二阶段：OBP4、ORco、关键 OR

| 靶标 | 作用 | 优先级 | 备注 |
| --- | --- | --- | --- |
| OBP4 | 香茅醛、部分挥发物感知 / 转运 | 高 | AgamOBP4 X-ray 可作模板 |
| ORco | 广谱嗅觉共受体，拮抗剂跨蚊种 | 高 | cryo-EM 结构已发表 |
| 关键 OR | 宿主气味识别（indole、1-octen-3-ol、2-methylphenol） | 中高 | 需异源表达验证 |
| OBP7 等 | 精油成分、空间驱避 | 中 | 数据较少 |

### 3.5 杀虫靶标扩展

| 靶标 / 机制 | 关联活性 | 推荐结构来源 |
| --- | --- | --- |
| acetylcholinesterase (AChE) | 有机磷 / 氨基甲酸酯 | AlphaFold / PDB 同源 |
| voltage-gated sodium channel (VGSC) | 拟除虫菊酯击倒 | cryo-EM（昆虫直系同源） |
| GABA receptor / Rdl | 神经毒性杀虫 | PDB / 同源建模 |
| nicotinic AChR (nAChR) | 新烟碱类 | cryo-EM |
| mitochondrial complex I/III | 呼吸链抑制 | 同源建模 |
| GST / P450 / esterase | 解毒代谢 / 抗性 | 数据库 + 同源 |

> **结论**
>
> 驱避剂筛选：**OBP1 + SAP1 + SAP2 三靶标共识打分**起步；杀虫筛选独立建靶标层。

## 4. 模型层：多模型集成

**核心理念**：不追求单一"大一统分数"，而是多模型出多维证据，再用规则或学习的元模型合成排序。

### 4.1 分子结构模型

| 类型 | 代表方法 | 推荐场景 | 工具 |
| --- | --- | --- | --- |
| 预训练 Transformer | ChemBERTa / MolFormer / Uni-Mol | 冷启动 embedding | HuggingFace / Uni-Mol |
| GNN | MPNN / D-MPNN / AttentiveFP | 中小规模监督任务 | Chemprop / DGL-LifeSci |
| 传统 QSAR | RDKit descriptors + Morgan/MACCS + XGBoost/RF | 数据 < 1k 的稳健基线 | scikit-learn / XGBoost |
| 多任务 / 迁移 | DeepPurpose / Chemprop multi-task | 跨蚊种、跨终点共享表征 | Chemprop |

**冷启动建议**：先用 Chemprop D-MPNN 在 ChEMBL + 跨蚊种数据多任务预训练；再用中华按蚊小样本做 fine-tune 或线性 probe；scaffold split 5-fold CV，禁止 random split。

#### Chemprop 超参起手

```yaml
chemprop:
  hidden_size: 300
  depth: 3
  dropout: 0.1
  ffn_num_layers: 2
  batch_size: 50
  init_lr: 1e-4
  max_lr: 1e-3
  final_lr: 1e-4
  epochs: 50
  ensemble_size: 5
  features_generator: [rdkit_2d_normalized]
  split_type: scaffold_balanced
```

### 4.2 Docking 与结构特征

每个候选 × 每个靶标（OBP1 / SAP1 / SAP2 / OBP4 / ORco …）× 多 pose，建议输出：

| 特征 | 说明 |
| --- | --- |
| docking_score | Vina / Glide / GNINA 打分 |
| pose_cluster | RMSD 1.5 Å 聚类后的代表 pose |
| key_residue_contacts | OBP1（Trp114 / Phe123 / Leu76）、SAP2（疏水核心残基）等 |
| hbond_count / hydrophobic / π-stacking | PLIP 输出 |
| ligand_efficiency | -ΔG / heavy_atom_count |
| MD_rmsd_mean | 100 ns MD 配体 RMSD 均值 |
| MM_GBSA_dG | 结合自由能（可选） |
| **consensus_score** | OBP1+SAP1+SAP2 共识打分（rank-aggregation 或 Borda count） |

> **重要提醒**
>
> Docking score 与行为活性不是线性关系。references 中多次出现"结合强但 Y-tube 无响应"。务必把 docking、关键残基、姿态稳定性、挥发性、实验条件 **作为联合特征** 喂入下游 ML，而非单独排序。三靶标共识打分能显著降低单靶标假阳性。

### 4.3 药效团与指纹相似性

驱避剂模板库：DEET、picaridin、IR3535、EBAAP；citronellal、linalool、geraniol、α-pinene、limonene；carvacrol、thymol、eugenol；nepetalactone、cumin alcohol、methyl jasmonate；ethyl / butyl cinnamate、thymyl isovalerate。

| 度量 | 工具 | 用途 |
| --- | --- | --- |
| Morgan FP Tanimoto | RDKit | 2D 结构相似 |
| MACCS keys | RDKit | 子结构覆盖 |
| Murcko scaffold | RDKit | 骨架级相似 |
| ROCS 3D shape | OpenEye / obshape | 形状匹配 |
| 药效团 fit | Pharmer / RDKit Pharm2D | 关键官能团排列 |
| ESP electrostatic | OpenEye EON / Psi4 | 静电相似 |

### 4.4 ADMET 与挥发性过滤

| 特征 | 工具 | 驱避（参考） | 杀虫（参考） |
| --- | --- | --- | --- |
| MW | RDKit | 100–350 | 150–500 |
| logP | RDKit / XLOGP3 | 1.5–5 | 2–6 |
| TPSA | RDKit | 10–80 | < 140 |
| vapor pressure (25 °C) | EPI Suite / OPERA | 10⁻⁵–10⁻¹ mmHg | 不强制 |
| boiling point | EPI Suite | 150–280 °C | 不强制 |
| logS | ESOL / OPERA | > -5 | > -6 |
| skin sensitization | ProTox / admetSAR | 低风险 | — |
| 急性 LD50 | ProTox / TEST | 哺乳类 > 2000 mg/kg | 哺乳类 > 300 mg/kg |
| 鱼 / 蜂毒性 | OPERA / ECOSAR | LC50 > 1 mg/L | LC50 > 0.1 mg/L |
| 生物降解 | EPI Suite | readily | 可控 |

### 4.5 Ensemble 排名

| 输出列 | 来源 | 范围 |
| --- | --- | --- |
| contact_repellent_score | 接触驱避模型集成 | 0–1 |
| spatial_repellent_score | 空间驱避模型集成 | 0–1 |
| obp_sap_consensus | OBP1+SAP1+SAP2 共识打分 | 0–1 |
| larvicidal_score / adulticidal_score | 杀虫模型集成 | 0–1 |
| human_safety_score | ADMET 安全集成 | 0–1 |
| environmental_risk_score | 生态毒性集成 | 0–1（越低越好） |
| uncertainty | ensemble 方差 / Bayesian | 0–1 |
| recommended_assay | 决策表 | 枚举 |

#### 决策表（伪代码）

```python
def recommend_assay(row):
    if row.obp_sap_consensus > 0.7 and row.vapor_pressure_ok and row.safety_high:
        return "Y_tube_then_AIC"
    if row.contact_repellent_score > 0.7 and row.skin_risk_low:
        return "arm_in_cage_or_warm_body"
    if row.larvicidal_score > 0.6 and row.solubility_ok:
        return "larval_LC50_24_48h"
    if row.adulticidal_score > 0.6:
        return "adult_KT50_mortality"
    if row.activity_high and row.safety_risk_high:
        return "defer_or_invitro_only"
    return "hold"
```

## 5. 实验闭环与 active learning

### 5.1 候选选择策略（每轮 50–100）

| 类型 | 比例 | 目的 |
| --- | --- | --- |
| Top-N 高分候选 | 25–40 | 验证模型推荐能力 |
| 结构多样候选（MaxMin / Butina） | 15–25 | 避免骨架塌缩 |
| 高不确定性候选 | 10–20 | 主动学习边界 |
| 阳性对照 | 5–10 | DEET / picaridin / citronellal |
| 阴性 / 弱活性对照 | 5–10 | 校准假阳性 |

### 5.2 推荐实验矩阵

| 实验 | 适用问题 | 主要输出 | 时长 |
| --- | --- | --- | --- |
| Y-tube olfactometer | 空间趋避 | choice index, repellency% | 1–2 d |
| arm-in-cage | 接触驱避 / 防叮咬 | landing/probing rate, ED50/ED95 | 半日 / 化合物 |
| warm-body assay | 模拟体温 + CO₂ | repellency index | 半日 / 化合物 |
| GC-EAG | 触角感知 | EAG response | 1 d / 化合物 |
| **OBP / SAP fluorescence binding** | 体外结合验证（含 SAP1 / SAP2） | Ki / Kd / IC50 | 1 d |
| ORco / OR cell assay | 受体功能 | EC50 / IC50 / inhibition% | 2–3 d |
| larval bioassay | 幼虫毒杀 | LC50 / LC90 | 24–48 h |
| adult mortality / knockdown | 成虫杀虫 | KT50, mortality% | 24 h |

**第一阶段聚焦**：Y-tube → arm-in-cage → SAP1/SAP2/OBP1 重组蛋白荧光结合（验证靶标命中机制）→ 幼虫 LC50（若同步筛杀虫）。

### 5.3 Active learning 循环

```mermaid
flowchart LR
    R0["第 0 轮<br/>跨蚊种迁移 + OBP1 / SAP1 / SAP2 共识 docking<br/>推荐 50–100 候选"]
    R1["第 1 轮<br/>中华按蚊湿实验<br/>回填活性 + 失败样本，校准模型"]
    R2["第 2 轮<br/>高分 + 高不确定性 + 多样性混合采样<br/>再测 50–100"]
    R3["第 3 轮<br/>形成中华按蚊专属预测模型<br/>进入大规模虚拟筛选"]

    R0 --> R1 --> R2 --> R3
```

**回填要点**：阴性结果同样重要；失败样本（结构相似但无活性）是模型最需要学的信号。每轮做一次 SHAP / attention 解释，看模型为什么打错。

## 6. 多任务输出与决策矩阵

| 任务 | 主要机制 | 推荐标签 |
| --- | --- | --- |
| 接触驱避 | 减少落蚊 / 叮咬 | MED, ED50, ED95, landing inhibition |
| 空间驱避 | 远距离气味场干扰 | Y-tube choice, spatial repellency index |
| 幼虫毒杀 | 幼虫死亡 | LC50, LC90, 24/48 h mortality |
| 成虫杀虫 | 击倒 / 死亡 | KT50, mortality, knockdown rate |
| 人用安全 | 皮肤 / 吸入 / 急性 | sensitization, irritation, LD50 |
| 环境风险 | 非靶标 / 持久性 | fish/bee tox, biodegradation |

#### 多目标优化目标函数

`priority` 由以下加权项组成：

| 项 | 方向 | 含义 |
| --- | --- | --- |
| `w1 · repellent/insecticidal_activity` | + | 驱避 / 杀虫活性 |
| `w2 · target_evidence` | + | 靶标证据：OBP1 + SAP1 + SAP2 + ORco + AChE + VGSC 等 |
| `w3 · physchem_fit` | + | 理化适配度：volatility、logP、MW |
| `w4 · human_safety` | + | 人用安全性 |
| `w5 · environmental_risk` | - | 环境风险 |
| `w6 · availability` | + | 可购买性 / 可合成性 |
| `w7 · model_uncertainty` | - | 模型不确定性 |

权重 `w` 在第 0 轮先用专家判断，第 1 轮后用实验数据回归校准。

## 7. 落地路线与里程碑

### 阶段 1：驱避剂 MVP（M1–M3）

| 周次 | 里程碑 | 交付物 |
| --- | --- | --- |
| W1–W2 | references 数据抽取 | `compounds.csv`（≥ 200）、`bioassays.csv`（≥ 500） |
| W2–W3 | **AsiSAP1 / AsiSAP2 同源建模 + 质控** | 两个 .pdb + QMEAN / Ramachandran 报告 |
| W3 | OBP1 / SAP1 / SAP2 结构准备 | 三个 `.pdbqt` + 口袋报告 |
| W4–W5 | 第一层 benchmark（100–300 已知化合物）× 三靶标 docking + 后处理 | docking 总表 + PLIP 接触矩阵 + 与文献活性 Spearman ρ |
| W5–W6 | 固化 docking 参数与共识权重；拉取 COCONUT / ZINC in-stock / SuperNatural 并瘦身过滤 | ~5×10⁴ 第二层子集 + 过滤报告 |
| W6 | QSAR / Chemprop 基线训练 | scaffold-CV 报告 + ensemble 模型 |
| W7 | 第二层子集 × 三靶标 docking + ADMET / 挥发性筛 | 完整特征表 + consensus score 排序 |
| W8 | Ensemble 排序 + 候选 50 | `candidates_round1.csv` |
| W9–W12 | Y-tube + AIC + SAP1/SAP2/OBP1 荧光结合 | 回填活性 + 结合 Ki/Kd |

**人力**：计算建模 1 人 · 结构生物学 0.5 人 · 湿实验 1–2 人；3 个月跑完第一轮。

### 阶段 2：实验校准（M4–M6）

回填实验数据 → 多任务校准 → 加入 OBP4 / ORco → 第二轮 50–100 候选。

### 阶段 3：杀虫方向扩展（M6–M9）

整理 LC50 / KT50 数据 → 加入 AChE / VGSC / GABA / nAChR → larvicidal & adulticidal score → 环境毒性筛选。

### 阶段 4：稳态筛选平台（M9 起）

候选库自动导入 → 自动特征 + docking + ADMET + 相似性 → 多任务排名 + 推荐实验 → 实验数据自动回填 → 每轮自动更新模型与策略。

## 8. KPI 与数据质量门控

| 维度 | 指标 | 目标值（参考） |
| --- | --- | --- |
| 数据规模 | bioassays 标准化条目 | 阶段 1 末 ≥ 1000 |
| 数据质量 | `confidence=high` 占比 | ≥ 60% |
| 模型性能 | 跨蚊种 scaffold-CV ROC-AUC | ≥ 0.75 |
| 模型性能 | 中华按蚊 fine-tune R² | ≥ 0.5（第 1 轮） |
| 结构质控 | SAP1 / SAP2 同源模型 pLDDT | 核心域 > 70 |
| 候选命中率 | 湿实验确认活性 / 推荐总数 | ≥ 20%（R1）/ ≥ 35%（R2） |
| 三靶标一致性 | OBP1 / SAP1 / SAP2 共识 Top-50 重叠率 | 30–60%（过高过低都需排查） |
| 结构多样性 | Top-50 候选 Murcko scaffold 数 | ≥ 15 |
| 安全性 | 候选 ADMET 红旗比例 | ≤ 20% |

## 9. 风险与回退方案

| 风险 | 触发信号 | 回退方案 |
| --- | --- | --- |
| 中华按蚊数据不足 | R2 命中率 < 15% | 长期保持跨蚊种迁移，把中华按蚊作 fine-tune；扩展冈比亚按蚊湿实验 |
| OBP1 单靶标脱节 | docking 高分但 Y-tube 无响应 > 50% | 降低 OBP1 权重，**加重 SAP1 / SAP2 + OBP4 + ORco 证据**；引入 MD + MM/GBSA |
| SAP1 / SAP2 同源模型质量差 | 核心域 pLDDT < 60 或关键残基不合理 | 用 ColabFold-Multimer 重做；或以 AgamSAP2 X-ray / cryo-EM 为靶标，结合姿态投影回中华按蚊 |
| 三靶标共识冲突 | OBP1 / SAP1 / SAP2 Top-50 重叠率 < 10% | 检查是否化合物理化空间偏置；引入 rank-aggregation 或加权策略 |
| 实验吞吐瓶颈 | 每轮湿实验 > 3 个月 | Y-tube 高通量筛 → 漏斗式只让前 20 进 AIC；幼虫 LC50 用 96 孔板 |
| 过拟合到精油 / 萜类 | scaffold-CV 训练高、验证低 | 强制 scaffold split；补合成驱避剂训练数据；做 chemotype 平衡采样 |
| 候选不可获取 | Top-50 可购买 < 30% | `purchasable` 作为硬约束或正权重；提前对接合成资源 |
| ADMET 假阳性 | 多模型红旗但文献安全 | 集成 + uncertainty，不一票否决；标 `confidence=low` |

## 10. 立即可执行的下一步

1. **结构起点**：以 `data/interim/receptors/Asi_obp1_qmean_in_B-factor.pdb` 为 OBP1 受体；PDBFixer 补氢、QMEAN 复测。
2. **SAP1 / SAP2 建模**（本周新增）：
    - 从 NCBI / VectorBase 取 *An. sinensis* SAP1 / SAP2 序列。
    - 用 ColabFold（AlphaFold2）或 ESMFold 跑同源建模，再用 MODELLER + AgamSAP2 模板做精修。
    - QMEAN / MolProbity 质控；fpocket 找口袋。
    - 用 DEET / picaridin / IR3535 / citronellal 做 4 个探针 docking，验证 pose 合理性。
3. **格式模板**：参考 `obp1_pocket2.sdf`，确定 ligand 准备 / 输出 schema。
4. **首批化合物清单（≥ 100）**：DEET / picaridin / IR3535 / EBAAP；citronellal / linalool / geraniol / α-pinene / limonene / myrcene；carvacrol / thymol / eugenol / cumin alcohol；nepetalactone / methyl jasmonate；ethyl・butyl cinnamate / thymyl isovalerate；ZINC15 子集 + 商业可获取天然产物库。
5. **第一层小规模 benchmark**：100–300 化合物（references 抽取 + `obp1_pocket2.sdf` + 已知驱避剂模板）先跑完整 pipeline（含三靶标共识打分），验证数据流、docking、模型、排序、ADMET 都通；用文献活性做 Spearman ρ 一致性检查。
6. **第二层扩展虚筛准备**：
    - 账号 / 下载：COCONUT、SuperNatural 3、ZINC22 in-stock 子集（按 MW/logP 切片下载，省带宽）。
    - 瘦身过滤脚本：MW / logP / TPSA → 挥发性 → PAINS / reactive groups 去除 → Tanimoto 粗筛，目标产出 ~5×10⁴ 子集。
    - 批量 docking 调度：Vina + GNU parallel / SLURM；预估 ~5×10⁴ × 3 靶标 ≈ 1.5×10⁵ 任务，单 CPU 核 ~10 s/任务，约 400 核·小时。
7. **放大虚筛（阶段 2 起）**：第一轮湿实验回填后，把第二层规模继续扩到 10⁵–10⁶（加 PubChem BioAssay、ZINC 全库），并启用 active learning 选样。

> **推进顺序（风险最低）**
>
> OBP1 + SAP1 + SAP2 三靶标驱避剂闭环 → 加 OBP4 / ORco → 加杀虫靶标 → 多任务平台稳态化。

## 附录：常用工具速查

| 用途 | 工具 |
| --- | --- |
| 结构建模 / 准备 | AlphaFold2 / ColabFold / ESMFold / MODELLER / PDBFixer / Schrödinger Protein Prep |
| 口袋识别 | fpocket / SiteMap / P2Rank |
| Docking | AutoDock Vina / Smina / GNINA / Glide |
| 后处理 | PLIP / ProLIF / PyMOL |
| MD | GROMACS / OpenMM / AMBER；MDAnalysis |
| ML | RDKit / Chemprop / DeepPurpose / Uni-Mol / scikit-learn / XGBoost |
| ADMET | admet_ai / ADMETlab 3.0 / ProTox / EPI Suite / OPERA |
| 可视化与报表 | DataMol / Mols2Grid / Pandas + Plotly |

---

## 修订记录

- 本文件由 `screening_model_plan.md` 演化而来。
- **v2.1**：HTML 渲染、目录侧边栏、AsiSAP1 / AsiSAP2 加入第一阶段靶标层、三靶标共识打分、KPI 与风险表纳入 SAP 相关项。
- **v2.2**：新增 3.2 化合物来源策略（两层 + 分阶段），章节顺延至 3.5；阶段 1 里程碑细化第一层 benchmark / 第二层瘦身 / 第二层 docking 三步；第 10 节加入扩展虚筛的下载、过滤、批量调度准备项。
