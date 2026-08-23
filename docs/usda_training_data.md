# USDA 历史驱避数据训练表

由三个历史 USDA/King CSV 可复现构建。原始文件只读，未生成任何 train、validation、test 或 split 列。

## 目录约定

| 内容 | 路径 |
| --- | --- |
| Dryad 原始 King CSV（只读） | `data/external/usda_dryad/` |
| 构建出的训练表 / splits / 审计表 | `data/processed/training/` |
| PubChem 解析缓存 | `data/interim/training/pubchem_resolution_cache.jsonl` |
| 构建脚本 | `protein_docking/modeling/build_training_data.py`、`split_dataset.py` |
| 历史 Mac arm64 pixi 锁 | `data/processed/training/builder_env/`（不要在本机 Linux pixi 上安装） |

## 主要输出

- `data/processed/training/usda_repellency_core_training.csv`: 高置信单一结构核心训练表，共 3,251 个连接结构。
- `data/processed/training/usda_repellency_multitask.csv`: 包含核心任务和 1967 扩展任务，共 3,258 个连接结构。
- `data/processed/training/usda_repellency_observations_long.csv`: 全部 81,346 个原始行×端点单元，保留 blank、`-`、`N/A`。
- `data/processed/training/usda_molecule_registry.csv`: 23,282 个跨年份规范化名称的结构映射登记表。
- `data/processed/training/usda_repellency_exclusions.csv`: 重复、冲突、异常、未解析和非单一物质记录。
- `data/processed/training/usda_training_audit.xlsx`: 汇总、任务分布、结构覆盖、冲突、排除和字段字典。

## 源文件完整性

- `1947-King-USDA_Dataset.csv`: 7,089 行，SHA-256 `07c7638f80048e355d6162c9dbf38a029fdc760eff09912745ad350774a4175b`
- `1954-King_dataset.csv`: 8,201 行，SHA-256 `7e7accb342e0ffb96edd9ea400bf2dc67210a12c498247ec79102a8e710341ca`
- `1967_USDA_datasetcsv.csv`: 8,591 行，SHA-256 `648b19074aa1ead35033737b419888d36033f875352b909c82e319eed92feaad`

## 标签规则

- 1947 年保留 1–4 级，4 为最高等级；cloth=`5` 被标记为无效。
- 1954 年永久保留 `4A` 原字符串，同时将其规范等级映射为 5；`1.1` 被标记为无效。
- 1967 年 cloth 1–5 为核心任务；skin、wash、space 仅作为扩展任务，不派生核心二分类目标。
- `active_ge4` 表示规范等级至少为 4；`objective_ge3` 表示规范等级至少为 3。
- 缺失值绝不填成 0。冲突标签不平均、不取最大值，mask 保持 0。

## 非缺失标签最终状态

- `conflict`: 34
- `deduplicated`: 48
- `included`: 5,451
- `invalid`: 2
- `unresolved`: 20,935

名称级去重前共有 26,470 个非缺失标签。名称-任务去同值重复并暂缓冲突后为 26,413 个；隔离两个已知异常标签后为 26,411 个。结构映射后可能出现额外同结构重复或冲突，均在长表和排除表中记录。

## 结构准入

训练表只接受名称能够唯一核对、RDKit 可解析、InChIKey 可重算且仅含一个分子片段的结构。混合物、油、提取物、树脂、聚合物、多 CID、OCR 不确定名称及语义多义通用名不进入训练表。立体信息保留在 `isomeric_smiles`、`inchikey_variants` 和 `stereo_status` 中；不会静默忽略。

同一连接结构只保留一行。后续划分数据时至少按 `molecule_group_id` 分组，推荐按 `scaffold_group_id` 分组，保证同一结构或骨架不跨数据集。

## 复现

```bash
# Place the three King CSVs in data/external/usda_dryad/ first.
pixi run python -m protein_docking.modeling.build_training_data
pixi run python -m protein_docking.modeling.split_dataset
```

原始构建环境是 macOS arm64、Python 3.14.6、RDKit 2025.09.6（见 `data/processed/training/builder_env/pixi.lock`）。本仓库日常用项目根目录 pixi（Linux + Python 3.9）。已生成的 CSV 可直接用，不必重跑 PubChem。PubChem 查询使用官方 PUG REST：以 `name_type=complete` 获取完整名称精确匹配的属性表；属性表返回全部匹配 CID，仅在恰好一条记录时接受，再由 RDKit 重算并核对 InChIKey 与单片段约束。请求启动限制为每秒少于 5 次，结果写入并最终压缩为每名称一条的 `pubchem_resolution_cache.jsonl`。

表格安全检查会单独统计以敏感字符开头的历史名称。以连字符开头的历史命名保留原文并在审计表中标记；构建器不会向工作簿写入任何可执行公式。

## 来源

- Dryad: https://doi.org/10.5061/dryad.73n5tb38b
- 原始论文: https://academic.oup.com/chemse/article/doi/10.1093/chemse/bjaf021/8180865
- PubChem PUG REST: https://pubchem.ncbi.nlm.nih.gov/rest/pug
