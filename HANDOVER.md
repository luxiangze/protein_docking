# 蛋白质对接项目交接文档

> 项目根目录：`/home/gyk/projects/protein_docking`
> 状态：9 组 3×3 对接任务已全部完成，当前无活跃对接进程，系统资源可用。

---

## 1. 快速交接清单（下一步Agent直接执行）

- [x] 进入项目目录：`cd /home/gyk/projects/protein_docking`
- [x] 确认 9 个 SQLite 结果数据库已存在（见第 5 节“已完成 3×3 矩阵”）。
- [x] 编写/复用 `protein_docking/post_process_results.py`：
  - 读取 `data/processed/*_docking_*/{receptor}_{library}.db`；
  - 按 `docking_score` 升序排序，提取 Top N（1,000 / 10,000）候选；
  - 表输出在 `data/processed/post_process/`（`top_hits.csv` / `top_hits.sdf` 及 n10000 版本）；
  - 图与摘要在 `reports/post_process/`。
- [ ] （可选）对 Top poses 使用 **Gnina** 重新打分：方案与驱动已就绪（`docs/gnina_rescoring_plan.md`，`protein_docking/rescore_top_hits_gnina.py`），**尚未跑 GPU 作业**。Rescored `.db` 写到 `data/processed/gnina_rescore_{YYYYMMDD}/redock/`。
- [x] 生成可视化（score 分布、Venn 图、重叠热图）：`reports/post_process/figures/`。
- [x] 不要尝试用 `vinagpu.sif` 跑 GPU Vina，已知会报 `Err-9999: Unknown OpenCL error`（见第 7 节）。

---

## 2. 项目概述

- **框架**：EasyDock + Vina / Gnina
- **目标**：3 个受体（OBP1、SAP1、SAP2）分别与 3 个化合物库（supernatural3、coconut、zinc22）对接，构成 3×3 矩阵。
- **当前进度**：全部 9 组对接已完成，结果以 SQLite 数据库 + SDF 文件形式存储在 `data/processed/`。
- **系统状态**：无活跃 docking 进程，CPU/内存可自由使用。

---

## 3. 受体与口袋信息

| 受体 | 使用口袋 | 受体 PDBQT 路径 | Grid Box 文件路径 |
| --- | --- | --- | --- |
| OBP1 | `pocket2` | `data/interim/obp1_docking_20260623/obp1.pdbqt` | `data/interim/obp1_docking_20260623/obp1_pocket_grid.txt` |
| SAP1 | `pocket1` | `data/interim/sap1_docking_20260622/sap1.pdbqt` | `data/interim/sap1_docking_20260622/sap1_pocket_grid.txt` |
| SAP2 | `pocket1` | `data/interim/sap2_docking_20260623/sap2.pdbqt` | `data/interim/sap2_docking_20260623/sap2_pocket_grid.txt` |

### Grid Box 参数

**OBP1 pocket2**（`data/interim/obp1_docking_20260623/obp1_pocket_grid.txt`）

```text
center_x = 8.256
center_y = -0.408
center_z = -31.388
size_x   = 28.906
size_y   = 16.041
size_z   = 26.110
```

**SAP1 pocket1**（`data/interim/sap1_docking_20260622/sap1_pocket_grid.txt`）

```text
center_x = 26.100
center_y = 14.835
center_z = 21.708
size_x   = 13.805
size_y   = 11.163
size_z   = 10.655
```

**SAP2 pocket1**（`data/interim/sap2_docking_20260623/sap2_pocket_grid.txt`）

```text
center_x = 25.382
center_y = 14.265
center_z = 21.836
size_x   = 15.463
size_y   = 12.300
size_z   = 10.884
```

---

## 4. 对接参数

### 当前已完成的 Vina 参数（CPU 模式）

```yaml
program:        vina
exhaustiveness: 8
n_poses:        9
seed:           0
cpu:            1
protonation:    molgpka
```

### Gnina 重新打分参数（预留，尚未运行）

```yaml
exhaustiveness: 16
cnn:            dense_ensemble
cnn_scoring:    rescore
```

- Gnina 使用 CUDA，可在 RTX 4090 上运行；当前数据库尚未进行 Gnina rescoring。
- 已存在的 `data/processed/obp1_docking_20260623/obp1_pocket_gnina.db` 等为旧 ZINC20 / pocket2 试点数据，不属于本次 3×3 矩阵。

---

## 5. 已完成 3×3 对接矩阵

所有数据库表结构一致：

```sql
CREATE TABLE mols (
    id TEXT,
    stereo_id INTEGER DEFAULT 0,
    smi_input TEXT,
    smi TEXT,
    smi_protonated TEXT,
    source_mol_block_input TEXT,
    source_mol_block TEXT,
    source_mol_block_protonated TEXT,
    docking_score REAL,
    raw_block TEXT,
    mol_block TEXT,
    dock_time REAL,
    time TEXT,
    PRIMARY KEY (id, stereo_id)
);
```

| 组合 | 输入分子数 | 成功对接数 | 失败/未对接率 | SQLite 数据库路径 | SDF 路径 |
| --- | --- | --- | --- | --- | --- |
| OBP1 × supernatural3 | 84,416 | 80,251 | ~4.9% | `data/processed/obp1_supernatural3_docking_20260801/obp1_supernatural3.db`（2.2G） | `.../obp1_supernatural3.sdf`（324M） |
| OBP1 × coconut | 515,616 | 505,705 | ~1.9% | `data/processed/obp1_coconut_docking_20260801/obp1_coconut.db`（15G） | `.../obp1_coconut.sdf`（2.2G） |
| SAP1 × supernatural3 | 84,416 | 80,196 | ~4.9% | `data/processed/sap1_supernatural3_docking_20260807/sap1_supernatural3.db`（2.0G） | `.../sap1_supernatural3.sdf`（324M） |
| SAP2 × supernatural3 | 84,416 | 80,229 | ~4.9% | `data/processed/sap2_supernatural3_docking_20260807/sap2_supernatural3.db`（2.3G） | `.../sap2_supernatural3.sdf`（324M） |
| SAP1 × coconut | 515,616 | 504,782 | ~2.1% | `data/processed/sap1_coconut_docking_20260807/sap1_coconut.db`（13G） | `.../sap1_coconut.sdf`（2.2G） |
| SAP2 × coconut | 515,616 | 505,050 | ~2.0% | `data/processed/sap2_coconut_docking_20260807/sap2_coconut.db`（15G） | `.../sap2_coconut.sdf`（2.2G） |
| OBP1 × ZINC22 | 303,077 | 302,242 | ~0.28% | `data/processed/obp1_zinc22_docking_20260807/obp1_zinc22.db`（5.0G） | `.../obp1_zinc22.sdf`（448M） |
| SAP1 × ZINC22 | 303,077 | 302,231 | ~0.28% | `data/processed/sap1_zinc22_docking_20260807/sap1_zinc22.db`（5.0G） | `.../sap1_zinc22.sdf`（448M） |
| SAP2 × ZINC22 | 303,077 | 302,232 | ~0.28% | `data/processed/sap2_zinc22_docking_20260807/sap2_zinc22.db`（5.0G） | `.../sap2_zinc22.sdf`（448M） |

**失败原因**：主要来自 stereoisomer 生成失败或 RDKit 处理异常，未对接分子仍保留在 `mols` 表中，`docking_score` 为 NULL。

---

## 6. 库文件制备脚本

| 脚本 | 作用 | 输入 | 输出 |
| --- | --- | --- | --- |
| `protein_docking/prepare_natural_products.py` | 处理 supernatural3 与 coconut：去盐、标准化、去重、过滤 | 原始 SMI | `data/interim/easydock_input/supernatural3_compounds.smi` `coconut_compounds.smi` |
| `protein_docking/prepare_zinc22.py` | 处理 ZINC22：去盐、标准化、按 canonical SMILES 与 molecule ID 去重，重命名重复 ID 为 `<id>_dupX` | `/home/gyk/projects/protein_docking/data/external/zinc22`（1276 个 `pdbqt.tgz`） | `data/interim/easydock_input/zinc22_compounds.smi`（303,077 个唯一分子） |

### ZINC22 处理要点

- 初始输入：462,753 个分子；
- 去重后：303,077 个唯一分子；
- 初次 `obp1 × zinc22` 运行时曾因 `zinc22_compounds.smi` 中有 10 个重复 ID 导致 `sqlite3.IntegrityError: UNIQUE constraint failed: mols.id, mols.stereo_id`；
- 已通过更新 `prepare_zinc22.py`（重命名重复 ID）并清空损坏数据库修复。

---

## 7. 重要已知问题与限制

1. **Vina-GPU 不可用**：尝试使用 `sifs/vinagpu.sif` 跑 GPU Vina 时遇到 `Err-9999: Unknown OpenCL error`，即使系统有 RTX 4090。当前全部对接使用 **CPU Vina** 完成。
2. **Gnina 可用**：Gnina 基于 CUDA，可正常在 RTX 4090 上用于 rescoring，但尚未运行。
3. **高并发负载**：ZINC22 任务单组约 16 小时（含 protonation），coconut 约 2.7 分子/秒；高峰时系统负载约 194（208 核）。若再次运行类似任务，建议保留 `CONCURRENCY=190` 左右。

---

## 8. 关键驱动脚本

| 脚本 | 说明 |
| --- | --- |
| `scripts/screen_3x3_driver.sh` | 完整 3×3 驱动（supernatural3、coconut、zinc22 vs OBP1/SAP1/SAP2），用于历史追溯 |
| `scripts/screen_zinc22_driver.sh` | 专门用于运行/恢复 ZINC22 三组任务，含已完成检测逻辑 |

两脚本均定义了：受体 PDBQT/Grid 路径、输出目录、数据库路径、Vina 参数、并发数（`CONCURRENCY=190`）。

---

## 9. 建议的后续工作

### 9.1 首要：结果后处理（已完成 2026-08-23）

- 脚本：`protein_docking/post_process_results.py`（只读 SQLite，pixi 环境）。
- 表：`data/processed/post_process/`
  - `top_hits.csv` / `top_hits.sdf`：9 组各 Top 1000（共 9000）
  - `top_hits_n10000.csv` / `.sdf`：9 组各 Top 10000（共 90000）
  - `by_combination/`：各组单独 CSV/SDF，供 Gnina 使用
- 图与摘要：`reports/post_process/figures/`、`summary.md`、`summary.json`

### 9.2 可选：Gnina 重新打分（方案已写，未跑）

- 方案：`docs/gnina_rescoring_plan.md`
- 驱动：`protein_docking/rescore_top_hits_gnina.py`（`score-only` / `redock`）
- 版本化参数：`config/gnina.yml`；运行时 YAML：`data/interim/gnina_rescore/{obp1,sap1,sap2}_gnina.yml`
- 输出：`data/processed/gnina_rescore_{YYYYMMDD}/score_only/` 与 `.../redock/`（`--run-date` 可指定）
- 推荐先对 Top 1000 做 `--score_only`，不要用 `vinagpu.sif`。

### 9.3 可选：报告与可视化

- score 密度图/箱线图（按受体、按库）
- 受体间共同命中分子 Venn 图
- 结合模式聚类（基于 SDF pose）

---

## 10. 关键路径速查

```text
项目根目录
├── protein_docking/                 # 包代码
├── scripts/screen_*_driver.sh       # 历史对接驱动
├── config/                          # 进 Git 的 Vina/Gnina/grid
├── docs/gnina_rescoring_plan.md
├── data/
│   ├── interim/
│   │   ├── easydock_input/          # 输入 SMI
│   │   ├── obp1_docking_20260623/   # OBP1 pdbqt + grid
│   │   ├── sap1_docking_20260622/   # SAP1 pdbqt + grid
│   │   └── sap2_docking_20260623/   # SAP2 pdbqt + grid
│   └── processed/
│       ├── {receptor}_{library}_docking_{date}/   # 9 组 *.db + *.sdf
│       ├── post_process/            # Top-N 表
│       └── gnina_rescore_{YYYYMMDD}/  # score_only/ 与 redock/，尚未跑
├── reports/post_process/            # 图与 summary
└── sifs/
    ├── vinagpu.sif                  # GPU Vina 不可用（OpenCL Err-9999）
    └── gnina.sif                    # CUDA rescoring
```

---

**文档生成时间**：本次运行结束时
**交接要点**：对接阶段已全部完成，下一阶段重点是结果汇总、Top hits 提取与可选的 Gnina rescoring，无需再运行 Vina 对接。
