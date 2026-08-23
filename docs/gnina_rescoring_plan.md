# Gnina 对 Top poses 重新打分方案

> 状态：方案与驱动脚本已就绪，**尚未实际跑 Gnina**（避免占用 GPU / 长时间作业）。
> 禁止：`sifs/vinagpu.sif`（已知 `Err-9999: Unknown OpenCL error`）。
> 使用：项目 `bin/gnina`（Apptainer + CUDA）以及 `mamba run -n easydock`，后处理本身用 pixi。

## 1. 背景

3×3 矩阵（OBP1/SAP1/SAP2 × SuperNatural3/COCONUT/ZINC22）已用 **CPU Vina** 完成对接（exhaustiveness=8, n_poses=9, seed=0）。`mols.mol_block` / 各组 `.sdf` 保存的是 **Vina 最佳构象**。Gnina CNN（`dense_ensemble`）尚未用于本次矩阵。

`data/processed/*_pocket_gnina.db` 是旧 ZINC20 / pocket 试点，**不属于**本次 3×3。

## 2. 推荐两档策略

| 档位 | 做什么 | 输入 | 速度（量级） | 适用 |
| --- | --- | --- | --- | --- |
| **A. score-only（优先）** | 保持 Vina 坐标，只用 Gnina CNN 给现有 pose 打分 | `data/processed/post_process/by_combination/*_top{N}.sdf` | 约 10⁴ 分子 / 数十分钟（单卡） | 先筛、与 Vina 相关对比 |
| **B. redock（可选加深）** | EasyDock 调用 Gnina 重新对接，再 CNN rescore | 同上 SDF（作配体输入） | Top 1000 × 9 组可达十余小时 | 对 A 档高 CNN 分子做确认 |

分数方向不同：

- Vina `docking_score`：kcal/mol，**越低越好**。
- Gnina `CNNaffinity`：经验亲和力，**越高越好**。
- 同时会给出 `minimizedAffinity`（类 Vina 经验函数）。

## 3. 参数（与交接文档一致）

```yaml
exhaustiveness: 16    # 仅 B 档 redock
n_poses: 9
seed: 0
scoring: default
cnn: dense_ensemble
cnn_scoring: rescore
ncpu: 1               # 单 GPU 不要并行多个 Gnina 进程
addH: "no"
```

受体与口袋（与 Vina 3×3 相同）：

| 受体 | PDBQT | Grid |
| --- | --- | --- |
| OBP1 | `data/interim/obp1_docking_20260623/obp1.pdbqt` | `.../obp1_pocket_grid.txt` |
| SAP1 | `data/interim/sap1_docking_20260622/sap1.pdbqt` | `.../sap1_pocket_grid.txt` |
| SAP2 | `data/interim/sap2_docking_20260623/sap2.pdbqt` | `.../sap2_pocket_grid.txt` |

旧文件 `data/interim/sap1_docking_20260622/gnina_config.yml` 中的 `sap1_docking_20260522` 路径已过期，**不要用**。版本化参数在 `config/gnina.yml`；运行时填充副本由脚本写入 `data/interim/gnina_rescore/{receptor}_gnina.yml`。

## 4. 执行命令

后处理完成后，Top-N SDF 在 `data/processed/post_process/by_combination/`。

### A 档：对现有 Vina pose 打分（推荐先跑 Top 1000）

```bash
cd /home/gyk/projects/protein_docking
# 可选：先写 YAML（A 档不需要 YAML，B 档需要）
pixi run python -m protein_docking.rescore_top_hits_gnina write-configs

# 九组全部 score-only（默认写到当天日期目录）
pixi run python -m protein_docking.rescore_top_hits_gnina score-only --top-n 1000 --run-date 20260823

# 单组试跑
pixi run python -m protein_docking.rescore_top_hits_gnina score-only \
    --top-n 1000 --receptor obp1 --library supernatural3 --run-date 20260823
```

等价的底层调用（由 `bin/gnina` 包进 `sifs/gnina.sif --nv`）：

```bash
CUDA_VISIBLE_DEVICES=0 bin/gnina \
  --receptor data/interim/obp1_docking_20260623/obp1.pdbqt \
  --ligand  data/processed/post_process/by_combination/obp1_supernatural3_top1000.sdf \
  --config  data/interim/obp1_docking_20260623/obp1_pocket_grid.txt \
  --score_only --scoring default \
  --cnn dense_ensemble --cnn_scoring rescore \
  --cpu 1 --seed 0 \
  --out data/processed/gnina_rescore_YYYYMMDD/score_only/obp1_supernatural3_top1000_gnina_score_only.sdf
```

可选加强：把 `--score_only` 换成 `--minimize`，做口袋内局部优化后再 CNN 打分，仍不重新全局搜索。

### B 档：EasyDock Gnina 重新对接

必须用 easydock 环境，不要用 pixi 里不存在的 easydock 包：

```bash
cd /home/gyk/projects/protein_docking
mamba run -n easydock python -m protein_docking.rescore_top_hits_gnina redock \
    --top-n 1000 --ncpu 1 --run-date 20260823
```

EasyDock 会把 `CNNaffinity` 写入新 DB 的 `docking_score`（越高越好，见 `easydock/easydock/dock/gnina_dock.py`）。输出：

- `data/processed/gnina_rescore_{YYYYMMDD}/redock/{receptor}_{library}_top{N}_gnina.db`
- 同目录 `.sdf`（`--sdf`）

单 GPU 请保持 `-c 1`。若要扩大到 Top 10000，先确认 A 档 Top 1000 的 CNN 与 Vina 排序相关后再决定。

## 5. 结果合并与判读

1. 以 `(id, stereo_id, receptor, library)` 为键，把 Gnina 输出并回 `data/processed/post_process/top_hits.csv`。
2. 画 Vina score vs CNNaffinity 散点（按库着色）。
3. 取 **Vina Top 1000 ∩ CNN Top 1000** 作为高置信候选；两边都进 Top 100、但另一边很差的分子优先人工看 pose。
4. 不要把 CNNaffinity 与 Vina kcal/mol 做数值加减。

建议优先顺序：

1. 九组 **Top 1000 score-only**（本方案默认）。
2. 每组 CNN Top 200 做 `--minimize` 或 B 档 redock。
3. 需要扩大库时再对 Top 10000 做 A 档，而不是一上来 B 档 9×10000。

## 6. 资源与风险

- GPU：RTX 4090；`bin/gnina` 已 `--nv` 绑定项目目录与 `/tmp`。
- 不要并行多个 Gnina 进程抢同一张卡。
- 不要改写原始 9 个 Vina `.db`；Gnina 输出必须写到 `data/processed/gnina_rescore_{YYYYMMDD}/score_only/` 或 `.../redock/`。
- 若 Apptainer 报 CUDA / overlay 错误，先 `nvidia-smi` 与 `bin/gnina --help` 确认容器可用。
