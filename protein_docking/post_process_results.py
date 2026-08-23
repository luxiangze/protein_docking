"""Extract Top-N hits from the 3x3 EasyDock SQLite results and plot summaries.

Reads each receptor x library docking database in read-only mode, ranks rows by
Vina docking_score (ascending; more negative is better), writes CSV/SDF tables
to ``data/processed/post_process/``, and writes figures plus summary markdown
to ``reports/post_process/``.
"""

from __future__ import annotations

from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import sqlite3

from loguru import logger
from matplotlib.patches import Circle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from tqdm import tqdm
import typer

from protein_docking.config import (
    POST_PROCESS_REPORTS_DIR,
    POST_PROCESS_TABLES_DIR,
    PROCESSED_DATA_DIR,
)

app = typer.Typer(pretty_exceptions_enable=False, add_completion=False)

RANDOM_SEED = 0

# Completed 3x3 matrix from HANDOVER.md. Do not include older ZINC20 / gnina pilot DBs.
COMBINATIONS: tuple[dict[str, str], ...] = (
    {"receptor": "obp1", "library": "supernatural3", "date": "20260801"},
    {"receptor": "obp1", "library": "coconut", "date": "20260801"},
    {"receptor": "obp1", "library": "zinc22", "date": "20260807"},
    {"receptor": "sap1", "library": "supernatural3", "date": "20260807"},
    {"receptor": "sap1", "library": "coconut", "date": "20260807"},
    {"receptor": "sap1", "library": "zinc22", "date": "20260807"},
    {"receptor": "sap2", "library": "supernatural3", "date": "20260807"},
    {"receptor": "sap2", "library": "coconut", "date": "20260807"},
    {"receptor": "sap2", "library": "zinc22", "date": "20260807"},
)

RECEPTORS = ("obp1", "sap1", "sap2")
LIBRARIES = ("supernatural3", "coconut", "zinc22")
RECEPTOR_LABEL = {"obp1": "OBP1", "sap1": "SAP1", "sap2": "SAP2"}
LIBRARY_LABEL = {
    "supernatural3": "SuperNatural3",
    "coconut": "COCONUT",
    "zinc22": "ZINC22",
}

SCORE_BINS = (
    ("strong", "强结合 (≤ -10)", -np.inf, -10.0),
    ("good", "良好 (-10 ~ -8)", -10.0, -8.0),
    ("medium", "中等 (-8 ~ -7)", -8.0, -7.0),
    ("weak", "偏弱 (> -7)", -7.0, 0.0),
)

CSV_COLUMNS = (
    "id",
    "stereo_id",
    "smi",
    "docking_score",
    "dock_time",
    "receptor",
    "library",
    "rank",
)


def _setup_style() -> None:
    np.random.seed(RANDOM_SEED)
    plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 150
    plt.rcParams["savefig.bbox"] = "tight"


def combination_paths(item: dict[str, str], processed_dir: Path) -> tuple[Path, Path]:
    """Return (sqlite_db, sdf) paths for one receptor/library run."""
    run = f"{item['receptor']}_{item['library']}_docking_{item['date']}"
    stem = f"{item['receptor']}_{item['library']}"
    folder = processed_dir / run
    return folder / f"{stem}.db", folder / f"{stem}.sdf"


def _open_readonly(db_path: Path) -> sqlite3.Connection:
    uri = f"file:{db_path.resolve()}?mode=ro"
    conn = sqlite3.connect(uri, uri=True, timeout=120)
    conn.execute("PRAGMA query_only = ON")
    conn.execute("PRAGMA temp_store = MEMORY")
    conn.execute("PRAGMA cache_size = -500000")  # ~500 MiB page cache
    return conn


def load_mols_table(db_path: Path) -> pd.DataFrame:
    """Load ranking columns for all rows; skip mol_block / raw_block BLOBs.

    One table scan per database. Callers split scored vs unscored in memory.
    """
    sql = """
        SELECT id, stereo_id, smi, docking_score, dock_time
        FROM mols
    """
    with _open_readonly(db_path) as conn:
        df = pd.read_sql_query(sql, conn)
    if df.empty:
        raise RuntimeError(f"No rows in {db_path}")
    df["stereo_id"] = df["stereo_id"].astype(int)
    return df


def classify_score(score: float) -> str:
    if score > 0:
        return "对接异常 (> 0)"
    for _key, label, lo, hi in SCORE_BINS:
        if lo < score <= hi or (lo == -np.inf and score <= hi):
            return label
    return "对接异常 (> 0)"


def summarize_scores(df: pd.DataFrame, n_input_rows: int | None = None) -> dict:
    valid = df.loc[df["docking_score"] <= 0, "docking_score"]
    abnormal = int((df["docking_score"] > 0).sum())
    cats = df.loc[df["docking_score"] <= 0, "docking_score"].map(classify_score)
    out = {
        "n_scored": int(len(df)),
        "n_valid": int(len(valid)),
        "n_abnormal_positive": abnormal,
        "min": float(valid.min()) if len(valid) else None,
        "max": float(valid.max()) if len(valid) else None,
        "mean": float(valid.mean()) if len(valid) else None,
        "median": float(valid.median()) if len(valid) else None,
        "std": float(valid.std()) if len(valid) else None,
        "q1": float(valid.quantile(0.25)) if len(valid) else None,
        "q3": float(valid.quantile(0.75)) if len(valid) else None,
        "n_le_neg10": int((valid <= -10.0).sum()) if len(valid) else 0,
        "n_le_neg8": int((valid <= -8.0).sum()) if len(valid) else 0,
        "n_le_neg7": int((valid <= -7.0).sum()) if len(valid) else 0,
        "category_counts": cats.value_counts().to_dict() if len(valid) else {},
        "mean_dock_time_s": float(df["dock_time"].mean()) if df["dock_time"].notna().any() else None,
    }
    if n_input_rows is not None:
        out["n_input_rows"] = n_input_rows
        out["n_unscored"] = n_input_rows - int(len(df))
    return out


def top_n_hits(df: pd.DataFrame, n: int, receptor: str, library: str) -> pd.DataFrame:
    """Keep the N lowest (best) valid Vina scores. Ties keep SQLite encounter order."""
    ranked = (
        df.loc[df["docking_score"] <= 0]
        .sort_values(["docking_score", "id", "stereo_id"], kind="mergesort")
        .head(n)
        .copy()
    )
    ranked["receptor"] = receptor
    ranked["library"] = library
    ranked["rank"] = np.arange(1, len(ranked) + 1)
    return ranked.reset_index(drop=True)


def fetch_mol_blocks(
    db_path: Path, keys: list[tuple[str, int]], chunk_size: int = 400
) -> dict[tuple[str, int], str]:
    """Primary-key lookup of best-pose mol_block for selected (id, stereo_id)."""
    blocks: dict[tuple[str, int], str] = {}
    with _open_readonly(db_path) as conn:
        for i in range(0, len(keys), chunk_size):
            chunk = keys[i : i + chunk_size]
            placeholders = ",".join("(?, ?)" for _ in chunk)
            params = [value for pair in chunk for value in pair]
            sql = (
                "SELECT id, stereo_id, mol_block FROM mols "
                f"WHERE (id, stereo_id) IN (VALUES {placeholders})"
            )
            for mol_id, stereo_id, mol_block in conn.execute(sql, params):
                if mol_block:
                    blocks[(mol_id, int(stereo_id))] = mol_block
    return blocks


def _strip_sdf_terminator(mol_block: str) -> str:
    text = mol_block.replace("\r\n", "\n").rstrip()
    if text.endswith("$$$$"):
        text = text[: -4].rstrip()
    return text


def write_sdf(path: Path, rows: pd.DataFrame, blocks: dict[tuple[str, int], str]) -> int:
    """Write EasyDock mol_block records plus extra SDF properties. Returns n written."""
    path.parent.mkdir(parents=True, exist_ok=True)
    n_written = 0
    n_missing = 0
    with path.open("w", encoding="utf-8") as handle:
        for rec in rows.itertuples(index=False):
            key = (rec.id, int(rec.stereo_id))
            mol_block = blocks.get(key)
            if not mol_block:
                n_missing += 1
                continue
            handle.write(_strip_sdf_terminator(mol_block))
            handle.write("\n")
            props = {
                "id": rec.id,
                "stereo_id": rec.stereo_id,
                "docking_score": rec.docking_score,
                "receptor": rec.receptor,
                "library": rec.library,
                "rank": rec.rank,
            }
            if getattr(rec, "smi", None):
                props["smi"] = rec.smi
            for name, value in props.items():
                handle.write(f">  <{name}>\n{value}\n\n")
            handle.write("$$$$\n")
            n_written += 1
    if n_missing:
        logger.warning(f"{path.name}: skipped {n_missing} rows without mol_block")
    return n_written


def _save_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.loc[:, list(CSV_COLUMNS)].to_csv(path, index=False)


def _combination_label(receptor: str, library: str) -> str:
    return f"{RECEPTOR_LABEL[receptor]} × {LIBRARY_LABEL[library]}"


def plot_score_histogram_grid(scores: dict[tuple[str, str], pd.Series], out_path: Path) -> None:
    receptors = [r for r in RECEPTORS if any(k[0] == r for k in scores)]
    libraries = [lib for lib in LIBRARIES if any(k[1] == lib for k in scores)]
    n_r, n_l = len(receptors), len(libraries)
    fig, axes = plt.subplots(n_r, n_l, figsize=(4.6 * n_l, 3.3 * n_r), sharex=True, squeeze=False)
    for i, receptor in enumerate(receptors):
        for j, library in enumerate(libraries):
            ax = axes[i, j]
            series = scores.get((receptor, library))
            if series is None:
                ax.set_visible(False)
                continue
            valid = series[series <= 0]
            bins = np.arange(np.floor(valid.min()) - 0.25, 0.5, 0.25)
            ax.hist(valid, bins=bins, color="steelblue", edgecolor="white", alpha=0.85)
            ax.axvline(valid.mean(), color="darkorange", ls="--", lw=1.0, label=f"均值 {valid.mean():.2f}")
            ax.axvline(valid.median(), color="green", ls="--", lw=1.0, label=f"中位 {valid.median():.2f}")
            ax.axvline(-10.0, color="red", ls=":", lw=1.0)
            ax.set_title(_combination_label(receptor, library), fontsize=10)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            if i == n_r - 1:
                ax.set_xlabel("Vina 对接分数 (kcal/mol)")
            if j == 0:
                ax.set_ylabel("化合物数")
            ax.legend(fontsize=7, loc="upper left", frameon=False)
    fig.suptitle("对接分数分布", fontsize=14, y=1.01)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_ecdf(scores: dict[tuple[str, str], pd.Series], out_path: Path) -> None:
    colors = {"obp1": "#1f77b4", "sap1": "#ff7f0e", "sap2": "#2ca02c"}
    libraries = [lib for lib in LIBRARIES if any(k[1] == lib for k in scores)]
    fig, axes = plt.subplots(1, len(libraries), figsize=(4.6 * len(libraries), 4.5), sharey=True)
    axes_list = np.atleast_1d(axes)
    for ax, library in zip(axes_list, libraries):
        for receptor in RECEPTORS:
            series = scores.get((receptor, library))
            if series is None:
                continue
            values = np.sort(series[series <= 0])
            y = np.arange(1, len(values) + 1) / len(values) * 100
            ax.plot(values, y, color=colors[receptor], lw=1.6, label=RECEPTOR_LABEL[receptor])
        for thr, color in ((-10.0, "red"), (-8.0, "gray")):
            ax.axvline(thr, color=color, ls="--", lw=0.8)
        ax.set_title(LIBRARY_LABEL[library])
        ax.set_xlabel("Vina 对接分数 (kcal/mol)")
        ax.set_xlim(None, 0)
        ax.set_ylim(0, 100)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=False, fontsize=8)
    axes_list[0].set_ylabel("累积百分比 (%)")
    fig.suptitle("对接分数经验累积分布", fontsize=13, y=1.03)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_boxplot(long_df: pd.DataFrame, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 5))
    data = []
    labels = []
    colors = []
    palette = {"obp1": "#1f77b4", "sap1": "#ff7f0e", "sap2": "#2ca02c"}
    present = set(zip(long_df["receptor"], long_df["library"]))
    for library in LIBRARIES:
        for receptor in RECEPTORS:
            if (receptor, library) not in present:
                continue
            subset = long_df[
                (long_df["library"] == library)
                & (long_df["receptor"] == receptor)
                & (long_df["docking_score"] <= 0)
            ]["docking_score"]
            data.append(subset.values)
            labels.append(f"{RECEPTOR_LABEL[receptor]}\n{LIBRARY_LABEL[library]}")
            colors.append(palette[receptor])
    bp = ax.boxplot(data, vert=True, patch_artist=True, widths=0.6, showfliers=False)
    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    for median in bp["medians"]:
        median.set_color("black")
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("Vina 对接分数 (kcal/mol)")
    ax.set_title("对接分数箱线图（隐藏离群点）")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_category_bars(long_df: pd.DataFrame, out_path: Path) -> None:
    labels = [item[1] for item in SCORE_BINS]
    colors = ["#2E7D32", "#66BB6A", "#FFCA28", "#EF5350"]
    combo_items = (
        long_df[["receptor", "library"]]
        .drop_duplicates()
        .values.tolist()
    )
    # Keep canonical 3x3 order when present.
    order = [(item["receptor"], item["library"]) for item in COMBINATIONS]
    combo_pairs = [pair for pair in order if pair in {tuple(x) for x in combo_items}]
    fig, ax = plt.subplots(figsize=(11, 5))
    x = np.arange(len(combo_pairs))
    bottoms = np.zeros(len(combo_pairs))
    valid = long_df[long_df["docking_score"] <= 0].copy()
    valid["category"] = valid["docking_score"].map(classify_score)
    combo_names = []
    for k, (receptor, library) in enumerate(combo_pairs):
        combo_names.append(f"{RECEPTOR_LABEL[receptor]}\n{LIBRARY_LABEL[library]}")
        sub = valid[(valid["receptor"] == receptor) & (valid["library"] == library)]
        counts = sub["category"].value_counts()
        total = max(len(sub), 1)
        heights = np.array([counts.get(lab, 0) / total * 100 for lab in labels])
        if k == 0:
            for height, lab, color in zip(heights, labels, colors):
                ax.bar(k, height, bottom=bottoms[k], color=color, label=lab, width=0.75)
                bottoms[k] += height
        else:
            for height, color in zip(heights, colors):
                ax.bar(k, height, bottom=bottoms[k], color=color, width=0.75)
                bottoms[k] += height
    ax.set_xticks(x)
    ax.set_xticklabels(combo_names, fontsize=8)
    ax.set_ylabel("占比 (%)")
    ax.set_title("对接分数质量分级")
    ax.set_ylim(0, 100)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _venn_counts(a: set, b: set, c: set) -> dict[str, int]:
    return {
        "only_a": len(a - b - c),
        "only_b": len(b - a - c),
        "only_c": len(c - a - b),
        "ab": len((a & b) - c),
        "ac": len((a & c) - b),
        "bc": len((b & c) - a),
        "abc": len(a & b & c),
        "n_a": len(a),
        "n_b": len(b),
        "n_c": len(c),
        "union": len(a | b | c),
    }


def plot_venn3(
    sets: dict[str, set[str]],
    title: str,
    out_path: Path,
) -> dict[str, int]:
    """Approximate 3-circle Venn (matplotlib only; region positions are schematic)."""
    keys = list(sets)
    a, b, c = (sets[keys[0]], sets[keys[1]], sets[keys[2]])
    counts = _venn_counts(a, b, c)
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    circles = (
        ((-0.55, 0.28), "#1f77b4"),
        ((0.55, 0.28), "#ff7f0e"),
        ((0.0, -0.48), "#2ca02c"),
    )
    for (xy, color), key in zip(circles, keys):
        ax.add_patch(
            Circle(xy, 0.95, facecolor=color, edgecolor="black", alpha=0.28, lw=1.2, label=key)
        )
    ax.text(-0.95, 0.55, str(counts["only_a"]), ha="center", va="center", fontsize=11)
    ax.text(0.95, 0.55, str(counts["only_b"]), ha="center", va="center", fontsize=11)
    ax.text(0.0, -1.05, str(counts["only_c"]), ha="center", va="center", fontsize=11)
    ax.text(0.0, 0.50, str(counts["ab"]), ha="center", va="center", fontsize=11)
    ax.text(-0.50, -0.28, str(counts["ac"]), ha="center", va="center", fontsize=11)
    ax.text(0.50, -0.28, str(counts["bc"]), ha="center", va="center", fontsize=11)
    ax.text(0.0, 0.02, str(counts["abc"]), ha="center", va="center", fontsize=12, fontweight="bold")
    ax.set_xlim(-1.8, 1.8)
    ax.set_ylim(-1.75, 1.55)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=12)
    legend_labels = [
        f"{keys[0]} (n={counts['n_a']})",
        f"{keys[1]} (n={counts['n_b']})",
        f"{keys[2]} (n={counts['n_c']})",
    ]
    ax.legend(legend_labels, loc="upper center", ncol=3, frameon=False, fontsize=8)
    ax.text(
        0.0,
        -1.55,
        f"并集 {counts['union']}  |  三者共有 {counts['abc']}",
        ha="center",
        fontsize=9,
    )
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    return counts


def plot_overlap_heatmap(
    id_sets: dict[tuple[str, str], set[str]], n: int, out_path: Path
) -> pd.DataFrame:
    names = [f"{RECEPTOR_LABEL[r]}-{LIBRARY_LABEL[lib]}" for r, lib in id_sets]
    keys = list(id_sets)
    mat = np.zeros((len(keys), len(keys)), dtype=int)
    for i, ki in enumerate(keys):
        for j, kj in enumerate(keys):
            mat[i, j] = len(id_sets[ki] & id_sets[kj])
    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(mat, cmap="Blues")
    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))
    ax.set_xticklabels(names, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(names, fontsize=8)
    for i in range(len(keys)):
        for j in range(len(keys)):
            ax.text(j, i, str(mat[i, j]), ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="共同分子数")
    ax.set_title(f"Top {n} 分子 ID 两两重叠")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    return pd.DataFrame(mat, index=names, columns=names)


def plot_min_score_heatmap(stats: dict[str, dict], out_path: Path) -> None:
    receptors = [r for r in RECEPTORS if any(k.startswith(f"{r}_") for k in stats)]
    libraries = [lib for lib in LIBRARIES if any(k.endswith(f"_{lib}") for k in stats)]
    mat = np.full((len(receptors), len(libraries)), np.nan)
    for i, receptor in enumerate(receptors):
        for j, library in enumerate(libraries):
            payload = stats.get(f"{receptor}_{library}")
            if payload and payload.get("min") is not None:
                mat[i, j] = payload["min"]
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    im = ax.imshow(mat, cmap="RdYlGn_r")
    ax.set_xticks(range(len(libraries)))
    ax.set_yticks(range(len(receptors)))
    ax.set_xticklabels([LIBRARY_LABEL[x] for x in libraries])
    ax.set_yticklabels([RECEPTOR_LABEL[x] for x in receptors])
    for i in range(len(receptors)):
        for j in range(len(libraries)):
            if np.isnan(mat[i, j]):
                continue
            ax.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=10)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="最低 Vina 分数")
    ax.set_title("各组最佳对接分数")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_top20(df: pd.DataFrame, title: str, out_path: Path) -> None:
    top = df.nsmallest(20, "docking_score").sort_values("docking_score", ascending=True)
    fig, ax = plt.subplots(figsize=(8, 7))
    colors = plt.cm.RdYlGn_r(np.linspace(0.15, 0.65, len(top)))
    ax.barh(
        range(len(top)),
        -top["docking_score"],
        left=top["docking_score"],
        color=colors,
        edgecolor="white",
    )
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top["id"].astype(str), fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Vina 对接分数 (kcal/mol)")
    ax.set_title(title)
    for i, score in enumerate(top["docking_score"]):
        ax.text(score + 0.12, i, f"{score:.2f}", va="center", fontsize=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _markdown_report(
    path: Path,
    stats: dict,
    venn: dict,
    top_ns: list[int],
    tables_dir: Path,
    reports_dir: Path,
) -> None:
    lines = [
        "# 3×3 对接结果后处理摘要",
        "",
        f"- 生成时间：{datetime.now(timezone.utc).astimezone().isoformat(timespec='seconds')}",
        f"- Top N：{', '.join(str(n) for n in top_ns)}",
        f"- 表 / SDF：`{tables_dir}`",
        f"- 图 / 摘要：`{reports_dir}`",
        "",
        "## 各组对接分数",
        "",
        "| 组合 | 输入行数 | 成功对接 | 有效分数 | 未对接 | 最低分 | 中位数 | 均值 | ≤ -10 |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for item in COMBINATIONS:
        key = f"{item['receptor']}_{item['library']}"
        if key not in stats:
            continue
        s = stats[key]
        lines.append(
            "| {lab} | {n_in} | {n_scored} | {n_valid} | {n_un} | {mn:.2f} | {med:.2f} | {mean:.2f} | {n10} |".format(
                lab=_combination_label(item["receptor"], item["library"]),
                n_in=s.get("n_input_rows", ""),
                n_scored=s["n_scored"],
                n_valid=s["n_valid"],
                n_un=s.get("n_unscored", ""),
                mn=s["min"],
                med=s["median"],
                mean=s["mean"],
                n10=s["n_le_neg10"],
            )
        )
    lines += ["", "## 受体间 Top 命中重叠（按分子 id）", ""]
    for n_key, payload in venn.items():
        lines.append(f"### {n_key}")
        lines.append("")
        for library, counts in payload.items():
            lines.append(
                f"- **{LIBRARY_LABEL[library]}**：OBP1={counts['n_a']}, SAP1={counts['n_b']}, "
                f"SAP2={counts['n_c']}, 三者共有={counts['abc']}, 并集={counts['union']}"
            )
        lines.append("")
    lines += [
        "## 输出文件",
        "",
        "- 表：`data/processed/post_process/top_hits.csv` / `.sdf`（默认 Top 1000）",
        "- 表：`top_hits_n{N}.csv` / `.sdf` 与 `by_combination/`（供 Gnina）",
        "- 图：`reports/post_process/figures/`",
        "",
        "Vina 分数越低越好。正分视为对接异常，不进入 Top N。",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@app.command()
def main(
    processed_dir: Path = typer.Option(PROCESSED_DATA_DIR, help="Directory with docking run folders."),
    tables_dir: Path = typer.Option(
        POST_PROCESS_TABLES_DIR, help="Directory for Top-N CSV/SDF tables."
    ),
    reports_dir: Path = typer.Option(
        POST_PROCESS_REPORTS_DIR, help="Directory for figures and summary markdown."
    ),
    top_n: list[int] = typer.Option([1000, 10000], help="Top-N sizes to extract (repeatable)."),
    default_n: int = typer.Option(1000, help="N used for top_hits.csv / top_hits.sdf aliases."),
    skip_sdf: bool = typer.Option(False, help="Skip SDF export (CSV + figures only)."),
    skip_figures: bool = typer.Option(False, help="Skip figure generation."),
    receptor: str | None = typer.Option(None, help="Optional receptor filter (obp1/sap1/sap2)."),
    library: str | None = typer.Option(None, help="Optional library filter."),
) -> None:
    """Rank 9 docking DBs, write Top-N CSV/SDF, and generate summary figures."""
    _setup_style()
    top_ns = sorted(set(int(n) for n in top_n if int(n) > 0))
    if not top_ns:
        raise typer.BadParameter("At least one positive --top-n is required")
    max_n = max(top_ns)
    if default_n not in top_ns:
        raise typer.BadParameter("--default-n must be one of the --top-n values")
    selected = [
        item
        for item in COMBINATIONS
        if (receptor is None or item["receptor"] == receptor)
        and (library is None or item["library"] == library)
    ]
    if not selected:
        raise typer.BadParameter("No combinations match --receptor/--library")

    fig_dir = reports_dir / "figures"
    combo_dir = tables_dir / "by_combination"
    fig_dir.mkdir(parents=True, exist_ok=True)
    combo_dir.mkdir(parents=True, exist_ok=True)

    logger.info(f"Processed dir: {processed_dir}")
    logger.info(f"Tables dir: {tables_dir}")
    logger.info(f"Reports dir: {reports_dir}")
    logger.info(f"Top N values: {top_ns}")

    all_scores: dict[tuple[str, str], pd.Series] = {}
    long_frames: list[pd.DataFrame] = []
    stats: dict[str, dict] = {}
    top_by_n: dict[int, list[pd.DataFrame]] = defaultdict(list)
    id_sets_by_n: dict[int, dict[tuple[str, str], set[str]]] = {n: {} for n in top_ns}

    for item in tqdm(selected, desc="Reading docking DBs"):
        receptor, library = item["receptor"], item["library"]
        db_path, _sdf_path = combination_paths(item, processed_dir)
        if not db_path.exists():
            raise FileNotFoundError(db_path)
        logger.info(f"Reading {db_path} ({db_path.stat().st_size / 1e9:.1f} GB)")
        full_df = load_mols_table(db_path)
        n_input = int(len(full_df))
        df = full_df.loc[full_df["docking_score"].notna()].copy()
        if df.empty:
            raise RuntimeError(f"No scored molecules in {db_path}")
        df["receptor"] = receptor
        df["library"] = library
        key = f"{receptor}_{library}"
        stats[key] = summarize_scores(df, n_input_rows=n_input)
        logger.info(
            f"{_combination_label(receptor, library)}: input={n_input}, "
            f"scored={stats[key]['n_scored']}, valid={stats[key]['n_valid']}, "
            f"min={stats[key]['min']:.2f}"
        )
        all_scores[(receptor, library)] = df["docking_score"]
        long_frames.append(df[["receptor", "library", "docking_score"]])

        ranked_max = top_n_hits(df, max_n, receptor, library)
        keys = list(zip(ranked_max["id"].astype(str), ranked_max["stereo_id"].astype(int)))
        blocks = {} if skip_sdf else fetch_mol_blocks(db_path, keys)
        logger.info(f"{key}: fetched {len(blocks)} mol_blocks for top {len(ranked_max)}")

        for n in top_ns:
            ranked = ranked_max.head(n).copy()
            ranked["rank"] = np.arange(1, len(ranked) + 1)
            top_by_n[n].append(ranked)
            id_sets_by_n[n][(receptor, library)] = set(ranked["id"].astype(str))
            _save_csv(combo_dir / f"{receptor}_{library}_top{n}.csv", ranked)
            if not skip_sdf:
                n_sdf = write_sdf(combo_dir / f"{receptor}_{library}_top{n}.sdf", ranked, blocks)
                logger.info(f"Wrote {n_sdf} SDF records for {key} top{n}")

        plot_top20(
            ranked_max,
            f"{_combination_label(receptor, library)} Top 20",
            fig_dir / f"top20_{receptor}_{library}.png",
        )

    long_df = pd.concat(long_frames, ignore_index=True)
    venn_payload: dict[str, dict] = {}

    for n in top_ns:
        combined = pd.concat(top_by_n[n], ignore_index=True)
        combined_csv = tables_dir / f"top_hits_n{n}.csv"
        _save_csv(combined_csv, combined)
        logger.success(f"Wrote {combined_csv} ({len(combined)} rows)")
        if not skip_sdf:
            # Re-read per-combination SDFs would duplicate I/O; stitch from combo files.
            combined_sdf = tables_dir / f"top_hits_n{n}.sdf"
            with combined_sdf.open("w", encoding="utf-8") as out_fh:
                for item in selected:
                    src = combo_dir / f"{item['receptor']}_{item['library']}_top{n}.sdf"
                    out_fh.write(src.read_text(encoding="utf-8"))
            logger.success(f"Wrote {combined_sdf}")
        if n == default_n:
            _save_csv(tables_dir / "top_hits.csv", combined)
            if not skip_sdf:
                (tables_dir / "top_hits.sdf").write_bytes(
                    (tables_dir / f"top_hits_n{n}.sdf").read_bytes()
                )

        venn_payload[f"top{n}"] = {}
        present_libraries = sorted({item["library"] for item in selected}, key=LIBRARIES.index)
        present_receptors = [r for r in RECEPTORS if any(item["receptor"] == r for item in selected)]
        for lib in present_libraries:
            sets = {
                RECEPTOR_LABEL[r]: id_sets_by_n[n].get((r, lib), set())
                for r in present_receptors
                if (r, lib) in id_sets_by_n[n]
            }
            if len(sets) == 3:
                counts = plot_venn3(
                    sets,
                    f"{LIBRARY_LABEL[lib]} Top {n} 命中分子重叠",
                    fig_dir / f"venn_{lib}_top{n}.png",
                )
                venn_payload[f"top{n}"][lib] = counts
        heatmap_df = plot_overlap_heatmap(
            id_sets_by_n[n], n, fig_dir / f"overlap_heatmap_top{n}.png"
        )
        heatmap_df.to_csv(tables_dir / f"overlap_counts_top{n}.csv")

    if not skip_figures:
        plot_score_histogram_grid(all_scores, fig_dir / "01_score_histogram_grid.png")
        plot_ecdf(all_scores, fig_dir / "02_score_ecdf.png")
        plot_boxplot(long_df, fig_dir / "03_score_boxplot.png")
        plot_category_bars(long_df, fig_dir / "04_score_categories.png")
        plot_min_score_heatmap(stats, fig_dir / "05_best_score_heatmap.png")
        logger.success(f"Figures written to {fig_dir}")

    summary = {
        "generated_at": datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds"),
        "top_n": top_ns,
        "default_n": default_n,
        "combinations": stats,
        "venn": venn_payload,
        "notes": (
            "docking_score is Vina affinity (kcal/mol), lower is better. "
            "Positive scores are excluded from Top-N. "
            "Venn diagrams use molecule id (stereo_id ignored)."
        ),
    }
    summary_path = reports_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    _markdown_report(
        reports_dir / "summary.md", stats, venn_payload, top_ns, tables_dir, reports_dir
    )
    logger.success(f"Summary written to {summary_path}")


if __name__ == "__main__":
    app()
