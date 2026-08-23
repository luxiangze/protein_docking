#!/usr/bin/env python3
"""
Split USDA repellency model training data into train/val/test sets.

Strategy (recommended by README.md):
- Group by scaffold_group_id to prevent the same scaffold appearing in multiple splits.
- Stratify by the core binary label y1967_ae_cloth_active_ge4 when available,
  falling back to any *_active_ge4 label for groups without the core label.
- Fixed random seed for reproducibility.
- Default split ratios: train 80%, validation 10%, test 10%.

The script only reads the original CSV and writes to
``data/processed/training/splits/``; original data is never modified.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
from typing import Optional, Sequence

import pandas as pd

from protein_docking.config import TRAINING_DATA_DIR, TRAINING_SPLITS_DIR

DEFAULT_INPUT_FILE = TRAINING_DATA_DIR / "usda_repellency_core_training.csv"
DEFAULT_GROUP_COL = "scaffold_group_id"
DEFAULT_STRATIFY_COL = "y1967_ae_cloth_active_ge4"
DEFAULT_SEED = 42
DEFAULT_TRAIN_RATIO = 0.80
DEFAULT_VAL_RATIO = 0.10
DEFAULT_TEST_RATIO = 0.10


def _parse_ratios(train_ratio: float, val_ratio: float, test_ratio: float) -> tuple[float, float, float]:
    total = train_ratio + val_ratio + test_ratio
    if not abs(total - 1.0) < 1e-6:
        raise ValueError(f"Split ratios must sum to 1.0, got {total:.4f}")
    if train_ratio <= 0 or val_ratio < 0 or test_ratio < 0:
        raise ValueError("Split ratios must be non-negative and train must be > 0")
    return train_ratio, val_ratio, test_ratio


def build_stratification_label(
    df: pd.DataFrame,
    group_col: str,
    stratify_col: str,
    fallback_pattern: str = "_active_ge4",
) -> pd.DataFrame:
    """
    Build a group-level stratification label.

    - If `stratify_col` exists and has non-null values in a group:
      label =  1 if any value is 1,
      label =  0 if any value is 0 and none are 1,
      label = -1 if all values are NaN.
    - If `stratify_col` does not exist, fall back to any column ending with
      `fallback_pattern`: 1 if any value is 1, else 0 if any value is 0, else -1.
    - Returns a DataFrame with columns: group_col, 'strat_label', 'group_size'.
    """
    groups = df.groupby(group_col, sort=False)
    active_cols = [c for c in df.columns if c.endswith(fallback_pattern)]

    records = []
    for gid, g in groups:
        label: int
        if stratify_col in g.columns:
            vals = g[stratify_col]
            if (vals == 1).any():
                label = 1
            elif (vals == 0).any():
                label = 0
            else:
                label = -1
        elif active_cols:
            flat = g[active_cols].values.flatten()
            flat = flat[pd.notna(flat)]
            if len(flat) == 0:
                label = -1
            elif (flat == 1).any():
                label = 1
            else:
                label = 0
        else:
            label = -1

        records.append({group_col: gid, "strat_label": label, "group_size": len(g)})

    return pd.DataFrame(records)


def _stratified_group_split_sklearn(
    group_df: pd.DataFrame,
    train_ratio: float,
    val_ratio: float,
    test_ratio: float,
    seed: int,
    group_col: str,
) -> dict[str, set]:
    """Use sklearn StratifiedShuffleSplit for a reproducible grouped split."""
    try:
        from sklearn.model_selection import StratifiedShuffleSplit
    except ImportError as exc:  # pragma: no cover - fallback below
        raise ImportError("sklearn is not installed") from exc

    X = group_df[[group_col]].values
    y = group_df["strat_label"].values

    # First split: train vs (val + test)
    val_test_ratio = val_ratio + test_ratio
    sss1 = StratifiedShuffleSplit(n_splits=1, test_size=val_test_ratio, random_state=seed)
    train_idx, rest_idx = next(sss1.split(X, y))

    # Second split: val vs test from the rest
    if test_ratio == 0.0:
        val_idx = rest_idx
        test_idx = []
    elif val_ratio == 0.0:
        test_idx = rest_idx
        val_idx = []
    else:
        relative_test = test_ratio / val_test_ratio
        sss2 = StratifiedShuffleSplit(n_splits=1, test_size=relative_test, random_state=seed + 1)
        rest_X = group_df.iloc[rest_idx][[group_col]].values
        rest_y = group_df.iloc[rest_idx]["strat_label"].values
        val_idx_local, test_idx_local = next(sss2.split(rest_X, rest_y))
        val_idx = rest_idx[val_idx_local]
        test_idx = rest_idx[test_idx_local]

    groups = group_df[group_col].values
    return {
        "train": set(groups[train_idx]),
        "val": set(groups[val_idx]),
        "test": set(groups[test_idx]),
    }


def _stratified_group_split_size_aware(
    group_df: pd.DataFrame,
    train_ratio: float,
    val_ratio: float,
    test_ratio: float,
    seed: int,
    group_col: str,
) -> dict[str, set]:
    """
    Size-aware grouped stratified split.

    Groups are kept whole to prevent data leakage. The algorithm processes groups
    from largest to smallest and assigns each group to the split that is most
    under-filled relative to both its global row target and its stratum-specific
    row target. This produces row ratios close to the requested 80/10/10 while
    still preserving class balance and keeping scaffold groups intact.
    """
    rng = random.Random(seed)

    # Prepare group records with a reproducible tie-breaker for equal-size groups.
    records = group_df[[group_col, "strat_label", "group_size"]].to_dict("records")
    for rec in records:
        rec["rand"] = rng.random()
    records.sort(key=lambda r: (-r["group_size"], r["rand"]))

    total_rows = sum(r["group_size"] for r in records)
    targets = {
        "train": int(round(total_rows * train_ratio)),
        "val": int(round(total_rows * val_ratio)),
        "test": total_rows - int(round(total_rows * train_ratio)) - int(round(total_rows * val_ratio)),
    }

    # Per-stratum targets: ensure each split receives the same fraction of each class.
    stratum_totals = {}
    for r in records:
        stratum_totals.setdefault(r["strat_label"], 0)
        stratum_totals[r["strat_label"]] += r["group_size"]
    stratum_targets = {
        label: {
            "train": int(round(count * train_ratio)),
            "val": int(round(count * val_ratio)),
            "test": count
            - int(round(count * train_ratio))
            - int(round(count * val_ratio)),
        }
        for label, count in stratum_totals.items()
    }

    current = {"train": 0, "val": 0, "test": 0}
    stratum_current = {
        label: {"train": 0, "val": 0, "test": 0} for label in stratum_totals
    }
    splits: dict[str, list] = {"train": [], "val": [], "test": []}

    for rec in records:
        size = rec["group_size"]
        label = rec["strat_label"]

        scores = {}
        for split in ["train", "val", "test"]:
            if targets[split] == 0:
                scores[split] = -1.0
                continue
            global_need = max(0, targets[split] - current[split]) / targets[split]
            st_target = stratum_targets[label][split]
            if st_target == 0:
                # If this split already has all the stratum rows it should, reduce its score.
                stratum_need = -0.5
            else:
                stratum_need = max(0, st_target - stratum_current[label][split]) / st_target
            # Equal weight to global row balance and stratum balance.
            scores[split] = 0.5 * global_need + 0.5 * stratum_need

        # Choose split with highest score; ties broken deterministically by fixed order.
        chosen = max(scores, key=scores.get)  # type: ignore[arg-type]
        splits[chosen].append(rec[group_col])
        current[chosen] += size
        stratum_current[label][chosen] += size

    return {"train": set(splits["train"]), "val": set(splits["val"]), "test": set(splits["test"])}


def stratified_group_split(
    group_df: pd.DataFrame,
    train_ratio: float,
    val_ratio: float,
    test_ratio: float,
    seed: int,
    group_col: str,
    prefer_sklearn: bool = False,
) -> dict[str, set]:
    """Route to sklearn if requested, otherwise use the size-aware pure-pandas default."""
    if prefer_sklearn:
        try:
            return _stratified_group_split_sklearn(
                group_df, train_ratio, val_ratio, test_ratio, seed, group_col
            )
        except ImportError:
            pass
    return _stratified_group_split_size_aware(
        group_df, train_ratio, val_ratio, test_ratio, seed, group_col
    )


def compute_statistics(df: pd.DataFrame, group_col: str, split_map: dict[str, set]) -> dict:
    """Compute split-level and group-level statistics."""
    df = df.copy()
    df["split"] = df[group_col].map(
        {g: s for s, groups in split_map.items() for g in groups}
    )

    stats: dict = {
        "total_rows": len(df),
        "total_groups": df[group_col].nunique(),
        "seed": None,  # filled later
        "group_col": group_col,
        "splits": {},
    }

    active_cols = [c for c in df.columns if c.endswith("_active_ge4")]
    obj_cols = [c for c in df.columns if c.endswith("_objective_ge3")]

    for split_name in ["train", "val", "test"]:
        split_df = df[df["split"] == split_name]
        stats["splits"][split_name] = {
            "rows": len(split_df),
            "groups": split_df[group_col].nunique(),
            "row_ratio": round(len(split_df) / len(df), 6),
            "group_ratio": round(split_df[group_col].nunique() / df[group_col].nunique(), 6),
        }

        # Label distributions for active_ge4 and objective_ge3 columns
        stats["splits"][split_name]["active_ge4_distribution"] = {
            c: split_df[c].value_counts(dropna=True).sort_index().to_dict()
            for c in active_cols
            if split_df[c].notna().any()
        }
        stats["splits"][split_name]["objective_ge3_distribution"] = {
            c: split_df[c].value_counts(dropna=True).sort_index().to_dict()
            for c in obj_cols
            if split_df[c].notna().any()
        }

        # Largest scaffold groups in this split
        group_sizes = split_df[group_col].value_counts().head(5)
        stats["splits"][split_name]["top_groups"] = group_sizes.to_dict()

    # Overall strat label distribution
    strat_counts = df.groupby("strat_label")[group_col].nunique().to_dict()
    stats["strat_label_group_distribution"] = {str(k): v for k, v in strat_counts.items()}

    return stats


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Split USDA repellency core training data into train/val/test sets."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT_FILE,
        help="Path to the input CSV file (default: data/processed/training/usda_repellency_core_training.csv).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=TRAINING_SPLITS_DIR,
        help="Directory to write split outputs (default: data/processed/training/splits/).",
    )
    parser.add_argument(
        "--group-col",
        type=str,
        default=DEFAULT_GROUP_COL,
        help="Column to use for grouping (default: scaffold_group_id).",
    )
    parser.add_argument(
        "--stratify-col",
        type=str,
        default=DEFAULT_STRATIFY_COL,
        help="Primary stratification column (default: y1967_ae_cloth_active_ge4).",
    )
    parser.add_argument(
        "--train-ratio",
        type=float,
        default=DEFAULT_TRAIN_RATIO,
        help="Training set ratio (default: 0.80).",
    )
    parser.add_argument(
        "--val-ratio",
        type=float,
        default=DEFAULT_VAL_RATIO,
        help="Validation set ratio (default: 0.10).",
    )
    parser.add_argument(
        "--test-ratio",
        type=float,
        default=DEFAULT_TEST_RATIO,
        help="Test set ratio (default: 0.10).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=DEFAULT_SEED,
        help="Random seed for reproducibility (default: 42).",
    )
    parser.add_argument(
        "--use-sklearn",
        action="store_true",
        help="Use sklearn StratifiedShuffleSplit on groups instead of the default size-aware balanced split.",
    )
    args = parser.parse_args(argv)

    # Validate ratios
    train_ratio, val_ratio, test_ratio = _parse_ratios(
        args.train_ratio, args.val_ratio, args.test_ratio
    )

    input_path = Path(args.input)
    if not input_path.is_absolute():
        input_path = TRAINING_DATA_DIR / input_path
    if not input_path.exists():
        print(f"Error: input file not found: {input_path}", file=sys.stderr)
        return 1

    # Read data
    df = pd.read_csv(input_path)
    print(f"Loaded {len(df):,} rows from {input_path}")

    if args.group_col not in df.columns:
        print(f"Error: group column '{args.group_col}' not found in CSV", file=sys.stderr)
        return 1

    # Build group-level stratification label
    group_df = build_stratification_label(df, args.group_col, args.stratify_col)
    print(
        f"Groups: {len(group_df):,} unique {args.group_col} values; "
        f"stratification column: {args.stratify_col}"
    )
    print("Group-level strat label distribution:")
    print(group_df["strat_label"].value_counts().sort_index().to_string())

    # Split groups
    split_map = stratified_group_split(
        group_df,
        train_ratio,
        val_ratio,
        test_ratio,
        args.seed,
        args.group_col,
        prefer_sklearn=args.use_sklearn,
    )

    # Map group split and stratification label back to rows
    df = df.merge(group_df[[args.group_col, "strat_label"]], on=args.group_col, how="left")
    df["split"] = df[args.group_col].map(
        {g: s for s, groups in split_map.items() for g in groups}
    )

    # Verify: no group should appear in more than one split
    for split_name, groups in split_map.items():
        for other_name, other_groups in split_map.items():
            if split_name != other_name:
                overlap = groups & other_groups
                if overlap:
                    print(
                        f"Error: groups found in both {split_name} and {other_name}: {overlap}",
                        file=sys.stderr,
                    )
                    return 1

    # Write outputs
    output_dir = Path(args.output_dir)
    if not output_dir.is_absolute():
        output_dir = TRAINING_DATA_DIR / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    for split_name in ["train", "val", "test"]:
        split_df = df[df["split"] == split_name].copy()
        out_path = output_dir / f"{split_name}.csv"
        split_df.to_csv(out_path, index=False)
        print(f"Wrote {split_name}: {len(split_df):,} rows -> {out_path}")

    # Compute and save statistics
    stats = compute_statistics(df, args.group_col, split_map)
    stats["seed"] = args.seed
    stats["train_ratio"] = train_ratio
    stats["val_ratio"] = val_ratio
    stats["test_ratio"] = test_ratio
    stats["stratify_col"] = args.stratify_col
    stats["input_file"] = str(input_path)

    stats_path = output_dir / "split_stats.json"
    with open(stats_path, "w", encoding="utf-8") as f:
        json.dump(stats, f, indent=2, ensure_ascii=False)
    print(f"Wrote statistics -> {stats_path}")

    # Print summary
    print("\nSplit summary:")
    for split_name in ["train", "val", "test"]:
        info = stats["splits"][split_name]
        print(
            f"  {split_name:5}: rows={info['rows']:>5,} ({info['row_ratio']*100:5.2f}%) | "
            f"groups={info['groups']:>4,} ({info['group_ratio']*100:5.2f}%)"
        )

    return 0


if __name__ == "__main__":
    sys.exit(main())
