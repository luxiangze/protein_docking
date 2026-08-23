"""Gnina CNN rescoring of Top-N Vina poses from the 3x3 docking matrix.

Two modes (do NOT use vinagpu.sif; it raises OpenCL Err-9999):

1. score-only: keep existing Vina coordinates, score with Gnina dense_ensemble.
2. redock: EasyDock + Gnina CNN rescore (exhaustiveness 16, n_poses 9).

Requires: project ``bin/gnina`` wrapper (Apptainer + CUDA), receptor PDBQT/grid
from ``data/interim/``, and Top-N SDFs in ``data/processed/post_process/``.
"""

from __future__ import annotations

from datetime import date
import os
from pathlib import Path
import shutil
import subprocess

from loguru import logger
import typer

from protein_docking.config import (
    INTERIM_DATA_DIR,
    POST_PROCESS_TABLES_DIR,
    PROJ_ROOT,
    gnina_rescore_root,
)
from protein_docking.post_process_results import COMBINATIONS

app = typer.Typer(pretty_exceptions_enable=False, add_completion=False)

GNINA_BIN = PROJ_ROOT / "bin" / "gnina"


def _easydock_bin() -> str | None:
    found = shutil.which("easydock")
    if found:
        return found
    env_path = os.environ.get("EASYDOCK_BIN", "").strip()
    if env_path and Path(env_path).exists():
        return env_path
    return None

RECEPTOR_ASSETS = {
    "obp1": {
        "pdbqt": INTERIM_DATA_DIR / "obp1_docking_20260623" / "obp1.pdbqt",
        "grid": INTERIM_DATA_DIR / "obp1_docking_20260623" / "obp1_pocket_grid.txt",
    },
    "sap1": {
        "pdbqt": INTERIM_DATA_DIR / "sap1_docking_20260622" / "sap1.pdbqt",
        "grid": INTERIM_DATA_DIR / "sap1_docking_20260622" / "sap1_pocket_grid.txt",
    },
    "sap2": {
        "pdbqt": INTERIM_DATA_DIR / "sap2_docking_20260623" / "sap2.pdbqt",
        "grid": INTERIM_DATA_DIR / "sap2_docking_20260623" / "sap2_pocket_grid.txt",
    },
}

GNINA_CNN = "dense_ensemble"
GNINA_CNN_SCORING = "rescore"
REDDOCK_EXHAUSTIVENESS = 16
REDDOCK_N_POSES = 9
SEED = 0


def _today_stamp() -> str:
    return date.today().strftime("%Y%m%d")


def _gnina_yml(receptor: str, out_path: Path) -> None:
    assets = RECEPTOR_ASSETS[receptor]
    text = (
        f"script_file: {GNINA_BIN}\n"
        f"protein: {assets['pdbqt']}\n"
        f"protein_setup: {assets['grid']}\n"
        f"exhaustiveness: {REDDOCK_EXHAUSTIVENESS}\n"
        f"seed: {SEED}\n"
        f"scoring: default\n"
        f"ncpu: 1\n"
        f'addH: "no"\n'
        f"cnn: {GNINA_CNN}\n"
        f"cnn_scoring: {GNINA_CNN_SCORING}\n"
        f"n_poses: {REDDOCK_N_POSES}\n"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(text, encoding="utf-8")


def _iter_jobs(
    post_dir: Path, top_n: int, receptor: str | None, library: str | None
) -> list[dict[str, str | Path]]:
    jobs = []
    for item in COMBINATIONS:
        if receptor and item["receptor"] != receptor:
            continue
        if library and item["library"] != library:
            continue
        sdf = post_dir / "by_combination" / f"{item['receptor']}_{item['library']}_top{top_n}.sdf"
        jobs.append(
            {
                "receptor": item["receptor"],
                "library": item["library"],
                "sdf": sdf,
                **RECEPTOR_ASSETS[item["receptor"]],
            }
        )
    return jobs


def _run(cmd: list[str], env: dict[str, str] | None = None) -> None:
    logger.info("Running: " + " ".join(str(x) for x in cmd))
    subprocess.run(cmd, check=True, env=env)


@app.command("write-configs")
def write_configs(
    output_dir: Path = typer.Option(
        INTERIM_DATA_DIR / "gnina_rescore",
        help="Directory for EasyDock Gnina YAML configs.",
    ),
) -> None:
    """Write per-receptor EasyDock Gnina YAML (redock mode)."""
    for receptor in RECEPTOR_ASSETS:
        path = output_dir / f"{receptor}_gnina.yml"
        _gnina_yml(receptor, path)
        logger.success(f"Wrote {path}")


@app.command("score-only")
def score_only(
    post_dir: Path = typer.Option(
        POST_PROCESS_TABLES_DIR, help="Directory with Top-N SDF tables."
    ),
    run_date: str = typer.Option(_today_stamp(), help="YYYYMMDD stamp for the output folder."),
    output_dir: Path | None = typer.Option(
        None,
        help="Override output dir. Default: data/processed/gnina_rescore_{run_date}/score_only.",
    ),
    top_n: int = typer.Option(1000, help="Which Top-N SDF to rescore."),
    receptor: str | None = typer.Option(None, help="Optional receptor filter (obp1/sap1/sap2)."),
    library: str | None = typer.Option(None, help="Optional library filter."),
    device: int = typer.Option(0, help="CUDA device index."),
) -> None:
    """Rescore existing Vina poses with Gnina CNN (no search / no vinagpu)."""
    if not GNINA_BIN.exists():
        raise FileNotFoundError(GNINA_BIN)
    if output_dir is None:
        output_dir = gnina_rescore_root(run_date) / "score_only"
    jobs = _iter_jobs(post_dir, top_n, receptor, library)
    if not jobs:
        raise typer.BadParameter("No matching combinations")
    output_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = str(device)
    for job in jobs:
        sdf = Path(job["sdf"])
        if not sdf.exists():
            raise FileNotFoundError(
                f"Missing {sdf}; run protein_docking.post_process_results first"
            )
        stem = f"{job['receptor']}_{job['library']}_top{top_n}"
        out_sdf = output_dir / f"{stem}_gnina_score_only.sdf"
        log_path = output_dir / f"{stem}_gnina_score_only.log"
        cmd = [
            str(GNINA_BIN),
            "--receptor",
            str(job["pdbqt"]),
            "--ligand",
            str(sdf),
            "--config",
            str(job["grid"]),
            "--score_only",
            "--scoring",
            "default",
            "--cnn",
            GNINA_CNN,
            "--cnn_scoring",
            GNINA_CNN_SCORING,
            "--cpu",
            "1",
            "--seed",
            str(SEED),
            "--out",
            str(out_sdf),
        ]
        logger.info(f"score-only {stem}")
        with log_path.open("w", encoding="utf-8") as log_fh:
            logger.info("Running: " + " ".join(cmd))
            subprocess.run(cmd, check=True, env=env, stdout=log_fh, stderr=subprocess.STDOUT)
        logger.success(f"Wrote {out_sdf}")


@app.command("redock")
def redock(
    post_dir: Path = typer.Option(
        POST_PROCESS_TABLES_DIR, help="Directory with Top-N SDF tables."
    ),
    run_date: str = typer.Option(_today_stamp(), help="YYYYMMDD stamp for the output folder."),
    output_dir: Path | None = typer.Option(
        None,
        help="Override output dir. Default: data/processed/gnina_rescore_{run_date}/redock.",
    ),
    config_dir: Path = typer.Option(
        INTERIM_DATA_DIR / "gnina_rescore",
        help="Directory of per-receptor YAML configs.",
    ),
    top_n: int = typer.Option(1000, help="Which Top-N SDF to redock."),
    receptor: str | None = typer.Option(None, help="Optional receptor filter."),
    library: str | None = typer.Option(None, help="Optional library filter."),
    ncpu: int = typer.Option(1, help="EasyDock -c; keep 1 so a single GPU is not oversubscribed."),
    device: int = typer.Option(0, help="CUDA device index."),
) -> None:
    """Redock Top-N hits with EasyDock Gnina (CNN rescore). Uses easydock env, not pixi."""
    if output_dir is None:
        output_dir = gnina_rescore_root(run_date) / "redock"
    easydock = _easydock_bin()
    if not easydock:
        raise FileNotFoundError(
            "easydock not on PATH. Activate the easydock env "
            "(`mamba run -n easydock ...`) or set EASYDOCK_BIN."
        )
    write_configs(config_dir)
    jobs = _iter_jobs(post_dir, top_n, receptor, library)
    if not jobs:
        raise typer.BadParameter("No matching combinations")
    output_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = str(device)
    for job in jobs:
        sdf = Path(job["sdf"])
        if not sdf.exists():
            raise FileNotFoundError(sdf)
        stem = f"{job['receptor']}_{job['library']}_top{top_n}"
        db_path = output_dir / f"{stem}_gnina.db"
        cfg = config_dir / f"{job['receptor']}_gnina.yml"
        if db_path.exists():
            logger.warning(f"Skip existing {db_path} (delete to rerun)")
            continue
        cmd = [
            easydock,
            "-i",
            str(sdf),
            "-o",
            str(db_path),
            "--program",
            "gnina",
            "--config",
            str(cfg),
            "-c",
            str(ncpu),
            "--sdf",
        ]
        _run(cmd, env=env)
        logger.success(f"Finished {stem}")


@app.command("print-plan")
def print_plan() -> None:
    """Print the recommended Gnina rescoring commands (does not run docking)."""
    stamp = _today_stamp()
    plan = f"""
Recommended Gnina rescoring (RTX 4090, CUDA). Do NOT use sifs/vinagpu.sif.

A) Fast: score existing Vina poses (Top 1000 first)
   pixi run python -m protein_docking.rescore_top_hits_gnina score-only --top-n 1000 --run-date {stamp}

B) Slow: EasyDock Gnina redock + dense_ensemble CNN rescore
   mamba run -n easydock python -m protein_docking.rescore_top_hits_gnina redock --top-n 1000 --ncpu 1 --run-date {stamp}

Top-N SDF: {POST_PROCESS_TABLES_DIR}/by_combination/
score-only out: data/processed/gnina_rescore_{stamp}/score_only
redock .db: data/processed/gnina_rescore_{stamp}/redock
Configs: exhaustiveness={REDDOCK_EXHAUSTIVENESS}, cnn={GNINA_CNN}, cnn_scoring={GNINA_CNN_SCORING}, seed={SEED}
Gnina binary: {GNINA_BIN}
    """.strip()
    print(plan)


if __name__ == "__main__":
    app()
