"""Prepare a large odorant-like ligand library from ZINC20 2D tranches.

Pipeline: download tranches -> RDKit filter (drug-like + PAINS) -> standardize
-> dedupe canonical SMILES -> tab-delimited SMI output.
"""

from __future__ import annotations

import gzip
import multiprocessing as mp
import shutil
import urllib.request
from pathlib import Path
from typing import Optional

import typer
from loguru import logger
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Lipinski
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize
from tqdm import tqdm

from protein_docking.config import EXTERNAL_DATA_DIR, INTERIM_DATA_DIR

RDLogger.DisableLog("rdApp.*")  # silence RDKit warnings from malformed SMILES

app = typer.Typer(pretty_exceptions_enable=False)

ZINC20_TRANCHE_URL = "https://files.docking.org/2D/{prefix}/{tranche}.smi"


# ---------- Worker-local singletons (initialized once per subprocess) ----------

_FILTER_CATALOG: Optional[FilterCatalog] = None
_SALT_REMOVER: Optional[rdMolStandardize.LargestFragmentChooser] = None
_NORMALIZER: Optional[rdMolStandardize.Normalizer] = None


def _init_worker() -> None:
    global _FILTER_CATALOG, _SALT_REMOVER, _NORMALIZER
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    _FILTER_CATALOG = FilterCatalog(params)
    _SALT_REMOVER = rdMolStandardize.LargestFragmentChooser()
    _NORMALIZER = rdMolStandardize.Normalizer()


# ---------- Filtering ----------


def _passes_property_filters(
    mol: Chem.Mol,
    mw_min: float,
    mw_max: float,
    logp_min: float,
    logp_max: float,
    hbd_max: int,
    hba_max: int,
    rotatable_max: int,
) -> bool:
    mw = Descriptors.MolWt(mol)
    if not (mw_min <= mw <= mw_max):
        return False
    logp = Crippen.MolLogP(mol)
    if not (logp_min <= logp <= logp_max):
        return False
    if Lipinski.NumHDonors(mol) > hbd_max:
        return False
    if Lipinski.NumHAcceptors(mol) > hba_max:
        return False
    if Lipinski.NumRotatableBonds(mol) > rotatable_max:
        return False
    return True


def _process_line(
    args: tuple[str, float, float, float, float, int, int, int],
) -> Optional[tuple[str, str]]:
    """Parse one SMI line, standardize, filter; return (canonical_smiles, zinc_id) or None."""
    line, mw_min, mw_max, logp_min, logp_max, hbd_max, hba_max, rot_max = args
    parts = line.strip().split()
    if len(parts) < 2:
        return None
    smi_raw, zinc_id = parts[0], parts[1]
    mol = Chem.MolFromSmiles(smi_raw)
    if mol is None:
        return None
    try:
        mol = _SALT_REMOVER.choose(mol)
        mol = _NORMALIZER.normalize(mol)
    except Exception:
        return None
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None
    # PAINS / BRENK
    if _FILTER_CATALOG.HasMatch(mol):
        return None
    if not _passes_property_filters(
        mol, mw_min, mw_max, logp_min, logp_max, hbd_max, hba_max, rot_max
    ):
        return None
    try:
        canonical = Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return None
    return canonical, zinc_id


# ---------- Download ----------


def _download_tranche(tranche: str, cache_dir: Path) -> Optional[Path]:
    """Download a ZINC20 2D tranche .smi file to cache_dir; return local path or None."""
    prefix = tranche[:2]
    url = ZINC20_TRANCHE_URL.format(prefix=prefix, tranche=tranche)
    target = cache_dir / f"{tranche}.smi"
    if target.exists() and target.stat().st_size > 0:
        logger.info(f"cached: {target.name}")
        return target
    cache_dir.mkdir(parents=True, exist_ok=True)
    logger.info(f"downloading {url}")
    try:
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "Mozilla/5.0 (protein_docking/zinc_fetch)"},
        )
        with urllib.request.urlopen(req, timeout=60) as resp, open(target, "wb") as fh:
            shutil.copyfileobj(resp, fh)
    except Exception as e:
        logger.warning(f"download failed for {tranche}: {e}")
        if target.exists():
            target.unlink()
        return None
    if target.stat().st_size == 0:
        target.unlink()
        logger.warning(f"empty tranche file for {tranche}, skipped")
        return None
    return target


def _iter_smi_lines(path: Path):
    """Yield lines from a .smi file, skipping the SMILES header if present."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        first = True
        for line in fh:
            if first:
                first = False
                # ZINC20 tranches have a header: "smiles zinc_id"
                if line.lower().startswith("smiles"):
                    continue
            yield line


# ---------- Main ----------


@app.command()
def main(
    output_path: Path = INTERIM_DATA_DIR / "easydock_input" / "ligands_zinc20.smi",
    # Broad drug-like filters; rely on docking score for selectivity.
    # ZINC20 2D tranches skew hydrophilic, so we keep logP lower bound permissive.
    mw_min: float = 80.0,
    mw_max: float = 350.0,
    logp_min: float = -1.0,
    logp_max: float = 5.0,
    hbd_max: int = 3,
    hba_max: int = 8,
    rotatable_max: int = 8,
    # ZINC20 2D tranches: large pools spanning MW 200-325 and wide logP range.
    # Selected empirically from files.docking.org/2D/ by probing MW/logP stats.
    tranches: list[str] = typer.Option(
        ["BBED", "BBEE", "CBED", "CBEE", "DBED"],
        "--tranche",
        help="ZINC20 2D tranche codes; repeat flag for multiple.",
    ),
    cache_dir: Path = EXTERNAL_DATA_DIR / "zinc20_cache",
    source_file: Optional[Path] = typer.Option(
        None,
        help="Use an existing SMI file instead of downloading ZINC20 tranches.",
    ),
    n_workers: int = 32,
):
    """Build a filtered, deduped ligand library and write as tab-delimited SMI."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # 1. Collect source SMI files
    smi_files: list[Path] = []
    if source_file is not None:
        if not source_file.exists():
            raise typer.BadParameter(f"source_file not found: {source_file}")
        smi_files.append(source_file)
    else:
        for t in tranches:
            p = _download_tranche(t, cache_dir)
            if p is not None:
                smi_files.append(p)
    if not smi_files:
        raise RuntimeError("No input SMI files available (downloads failed).")
    logger.info(f"input files: {len(smi_files)}")

    # 2. Parallel filter
    filter_args = (mw_min, mw_max, logp_min, logp_max, hbd_max, hba_max, rotatable_max)

    def _line_iter():
        for p in smi_files:
            for line in _iter_smi_lines(p):
                yield (line, *filter_args)

    kept: dict[str, str] = {}  # canonical_smiles -> zinc_id (dedupe)
    n_in = 0
    with mp.Pool(processes=n_workers, initializer=_init_worker) as pool:
        for result in tqdm(
            pool.imap_unordered(_process_line, _line_iter(), chunksize=1000),
            desc="filtering",
            unit="mol",
        ):
            n_in += 1
            if result is None:
                continue
            canonical, zinc_id = result
            if canonical not in kept:
                kept[canonical] = zinc_id

    logger.info(
        f"input={n_in:,} passed_filter_and_dedup={len(kept):,} "
        f"({100*len(kept)/max(n_in,1):.2f}%)"
    )

    # 3. Write tab-delimited SMI (easydock format); keep all that passed filters.
    with open(output_path, "w") as fh:
        for smi, zid in kept.items():
            fh.write(f"{smi}\t{zid}\n")
    logger.success(f"wrote {len(kept):,} ligands to {output_path}")


if __name__ == "__main__":
    app()
