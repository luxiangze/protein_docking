"""Prepare a curated natural-product SDF library (e.g. COCONUT, Supernatural3)
for docking: salt-strip, standardize, dedupe by canonical SMILES.

Unlike prepare_ligands.py (ZINC20), no drug-likeness/PAINS filtering is applied
here since these libraries are already curated natural-product sets.
"""

from __future__ import annotations

import multiprocessing as mp
from pathlib import Path
from typing import Optional

import typer
from loguru import logger
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski
from rdkit.Chem.MolStandardize import rdMolStandardize
from tqdm import tqdm

RDLogger.DisableLog("rdApp.*")  # silence RDKit warnings from malformed structures

app = typer.Typer(pretty_exceptions_enable=False)

# ---------- Worker-local singletons (initialized once per subprocess) ----------

_SALT_REMOVER: Optional[rdMolStandardize.LargestFragmentChooser] = None
_NORMALIZER: Optional[rdMolStandardize.Normalizer] = None


def _init_worker() -> None:
    global _SALT_REMOVER, _NORMALIZER
    _SALT_REMOVER = rdMolStandardize.LargestFragmentChooser()
    _NORMALIZER = rdMolStandardize.Normalizer()


def _find_id(mol: Chem.Mol, id_field_name: Optional[str]) -> Optional[str]:
    """Return the compound ID, preferring id_field_name, else an <identifier>-like
    SDF property (case-insensitive), else the mol title."""
    if id_field_name is not None:
        return mol.GetProp(id_field_name) if mol.HasProp(id_field_name) else None
    for prop in mol.GetPropNames():
        if prop.lower() == "identifier":
            return mol.GetProp(prop)
    if mol.HasProp("_Name") and mol.GetProp("_Name"):
        return mol.GetProp("_Name")
    return None


def _process(
    args: tuple[bytes, Optional[str], float, int],
) -> Optional[tuple[str, str]]:
    """Unpickle one mol, strip salts, standardize; return (canonical_smiles, id) or None."""
    mol_bytes, id_field_name, mw_max, rotatable_max = args
    mol = Chem.Mol(mol_bytes)
    mol_id = _find_id(mol, id_field_name)
    if mol_id is None:
        return None
    try:
        mol = _SALT_REMOVER.choose(mol)
        mol = _NORMALIZER.normalize(mol)
    except Exception:
        return None
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None
    # Practical dockability filter: Vina hard-caps active torsions at 32, and
    # oversized/overly flexible ligands (e.g. triglycerides) cannot fit the
    # small OBP/SAP pockets nor reliably embed in 3D.
    if Descriptors.MolWt(mol) > mw_max or Lipinski.NumRotatableBonds(mol) > rotatable_max:
        return None
    try:
        canonical = Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return None
    return canonical, mol_id


def _iter_mol_args(
    sdf_path: Path, id_field_name: Optional[str], mw_max: float, rotatable_max: int
):
    supplier = Chem.MultithreadedSDMolSupplier(str(sdf_path), sanitize=True, removeHs=False)
    for mol in supplier:
        if mol is not None:
            yield mol.ToBinary(Chem.PropertyPickleOptions.AllProps), id_field_name, mw_max, rotatable_max


@app.command()
def main(
    sdf_path: Path,
    output_path: Path,
    id_field_name: Optional[str] = typer.Option(
        None, help="SDF property holding the compound ID; auto-detected if omitted."
    ),
    mw_max: float = 600.0,
    rotatable_max: int = 15,
    n_workers: int = 64,
):
    """Salt-strip, standardize, dedupe an SDF library and write tab-delimited SMI.

    Also drops oversized/overly flexible ligands (MW > mw_max or rotatable bonds
    > rotatable_max) that cannot realistically dock into a small binding pocket
    and often fail 3D embedding or exceed Vina's 32-torsion hard limit.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)

    kept: dict[str, str] = {}  # canonical_smiles -> compound_id (dedupe)
    n_in = 0
    n_dropped = 0
    with mp.Pool(processes=n_workers, initializer=_init_worker) as pool:
        for result in tqdm(
            pool.imap_unordered(
                _process,
                _iter_mol_args(sdf_path, id_field_name, mw_max, rotatable_max),
                chunksize=500,
            ),
            desc=f"processing {sdf_path.name}",
            unit="mol",
        ):
            n_in += 1
            if result is None:
                n_dropped += 1
                continue
            canonical, mol_id = result
            if canonical not in kept:
                kept[canonical] = mol_id

    logger.info(
        f"input={n_in:,} kept_after_dedup={len(kept):,} dropped(no_id/failed/too_big)={n_dropped:,} "
        f"({100 * len(kept) / max(n_in, 1):.2f}% kept)"
    )

    with open(output_path, "w") as fh:
        for smi, mol_id in kept.items():
            fh.write(f"{smi}\t{mol_id}\n")
    logger.success(f"wrote {len(kept):,} ligands to {output_path}")


if __name__ == "__main__":
    app()
