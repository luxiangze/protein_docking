"""Prepare ZINC22 fragment library (pdbqt.tgz) for EasyDock.

Reads compressed PDBQT tarballs, converts each molecule to canonical SMILES via
OpenBabel -> RDKit, applies salt stripping / standardization, filters out
oversized/overly-flexible molecules, and deduplicates by canonical SMILES.
"""

from __future__ import annotations

import argparse
import functools
import multiprocessing as mp
from pathlib import Path
import tarfile

from loguru import logger
from openbabel import pybel
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski
from rdkit.Chem.MolStandardize import rdMolStandardize
from tqdm import tqdm

RDLogger.DisableLog("rdApp.*")

_SALT_REMOVER: rdMolStandardize.LargestFragmentChooser | None = None
_NORMALIZER: rdMolStandardize.Normalizer | None = None


def _init_worker() -> None:
    global _SALT_REMOVER, _NORMALIZER
    _SALT_REMOVER = rdMolStandardize.LargestFragmentChooser()
    _NORMALIZER = rdMolStandardize.Normalizer()


def _process_pdbqt(data: str, mol_id: str, mw_max: float, rot_max: int) -> tuple[str, str] | None:
    try:
        obmol = pybel.readstring("pdbqt", data)
    except Exception:  # noqa: BLE001 -- OpenBabel may raise broad errors for malformed PDBQT
        return None
    if not obmol.OBMol.NumAtoms():
        return None
    # OpenBabel -> SDF -> RDKit gives the cleanest RDKit-ready molecule.
    sdf = obmol.write("sdf")
    rdmol = Chem.MolFromMolBlock(sdf, removeHs=False)
    if rdmol is None:
        return None
    try:
        rdmol = _SALT_REMOVER.choose(rdmol)
        rdmol = _NORMALIZER.normalize(rdmol)
    except Exception:  # noqa: BLE001 -- rdMolStandardize may raise various errors for bad molecules
        return None
    if rdmol is None or rdmol.GetNumHeavyAtoms() == 0:
        return None
    if Descriptors.MolWt(rdmol) > mw_max or Lipinski.NumRotatableBonds(rdmol) > rot_max:
        return None
    try:
        smi = Chem.MolToSmiles(rdmol, canonical=True)
    except ValueError:  # SMILES serialization may fail for sanitization edge-cases
        return None
    if not smi:
        return None
    return smi, mol_id


def _process_tgz(tgz_path: Path, mw_max: float, rot_max: int) -> list[tuple[str, str]]:
    results: list[tuple[str, str]] = []
    try:
        with tarfile.open(tgz_path, "r:gz") as tf:
            for member in tf.getmembers():
                if not member.name.endswith(".pdbqt"):
                    continue
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                data = fh.read().decode("utf-8", errors="ignore")
                mol_id = Path(member.name).stem
                res = _process_pdbqt(data, mol_id, mw_max, rot_max)
                if res is not None:
                    results.append(res)
    except tarfile.ReadError:
        logger.warning(f"Skipping non-gzip tarball: {tgz_path}")
    except (OSError, EOFError) as exc:
        logger.warning(f"Error reading {tgz_path}: {exc}")
    return results


def _collect_tgz_paths(zinc22_dir: Path) -> list[Path]:
    return sorted(p for p in zinc22_dir.rglob("*.pdbqt.tgz"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare ZINC22 pdbqt.tgz library for docking.")
    parser.add_argument("zinc22_dir", type=Path, help="Directory containing ZINC22 *.pdbqt.tgz files.")
    parser.add_argument("output_path", type=Path, help="Output SMILES file (SMILES<TAB>ID).")
    parser.add_argument("--mw-max", type=float, default=600.0, help="Maximum molecular weight (Da).")
    parser.add_argument("--rotatable-max", type=int, default=15, help="Maximum rotatable bonds.")
    parser.add_argument("--n-workers", type=int, default=64, help="Number of parallel workers.")
    args = parser.parse_args()

    tgz_paths = _collect_tgz_paths(args.zinc22_dir)
    if not tgz_paths:
        logger.error(f"No *.pdbqt.tgz files found under {args.zinc22_dir}")
        raise SystemExit(1)

    logger.info(f"Found {len(tgz_paths):,} tarballs under {args.zinc22_dir}")
    args.output_path.parent.mkdir(parents=True, exist_ok=True)

    kept: list[tuple[str, str]] = []
    seen_smiles: set[str] = set()
    seen_ids: dict[str, int] = {}
    n_input = 0
    n_failed = 0

    init = _init_worker
    with mp.Pool(processes=args.n_workers, initializer=init) as pool:
        worker = functools.partial(_process_tgz, mw_max=args.mw_max, rot_max=args.rotatable_max)
        for results in tqdm(
            pool.imap_unordered(worker, tgz_paths, chunksize=1),
            total=len(tgz_paths),
            desc="Processing ZINC22 tarballs",
            unit="tgz",
        ):
            n_input += len(results)
            for smi, mol_id in results:
                if smi in seen_smiles:
                    n_failed += 1
                    continue
                seen_smiles.add(smi)
                if mol_id in seen_ids:
                    seen_ids[mol_id] += 1
                    mol_id = f"{mol_id}_dup{seen_ids[mol_id]}"
                else:
                    seen_ids[mol_id] = 0
                kept.append((smi, mol_id))

    logger.info(
        f"input_mols={n_input:,} kept_unique={len(kept):,} "
        f"dropped={n_input - len(kept):,} ({100 * len(kept) / max(n_input, 1):.2f}% kept)"
    )

    with open(args.output_path, "w") as fh:
        for smi, mol_id in kept:
            fh.write(f"{smi}\t{mol_id}\n")
    logger.success(f"Wrote {len(kept):,} ligands to {args.output_path}")


if __name__ == "__main__":
    main()
