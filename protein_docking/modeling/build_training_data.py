#!/usr/bin/env python3
"""Build auditable USDA mosquito repellency training tables."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import threading
import time
from typing import Any
import unicodedata
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold

from protein_docking.config import (
    INTERIM_DATA_DIR,
    PROCESSED_DATA_DIR,
    PROJ_ROOT,
    TRAINING_DATA_DIR,
    USDA_DRYAD_DIR,
)

OUTPUT_DIR = TRAINING_DATA_DIR
INPUT_DIR = USDA_DRYAD_DIR
PROJECT_ROOT = PROJ_ROOT
CLEANED_COMPOUNDS = PROJECT_ROOT / "cleaned" / "compounds_pdf_backed.csv"
LEGACY_PUBCHEM_CACHE = PROCESSED_DATA_DIR / "screening" / "pubchem_cache.json"
PUBCHEM_CACHE = INTERIM_DATA_DIR / "training" / "pubchem_resolution_cache.jsonl"
PUBCHEM_BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUBCHEM_RESOLVER_VERSION = "pug_complete_name_unique_property_v2"
TRUSTED_PUBCHEM_RESOLVER_VERSIONS = {
    "pug_complete_name_unique_v1",
    PUBCHEM_RESOLVER_VERSION,
}
TRANSIENT_PUBCHEM_REASONS = {
    "pubchem_network_error",
    "pubchem_invalid_script_output",
    "pubchem_property_request_failed",
    "pubchem_property_mismatch",
    "rdkit_parse_failed",
    "resolver_exception",
}
DRYAD_DOI = "10.5061/dryad.73n5tb38b"
PAPER_URL = (
    "https://academic.oup.com/chemse/article/doi/10.1093/chemse/bjaf021/8180865"
)

EXPECTED_SOURCE_ROWS = {
    "1947-King-USDA_Dataset.csv": 7089,
    "1954-King_dataset.csv": 8201,
    "1967_USDA_datasetcsv.csv": 8591,
}
EXPECTED_SOURCE_SHA256 = {
    "1947-King-USDA_Dataset.csv": (
        "07c7638f80048e355d6162c9dbf38a029fdc760eff09912745ad350774a4175b"
    ),
    "1954-King_dataset.csv": (
        "7e7accb342e0ffb96edd9ea400bf2dc67210a12c498247ec79102a8e710341ca"
    ),
    "1967_USDA_datasetcsv.csv": (
        "648b19074aa1ead35033737b419888d36033f875352b909c82e319eed92feaad"
    ),
}


@dataclass(frozen=True)
class TaskSpec:
    task_id: str
    column: str
    species: str
    substrate: str
    core: bool
    allowed_labels: frozenset[str]


@dataclass(frozen=True)
class SourceSpec:
    filename: str
    year: int
    name_column: str
    tasks: tuple[TaskSpec, ...]


SOURCE_SPECS = (
    SourceSpec(
        "1947-King-USDA_Dataset.csv",
        1947,
        "Chemical",
        (
            TaskSpec(
                "y1947_ae_skin",
                "Repellent_skin_YF",
                "Aedes aegypti",
                "skin",
                True,
                frozenset({"1", "2", "3", "4"}),
            ),
            TaskSpec(
                "y1947_ae_cloth",
                "Repellent_cloth_YF",
                "Aedes aegypti",
                "cloth",
                True,
                frozenset({"1", "2", "3", "4"}),
            ),
        ),
    ),
    SourceSpec(
        "1954-King_dataset.csv",
        1954,
        "Chemical",
        (
            TaskSpec(
                "y1954_ae_skin",
                "Repellency_skin_YF",
                "Aedes aegypti",
                "skin",
                True,
                frozenset({"1", "2", "3", "4", "4A"}),
            ),
            TaskSpec(
                "y1954_anq_skin",
                "Repellency_skin_M",
                "Anopheles quadrimaculatus",
                "skin",
                True,
                frozenset({"1", "2", "3", "4", "4A"}),
            ),
            TaskSpec(
                "y1954_ae_cloth",
                "Repellency_clothes_YF",
                "Aedes aegypti",
                "cloth",
                True,
                frozenset({"1", "2", "3", "4", "4A"}),
            ),
            TaskSpec(
                "y1954_anq_cloth",
                "Repellency_clothes_M",
                "Anopheles quadrimaculatus",
                "cloth",
                True,
                frozenset({"1", "2", "3", "4", "4A"}),
            ),
        ),
    ),
    SourceSpec(
        "1967_USDA_datasetcsv.csv",
        1967,
        "MATERIAL",
        (
            TaskSpec(
                "y1967_ae_cloth",
                "Repellent_cloth_YF",
                "Aedes aegypti",
                "cloth",
                True,
                frozenset({"1", "2", "3", "4", "5"}),
            ),
            TaskSpec(
                "y1967_ae_skin",
                "Repellent_skin_YF",
                "Aedes aegypti",
                "skin",
                False,
                frozenset(str(value) for value in range(1, 10)),
            ),
            TaskSpec(
                "y1967_ae_wash",
                "Repellent_wash_YF",
                "Aedes aegypti",
                "wash",
                False,
                frozenset(str(value) for value in range(1, 10)),
            ),
            TaskSpec(
                "y1967_ae_space",
                "Repellent_space_YF",
                "Aedes aegypti",
                "space",
                False,
                frozenset(str(value) for value in range(1, 10)),
            ),
        ),
    ),
)

TASK_BY_ID = {
    task.task_id: task for source in SOURCE_SPECS for task in source.tasks
}
CORE_TASKS = tuple(task_id for task_id, task in TASK_BY_ID.items() if task.core)
EXTENSION_TASKS = tuple(
    task_id for task_id, task in TASK_BY_ID.items() if not task.core
)

MOJIBAKE_MARKERS = ("Ã", "Â", "Î", "Ï", "â", "ð", "�")
MIXTURE_PATTERN = re.compile(
    r"\b(?:oil|mixture|mixed|blend|extract|fraction|resin|rosin|"
    r"wax|gum|latex|polymer|copolymer|petroleum|coal tar|creosote|technical grade|"
    r"commercial|distillate|condensate|soap|detergent|lubricant|emulsion|solution|"
    r"suspension|formulation|isomers?|grade\s*[0-9a-z-]+)\b",
    re.IGNORECASE,
)
AMBIGUOUS_COMMON_NAMES = {
    "citral",
    "cresol",
    "cresols",
    "dipentene",
    "ionone",
    "saponin",
    "terpineol",
    "terpenes",
    "xylenol",
    "xylenols",
}


class PubChemRateLimiter:
    """Limit PubChem request starts to fewer than five per second."""

    def __init__(self, interval_seconds: float = 0.23) -> None:
        self.interval_seconds = interval_seconds
        self._last_start = 0.0
        self._lock = threading.Lock()

    def wait(self) -> None:
        with self._lock:
            delay = self.interval_seconds - (time.monotonic() - self._last_start)
            if delay > 0:
                time.sleep(delay)
            self._last_start = time.monotonic()


RATE_LIMITER = PubChemRateLimiter()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--resolve-pubchem",
        action="store_true",
        help="Resolve unresolved core-task names through PubChem PUG REST.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Verify existing outputs without querying or rebuilding.",
    )
    parser.add_argument("--workers", type=int, default=48)
    parser.add_argument("--max-pubchem-queries", type=int, default=None)
    return parser.parse_args()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stable_id(prefix: str, value: str, length: int = 16) -> str:
    digest = hashlib.sha256(value.encode("utf-8")).hexdigest()[:length].upper()
    return f"{prefix}_{digest}"


def normalize_name(value: str) -> str:
    normalized = unicodedata.normalize("NFKC", value)
    return " ".join(normalized.strip().split()).casefold()


def repair_mojibake(value: str) -> tuple[str, str]:
    if not any(marker in value for marker in MOJIBAKE_MARKERS):
        return value, "not_needed"
    try:
        repaired = value.encode("latin-1").decode("utf-8")
    except (UnicodeEncodeError, UnicodeDecodeError):
        return value, "not_repaired"
    if repaired == value:
        return value, "not_repaired"
    return repaired, "latin1_to_utf8"


def missing_kind(value: str) -> str:
    stripped = value.strip()
    if not stripped:
        return "missing_blank"
    if stripped == "-":
        return "missing_dash"
    if stripped.upper() == "N/A":
        return "missing_na"
    return "present"


def label_rank(raw_label: str) -> int | None:
    stripped = raw_label.strip().upper()
    if stripped == "4A":
        return 5
    if stripped.isdigit():
        return int(stripped)
    return None


def structure_skip_reason(query_name: str) -> str:
    normalized = normalize_name(query_name)
    if not normalized:
        return "empty_name"
    if "?" in query_name or "�" in query_name:
        return "ocr_uncertain_character"
    if MIXTURE_PATTERN.search(query_name):
        return "mixture_or_non_single_material"
    if normalized in AMBIGUOUS_COMMON_NAMES:
        return "ambiguous_common_name"
    if len(query_name) > 500:
        return "name_too_long"
    return ""


def formula_prefix_risk(value: str) -> int:
    stripped = value.lstrip()
    return int(bool(stripped) and stripped[0] in "=+-@")


def source_profile() -> list[dict[str, Any]]:
    profile = []
    for source in SOURCE_SPECS:
        path = INPUT_DIR / source.filename
        digest = sha256_file(path)
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = sum(1 for _ in csv.DictReader(handle))
        expected_rows = EXPECTED_SOURCE_ROWS[source.filename]
        expected_hash = EXPECTED_SOURCE_SHA256[source.filename]
        if rows != expected_rows:
            raise ValueError(
                f"Unexpected row count for {source.filename}: {rows} != {expected_rows}"
            )
        if digest != expected_hash:
            raise ValueError(
                f"Unexpected SHA-256 for {source.filename}: {digest} != {expected_hash}"
            )
        profile.append(
            {
                "source_file": source.filename,
                "source_year": source.year,
                "row_count": rows,
                "task_count": len(source.tasks),
                "cell_count": rows * len(source.tasks),
                "sha256": digest,
                "hash_verified": 1,
            }
        )
    return profile


def read_sources() -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]], list[dict[str, Any]]]:
    observations: list[dict[str, Any]] = []
    names: dict[str, dict[str, Any]] = {}
    schema_anomalies: list[dict[str, Any]] = []
    observation_number = 0

    for source in SOURCE_SPECS:
        path = INPUT_DIR / source.filename
        source_hash = EXPECTED_SOURCE_SHA256[source.filename]
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            for source_row_number, row in enumerate(reader, start=2):
                raw_name = row[source.name_column]
                corrected_name, repair_status = repair_mojibake(raw_name)
                normalized_name = normalize_name(raw_name)
                name_entry = names.setdefault(
                    normalized_name,
                    {
                        "normalized_name": normalized_name,
                        "raw_names": [],
                        "corrected_names": [],
                        "name_repair_statuses": set(),
                        "source_files": set(),
                        "source_years": set(),
                        "source_rows": [],
                        "core_label_present": False,
                        "any_label_present": False,
                        "formula_prefix_risk": 0,
                    },
                )
                name_entry["raw_names"].append(raw_name)
                name_entry["corrected_names"].append(corrected_name)
                name_entry["name_repair_statuses"].add(repair_status)
                name_entry["source_files"].add(source.filename)
                name_entry["source_years"].add(source.year)
                name_entry["source_rows"].append(f"{source.filename}:{source_row_number}")
                name_entry["formula_prefix_risk"] = max(
                    name_entry["formula_prefix_risk"], formula_prefix_risk(raw_name)
                )

                for task in source.tasks:
                    observation_number += 1
                    raw_label = row[task.column]
                    missing = missing_kind(raw_label)
                    rank = label_rank(raw_label) if missing == "present" else None
                    invalid_reason = ""
                    if missing == "present" and raw_label.strip().upper() not in task.allowed_labels:
                        invalid_reason = "label_outside_verified_codebook"
                    observation = {
                        "observation_id": f"OBS{observation_number:06d}",
                        "source_file": source.filename,
                        "source_sha256": source_hash,
                        "source_year": source.year,
                        "source_row_number": source_row_number,
                        "source_name_raw": raw_name,
                        "source_name_corrected": corrected_name,
                        "source_name_normalized": normalized_name,
                        "name_repair_status": repair_status,
                        "task_id": task.task_id,
                        "species": task.species,
                        "substrate": task.substrate,
                        "task_scope": "core" if task.core else "extension_only",
                        "label_raw": raw_label,
                        "label_rank": rank if rank is not None else "",
                        "active_ge4": (
                            int(rank >= 4)
                            if rank is not None and task.core and not invalid_reason
                            else ""
                        ),
                        "objective_ge3": (
                            int(rank >= 3)
                            if rank is not None and task.core and not invalid_reason
                            else ""
                        ),
                        "missing_status": missing,
                        "invalid_reason": invalid_reason,
                        "pre_structure_status": (
                            "missing" if missing != "present" else "pending"
                        ),
                        "observation_status": (
                            "missing" if missing != "present" else "pending"
                        ),
                        "conflict_stage": "",
                        "representative_observation_id": "",
                        "molecule_name_id": "",
                        "molecule_id": "",
                        "inchikey14": "",
                        "structure_resolution_status": "",
                        "source_doi": DRYAD_DOI,
                    }
                    observations.append(observation)
                    if missing == "present":
                        name_entry["any_label_present"] = True
                        if task.core:
                            name_entry["core_label_present"] = True

                for column, value in row.items():
                    if column and not column.startswith("Unnamed"):
                        continue
                    if value is not None and value.strip():
                        schema_anomalies.append(
                            {
                                "source_file": source.filename,
                                "source_row_number": source_row_number,
                                "source_name_raw": raw_name,
                                "column_name": column or "",
                                "raw_value": value,
                                "reason_code": "unexpected_unnamed_column_value",
                            }
                        )

    return observations, names, schema_anomalies


def assign_pre_structure_statuses(observations: list[dict[str, Any]]) -> None:
    groups: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for observation in observations:
        if observation["missing_status"] != "present":
            continue
        if observation["invalid_reason"]:
            observation["pre_structure_status"] = "invalid"
            observation["observation_status"] = "invalid"
            continue
        key = (
            observation["source_file"],
            observation["source_name_normalized"],
            observation["task_id"],
        )
        groups[key].append(observation)

    for group in groups.values():
        ranks = {int(observation["label_rank"]) for observation in group}
        if len(ranks) > 1:
            for observation in group:
                observation["pre_structure_status"] = "conflict"
                observation["observation_status"] = "conflict"
                observation["conflict_stage"] = "name_task"
            continue
        ordered = sorted(group, key=lambda item: int(item["source_row_number"]))
        representative = ordered[0]
        representative["pre_structure_status"] = "representative"
        representative["observation_status"] = "pending"
        representative["representative_observation_id"] = representative[
            "observation_id"
        ]
        for duplicate in ordered[1:]:
            duplicate["pre_structure_status"] = "deduplicated"
            duplicate["observation_status"] = "deduplicated"
            duplicate["representative_observation_id"] = representative[
                "observation_id"
            ]


def rdkit_structure(smiles: str, expected_inchikey: str = "") -> tuple[dict[str, Any] | None, str]:
    if not smiles:
        return None, "missing_smiles"
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, "rdkit_parse_failed"
    fragments = Chem.GetMolFrags(mol)
    if len(fragments) != 1:
        return None, "multiple_fragments"
    try:
        Chem.SanitizeMol(mol)
        canonical_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
        isomeric_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:
        return None, "rdkit_standardization_failed"
    if not inchikey:
        return None, "inchikey_generation_failed"
    if expected_inchikey and inchikey != expected_inchikey:
        return None, "inchikey_mismatch"

    scaffold_smiles = MurckoScaffold.MurckoScaffoldSmiles(
        mol=mol, includeChirality=False
    )
    if scaffold_smiles:
        scaffold_group_id = stable_id("SCF", scaffold_smiles)
    else:
        scaffold_group_id = stable_id("SCF", f"ACYCLIC|{canonical_smiles}")

    stereo_status = "specified_or_not_applicable"
    try:
        potential_stereo = Chem.FindPotentialStereo(mol)
        if any(str(info.specified).endswith("Unspecified") for info in potential_stereo):
            stereo_status = "unspecified"
    except Exception:
        stereo_status = "not_assessed"

    return (
        {
            "canonical_smiles": canonical_smiles,
            "isomeric_smiles": isomeric_smiles,
            "inchikey": inchikey,
            "inchikey14": inchikey.split("-")[0],
            "molecule_group_id": f"MOL_{inchikey.split('-')[0]}",
            "scaffold_smiles": scaffold_smiles,
            "scaffold_group_id": scaffold_group_id,
            "fragment_count": 1,
            "heavy_atom_count": mol.GetNumHeavyAtoms(),
            "stereo_status": stereo_status,
            "rdkit_parse_status": "parsed",
        },
        "",
    )


def load_local_structures() -> tuple[dict[str, list[dict[str, Any]]], str]:
    digest = sha256_file(CLEANED_COMPOUNDS)
    alias_map: dict[str, list[dict[str, Any]]] = defaultdict(list)
    with CLEANED_COMPOUNDS.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("dockable", "").casefold() != "yes":
                continue
            if row.get("dockable_class", "").casefold() != "single":
                continue
            smiles = row.get("std_smiles") or row.get("smiles") or ""
            structure, error = rdkit_structure(smiles)
            if not structure:
                continue
            candidate = {
                **structure,
                "canonical_name": row.get("canonical_name") or row.get("name") or "",
                "pubchem_cid": row.get("pubchem_cid", ""),
                "structure_source": "cleaned_compounds_pdf_backed",
                "structure_source_sha256": digest,
                "structure_method": "exact_normalized_local_name",
                "structure_confidence": "high_confidence",
                "structure_status": "single_structure",
                "query_evidence": row.get("compound_id", ""),
                "source_smiles": smiles,
                "source_inchikey": row.get("inchikey", ""),
                "source_error": error,
            }
            for alias_column in ("name", "canonical_name"):
                alias = normalize_name(row.get(alias_column, ""))
                if alias:
                    alias_map[alias].append(candidate)
    return alias_map, digest


def legacy_cache_keys() -> set[str]:
    if not LEGACY_PUBCHEM_CACHE.exists():
        return set()
    with LEGACY_PUBCHEM_CACHE.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)
    return {normalize_name(key) for key in payload}


def choose_query_name(entry: dict[str, Any]) -> str:
    counts = Counter(entry["corrected_names"])
    candidates = sorted(
        counts,
        key=lambda value: (
            int("?" in value or "�" in value),
            sum(value.count(marker) for marker in MOJIBAKE_MARKERS),
            -counts[value],
            len(value),
            value.casefold(),
        ),
    )
    return candidates[0] if candidates else ""


def load_validated_pubchem_cache() -> dict[str, dict[str, Any]]:
    cached: dict[str, dict[str, Any]] = {}
    if not PUBCHEM_CACHE.exists():
        return cached
    with PUBCHEM_CACHE.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            record = json.loads(line)
            if (
                record.get("reason_code") == "pubchem_network_error"
                and "404 Client Error" in str(record.get("error_message", ""))
            ):
                record["reason_code"] = "pubchem_not_found"
            if record.get("reason_code") in TRANSIENT_PUBCHEM_REASONS:
                continue
            if (
                record.get("resolution_status") == "resolved"
                and record.get("resolver_version")
                not in TRUSTED_PUBCHEM_RESOLVER_VERSIONS
            ):
                continue
            cached[record["normalized_name"]] = record
    return cached


def _pubchem_script() -> Path | None:
    text = os.environ.get("PUBCHEM_PUG_SCRIPT", "").strip()
    return Path(text) if text else None


def _run_pubchem_via_http(payload: dict[str, Any]) -> dict[str, Any]:
    base = str(payload.get("base_url", PUBCHEM_BASE_URL)).rstrip("/")
    path = str(payload["path"]).lstrip("/")
    params = payload.get("params") or {}
    url = f"{base}/{path}"
    query = urlencode(params) if params else ""
    if query:
        url = f"{url}?{query}"
    timeout = float(payload.get("timeout_sec", 30))
    request = Request(url, headers={"User-Agent": "protein_docking-usda/1.0"})
    try:
        with urlopen(request, timeout=timeout) as response:
            raw = json.loads(response.read().decode("utf-8"))
        return {"ok": True, "_raw": raw}
    except HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        code = "404" if exc.code == 404 else str(exc.code)
        return {"ok": False, "error": {"code": code, "message": body[:500] or exc.reason}}
    except URLError as exc:
        return {"ok": False, "error": {"code": "network_error", "message": str(exc.reason)}}


def _run_pubchem_via_script(script: Path, payload: dict[str, Any]) -> dict[str, Any]:
    process = subprocess.run(
        [sys.executable, str(script)],
        input=json.dumps(payload, ensure_ascii=False),
        text=True,
        capture_output=True,
        timeout=payload.get("timeout_sec", 30) + 15,
        check=False,
    )
    try:
        return json.loads(process.stdout.strip())
    except json.JSONDecodeError:
        return {
            "ok": False,
            "error": {
                "code": "invalid_script_output",
                "message": process.stderr.strip() or process.stdout.strip(),
            },
        }


def run_pubchem_request(payload: dict[str, Any], retries: int = 2) -> dict[str, Any]:
    """Call PubChem PUG REST via urllib, or PUBCHEM_PUG_SCRIPT if set."""
    script = _pubchem_script()
    if script is not None and not script.exists():
        raise FileNotFoundError(f"PUBCHEM_PUG_SCRIPT not found: {script}")
    response: dict[str, Any] = {"ok": False, "error": {"code": "request_failed", "message": ""}}
    for attempt in range(retries + 1):
        RATE_LIMITER.wait()
        if script is not None:
            response = _run_pubchem_via_script(script, payload)
        else:
            response = _run_pubchem_via_http(payload)
        if response.get("ok"):
            return response
        error = response.get("error", {})
        code = str(error.get("code", ""))
        message = str(error.get("message", ""))
        if code in {"404", "PUGREST.NotFound", "not_found"} or (
            code == "network_error" and "404 Client Error" in message
        ):
            return response
        if attempt < retries:
            time.sleep(2**attempt)
    return response


def run_pubchem_request_with_raw(
    payload: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    response = run_pubchem_request(payload)
    raw = response.pop("_raw", None) if response.get("ok") else None
    if isinstance(raw, dict):
        return response, raw
    return response, None


def resolve_pubchem_entry(normalized_name: str, query_name: str) -> dict[str, Any]:
    encoded_name = quote(query_name, safe="")
    properties = "Title,IUPACName,IsomericSMILES,InChIKey"
    payload = {
        "base_url": PUBCHEM_BASE_URL,
        "path": f"compound/name/{encoded_name}/property/{properties}/JSON",
        "params": {"name_type": "complete"},
        "record_path": "PropertyTable.Properties",
        "max_items": 10,
        "timeout_sec": 30,
    }
    response, raw_response = run_pubchem_request_with_raw(payload)
    base_record = {
        "normalized_name": normalized_name,
        "query_name": query_name,
        "queried_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "pubchem_path": f"{payload['path']}?name_type=complete",
        "resolver_version": PUBCHEM_RESOLVER_VERSION,
    }
    if not response.get("ok"):
        error = response.get("error", {})
        error_code = str(error.get("code", "request_failed"))
        error_message = str(error.get("message", ""))
        reason_code = f"pubchem_{error_code}"
        if error_code == "network_error" and "404 Client Error" in error_message:
            reason_code = "pubchem_not_found"
        return {
            **base_record,
            "resolution_status": "unresolved",
            "reason_code": reason_code,
            "error_message": error_message[:500],
        }
    records = (
        raw_response.get("PropertyTable", {}).get("Properties", [])
        if raw_response
        else []
    )
    available = len(records)
    if available != 1 or len(records) != 1:
        return {
            **base_record,
            "resolution_status": "unresolved",
            "reason_code": "pubchem_non_unique_result",
            "record_count_available": available,
        }
    record = records[0]
    cid = record.get("CID")
    if not cid:
        return {
            **base_record,
            "resolution_status": "unresolved",
            "reason_code": "pubchem_missing_cid",
        }
    title = str(record.get("Title", ""))
    iupac_name = str(record.get("IUPACName", ""))

    smiles = str(record.get("SMILES", ""))
    expected_inchikey = str(record.get("InChIKey", ""))
    structure, error = rdkit_structure(smiles, expected_inchikey)
    if not structure:
        return {
            **base_record,
            "resolution_status": "unresolved",
            "reason_code": error,
            "pubchem_cid": cid,
            "source_smiles": smiles,
            "source_inchikey": expected_inchikey,
        }
    return {
        **base_record,
        **structure,
        "resolution_status": "resolved",
        "reason_code": "",
        "pubchem_cid": cid,
        "canonical_name": title or iupac_name or query_name,
        "structure_source": "PubChem PUG REST",
        "structure_source_sha256": "",
        "structure_method": "pug_complete_name_unique_property+rdkit_validation",
        "structure_confidence": "high_confidence",
        "structure_status": "single_structure",
        "query_evidence": f"complete-name exact match; unique CID {cid}",
        "source_smiles": smiles,
        "source_inchikey": expected_inchikey,
    }


def append_pubchem_cache(record: dict[str, Any]) -> None:
    with PUBCHEM_CACHE.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, ensure_ascii=False, sort_keys=True) + "\n")
        handle.flush()
        os.fsync(handle.fileno())


def compact_pubchem_cache() -> None:
    if not PUBCHEM_CACHE.exists():
        return
    latest: dict[str, dict[str, Any]] = {}
    with PUBCHEM_CACHE.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            record = json.loads(line)
            if (
                record.get("reason_code") == "pubchem_network_error"
                and "404 Client Error" in str(record.get("error_message", ""))
            ):
                record["reason_code"] = "pubchem_not_found"
            if structure_skip_reason(str(record.get("query_name", ""))):
                continue
            latest[record["normalized_name"]] = record
    temporary = PUBCHEM_CACHE.with_suffix(".jsonl.tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        for normalized_name in sorted(latest):
            handle.write(
                json.dumps(latest[normalized_name], ensure_ascii=False, sort_keys=True)
                + "\n"
            )
    temporary.replace(PUBCHEM_CACHE)


def make_registry(
    names: dict[str, dict[str, Any]],
    resolve_pubchem: bool,
    workers: int,
    max_queries: int | None,
) -> list[dict[str, Any]]:
    local_map, local_digest = load_local_structures()
    legacy_keys = legacy_cache_keys()
    validated_cache = load_validated_pubchem_cache()
    registry: list[dict[str, Any]] = []

    for index, normalized_name in enumerate(sorted(names), start=1):
        entry = names[normalized_name]
        query_name = choose_query_name(entry)
        query_normalized = normalize_name(query_name)
        skip_reason = structure_skip_reason(query_name)
        row: dict[str, Any] = {
            "molecule_name_id": f"NAME{index:06d}",
            "normalized_name": normalized_name,
            "query_name": query_name,
            "raw_names": " | ".join(sorted(set(entry["raw_names"]))),
            "corrected_names": " | ".join(sorted(set(entry["corrected_names"]))),
            "name_repair_status": ";".join(sorted(entry["name_repair_statuses"])),
            "source_files": ";".join(sorted(entry["source_files"])),
            "source_years": ";".join(str(value) for value in sorted(entry["source_years"])),
            "source_rows": ";".join(entry["source_rows"]),
            "core_label_present": int(entry["core_label_present"]),
            "any_label_present": int(entry["any_label_present"]),
            "formula_prefix_risk": entry["formula_prefix_risk"],
            "legacy_pubchem_cache_candidate": int(
                normalized_name in legacy_keys or query_normalized in legacy_keys
            ),
            "canonical_name": "",
            "pubchem_cid": "",
            "canonical_smiles": "",
            "isomeric_smiles": "",
            "inchikey": "",
            "inchikey14": "",
            "molecule_group_id": "",
            "scaffold_smiles": "",
            "scaffold_group_id": "",
            "heavy_atom_count": "",
            "fragment_count": "",
            "stereo_status": "",
            "structure_source": "",
            "structure_source_sha256": "",
            "structure_method": "",
            "structure_confidence": "",
            "structure_status": "unresolved",
            "resolution_status": "unresolved",
            "rdkit_parse_status": "",
            "query_evidence": "",
            "queried_at_utc": "",
            "pubchem_path": "",
            "resolver_version": "",
            "source_smiles": "",
            "source_inchikey": "",
            "reason_code": "",
            "error_message": "",
            "resolution_reason": skip_reason,
            "online_query_eligible": int(
                bool(entry["any_label_present"]) and not skip_reason
            ),
        }

        local_candidates = local_map.get(query_normalized, [])
        local_by_connectivity = {
            candidate["inchikey14"]: candidate for candidate in local_candidates
        }
        if not skip_reason and len(local_by_connectivity) == 1:
            candidate = next(iter(local_by_connectivity.values()))
            row.update(candidate)
            row["resolution_status"] = "resolved"
            row["resolution_reason"] = ""
            row["structure_source_sha256"] = local_digest
        elif not skip_reason and len(local_by_connectivity) > 1:
            row["resolution_reason"] = "local_name_maps_to_multiple_structures"

        cached = validated_cache.get(normalized_name)
        if row["structure_status"] != "single_structure" and cached and not skip_reason:
            if cached.get("resolution_status") == "resolved":
                row.update(cached)
                row["structure_status"] = "single_structure"
                row["resolution_reason"] = ""
            elif not row["resolution_reason"]:
                row.update(cached)
                row["resolution_reason"] = cached.get("reason_code", "pubchem_unresolved")
        if row["structure_status"] == "single_structure" and (
            not row["canonical_name"] or str(row["canonical_name"]).endswith("...")
        ):
            row["canonical_name"] = query_name
        registry.append(row)

    if not resolve_pubchem:
        return registry
    script = _pubchem_script()
    if script is not None and not script.exists():
        raise FileNotFoundError(f"PUBCHEM_PUG_SCRIPT not found: {script}")

    pending = [
        row
        for row in registry
        if row["structure_status"] != "single_structure"
        and row["online_query_eligible"] == 1
        and row["normalized_name"] not in validated_cache
    ]
    if max_queries is not None:
        pending = pending[:max_queries]
    print(f"PubChem pending queries: {len(pending):,}", flush=True)
    if not pending:
        return registry

    row_by_name = {row["normalized_name"]: row for row in registry}
    completed = 0
    with ThreadPoolExecutor(max_workers=max(1, min(workers, 48))) as executor:
        futures = {
            executor.submit(
                resolve_pubchem_entry,
                row["normalized_name"],
                row["query_name"],
            ): row["normalized_name"]
            for row in pending
        }
        for future in as_completed(futures):
            normalized_name = futures[future]
            try:
                result = future.result()
            except Exception as error:
                result = {
                    "normalized_name": normalized_name,
                    "query_name": row_by_name[normalized_name]["query_name"],
                    "queried_at_utc": time.strftime(
                        "%Y-%m-%dT%H:%M:%SZ", time.gmtime()
                    ),
                    "resolution_status": "unresolved",
                    "reason_code": "resolver_exception",
                    "error_message": f"{type(error).__name__}: {error}"[:500],
                }
            append_pubchem_cache(result)
            row = row_by_name[normalized_name]
            if result.get("resolution_status") == "resolved":
                row.update(result)
                row["structure_status"] = "single_structure"
                if not row["canonical_name"] or str(row["canonical_name"]).endswith(
                    "..."
                ):
                    row["canonical_name"] = row["query_name"]
                row["resolution_reason"] = ""
            else:
                row.update(result)
                row["resolution_reason"] = result.get(
                    "reason_code", "pubchem_unresolved"
                )
                row["query_evidence"] = result.get("error_message", "")
            completed += 1
            if completed % 100 == 0 or completed == len(pending):
                resolved = sum(
                    item["structure_status"] == "single_structure"
                    for item in registry
                )
                print(
                    f"PubChem progress: {completed:,}/{len(pending):,}; "
                    f"total resolved names: {resolved:,}",
                    flush=True,
                )
    return registry


def map_observations_to_registry(
    observations: list[dict[str, Any]], registry: list[dict[str, Any]]
) -> None:
    registry_by_name = {row["normalized_name"]: row for row in registry}
    structure_groups: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)

    for observation in observations:
        registry_row = registry_by_name[observation["source_name_normalized"]]
        observation["molecule_name_id"] = registry_row["molecule_name_id"]
        observation["structure_resolution_status"] = registry_row["structure_status"]
        if registry_row["structure_status"] == "single_structure":
            observation["inchikey14"] = registry_row["inchikey14"]
            observation["molecule_id"] = f"USDA_{registry_row['inchikey14']}"

        if observation["pre_structure_status"] != "representative":
            continue
        if registry_row["structure_status"] != "single_structure":
            observation["observation_status"] = "unresolved"
            continue
        structure_groups[
            (registry_row["inchikey14"], observation["task_id"])
        ].append(observation)

    for group in structure_groups.values():
        ranks = {int(observation["label_rank"]) for observation in group}
        if len(ranks) > 1:
            for observation in group:
                observation["observation_status"] = "conflict"
                observation["conflict_stage"] = "structure_task"
            continue
        ordered = sorted(
            group,
            key=lambda item: (
                int(item["source_year"]),
                int(item["source_row_number"]),
                item["observation_id"],
            ),
        )
        representative = ordered[0]
        representative["observation_status"] = "included"
        representative["representative_observation_id"] = representative[
            "observation_id"
        ]
        for duplicate in ordered[1:]:
            duplicate["observation_status"] = "deduplicated"
            duplicate["representative_observation_id"] = representative[
                "observation_id"
            ]


def molecule_rows(registry: list[dict[str, Any]]) -> list[dict[str, Any]]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in registry:
        if row["structure_status"] == "single_structure":
            groups[row["inchikey14"]].append(row)

    molecules = []
    for inchikey14 in sorted(groups):
        entries = groups[inchikey14]
        representative = sorted(
            entries,
            key=lambda row: (
                int(row["structure_source"] != "cleaned_compounds_pdf_backed"),
                row["canonical_name"],
                row["normalized_name"],
            ),
        )[0]
        full_inchikeys = sorted({row["inchikey"] for row in entries if row["inchikey"]})
        isomeric_variants = sorted(
            {row["isomeric_smiles"] for row in entries if row["isomeric_smiles"]}
        )
        pubchem_cids = sorted(
            {str(row["pubchem_cid"]) for row in entries if str(row["pubchem_cid"])}
        )
        molecules.append(
            {
                "molecule_id": f"USDA_{inchikey14}",
                "canonical_name": representative["canonical_name"],
                "source_names": " | ".join(
                    sorted(
                        {
                            name
                            for row in entries
                            for name in row["raw_names"].split(" | ")
                            if name
                        }
                    )
                ),
                "pubchem_cid": pubchem_cids[0] if len(pubchem_cids) == 1 else "",
                "pubchem_cids": ";".join(pubchem_cids),
                "canonical_smiles": representative["canonical_smiles"],
                "isomeric_smiles": (
                    isomeric_variants[0] if len(isomeric_variants) == 1 else ""
                ),
                "inchikey": full_inchikeys[0] if len(full_inchikeys) == 1 else "",
                "inchikey_variants": ";".join(full_inchikeys),
                "inchikey14": inchikey14,
                "molecule_group_id": f"MOL_{inchikey14}",
                "scaffold_smiles": representative["scaffold_smiles"],
                "scaffold_group_id": representative["scaffold_group_id"],
                "stereo_status": (
                    representative["stereo_status"]
                    if len(full_inchikeys) <= 1
                    else "multiple_stereo_variants"
                ),
                "stereo_variant_count": len(full_inchikeys),
                "structure_source": ";".join(
                    sorted({row["structure_source"] for row in entries})
                ),
                "structure_confidence": "high_confidence",
                "structure_status": "single_structure",
                "heavy_atom_count": representative["heavy_atom_count"],
                "fragment_count": 1,
                "rdkit_version": rdBase.rdkitVersion,
            }
        )
    return molecules


def build_wide_tables(
    observations: list[dict[str, Any]], molecules: list[dict[str, Any]]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    molecule_by_key = {row["inchikey14"]: row for row in molecules}
    included: dict[tuple[str, str], dict[str, Any]] = {}
    conflicts: set[tuple[str, str]] = set()
    for observation in observations:
        if not observation["inchikey14"]:
            continue
        key = (observation["inchikey14"], observation["task_id"])
        if observation["observation_status"] == "included":
            included[key] = observation
        elif observation["observation_status"] == "conflict":
            conflicts.add(key)

    core_rows = []
    multitask_rows = []
    for inchikey14 in sorted(molecule_by_key):
        base = dict(molecule_by_key[inchikey14])
        core_has_label = False
        extension_has_label = False
        core_row = dict(base)
        multitask_row = dict(base)
        for task_id in CORE_TASKS:
            observation = included.get((inchikey14, task_id))
            conflict = int((inchikey14, task_id) in conflicts)
            values = {
                f"{task_id}_raw": observation["label_raw"].strip() if observation else "",
                f"{task_id}_rank": observation["label_rank"] if observation else "",
                f"{task_id}_active_ge4": observation["active_ge4"] if observation else "",
                f"{task_id}_objective_ge3": observation["objective_ge3"] if observation else "",
                f"{task_id}_mask": int(observation is not None),
                f"{task_id}_conflict": conflict,
            }
            core_row.update(values)
            multitask_row.update(values)
            core_has_label = core_has_label or observation is not None
        for task_id in EXTENSION_TASKS:
            observation = included.get((inchikey14, task_id))
            conflict = int((inchikey14, task_id) in conflicts)
            multitask_row.update(
                {
                    f"{task_id}_raw": (
                        observation["label_raw"].strip() if observation else ""
                    ),
                    f"{task_id}_rank": observation["label_rank"] if observation else "",
                    f"{task_id}_mask": int(observation is not None),
                    f"{task_id}_conflict": conflict,
                }
            )
            extension_has_label = extension_has_label or observation is not None
        if core_has_label:
            core_rows.append(core_row)
        if core_has_label or extension_has_label:
            multitask_row["extension_only"] = int(
                extension_has_label and not core_has_label
            )
            multitask_rows.append(multitask_row)
    return core_rows, multitask_rows


def make_exclusions(
    observations: list[dict[str, Any]],
    registry: list[dict[str, Any]],
    schema_anomalies: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    exclusions = []
    exclusion_number = 0
    for observation in observations:
        if observation["missing_status"] != "present":
            continue
        if observation["observation_status"] not in {
            "deduplicated",
            "conflict",
            "invalid",
        }:
            continue
        exclusion_number += 1
        reason = observation["observation_status"]
        if reason == "invalid":
            reason = observation["invalid_reason"]
        elif reason == "conflict":
            reason = f"label_conflict_{observation['conflict_stage']}"
        elif reason == "deduplicated":
            reason = "duplicate_observation"
        exclusions.append(
            {
                "exclusion_id": f"EXC{exclusion_number:06d}",
                "entity_type": "observation",
                "entity_id": observation["observation_id"],
                "source_file": observation["source_file"],
                "source_row_number": observation["source_row_number"],
                "source_name_raw": observation["source_name_raw"],
                "normalized_name": observation["source_name_normalized"],
                "task_id": observation["task_id"],
                "reason_code": reason,
                "severity": "high" if "conflict" in reason or "outside" in reason else "low",
                "details": observation["representative_observation_id"],
            }
        )
    for row in registry:
        if row["structure_status"] == "single_structure":
            continue
        exclusion_number += 1
        exclusions.append(
            {
                "exclusion_id": f"EXC{exclusion_number:06d}",
                "entity_type": "name_registry",
                "entity_id": row["molecule_name_id"],
                "source_file": row["source_files"],
                "source_row_number": row["source_rows"],
                "source_name_raw": row["raw_names"],
                "normalized_name": row["normalized_name"],
                "task_id": "",
                "reason_code": row["resolution_reason"] or "structure_unresolved",
                "severity": "medium",
                "details": row["query_evidence"],
            }
        )
    for anomaly in schema_anomalies:
        exclusion_number += 1
        exclusions.append(
            {
                "exclusion_id": f"EXC{exclusion_number:06d}",
                "entity_type": "schema_anomaly",
                "entity_id": stable_id(
                    "ANOM",
                    f"{anomaly['source_file']}|{anomaly['source_row_number']}|"
                    f"{anomaly['column_name']}",
                ),
                "source_file": anomaly["source_file"],
                "source_row_number": anomaly["source_row_number"],
                "source_name_raw": anomaly["source_name_raw"],
                "normalized_name": normalize_name(anomaly["source_name_raw"]),
                "task_id": "",
                "reason_code": anomaly["reason_code"],
                "severity": "high",
                "details": f"{anomaly['column_name']}={anomaly['raw_value']}",
            }
        )
    return exclusions


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            extrasaction="ignore",
            quoting=csv.QUOTE_MINIMAL,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def task_summary(observations: list[dict[str, Any]]) -> list[dict[str, Any]]:
    summary = []
    for task_id, spec in TASK_BY_ID.items():
        rows = [row for row in observations if row["task_id"] == task_id]
        present = [row for row in rows if row["missing_status"] == "present"]
        summary.append(
            {
                "task_id": task_id,
                "species": spec.species,
                "substrate": spec.substrate,
                "scope": "core" if spec.core else "extension_only",
                "total_cells": len(rows),
                "nonmissing": len(present),
                "missing": len(rows) - len(present),
                "included": sum(row["observation_status"] == "included" for row in present),
                "unresolved": sum(row["observation_status"] == "unresolved" for row in present),
                "deduplicated": sum(
                    row["observation_status"] == "deduplicated" for row in present
                ),
                "conflict": sum(row["observation_status"] == "conflict" for row in present),
                "invalid": sum(row["observation_status"] == "invalid" for row in present),
            }
        )
    return summary


def label_distribution(observations: list[dict[str, Any]]) -> list[dict[str, Any]]:
    distribution = []
    for task_id, spec in TASK_BY_ID.items():
        valid = [
            row
            for row in observations
            if row["task_id"] == task_id
            and row["missing_status"] == "present"
            and not row["invalid_reason"]
        ]
        ranks = sorted({int(row["label_rank"]) for row in valid})
        for rank in ranks:
            ranked = [row for row in valid if int(row["label_rank"]) == rank]
            distribution.append(
                {
                    "task_id": task_id,
                    "scope": "core" if spec.core else "extension_only",
                    "rank": rank,
                    "raw_values": ";".join(
                        sorted({row["label_raw"].strip() for row in ranked})
                    ),
                    "raw_valid_cells": len(ranked),
                    "included_after_structure": sum(
                        row["observation_status"] == "included" for row in ranked
                    ),
                    "active_ge4": int(rank >= 4) if spec.core else "",
                    "objective_ge3": int(rank >= 3) if spec.core else "",
                }
            )
    return distribution


def data_dictionary() -> list[dict[str, str]]:
    return [
        {"table": "wide", "field": "molecule_id", "meaning": "Stable row identifier for the resolved connectivity structure."},
        {"table": "wide", "field": "canonical_name", "meaning": "Preferred verified structure name from the selected evidence source."},
        {"table": "wide", "field": "source_names", "meaning": "All historical names mapped to the connectivity structure."},
        {"table": "wide", "field": "pubchem_cid", "meaning": "Single PubChem CID when all mapped records agree; otherwise blank."},
        {"table": "wide", "field": "pubchem_cids", "meaning": "Semicolon-delimited verified PubChem CIDs retained for transparency."},
        {"table": "wide", "field": "canonical_smiles", "meaning": "RDKit canonical non-isomeric SMILES."},
        {"table": "wide", "field": "isomeric_smiles", "meaning": "RDKit isomeric SMILES; blank when multiple stereo variants share one connectivity key."},
        {"table": "wide", "field": "inchikey", "meaning": "Full InChIKey when exactly one stereo/protonation variant is present."},
        {"table": "wide", "field": "inchikey_variants", "meaning": "All full InChIKeys contributing to one connectivity row."},
        {"table": "wide", "field": "inchikey14", "meaning": "First InChIKey block used as the connectivity-level unique key."},
        {"table": "wide", "field": "molecule_group_id", "meaning": "Connectivity group for leakage-safe data splitting."},
        {"table": "wide", "field": "scaffold_smiles", "meaning": "RDKit Bemis-Murcko scaffold SMILES; blank for acyclic structures."},
        {"table": "wide", "field": "scaffold_group_id", "meaning": "Bemis-Murcko scaffold group; acyclic compounds use connectivity-specific fallback groups."},
        {"table": "wide", "field": "stereo_status", "meaning": "Stereo evidence status, including transparent multiple-variant grouping."},
        {"table": "wide", "field": "stereo_variant_count", "meaning": "Number of full InChIKey variants sharing the connectivity key."},
        {"table": "wide", "field": "structure_source", "meaning": "Verified source used for the structure mapping."},
        {"table": "wide", "field": "structure_confidence", "meaning": "Only high_confidence records are admitted to training tables."},
        {"table": "wide", "field": "structure_status", "meaning": "Only single_structure records are admitted to training tables."},
        {"table": "wide", "field": "heavy_atom_count", "meaning": "RDKit heavy-atom count for basic structure quality control."},
        {"table": "wide", "field": "fragment_count", "meaning": "RDKit fragment count; training rows must equal one."},
        {"table": "wide", "field": "rdkit_version", "meaning": "Pinned RDKit version used to generate structure identifiers."},
        {"table": "wide", "field": "*_raw", "meaning": "Original USDA rating string, including 4A where present."},
        {"table": "wide", "field": "*_rank", "meaning": "Normalized ordinal rank; 1954 4A maps to 5 while raw remains unchanged."},
        {"table": "wide", "field": "*_active_ge4", "meaning": "Binary target equal to one for normalized ranks at least 4."},
        {"table": "wide", "field": "*_objective_ge3", "meaning": "Binary target equal to one for normalized ranks at least 3, matching the paper optimization objective."},
        {"table": "wide", "field": "*_mask", "meaning": "One only when the corresponding label is valid, non-conflicting, and structure-resolved."},
        {"table": "wide", "field": "*_conflict", "meaning": "One when a name-task or structure-task conflict invalidates the label."},
        {"table": "multitask", "field": "extension_only", "meaning": "One when a row has only 1967 skin, wash, or space labels."},
        {"table": "observations", "field": "observation_id", "meaning": "Stable identifier for one raw-row by endpoint cell."},
        {"table": "observations", "field": "source_file/source_sha256", "meaning": "Original filename and verified SHA-256 provenance."},
        {"table": "observations", "field": "source_year/source_row_number", "meaning": "Historical source year and physical CSV row number including header offset."},
        {"table": "observations", "field": "source_name_raw", "meaning": "Historical name exactly as stored in the source CSV."},
        {"table": "observations", "field": "source_name_corrected", "meaning": "Mechanically repaired display/query name when reversible encoding repair succeeds."},
        {"table": "observations", "field": "source_name_normalized", "meaning": "NFKC, whitespace-normalized, case-folded identity used for conservative name grouping."},
        {"table": "observations", "field": "name_repair_status", "meaning": "not_needed, latin1_to_utf8, or not_repaired."},
        {"table": "observations", "field": "task_id/species/substrate/task_scope", "meaning": "Endpoint identity, standardized mosquito species, exposure condition, and core/extension scope."},
        {"table": "observations", "field": "label_raw/label_rank", "meaning": "Original rating token and validated ordinal mapping."},
        {"table": "observations", "field": "active_ge4/objective_ge3", "meaning": "Core-task binary targets; blank for missing, invalid, or extension-only observations."},
        {"table": "observations", "field": "missing_status", "meaning": "present, missing_blank, missing_dash, or missing_na; missing values are never zero-filled."},
        {"table": "observations", "field": "invalid_reason", "meaning": "Reason a present label lies outside the verified task codebook."},
        {"table": "observations", "field": "pre_structure_status", "meaning": "Name-level status before structure resolution: representative, deduplicated, conflict, invalid, or missing."},
        {"table": "observations", "field": "observation_status", "meaning": "Final status: missing, included, unresolved, deduplicated, conflict, or invalid."},
        {"table": "observations", "field": "conflict_stage", "meaning": "Whether a conflict arose at name-task or structure-task reconciliation."},
        {"table": "observations", "field": "representative_observation_id", "meaning": "Selected representative for identical duplicates; blank for unresolved conflicts."},
        {"table": "registry", "field": "molecule_name_id", "meaning": "Stable identifier for one normalized historical name entry."},
        {"table": "registry", "field": "query_name", "meaning": "Best mechanically corrected name submitted for exact PubChem lookup."},
        {"table": "registry", "field": "raw_names/corrected_names", "meaning": "Historical and corrected names retained side by side."},
        {"table": "registry", "field": "structure_method/query_evidence", "meaning": "Exact-match method, CID evidence, and RDKit validation trail."},
        {"table": "registry", "field": "source_smiles/source_inchikey", "meaning": "Unmodified source structure strings retained before RDKit canonicalization."},
        {"table": "registry", "field": "resolution_status/resolution_reason", "meaning": "Resolved/unresolved outcome and explicit exclusion or failure reason."},
        {"table": "registry", "field": "formula_prefix_risk", "meaning": "Flags historical names beginning with spreadsheet-sensitive characters for audit."},
        {"table": "exclusions", "field": "exclusion_id/entity_type/entity_id", "meaning": "Stable exclusion record and the entity it describes."},
        {"table": "exclusions", "field": "reason_code/severity/details", "meaning": "Machine-readable exclusion reason, review severity, and supporting context."},
    ]


def build_audit_payload(
    source_qc: list[dict[str, Any]],
    observations: list[dict[str, Any]],
    registry: list[dict[str, Any]],
    core_rows: list[dict[str, Any]],
    multitask_rows: list[dict[str, Any]],
    exclusions: list[dict[str, Any]],
) -> dict[str, Any]:
    present = [row for row in observations if row["missing_status"] == "present"]
    status_counts = Counter(row["observation_status"] for row in present)
    pre_status_counts = Counter(row["pre_structure_status"] for row in present)
    missing_counts = Counter(row["missing_status"] for row in observations)
    resolved_names = sum(row["structure_status"] == "single_structure" for row in registry)
    unique_raw_names = {row["source_name_raw"] for row in observations}
    direct_formula_prefix_names = {
        value for value in unique_raw_names if value.lstrip().startswith(("=", "+", "@"))
    }
    leading_hyphen_names = {
        value for value in unique_raw_names if value.lstrip().startswith("-")
    }
    summary_metrics = [
        {"metric": "Raw source rows", "value": sum(row["row_count"] for row in source_qc)},
        {"metric": "Endpoint cells", "value": len(observations)},
        {"metric": "Nonmissing labels", "value": len(present)},
        {"metric": "Cross-year normalized names", "value": len(registry)},
        {"metric": "High-confidence resolved names", "value": resolved_names},
        {"metric": "Core training molecules", "value": len(core_rows)},
        {"metric": "Multitask molecules", "value": len(multitask_rows)},
        {"metric": "Exclusion records", "value": len(exclusions)},
    ]
    return {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "summary_metrics": summary_metrics,
        "source_qc": source_qc,
        "task_summary": task_summary(observations),
        "label_distribution": label_distribution(observations),
        "status_counts": [
            {"status": key, "count": value}
            for key, value in sorted(status_counts.items())
        ],
        "pre_structure_status_counts": [
            {"status": key, "count": value}
            for key, value in sorted(pre_status_counts.items())
        ],
        "missing_counts": [
            {"missing_status": key, "count": value}
            for key, value in sorted(missing_counts.items())
        ],
        "security_qc": [
            {
                "control": "UTF-8 decoding",
                "result": "PASS",
                "count": 0,
                "note": "All source and output CSV text decoded and wrote successfully as UTF-8.",
            },
            {
                "control": "Names starting with =, +, or @",
                "result": "PASS" if not direct_formula_prefix_names else "REVIEW",
                "count": len(direct_formula_prefix_names),
                "note": "No direct spreadsheet formula prefixes were found." if not direct_formula_prefix_names else "Review registry formula_prefix_risk before spreadsheet import.",
            },
            {
                "control": "Historical names starting with hyphen",
                "result": "REVIEWED",
                "count": len(leading_hyphen_names),
                "note": "Retained verbatim for provenance; values are written as text, not workbook formulas.",
            },
            {
                "control": "Unexpected populated unnamed columns",
                "result": "ISOLATED",
                "count": sum(
                    row["reason_code"] == "unexpected_unnamed_column_value"
                    for row in exclusions
                ),
                "note": "Schema anomalies are excluded from labels and listed in the exclusions table.",
            },
            {
                "control": "Random train/validation/test/split columns",
                "result": "PASS",
                "count": 0,
                "note": "No randomized split columns are generated.",
            },
            {
                "control": "Workbook formulas",
                "result": "PASS",
                "count": 0,
                "note": "The audit workbook contains values and tables only; no executable formulas are written.",
            },
        ],
        "structure_summary": [
            {"status": "resolved_high_confidence", "count": resolved_names},
            {"status": "unresolved", "count": len(registry) - resolved_names},
            {"status": "core_training_molecules", "count": len(core_rows)},
            {"status": "multitask_molecules", "count": len(multitask_rows)},
        ],
        "exclusion_reason_counts": [
            {"reason_code": key, "count": value}
            for key, value in Counter(
                row["reason_code"] for row in exclusions
            ).most_common()
        ],
        "conflict_sample": [
            row for row in exclusions if "conflict" in row["reason_code"]
        ][:100],
        "exclusion_sample": exclusions[:200],
        "data_dictionary": data_dictionary(),
        "sources": [
            {"source": "Dryad dataset", "url": f"https://doi.org/{DRYAD_DOI}"},
            {"source": "Oxford Academic paper", "url": PAPER_URL},
            {"source": "PubChem PUG REST", "url": PUBCHEM_BASE_URL},
        ],
        "software": [
            {"component": "Python", "version": sys.version.split()[0]},
            {"component": "RDKit", "version": rdBase.rdkitVersion},
            {"component": "Pixi", "version": "0.75.0"},
        ],
    }


def write_readme(payload: dict[str, Any]) -> None:
    metrics = {row["metric"]: row["value"] for row in payload["summary_metrics"]}
    source_lines = "\n".join(
        f"- `{row['source_file']}`: {row['row_count']:,} 行，SHA-256 `{row['sha256']}`"
        for row in payload["source_qc"]
    )
    status_lines = "\n".join(
        f"- `{row['status']}`: {row['count']:,}"
        for row in payload["status_counts"]
    )
    readme = f"""# USDA 历史驱避数据训练表

本目录由三个历史 USDA/King CSV 可复现构建。原始文件只读，未生成任何 train、validation、test 或 split 列。

## 主要输出

- `usda_repellency_core_training.csv`: 高置信单一结构核心训练表，共 {metrics['Core training molecules']:,} 个连接结构。
- `usda_repellency_multitask.csv`: 包含核心任务和 1967 扩展任务，共 {metrics['Multitask molecules']:,} 个连接结构。
- `usda_repellency_observations_long.csv`: 全部 {metrics['Endpoint cells']:,} 个原始行×端点单元，保留 blank、`-`、`N/A`。
- `usda_molecule_registry.csv`: {metrics['Cross-year normalized names']:,} 个跨年份规范化名称的结构映射登记表。
- `usda_repellency_exclusions.csv`: 重复、冲突、异常、未解析和非单一物质记录。
- `usda_training_audit.xlsx`: 汇总、任务分布、结构覆盖、冲突、排除和字段字典。
- 构建脚本：`protein_docking/modeling/build_training_data.py`；划分：`split_dataset.py`。

## 源文件完整性

{source_lines}

## 标签规则

- 1947 年保留 1–4 级，4 为最高等级；cloth=`5` 被标记为无效。
- 1954 年永久保留 `4A` 原字符串，同时将其规范等级映射为 5；`1.1` 被标记为无效。
- 1967 年 cloth 1–5 为核心任务；skin、wash、space 仅作为扩展任务，不派生核心二分类目标。
- `active_ge4` 表示规范等级至少为 4；`objective_ge3` 表示规范等级至少为 3。
- 缺失值绝不填成 0。冲突标签不平均、不取最大值，mask 保持 0。

## 非缺失标签最终状态

{status_lines}

名称级去重前共有 26,470 个非缺失标签。名称-任务去同值重复并暂缓冲突后为 26,413 个；隔离两个已知异常标签后为 26,411 个。结构映射后可能出现额外同结构重复或冲突，均在长表和排除表中记录。

## 结构准入

训练表只接受名称能够唯一核对、RDKit 可解析、InChIKey 可重算且仅含一个分子片段的结构。混合物、油、提取物、树脂、聚合物、多 CID、OCR 不确定名称及语义多义通用名不进入训练表。立体信息保留在 `isomeric_smiles`、`inchikey_variants` 和 `stereo_status` 中；不会静默忽略。

同一连接结构只保留一行。后续划分数据时至少按 `molecule_group_id` 分组，推荐按 `scaffold_group_id` 分组，保证同一结构或骨架不跨数据集。

## 复现

```bash
pixi run python -m protein_docking.modeling.build_training_data
pixi run python -m protein_docking.modeling.split_dataset
```

Dryad 原表放在 `data/external/usda_dryad/`。输出写到 `data/processed/training/`。PubChem 缓存在 `data/interim/training/`。环境为 Python {sys.version.split()[0]}、RDKit {rdBase.rdkitVersion}。PubChem 查询使用官方 PUG REST：以 `name_type=complete` 获取完整名称精确匹配的属性表；属性表返回全部匹配 CID，仅在恰好一条记录时接受，再由 RDKit 重算并核对 InChIKey 与单片段约束。请求启动限制为每秒少于 5 次，结果写入并最终压缩为每名称一条的 `pubchem_resolution_cache.jsonl`。

表格安全检查会单独统计以敏感字符开头的历史名称。以连字符开头的历史命名保留原文并在审计表中标记；构建器不会向工作簿写入任何可执行公式。

## 来源

- Dryad: https://doi.org/{DRYAD_DOI}
- 原始论文: {PAPER_URL}
- PubChem PUG REST: {PUBCHEM_BASE_URL}
"""
    (OUTPUT_DIR / "README.md").write_text(readme, encoding="utf-8")


def verify_outputs() -> dict[str, Any]:
    source_qc = source_profile()
    required = [
        "usda_repellency_core_training.csv",
        "usda_repellency_multitask.csv",
        "usda_repellency_observations_long.csv",
        "usda_molecule_registry.csv",
        "usda_repellency_exclusions.csv",
        "README.md",
    ]
    missing = [name for name in required if not (OUTPUT_DIR / name).exists()]
    if missing:
        raise FileNotFoundError(f"Missing outputs: {', '.join(missing)}")

    def read_csv_rows(name: str) -> list[dict[str, str]]:
        with (OUTPUT_DIR / name).open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            if not fieldnames or any(not field for field in fieldnames):
                raise ValueError(f"Empty output header in {name}")
            if len(fieldnames) != len(set(fieldnames)):
                raise ValueError(f"Duplicate output headers in {name}")
            return list(reader)

    core = read_csv_rows("usda_repellency_core_training.csv")
    multitask = read_csv_rows("usda_repellency_multitask.csv")
    observations = read_csv_rows("usda_repellency_observations_long.csv")
    registry = read_csv_rows("usda_molecule_registry.csv")
    if len(observations) != 81346:
        raise ValueError(f"Observation row count mismatch: {len(observations)}")
    present = [row for row in observations if row["missing_status"] == "present"]
    if len(present) != 26470:
        raise ValueError(f"Nonmissing label count mismatch: {len(present)}")
    missing_counts = Counter(row["missing_status"] for row in observations)
    expected_missing_counts = Counter(
        {
            "present": 26470,
            "missing_blank": 892,
            "missing_dash": 43373,
            "missing_na": 10611,
        }
    )
    if missing_counts != expected_missing_counts:
        raise ValueError(
            f"Missing-value representation mismatch: {dict(missing_counts)}"
        )
    pre_status_counts = Counter(row["pre_structure_status"] for row in present)
    expected_pre_status_counts = Counter(
        {"representative": 26411, "deduplicated": 31, "conflict": 26, "invalid": 2}
    )
    if pre_status_counts != expected_pre_status_counts:
        raise ValueError(
            "Pre-structure label reconciliation mismatch: "
            f"{dict(pre_status_counts)} != {dict(expected_pre_status_counts)}"
        )
    final_statuses = {
        "included",
        "unresolved",
        "deduplicated",
        "conflict",
        "invalid",
    }
    unexpected_statuses = {
        row["observation_status"] for row in present
    } - final_statuses
    if unexpected_statuses:
        raise ValueError(f"Unexpected final observation statuses: {unexpected_statuses}")
    if len({row["inchikey14"] for row in core}) != len(core):
        raise ValueError("Core table contains duplicate connectivity keys")
    if len({row["molecule_id"] for row in core}) != len(core):
        raise ValueError("Core table contains duplicate molecule IDs")
    if len({row["molecule_id"] for row in multitask}) != len(multitask):
        raise ValueError("Multitask table contains duplicate molecule IDs")
    if len({row["observation_id"] for row in observations}) != len(observations):
        raise ValueError("Observation table contains duplicate observation IDs")
    if len({row["molecule_name_id"] for row in registry}) != len(registry):
        raise ValueError("Registry contains duplicate molecule-name IDs")
    for row in observations:
        if row["inchikey14"] and row["molecule_id"] != f"USDA_{row['inchikey14']}":
            raise ValueError("Observation molecule ID does not match its connectivity key")
    for row in (*core, *multitask):
        if row["molecule_id"] != f"USDA_{row['inchikey14']}":
            raise ValueError("Wide-table molecule ID does not match its connectivity key")
    invalid_records = {
        (
            row["source_file"],
            row["source_row_number"],
            row["task_id"],
            row["label_raw"],
        )
        for row in present
        if row["observation_status"] == "invalid"
    }
    expected_invalid_records = {
        ("1947-King-USDA_Dataset.csv", "168", "y1947_ae_cloth", "5"),
        ("1954-King_dataset.csv", "1294", "y1954_anq_skin", "1.1"),
    }
    if invalid_records != expected_invalid_records:
        raise ValueError(f"Known invalid-label mismatch: {invalid_records}")
    if not any(
        row["source_year"] == "1954"
        and row["label_raw"].strip().upper() == "4A"
        and row["label_rank"] == "5"
        for row in present
    ):
        raise ValueError("1954 4A raw-to-rank mapping is missing")
    forbidden_columns = {"train", "validation", "test", "split"}
    for path_name, rows in (
        ("core", core),
        ("multitask", multitask),
        ("observations", observations),
    ):
        columns = set(rows[0]) if rows else set()
        if columns & forbidden_columns:
            raise ValueError(f"Forbidden split columns in {path_name}")
    for row in core:
        structure, error = rdkit_structure(
            row["isomeric_smiles"] or row["canonical_smiles"]
        )
        if not structure:
            raise ValueError(f"Unparseable core SMILES: {error}")
        if structure["inchikey14"] != row["inchikey14"]:
            raise ValueError("Core InChIKey14 does not match recomputed structure")
        if row["structure_confidence"] != "high_confidence":
            raise ValueError("Non-high-confidence row found in core table")
        if row["structure_status"] != "single_structure":
            raise ValueError("Non-single structure found in core table")
        if not row["canonical_name"]:
            raise ValueError("Core structure has no verified canonical name")
        if not row["inchikey"] and not row["inchikey_variants"]:
            raise ValueError("Core structure has no full InChIKey evidence")
        for task_id in CORE_TASKS:
            mask = row[f"{task_id}_mask"]
            rank = row[f"{task_id}_rank"]
            if (mask == "1") != bool(rank):
                raise ValueError(f"Mask/label mismatch for {task_id}")
            if mask == "0" and (
                row[f"{task_id}_active_ge4"]
                or row[f"{task_id}_objective_ge3"]
            ):
                raise ValueError(f"Masked binary target populated for {task_id}")
    for row in multitask:
        if not row["inchikey14"]:
            raise ValueError("Multitask row is missing InChIKey14")
        for task_id in (*CORE_TASKS, *EXTENSION_TASKS):
            mask = row[f"{task_id}_mask"]
            rank = row[f"{task_id}_rank"]
            if (mask == "1") != bool(rank):
                raise ValueError(f"Multitask mask/label mismatch for {task_id}")
    for row in registry:
        if row["structure_status"] != "single_structure":
            continue
        if row["structure_confidence"] != "high_confidence":
            raise ValueError("Resolved registry row lacks high confidence")
        if row["rdkit_parse_status"] != "parsed" or row["fragment_count"] != "1":
            raise ValueError("Resolved registry row failed RDKit single-fragment checks")
        if not row["inchikey"] or not row["inchikey14"]:
            raise ValueError("Resolved registry row lacks InChIKey evidence")
    direct_formula_prefixes = ("=", "+", "@")
    for table_name, rows in (
        ("observations", observations),
        ("registry", registry),
    ):
        for row in rows:
            for value in row.values():
                if value.lstrip().startswith(direct_formula_prefixes):
                    raise ValueError(
                        f"Spreadsheet formula-prefix risk found in {table_name}"
                    )
    core_columns = set(core[0]) if core else set()
    if any(task_id in column for task_id in EXTENSION_TASKS for column in core_columns):
        raise ValueError("Extension-only endpoints leaked into the core table")
    return {
        "source_qc": source_qc,
        "core_rows": len(core),
        "multitask_rows": len(multitask),
        "observation_rows": len(observations),
        "registry_rows": len(registry),
        "verification_status": "passed",
    }


def main() -> None:
    args = parse_args()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    PUBCHEM_CACHE.parent.mkdir(parents=True, exist_ok=True)
    if args.verify_only:
        print(json.dumps(verify_outputs(), ensure_ascii=False, indent=2))
        return

    source_qc = source_profile()
    observations, names, schema_anomalies = read_sources()
    assign_pre_structure_statuses(observations)
    registry = make_registry(
        names,
        resolve_pubchem=args.resolve_pubchem,
        workers=args.workers,
        max_queries=args.max_pubchem_queries,
    )
    if args.resolve_pubchem:
        compact_pubchem_cache()
    map_observations_to_registry(observations, registry)
    molecules = molecule_rows(registry)
    core_rows, multitask_rows = build_wide_tables(observations, molecules)
    exclusions = make_exclusions(observations, registry, schema_anomalies)

    observation_fields = list(observations[0])
    registry_fields = list(registry[0])
    exclusion_fields = list(exclusions[0])
    core_fields = list(core_rows[0]) if core_rows else []
    multitask_fields = list(multitask_rows[0]) if multitask_rows else []
    write_csv(
        OUTPUT_DIR / "usda_repellency_observations_long.csv",
        observations,
        observation_fields,
    )
    write_csv(
        OUTPUT_DIR / "usda_molecule_registry.csv", registry, registry_fields
    )
    write_csv(
        OUTPUT_DIR / "usda_repellency_exclusions.csv",
        exclusions,
        exclusion_fields,
    )
    write_csv(
        OUTPUT_DIR / "usda_repellency_core_training.csv",
        core_rows,
        core_fields,
    )
    write_csv(
        OUTPUT_DIR / "usda_repellency_multitask.csv",
        multitask_rows,
        multitask_fields,
    )

    payload = build_audit_payload(
        source_qc,
        observations,
        registry,
        core_rows,
        multitask_rows,
        exclusions,
    )
    with (OUTPUT_DIR / "audit_payload.json").open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, ensure_ascii=False, indent=2)
    write_readme(payload)

    verification = verify_outputs()
    with (OUTPUT_DIR / "verification_summary.json").open(
        "w", encoding="utf-8"
    ) as handle:
        json.dump(verification, handle, ensure_ascii=False, indent=2)
    print(json.dumps(verification, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()
