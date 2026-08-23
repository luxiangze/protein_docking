from pathlib import Path

from dotenv import load_dotenv
from loguru import logger

# Load environment variables from .env file if it exists
load_dotenv()

# Paths
PROJ_ROOT = Path(__file__).resolve().parents[1]
logger.info(f"PROJ_ROOT path is: {PROJ_ROOT}")

DATA_DIR = PROJ_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
INTERIM_DATA_DIR = DATA_DIR / "interim"
PROCESSED_DATA_DIR = DATA_DIR / "processed"
EXTERNAL_DATA_DIR = DATA_DIR / "external"

SIFS_DIR = PROJ_ROOT / "sifs"
CONFIG_DIR = PROJ_ROOT / "config"
SCRIPTS_DIR = PROJ_ROOT / "scripts"
DOCS_DIR = PROJ_ROOT / "docs"
REFERENCES_DIR = PROJ_ROOT / "references"

MODELS_DIR = PROJ_ROOT / "models"

REPORTS_DIR = PROJ_ROOT / "reports"
FIGURES_DIR = REPORTS_DIR / "figures"

# Table/figure split: molecule tables live with processed data; plots stay in reports.
POST_PROCESS_TABLES_DIR = PROCESSED_DATA_DIR / "post_process"
POST_PROCESS_REPORTS_DIR = REPORTS_DIR / "post_process"
TRAINING_DATA_DIR = PROCESSED_DATA_DIR / "training"
TRAINING_SPLITS_DIR = TRAINING_DATA_DIR / "splits"
USDA_DRYAD_DIR = EXTERNAL_DATA_DIR / "usda_dryad"
MODELING_FIGURES_DIR = REPORTS_DIR / "modeling" / "figures"
MODELS_PREDICTIONS_DIR = MODELS_DIR / "predictions"


def gnina_rescore_root(run_date: str) -> Path:
    """Return data/processed/gnina_rescore_{YYYYMMDD}."""
    return PROCESSED_DATA_DIR / f"gnina_rescore_{run_date}"

# If tqdm is installed, configure loguru with tqdm.write
# https://github.com/Delgan/loguru/issues/135
try:
    from tqdm import tqdm

    logger.remove(0)
    logger.add(lambda msg: tqdm.write(msg, end=""), colorize=True)
except ModuleNotFoundError:
    pass
