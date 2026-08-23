# Protein docking

<a target="_blank" href="https://cookiecutter-data-science.drivendata.org/">
    <img src="https://img.shields.io/badge/CCDS-Project%20template-328F97?logo=cookiecutter" />
</a>

GPU-accelerated virtual screening pipeline for *Anopheles sinensis* CSP/OBP binding proteins (SAP1/SAP2/OBP1) using EasyDock with Vina-GPU docking and gnina CNN rescoring.

## Project Organization

CCDS v2 layout plus docking extras. Full placement rules: `AGENTS.md` §6.

```
├── LICENSE / Makefile / README.md / pixi.toml / pixi.lock / pyproject.toml
├── AGENTS.md          <- Agent policy, including directory constraints
├── HANDOVER.md        <- Current runbook (receptors, 3×3 DB paths)
├── config/            <- Versioned Vina/Gnina YAML and pocket grids (in Git)
├── scripts/           <- Thin shell drivers (screen_*.sh)
├── protein_docking/   <- Project Python package
├── notebooks/         <- Exploration only; no canonical tables/figures
├── docs/              <- Hand-written plans (mkdocs later if needed)
├── reports/           <- Generated figures and summaries
│   └── post_process/figures
├── models/            <- Trained model artifacts
├── references/        <- Bib, dictionaries; PDFs in references/pdfs/ (gitignored)
├── data/              <- gitignored
│   ├── raw/           <- Immutable original dumps
│   ├── external/      <- Third-party libraries
│   ├── interim/       <- Prepared SMI, PDBQT, per-run YAML copies
│   └── processed/     <- Docking DBs, Top-N tables, Gnina rescored DBs
├── sifs/              <- Apptainer images (gitignored). Do not use vinagpu.sif
├── bin/gnina          <- Wrapper → sifs/gnina.sif
└── easydock/          <- Vendored engine (gitignored)
```

--------

