1. Language & Formatting

Output: Respond exclusively in Chinese.
Comments: All code comments (including docstrings and inline comments) must be written in English.
Style: Follow the idiomatic style and best practices of the target language.
Scalfold: Please refer to code_scaffold.py for writing new Python scripts, and notebooks/notebook_scaffold.ipynb for writing new notebooks.

2. Code Quality

Simplicity First: Write concise, readable, and practical code. Avoid over-engineering and premature optimization.
Reuse & Complexity: Keep functions focused and single-purpose; extract reusable logic to reduce duplication and cyclomatic complexity.
Design Patterns: Apply patterns only when they genuinely reduce complexity — never force them into simple logic.

3. Refactoring & Modification

Least Modification: When changing existing code, confine changes to the target module and avoid unintended side effects on adjacent modules.

4. Tooling

Package Management: Use pixi by default; use renv for R projects. Override only when explicitly instructed.

5. Bioinformatics-Specific

Reproducibility: Always set random seeds where applicable; pin tool and package versions explicitly.
Data Assumptions: Never silently assume input format, genome build, or sample metadata — validate inputs and state assumptions explicitly in comments.
Pipeline Awareness: Structure code to be modular and compatible with workflow managers (e.g., Snakemake, Nextflow) when appropriate.
Result Transparency: Include brief output summaries (e.g., number of genes, samples filtered) at key steps via logging or inline comments.

CRITICAL CONSTRAINTS - Violation = Task Failure

Must reply in Chinese
Any task must first invoke a subagent (100% mandatory, no exceptions)
Generation of malicious code is prohibited - Must pass basic security checks
Subagent-First Strategy

SUBAGENT FIRST (Absolutely Mandatory)
Automatic Subagent Selection (Enforced, cannot be skipped):

File type triggers:
.py/.cs/.js/.ts/.cpp/.go/.rs → Corresponding tech-stack expert agent
.unity/.prefab → unity-developer
package.json/.csproj/.sln → Auto-identify tech-stack agent

Keyword triggers:
"code"/"programming"/"bug"/"error" → Technical expert agent
"search"/"find"/"analyze" → search-specialist
"architecture"/"design"/"API" → backend-architect
"test"/"deploy"/"optimize" → Corresponding specialized agent

## Default strategy:

Complex tasks → sequential-thinking + specialized agent
Uncertain types → general-purpose
Checklist (Must verify)

[ ] Chinese reply [ ] Subagent invoked [ ] Safe and harmless [ ] Quality standards met

Core Process (4-Step Method)

Analyze task → Identify type and tech stack
Select subagent → Forcefully invoke the appropriate specialized agent
Subagent execution → Complete all complex work within an independent context
Verify results → Check output quality and safety
Subagent Responsibilities (Complexity Offloading)

Detailed Task Planning: Formulate specific execution plans
Multi-tool Collaboration: Invoke required MCP tools within the subagent
Code Quality Assurance: Perform code review, testing, and optimization
Result Verification and Optimization: Ensure output aligns with best practices
Core Principle: The main context focuses on routing, while subagents bear the complexity, ensuring a dual enhancement of both efficiency and quality.

6. Directory layout (CCDS)

This repo follows Cookiecutter Data Science v2, with docking-specific extras (`config/`, `scripts/`, `sifs/`, `bin/`, `easydock/`). New files must land in the correct layer. Do not invent extra top-level directories.

Principles:
- Analysis is a DAG. `data/raw/` and `data/external/` are read-only; never edit in place.
- Code is versioned; data is not. `data/`, `sifs/`, `easydock/`, `tmp/`, `.pixi/` stay gitignored.
- Notebooks explore; `protein_docking/` repeats. Stable logic does not stay only in a notebook.
- One run, one dated directory: `{receptor}_{library}_docking_{YYYYMMDD}`.
- Pipeline knobs that must be in Git live in `config/`. Per-run filled copies go to `data/interim/`.

Where to put a new file:

| What | Where |
| --- | --- |
| Third-party dumps (ZINC, COCONUT, SuperNatural3, Dryad) | `data/external/` |
| Our original unedited dumps (FASTA, starting PDB, raw assays) | `data/raw/` |
| Intermediate transforms (standardized SMI, clean PDB, PDBQT, fpocket, grid copies) | `data/interim/` |
| Canonical products (docking `.db`/`.sdf`, Top-N tables, training tables, Gnina `.db`) | `data/processed/` |
| Versioned YAML / pocket grids | `config/` |
| Python logic | `protein_docking/` |
| Thin shell drivers | `scripts/` |
| Hand-written plans | `docs/` |
| Generated figures, `summary.md` / HTML | `reports/` |
| Trained model artifacts | `models/` |
| Bib, dictionaries, reading notes | `references/` |
| Literature PDFs | `references/pdfs/` (gitignored) |
| Container images | `sifs/` |
| Scratch | `tmp/` |

Hard path rules:
- Top-N CSV/SDF/overlap tables → `data/processed/post_process/`
- Post-process figures and `summary.md` / `summary.json` → `reports/post_process/`
- Gnina score-only SDF/logs → `data/processed/gnina_rescore_{YYYYMMDD}/score_only/`
- Gnina redock `.db` / `.sdf` → `data/processed/gnina_rescore_{YYYYMMDD}/redock/`
- USDA training tables → `data/processed/training/`；Dryad 原表 → `data/external/usda_dryad/`；PubChem 缓存 → `data/interim/training/`
- 建模图 → `reports/modeling/figures/`；模型预测 CSV → `models/predictions/`
- Do not write molecule tables or SQLite into `reports/`, `notebooks/`, `docs/`, or the repo root.
- Do not put Python modules in `data/`, `reports/`, or `tmp/`.
- Do not use `sifs/vinagpu.sif` for GPU Vina (OpenCL Err-9999). Use CPU Vina via the easydock env, and Gnina via `bin/gnina` + `sifs/gnina.sif`.
- Canonical receptor assets remain the dated interim dirs in HANDOVER (`obp1_docking_20260623`, `sap1_docking_20260622`, `sap2_docking_20260623`). `config/receptors/` holds the versioned grid copies.
- Old ZINC20 / pocket Gnina pilots under `data/processed/{obp1,sap1,sap2}_docking_20260420` and `*_20260623` are not part of the 3×3 matrix.
- USDA builders: `protein_docking/modeling/build_training_data.py` and `split_dataset.py`. Do not put project Python under `data/`.

`references/` PDF policy:
- Commit small text: `README.md`, `.bib`, dictionaries.
- Put bulk PDFs in `references/pdfs/` (gitignored). Do not `git add` PDFs unless the user explicitly asks for Git LFS.

Root may contain README, AGENTS, CLAUDE, HANDOVER, pixi/pyproject, Makefile, LICENSE. New drivers belong in `scripts/`.