# Human-GEM iMAT tool

This tool takes a gene-expression table and sample metadata (one control group,
one case group), builds per-sample reaction activity on the Human-GEM 1.12.0
metabolic model with iMAT (original TROPPO dense formulation), and compares the groups: a Fisher test per
reaction, a Python reporter-like subsystem analysis, and plots. Optionally it
sets the expression of chosen genes to `0` in chosen **case** samples, keeps the
control results fixed, and runs a second analysis so you can see what changes.
Input files are never edited. It runs in your browser (a local page, nothing is
uploaded anywhere); a terminal version is included too. R is not needed.

## Quick start (Linux)

1. Unzip the folder anywhere, e.g. `~/imat_tool-1.0.0`.
2. Double-click **`start.sh`** (choose "Run" / "Execute" if asked), or in a
   terminal run `./start.sh`.
3. The first launch creates a private Python environment in `.venv` inside the
   folder and downloads the tested package versions (a few minutes, internet
   needed once). A terminal window shows the progress.
4. Your browser opens the tool. Keep the terminal window open while you work;
   closing it (or pressing Ctrl+C) stops the tool.

Optional: `./install-desktop-shortcut.sh` adds a "Human-GEM iMAT" entry to the
application menu and an icon on the desktop. Remove them with
`./install-desktop-shortcut.sh --uninstall`. Run the installer again if you move
the folder.

Windows: double-click `start.bat` (**untested**; needs Python 3.10 from
python.org). macOS: run `python3.10 imat_gui.py` in the folder (untested).

## Linux AppImage (single file, no Python needed)

`imat_tool-1.0.0-x86_64.AppImage` contains Python 3.10, all packages and gurobipy.
Make it executable (`chmod +x`, or file properties -> "Allow executing") and
double-click it, or run `./imat_tool-1.0.0-x86_64.AppImage` (`--no-browser`,
`--port N`, `--cli` for the terminal version). Results, uploads and caches go to
`~/imat_tool_results` (change with `IMAT_HOME=/path`). Needs glibc 2.27 or newer
(2018+ distributions). If it fails with a FUSE error, install `fuse`/`libfuse2`
or run it with `--appimage-extract-and-run`.

## Requirements

- **Python 3.10** (exactly 3.10; only for the first setup). The launcher looks
  for `python3.10`, `python3` (if it is 3.10), uv- and pyenv-managed Pythons.
  Install it with:
  - Fedora: `sudo dnf install python3.10`
  - Ubuntu: `sudo add-apt-repository ppa:deadsnakes/ppa && sudo apt install python3.10 python3.10-venv`
  - Any distro: `uv python install 3.10` (https://docs.astral.sh/uv/)
  - Another interpreter: `IMAT_PYTHON=/path/to/python3.10 ./start.sh`
- **Adaptive resources:** each persistent worker loads the full model once and
  receives independent samples from a queue. Auto starts one worker, then scales
  up subject to logical CPU slots, measured system CPU and available
  RAM/commit, with an estimated per-worker budget (all real solvers 12 GiB;
  estimates, not hard memory limits) and a system reserve. Manual Worker limit
  is a ceiling, not a guaranteed concurrency count. Set `IMAT_WORKERS=auto`
  or a positive integer; advanced overrides `IMAT_WORKER_RAM_GIB` and
  `IMAT_CPU_TARGET` set planning estimates, not enforced limits. Gurobi, CPLEX, HiGHS and CBC divide
  their thread budget between the initially memory-feasible workers. Finished
  checkpoints and input/output order are preserved for newly tagged dense runs.
  Old, untagged checkpoints are not reused, because their formulation is unknown.
- **Disk:** about 2 GB for `.venv` plus space for `results/`.
- Your system Python is never modified. To reset the environment, delete `.venv`.

## Optional multi-solver support (experimental)

The Solver step includes Gurobi, GLPK, CPLEX, SCIP, HiGHS and CBC.
Optional packages are installed only when requested, using the existing constraints
file. Restart the tool afterward. Selection runs three small original TROPPO iMAT
tests in an isolated process and reports missing packages, licensing and native
library problems. CPLEX also checks a problem with more than 1,000 variables.
A failed or unchecked optional solver cannot start a run; there is no silent
solver fallback. CLI users can choose an optional solver by name.

CPLEX uses the COBAMP/optlang interface. For SCIP, HiGHS and CBC the original
TROPPO dense matrix is built through COBAMP/GLPK without optimizing it, and the
unchanged coefficients, variable types, bounds and objective are passed directly
to the selected native solver. TROPPO still extracts the reaction indices.
The adapters require proof of optimality and check the returned solution against
the original dense matrix before accepting any checkpoint. They use the normal
nonzero-coefficient native solver API; there is no sparse iMAT reformulation.
Native adapters can temporarily hold both models, so measured peak RAM may exceed
the 12 GiB scheduling estimate. Full Human-GEM and Windows validation are pending;
there is no guarantee of faster solves or matching alternative reaction sets.

Run the optional solver checks with `python test_multi_solver.py --native`
in the installed tool environment. Results are kept separate by solver and
formulation. Solver availability tests do not constitute scientific validation
of a full Human-GEM run.

## Solver: Gurobi and GLPK

**GLPK (free) is supported but very slow on the full Human-GEM model; Gurobi is
strongly recommended.** Expect often more than 10 minutes per sample with GLPK.

- Free academic licenses: https://www.gurobi.com/academia/academic-program-and-licenses/
  Create an account with your university e-mail, request a "Named-User Academic"
  license, and run the `grbgetkey <key>` command shown on the license page
  (`grbgetkey` comes with the Gurobi download from gurobi.com; run it on the
  university network or VPN). It writes `gurobi.lic`, usually to your home folder.
- The tool finds a license in `~/gurobi.lic`, `~/.gurobi/gurobi.lic` or via the
  `GRB_LICENSE_FILE` variable automatically. Otherwise, in the GUI **Solver** step
  choose "Gurobi with a license file", enter the path to `gurobi.lic` and press
  **Check license**. The file stays where it is; do not copy it into this folder.
- The Gurobi Python package (`gurobipy` 11.0.3) is installed automatically
  into `.venv` when you choose Gurobi (GUI Solver step or terminal version);
  internet access is needed for that once.

## Input files

The GUI shows these examples and validates files before a run. The bundled demo
can be loaded with one click.

Expression is a tab-separated `.tsv` or `.tsv.gz` file with one gene per row:

```text
gene_id         gene_name  biotype          sample_01  sample_02
ENSG00000000003 TSPAN6     protein_coding   12.4       11.8
ENSG00000000005 TNMD       protein_coding   8.9        9.1
```

`gene_id` and `biotype` are required; `gene_name` is optional. Sample columns
must be numeric. The tool keeps `protein_coding` rows, computes low/high cutoffs,
and maps Ensembl gene IDs to Human-GEM.

Metadata is tab-separated with exactly `sample_id` and `group` columns:

```text
sample_id  group
sample_01  ctrl
sample_02  Parkinson
```

Use exactly one control group and one case group. Common control labels
(`control`, `ctrl`, `healthy`, `normal`, ...) are detected; otherwise you choose
which group is the control. The case label can be any disease name. Sample IDs
must match the expression columns exactly and use letters, digits, `_`, `-`, `.`.

An optional target list is tab-separated with `sample_id` and `gene_id`
(`reason` optional), e.g. `demo_data/sample_gene_targets_example.tsv`. Targets
must be Human-GEM genes in **case** samples; control targets are rejected.

## Outputs

Everything is written under `results/` in this folder:

- `results/step2/run_NNN/` - processed expression and reaction scores
- `results/expression_only/run_NNN/` - iMAT matrix, Fisher table, reporter-like
  table, three PNG plots
- `results/target_zeroed/run_NNN/` - target audit, zeroing quality check,
  per-sample reaction changes, iMAT matrix, Fisher and reporter-like tables

Each stage has `summary.txt` (for reading) and `analysis_summary.tsv` (for
tables). In the GUI, **Results history** lists all runs, with "Open results
folder" and "Download zip". iMAT checkpoints are reused when you rerun matching
samples. These are reaction activity results, not exported sample-specific GEM
files.

## Demo data

`demo_data/*_4_control_4_ad*` is a **synthetic** cohort of 4 control + 4 "AD"
samples (plus a 10 + 10 version and a target list). The label "ad" is only an
example; your own data can use any disease label. The **Example results** page
shows a finished Gurobi run of this demo. Demo results are for testing the
software, not biological or clinical findings.

## Reaction filter (BH option)

By default (recommended) reactions with Fisher raw p < 0.05 go into the
reporter-like analysis - this is the original method. An advanced option uses
BH-adjusted p < 0.05 instead. **Not recommended:** with small cohorts Fisher
p-values cannot become small enough, so BH usually leaves zero reactions and the
reporter-like step has nothing to analyse. The reporter-like step reports its
own permutation-based corrected p-values.

## Model (bundled Human-GEM 1.12.0 or your own SBML file)

The default is the bundled `model/Human-GEM-1.12.0.xml` (SHA-256 checked before
every run, results verified against the original tool). To use another SBML
file, e.g. a newer Human-GEM release, choose "My own SBML model file" on the
Solver step of the GUI and press "Check model"; for the terminal version set
`IMAT_MODEL=/path/to/model.xml`. The tool reads the model once, derives its
reaction/gene/subsystem index with the same rule as `reference/model_index.tsv.gz`
(cached in `<results>/.cache/model_index/`) and records the model (name, path,
SHA-256) in each run's `run_info.json`. Requirements: the reactions MAR09034,
MAR09048 and MAR13082 (their bounds are part of the method) and gene IDs that
match the expression file. Custom-model results are not verified; checkpoints and
target-zeroing never mix runs of different models.

The SBML text is read by Python and handed to libsbml as a string, so models in
folders with non-English characters (e.g. `C:\Users\Şükrü\...`) load correctly.
When a model cannot be loaded, the message names the cause (missing/empty file,
not SBML, or Gurobi failing to start because of its license).

## Reporter-like analysis

The reporter-like stage is a Python translation of the earlier R calculation:
the Fisher threshold, subsystem aggregation, and 1,000 permutations (seed
20261010) are the same. Python and R use different random permutations, so
corrected p-values can differ slightly near a significance threshold. On the
supplied synthetic 20-sample reference result, all 105 subsystem scores matched
numerically, corrected p-values had Pearson correlation 0.9995, and the top 10
subsystems matched. The number with corrected p < 0.05 was 9 in Python versus 10
in R; one borderline subsystem crossed the threshold.

## Terminal version

```bash
./start-cli.sh                      # or: python3.10 patient_specific_imat_run.py
```

It asks the same questions as the GUI: expression file (Enter = demo), metadata,
control label, solver (it checks Gurobi; otherwise enter a `gurobi.lic` path or
type **No** for GLPK), BH filter (default no), then optionally a target list.

GUI options: `./start.sh --port 8080` (fixed port), `./start.sh --no-browser`
(only print the address).

## Troubleshooting

- **Browser did not open:** copy the address printed in the terminal
  (`Human-GEM iMAT GUI: http://127.0.0.1:PORT`) into your browser.
- **Port in use** (with `--port`): choose another port or omit `--port`; by
  default a free port is picked.
- **Double-click does nothing:** run `./start.sh` in a terminal to see messages;
  make it executable with `chmod +x start.sh start-cli.sh`.
- **"Python 3.10 is required" / not found:** install it (see Requirements).
- **Package installation failed:** check the internet connection, delete `.venv`,
  start again. After moving the folder, deleting `.venv` is also the safest fix.
- **Out of memory / the computer freezes:** budgets are estimates, not hard RAM caps; close other programs or run with one
  worker: `IMAT_WORKERS=1 ./start.sh`.
- **Gurobi license errors:** "license expired" or "not valid on this host" means
  a new academic key is needed (`grbgetkey`, on the university network or VPN).
  Check that the path points to the `.lic` file itself, not a folder. If Gurobi
  still fails you can choose GLPK (slow). If your user folder name contains
  non-English characters, copy `gurobi.lic` to a plain path such as
  `C:\gurobi\gurobi.lic` and choose "Gurobi with a license file".
- **"Something went wrong reading the SBML model" (older versions):** fixed in
  1.0.1. The real cause was a user folder with non-English characters or a Gurobi
  license that could not start; the message now names it.

## Licences and versions

- Human-GEM 1.12.0 (SysBioChalmers), CC BY 4.0: `third_party_licenses/`. Its
  SHA-256 is checked before every iMAT run.
- Python packages are installed from PyPI under their own licences. The exact
  tested versions are in `requirements.txt` and `constraints.txt` (e.g. cobra
  0.26.3 needs pydantic 1; the constraints file keeps installs reproducible).
- Gurobi is commercial software with free academic licenses; it is not bundled.
