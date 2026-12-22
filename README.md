# Predicted Forced Vital Capacity vs. Predicted Body Weight for Tidal Volume Dosing

## CLIF VERSION

2.1

## Objective

This project investigates whether **predicted forced vital capacity (PFVC)** is a
better scaling factor than **predicted body weight (PBW)** for tidal volume (VT)
dosing in mechanically ventilated ICU patients.

PBW is derived from height and sex alone (Devine formula) and does not account
for age- or race-related differences in lung size. Prior work
([PMC12313249](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12313249/)) showed
that PBW systematically overestimates lung size in older, female, and non-white
patients, which can translate into relatively higher delivered tidal volumes
(VT/PFVC) for those groups despite apparently lung-protective VT/PBW.

This repository replicates that analysis across the CLIF consortium: it derives
PBW and PFVC for each ventilated encounter, characterizes the PBW:PFVC
relationship across demographic strata, and relates VT scaled by each metric to
clinical outcomes.

For a high-level walkthrough of the pipeline and a catalog of every output file,
see [`EXECUTIVE_SUMMARY.md`](EXECUTIVE_SUMMARY.md).

## Required CLIF tables and fields

CLIF version 2.1. The following tables are required:

1. **patient**: `patient_id`, `race_category`, `ethnicity_category`, `sex_category`
2. **hospitalization**: `patient_id`, `hospitalization_id`, `admission_dttm`, `discharge_dttm`, `age_at_admission`, `discharge_category`
3. **adt**: `hospitalization_id`, `in_dttm`, `out_dttm`, `location_category`
4. **vitals**: `hospitalization_id`, `recorded_dttm`, `vital_category`, `vital_value`
   - `vital_category` = 'height_cm', 'weight_kg', 'spo2', 'map'
5. **labs**: `hospitalization_id`, `lab_result_dttm`, `lab_category`, `lab_value`
   - `lab_category` includes 'po2_arterial', 'pco2_arterial', 'creatinine', 'bilirubin_total', 'platelet_count'
6. **medication_admin_continuous**: `hospitalization_id`, `admin_dttm`, `med_category`, `med_dose`, `med_dose_unit`
   - `med_category` = 'norepinephrine', 'epinephrine', 'dopamine', 'dobutamine', 'phenylephrine', 'vasopressin' (vasopressors for SOFA cardiovascular scoring)
7. **patient_assessments**: `hospitalization_id`, `recorded_dttm`, `assessment_category`, `numerical_value`
   - `assessment_category` = 'gcs_total' (for the SOFA neurologic component)
8. **respiratory_support**: `hospitalization_id`, `recorded_dttm`, `device_category`, `mode_category`, `tracheostomy`, `fio2_set`, `peep_set`, `tidal_volume_set`, `tidal_volume_obs`, `resp_rate_set`, `resp_rate_obs`, `plateau_pressure_obs`, `mean_airway_pressure_obs`

The joint models also read three optional tables. Without them the pipeline still runs, and
the logs and panel summary say what was not available:

- **crrt_therapy**: `hospitalization_id`, `recorded_dttm` (the start of continuous renal
  replacement ends the creatinine trajectory)
- **patient_procedures**: `hospitalization_id`, `procedure_billed_dttm`, `procedure_code`
  (intermittent dialysis, CPT 90935/90937/90945/90947 or ICD-10-PCS 5A1D70Z/80Z/90Z,
  also ends it)
- **hospital_diagnosis**: `hospitalization_id`, `diagnosis_code` (ESRD, ICD-10
  N18.5/N18.6/Z99.2: no creatinine trajectory at all)

See the [CLIF data dictionary](https://clif-icu.com/data-dictionary) for
guidance on constructing these tables.

## Cohort identification

Adult ICU encounters (age 18-89: PFVC, and so the exposure, depends on age, and ages
above 89 are withheld under HIPAA Safe Harbor) receiving invasive mechanical ventilation, with
the height and ventilator data needed to compute PBW, PFVC, and delivered tidal
volume. Detailed inclusion/exclusion criteria and attrition are produced by
`cohort/identify.R` and logged to the cohort attrition table. The negative
control is built the same way: patients never invasively ventilated in the stay
(`nosupport`), indexed at their first room-air or nasal-cannula row with S/F < 315
after ICU admission and before any advanced support. When the injury-marker slopes are
compared with it (`06_injury_slopes.R`), both arms count days from ICU admission: the
ventilated patients on IMV within 6 hours of ICU admission, and the controls whose
hypoxemic index falls within 6 hours of it (24 hours as a sensitivity, with the counts
of both reported). A
noninvasive cohort (`niv`) can be built on request, but it is not a control: NIPPV
delivers large, unlimited positive-pressure volumes.

## Key derived variables

- **PBW** — Devine formula (height, sex).
- **PFVC** — GLI-2012 predicted FVC via `rspiro::pred_GLI()` (height, age, sex,
  race/ethnicity; valid ages 3–95).
- **VT/PBW**, **VT/PFVC**, **PBW/PFVC** ratio.
- Driving pressure, compliance, elastance.
- SOFA from the worst values over the 24 hours from the index, scored by
  [clifR](https://github.com/AartikSarma/clifR)'s `compute_sofa()`; SF/PF ratios.
- VFD-28 (ventilator-free days at 28 days).

Lung-protective ventilation is defined as VT/PBW between 6–8 mL/kg.

## The analyses, one script each

PFVC (GLI 2012) is the only estimate of lung size by default. PFVC at age 25, alveolar
volume and TLC are sensitivity analyses (`--sensitivity`).

| Comparison | Script | Results |
|---|---|---|
| Cohorts: ventilated (gated and ungated), the hypoxemic never-intubated control, the per-patient size table | `01_build_cohorts.R` (runs `cohort/`) | intermediates; attrition and distributions in `cross_sectional/` |
| PBW against predicted FVC: who PBW over- or understates, identifiability | `02_size_comparison.R` | `surrogate/` |
| VT/PFVC against VT/PBW, as in the original paper (PMC12313249): Table 1, mortality, AIC, E-values, CONSORT | `03_vt_pfvc_vs_vt_pbw.R` | `cross_sectional/`, `ungated/cross_sectional/` |
| Outcomes: mortality on log PBW + log PFVC | `04_outcomes.R` | `surrogate/` |
| Mechanics: compliance, calibration, tidal volume chosen on pressure support | `05_mechanics.R` | `surrogate/` |
| Injury biomarkers: platelet, creatinine, vasopressor dose (any vasopressor as a sensitivity) and OSI slopes and AKI, with the negative control | `06_injury_slopes.R` | `surrogate/` |
| Injury biomarkers day by day on controlled-mode days: VT/PBW x log PBW/PFVC | `07_injury_lag.R` | `surrogate/` |
| Injury biomarkers with informative dropout: one joint model per marker | `08_injury_joint_model.R` (runs `joint_model/`) | `injury/` |

Shared code is in `code/lib/`, the supplement in `code/supplement/` (off by default),
development and simulation scripts in `code/dev/` (never run at a site).
[`code/README.md`](code/README.md) lists every script and what it writes. Scripts removed
in the December 2026 trim are on `main` before that pull request; older removals are in
the tag `pre-prune-2026-09-19`.

## Outputs

Files live in the data zones of [SOP.md](SOP.md), set in `config/config.json` and
created by `utils/config.R`. By default both working zones sit next to the project
folder, in `../clif_workspace/<repo>/`, never inside it:

- **Core CLIF tables** are read in place from `data_directory` and never copied or written.
- **Intermediates** (`<intermediate_directory>/<site>/`) hold patient-level data and never
  leave the site; a control cohort's sit under `controls/<cohort>/`. They carry no dates:
  `read_parquet()` and `write_parquet()` (`utils/intermediate_io.R`) store every date-time
  as seconds from the hospitalization's admission and restore it, to the microsecond, when
  the file is read, top-code ages at 90, and refuse to write a file with a date, geography
  or identifier column.
- **Results** (`<results_directory>/<site>/`) hold aggregates only. They are sorted by
  manuscript block:

  | Subfolder | Holds | Written by |
  |---|---|---|
  | `cross_sectional/` | VT/PFVC against VT/PBW; the cohort's attrition and distributions | `03`, `cohort/derive_variables.R` |
  | `surrogate/` | size, outcomes, mechanics and the injury-marker slopes | `02`, `04`-`07` |
  | `injury/` | the joint models | `08` (`joint_model/`) |
  | `supplement/` | supplementary analyses (`--supplement`) | `code/supplement/` |
  | `controls/` | the control cohort's own tables; file names carry `<site>_<cohort>` | `cohort/` under `PBWPFVC_COHORT` |
  | `ungated/<block>/` | the same tables for the ventilated cohort without the VT/PBW 6-8 mL/kg entry band | `03` and the supplement, with `PBWPFVC_VTPBW_GATE=0` |

  A script asks `utils/config.R` for its folder with `final_dir_for("<block>")`.

- **Release** (`output/final_no_phi/`, the only data folder in the repository): reviewed
  aggregates that a person copied there with `release_result()`, which refuses a CSV
  with a count below `min_cell_size`. No script writes there.

Re-running a stage updates the results folder in place; the runner first clears a
block whose writers all run, so files from older code do not travel with a return.
No patient-level data is written there, and every table is masked the same way
(`code/lib/masking.R`): a count from 1 to 9 reads `<10`, an estimate for a group that
small is left blank, and the writer refuses a table that still holds such a count. Still
review every file, including counts that can be derived by subtraction, before releasing it. Each pipeline run writes
`run_manifest.json` (git commit, data release, R version) to the results folder.
Folders written by earlier versions of the code (`output/<site>_output/`) hold dated,
patient-level files inside the project folder: delete them after re-running from 01.

**Output file names are an interface between scripts.** Every pooling and figure
script finds its inputs by file-name prefix (`regression_results_long_`, `norm_`,
`jm_`, `injury_`, ...). A prefix may change until the code is distributed to other
sites, but change it together with its readers, in one commit: the pooling scripts in
`code/pooling/` and `joint_model/figures.R`. The December 2026 trim kept every
surviving file name. Once sites
have returned `final/` folders, a renamed prefix orphans their results.

## Running the project

### 1. Configure the site

Copy `config/config_template.json` to `config/config.json` and fill in the site name,
CLIF version, the site's time zone, the folder holding your CLIF tables
(`data_directory`) and the data release. Leave the three output folders empty to use the
defaults outside the project folder, or point them at a workspace that is outside both
the project and the data folder. See [SOP.md](SOP.md) and [config/README.md](config/README.md).

```json
{
  "site_name": "YOUR_SITE",
  "clif_version": "2.1",
  "data_directory": "/path/to/clif_tables",
  "filetype": "parquet",
  "timezone": "US/Pacific",
  "output_directory": "",
  "intermediate_directory": "",
  "results_directory": "",
  "data_release": "YOUR_RELEASE",
  "min_cell_size": 10
}
```

An older `config.json` with `tables_path` and `file_type` is refused with a message
naming the renames.

### 2. Install uvr

[uvr](https://github.com/nbafrank/uvr) manages the R packages. `uvr.toml` lists the
packages the scripts load and `uvr.lock` pins them and everything they depend on;
`uvr sync` installs them into `.uvr/library/`, and `uvr run` runs a script against
that library. Install uvr by following its
[instructions](https://github.com/nbafrank/uvr#installation). Run every script with
`uvr run`, never bare `Rscript`: bare `Rscript` does not see the project library.

Script 03 scores SOFA with clifR, which needs DuckDB's `icu` extension. DuckDB downloads
it on first use from `extensions.duckdb.org`, over plain HTTP. On a machine that cannot
reach that host that way (a secure enclave, or a proxy that carries only HTTPS), put the
file in DuckDB's extension folder once, for the duckdb version in `uvr.lock` (2.0.0 here):
download `https://extensions.duckdb.org/v2.0.0/linux_amd64/icu.duckdb_extension.gz`
(`osx_arm64` on Apple silicon, `windows_amd64` on Windows), unzip it, and save it as
`~/.duckdb/extensions/v2.0.0/<platform>/icu.duckdb_extension` (on Windows, `~` is the
user's home folder). DuckDB then loads it from there without downloading.

### 3. Run the pipeline

One entry point installs the locked packages (`uvr sync`) and runs the stages you
ask for, each script as a clean subprocess. From the repository root:

```bash
uvr run code/00_run_pipeline.R                                   # every core stage
uvr run code/00_run_pipeline.R -- --stages vt                    # one stage
uvr run code/00_run_pipeline.R -- --sensitivity --supplement     # the other sizes and the supplement
uvr run code/00_run_pipeline.R -- --plan                         # what would run, and why
```

The `--` separates uvr's options from the runner's.

| Stage | Script | Rough cost (estimate) |
|---|---|---|
| `cohorts` | `01_build_cohorts.R`; cached, so a current cohort is skipped | minutes to an hour |
| `size`, `vt`, `outcomes`, `mechanics` | `02`-`05` | minutes |
| `injury_slopes`, `injury_lag` | `06`, `07` (`--workers N` fits at a time) | minutes |
| `joint_model` | `08`: eight joint-model fits (platelets, creatinine, vasopressor dose and OSI, adjusted and unadjusted); fits on disk are reused | one to three hours per round of `PAR` fits |
| `supplement` | `supplement/`, with `--supplement` or by name | minutes |

If a step fails the runner stops and names it. `--rebuild` rebuilds the cohorts even
when they are current.

### Joint models

`08_injury_joint_model.R` fits one joint model per marker (JMbayes2) in the ventilated
cohort, day 0 at the index, over 7 days: platelets; creatinine with dialysis
(continuous or intermittent) as a third competing cause and ESRD censored at day 0;
vasopressor dose (the day's highest norepinephrine-equivalent rate, mcg/kg/min, log
scale, on the days a pressor runs);
and the oxygen saturation index (100 x mean airway pressure x FiO2 / SpO2); each
adjusted (age spline, sex, race) and unadjusted. `MARKERS` picks them (default
`platelets,creatinine,pressor_dose,osi`; `any_pressor`, any vasopressor that day as a
logistic mixed model, adds two fits as a sensitivity). Fits on disk are reused, so a rerun after a
failure, or after a marker is added, costs only the fits not yet on disk. It runs four
fits at a time (`PAR=4`); one 7-day fit at a 7,000-patient site needs about 15-25 GB,
so four at once can need 60-100 GB: lower `PAR` on a smaller machine. `ITER` and
`BURNIN` set the chain length; `FIGURE=1` draws the figure;
`uvr run code/08_injury_joint_model.R -- --dry-run` lists the steps.

To run a single script while debugging, run it from the repository root, for
example `uvr run code/03_vt_pfvc_vs_vt_pbw.R`, after the cohorts are built. Set
`PBWPFVC_COHORT=nosupport` to run a cohort script on the control cohort.

Every exposure-to-outcome estimate is reported both **demographic-adjusted**
(+ age, sex, race) and **unadjusted** (demographics dropped, illness severity retained).

### Cross-site pooling (run centrally)

Pooling is **not** part of the per-site pipeline. Once sites have returned their
results folders, the study coordinator puts each one under one results root (one
folder per site, any folder name) and runs one command:

```
uvr run code/pooling/run_pooling.R
```

The root is `PBWPFVC_RESULTS_ROOT` if set, else `results_directory` in
`config/config.json`, else `results/`. Every folder under it except `All sites/` is
checked, and the command prints which sites each step uses, which folders it skipped
and why (no `surrogate/` folder, a block one folder too deep, a missing table). It then
runs `surrogate_pool.R` (needs two or more sites), `surrogate_report.R`,
`pooled_biotrauma.R`, `pooled_injury.R` (the 06 slopes, their ventilated-minus-control
contrast, the 07 day-by-day changes, and 09's before-and-after-intubation tables), `pooled_displays.R` and `manuscript_set.R` in that
order. `All sites/` then holds the manuscript set, numbered (`Figure_1_...pdf`,
`Table_1_...csv`, ..., `Figure_S1_...`, `Table_S1_...`), and `INDEX.md`, which gives each
item's title, caption-ready legend and the script that makes it, and lists any file an
earlier run left there that no step writes now (delete those by hand). The pooled
estimates behind the items, each site's estimate beside the pool, are in
`All sites/estimates/`; the surrogate pool and its review report are in
`All sites/surrogate/`. Numbers, names and legends are set in `code/lib/manuscript_items.R`.
The site name is read from each folder's file names, so renaming a folder is safe.
Adding a twelfth site means adding its folder; nothing is listed by hand.

Optional overrides: `PBWPFVC_POOL_SITES=folderA,folderB` pools only those folders,
`PBWPFVC_POOL_LABEL` names the pooled set (default `all`), and
`PBWPFVC_POOL_STEPS=surrogate_report,displays,manuscript` runs only those steps. Each script can
still be run alone and finds its sites the same way. The scripts read only the block
they pool (`cross_sectional/`, `surrogate/` or `injury/`) and never `controls/`, so a
control cohort cannot enter a pool of the ventilated cohort. The joint models are
pooled from each site's cached fit tables and are never refitted here. Counts a site
masked (`<10`) are read as text: the pooled VT/PFVC histograms count a masked bin as 0
and give the share over the target as a range, and a site group too small to release
its moments is left out of the pooled variance decomposition.
`pooled_estimates.R` is kept local and gitignored.

Every pooled estimate follows one rule (`code/lib/pool_effects.R`): random effects from three
datasets up, with the prediction interval and the common effect beside it; with two, the
average of those two datasets, labelled as that.

**Sites that returned only the VT/PFVC against VT/PBW analysis (03).** Their returned tables
need one update: `evalues_<site>.csv` held the wrong "linear age" column (Table S3). Each reruns

```bash
uvr run code/00_run_pipeline.R -- --stages cohorts,vt
```

(the same command in PowerShell) and returns `cross_sectional/` and `ungated/`. The
coordinator pools those alone with the `manuscript` step, which makes Tables 1, 3, S1 and S3
and names the items it could not make:

```bash
PBWPFVC_RESULTS_ROOT=/path/to/results PBWPFVC_POOL_STEPS=manuscript uvr run code/pooling/run_pooling.R
```

```powershell
$env:PBWPFVC_RESULTS_ROOT = "C:/path/to/results"; $env:PBWPFVC_POOL_STEPS = "manuscript"; uvr run code/pooling/run_pooling.R
```

### Archive

`code/archive/` is gitignored local scratch. Scripts removed from the repository are
recoverable from the tag `pre-prune-2026-09-19`.

## Data safety

- Never commit patient data: only reviewed aggregates in `output/final_no_phi/` belong in
  the repository. The commit checks in `.pre-commit-config.yaml` (`uv tool install
  pre-commit`, then `pre-commit install`) refuse data files and `config/config.json`.
- Counts in the results folder are masked (see above); review them before release all the same.
- `config/config.json` is site-specific and is never committed.
