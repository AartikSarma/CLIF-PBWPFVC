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

Figure 4 also reads three optional tables. Without them the pipeline still runs, and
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
`01_cohort_identification.R` and logged to the cohort attrition table. The control
cohort for figure 4 is built the same way: patients never invasively ventilated in the
stay (`nosupport`), indexed at their first room-air or nasal-cannula row with S/F < 315
after ICU admission and before any advanced support, with the clock starting there
and its divergence read at the ventilated cohort's severity. A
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

## The manuscript, and the scripts behind each figure

| Figure | Claim | Stage | Scripts |
|---|---|---|---|
| 1 | PBW overestimates lung size in older, shorter, female and non-white patients (replicating PMC12313249 in modern cohorts) | `cross_sectional` | `04_analysis.R` |
| 2 | That bias tracks otherwise unexplained differences in respiratory mechanics | `cross_sectional` | `04_analysis.R`, `05_normalization_analysis.R` |
| 3 | The bias is associated with mortality | `cross_sectional` | `04_analysis.R`, `05_normalization_analysis.R` |
| 4 | The bias is associated with rising markers of organ injury over time, in ventilated patients and not in the control cohorts | `injury` | `20`–`29` |

A fifth figure, on causal inference, is not in the paper yet; its scripts are in the
tag `pre-prune-2026-09-19`. [`code/README.md`](code/README.md) lists every script and
what it writes, and says how to restore what was removed.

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
  | `cross_sectional/` | figures 1-3 | `03`-`05` |
  | `injury/` | figure 4 | `21`-`28` |
  | `supplement/` | supplementary analyses | `code/supplement/` |
  | `controls/` | the control cohorts, all in one folder; file names carry `<site>_<cohort>` | `01`-`03`, `21`-`26` under `PBWPFVC_COHORT` |
  | `ungated/<block>/` | the same tables for the ventilated cohort without the VT/PBW 6-8 mL/kg entry band | the runners, with `PBWPFVC_VTPBW_GATE=0` |

  A script asks `utils/config.R` for its folder with `final_dir_for("<block>")`.

- **Release** (`output/final_no_phi/`, the only data folder in the repository): reviewed
  aggregates that a person copied there with `release_result()`, which refuses a CSV
  with a count below `min_cell_size`. No script writes there.

Re-running a stage updates the results folder in place. No patient-level data is
written there, but counts are not masked: review every file, including counts that can
be derived by subtraction, before releasing it. Each pipeline run writes
`run_manifest.json` (git commit, data release, R version) to the results folder.
Folders written by earlier versions of the code (`output/<site>_output/`) hold dated,
patient-level files inside the project folder: delete them after re-running from 01.

**Output file names are an interface between scripts.** Every pooling and figure
script finds its inputs by file-name prefix (`regression_results_long_`, `norm_`,
`jm_`, `injury_`, ...). A prefix may change until the code is distributed to other
sites, but change it together with its readers, in one commit: the pooling scripts in
`code/pooling/`, `24_biotrauma_figures.R` and `27_control_comparison.R`. Once sites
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
uvr run code/00_run_pipeline.R                             # prep + cross_sectional (figures 1-3)
uvr run code/00_run_pipeline.R -- --stages injury          # figure 4, with its controls
uvr run code/00_run_pipeline.R -- --stages all
```

The `--` separates uvr's options from the runner's.

| Stage | Runs | Rough cost |
|---|---|---|
| `prep` | `01`–`03`: cohort, quality checks, derived variables | minutes |
| `cross_sectional` | `04`, `05`, then the supplement's `xsec_crs_channels.R` (figure 3C), `xsec_dp_vtpfvc_additive.R` and `xsec_mortality_prediction.R` | minutes |
| `injury` | `29_run_figure4.R`: every analysis behind figure 4 and the figure itself (see below) | a few hours |

If a step fails the runner stops and names it. The default, with no `--stages`, is
what this runner has always done, so existing site instructions still work.

### Figure 4 in one command

`code/29_run_figure4.R` runs everything behind figure 4 for a site and draws it:

- **Markers:** platelets, creatinine, vasopressors, and the oxygen saturation
  index, each over the first 7 days, adjusted and unadjusted. Bilirubin is drawn when
  a liver is suspected, so its missingness is informative; `26_measurement_check.R`
  reports that selection (`measurement_selection_`) and bilirubin is not a marker.
  Creatinine ends at renal replacement of any kind, continuous or intermittent, which
  is modelled as a third competing event; patients with ESRD are censored at day 0.
  Vasopressors are a two-part outcome, reported as a pair: on/off (`any_pressor`,
  every patient-day, in log-odds) and the dose on the days a pressor runs
  (`pressor_dose`). Being on a pressor is itself an outcome, so the dose part is
  conditional on it and is read only in the ventilated cohort; every comparison with
  the controls uses the on/off part.
- **Arms:** all ventilated patients, and the negative control, hypoxemic patients on
  room air or nasal cannula who are never invasively ventilated.
- **Severity:** the control is standardised, not matched. Severity cannot confound a
  PFVC fixed by height, age, sex and race, but it could modify the divergence, so the
  control keeps every patient, its divergence varies with the marker's severity
  anchor, and it is read at the ventilated cohort's mean anchor. The severity x
  divergence term tests whether sicker controls diverge faster.
- **Clock:** every comparison with the control counts days, the 7-day follow-up and the
  day-0 baseline from ICU admission in both arms (the ventilated patients on IMV at ICU
  admission; the control from its hypoxemic index after ICU admission;
  `PBWPFVC_JM_CLOCK=icu`), while the full ventilated arm,
  the sensitivity without the lags and the channel breakdown count them from the index.

It builds the control cohort when missing, reuses finished fits, carries on past a
failed step and lists the failures at the end. With the figure it writes the
difference-in-differences (ventilated minus control divergence), and after it the
channel breakdown for the supplement (`CHANNEL_MARKERS`, empty skips it).
By default it runs 46 fits (plus one channel fit) at 5,000 iterations with 1,000
burn-in, four at a time (`PAR=4`). One 7-day fit at a 7,000-patient site needs about
15-25 GB of memory, so four at once can need 60-100 GB: lower `PAR` on a smaller
machine. `ITER` and `BURNIN` set the chain length.
`uvr run code/29_run_figure4.R -- --dry-run` lists every step.

```bash
caffeinate -i nohup uvr run code/29_run_figure4.R > figure4.out 2>&1 &
```

The figure is `final/injury/biotrauma_fig_main_pfvc_7d_<site>.pdf`.

To run a single script while debugging, run it from the repository root, for
example `uvr run code/04_analysis.R`. Scripts read the previous step's outputs, so
they run in number order. Set `PBWPFVC_COHORT=nosupport` (or `niv`) to run a script
on a control cohort.

Scripts 04 and 05 report every exposure-to-outcome estimate both
**demographic-adjusted** (+ age/sex/race) and **unadjusted** (demographics dropped,
illness severity retained).

### Cross-site pooling (run centrally)

Pooling is **not** part of the per-site pipeline. The study coordinator runs the
scripts in `code/pooling/` after every site has returned its `final/` folder. They
expect a results root with one subfolder per site (each site's `final/` renamed to
the site name), by default the local `results/` folder, and write to an `All sites/`
subfolder there. Override the root with `PBWPFVC_RESULTS_ROOT`. Each script reads
only the block subfolder it pools (`cross_sectional/` or `injury/`) and never
`controls/`, so a control cohort cannot enter a pool of the ventilated cohort. `pooled_biotrauma.R` is in the repository;
`pooled_estimates.R` is kept local and gitignored.

### Archive

`code/archive/` is gitignored local scratch. Scripts removed from the repository are
recoverable from the tag `pre-prune-2026-09-19`.

## Data safety

- Never commit patient data: only reviewed aggregates in `output/final_no_phi/` belong in
  the repository. The commit checks in `.pre-commit-config.yaml` (`uv tool install
  pre-commit`, then `pre-commit install`) refuse data files and `config/config.json`.
- Counts in the results folder are unmasked; review them before release (see above).
- `config/config.json` is site-specific and is never committed.
