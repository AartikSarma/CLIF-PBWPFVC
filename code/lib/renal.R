# =============================================================================
# End-stage renal disease: one definition for every analysis that leaves ESRD
# patients' creatinine out (09's before/after design; the joint model's panel when
# PBWPFVC_JM_ESRD=n186)
# =============================================================================
# ESRD is a hospital_diagnosis code N18.6 (ICD-10-CM) or 585.6 (ICD-9-CM) on the stay.
# The broader set that identify.R writes to cohort_esrd also takes N18.5 / 585.5 (CKD
# stage 5, not necessarily on dialysis) and Z99.2 / V45.11 (dependence on dialysis),
# which a stay also carries when dialysis starts during it: at UCSF, 669 of 1,411
# ventilated "ESRD" stays had no N18.6 (December 27, 2026). Those codes alone exclude
# no one here; dialysis that starts during the stay still ends creatinine at its first
# record (cut_at_rrt, lib/injury_common.R). No present-on-admission condition: the
# flag is missing at MIMIC and implausible at UCSF (every Z99.2 not present on admission).
# Codes are matched after removing everything but letters and digits ("N18.6", " n186 ").
ESRD_CODES <- c("N186", "5856")
clean_dx_code <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
# The stays among `ids` with an ESRD code, read from the site's hospital_diagnosis table
# (config$tables_path, config$file_type). NULL when the site has no such table.
read_esrd_ids <- function(config, ids) {
  f <- file.path(path.expand(config$tables_path), paste0("clif_hospital_diagnosis.", config$file_type))
  if (!file.exists(f)) return(NULL)
  dx <- switch(config$file_type,
               parquet = read_parquet(f, col_select = c("hospitalization_id", "diagnosis_code")),
               csv = readr::read_csv(f, col_select = c("hospitalization_id", "diagnosis_code"), col_types = readr::cols(.default = "c")),
               fst = fst::read_fst(f, columns = c("hospitalization_id", "diagnosis_code")),
               stop("unsupported file_type: ", config$file_type))
  dx <- dx[as.character(dx$hospitalization_id) %in% as.character(ids), , drop = FALSE]
  unique(as.character(dx$hospitalization_id[clean_dx_code(dx$diagnosis_code) %in% ESRD_CODES]))
}
