# =============================================================================
# Unit tests for the injury surrogate analysis (synthetic CLIF only)
# =============================================================================
# uvr run code/supplement/injury_tests.R   ->  "all injury tests passed"
# With the generator reduced to the analysis model (base "matched") and the outcome set
# to the planted strain alone (y_strain), every candidate as the truth must give:
#   two-term, VT held:   b1 = 0, b2 = -beta, b1 (VT/PBW form) = +beta
#   pairwise:            b = -beta on the truth, 0 on the other candidate
# =============================================================================
# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
suppressPackageStartupMessages({ library(dplyr); library(arrow); library(tidyr) })
source("utils/config.R")
if (!identical(config$base_site, "synthetic_clif")) stop("injury_tests.R runs on synthetic CLIF only.")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "dev", "causal_generator.R"))
source(here::here("code", "lib", "injury_common.R"))
check <- function(ok, what) { if (!isTRUE(ok)) stop("FAILED: ", what); message("  ok  ", what) }
near <- function(a, b, tol = 1e-6) isTRUE(all(abs(a - b) < tol))

pats <- as.data.frame(load_causal_patients(config))
pr <- as.data.frame(load_causal_panel(config, pats, "platelet_count", complete = FALSE))
calib <- calibrate_site(pats, pr, complete_phases(pr))
beta <- -0.15
message("1. Exact recovery, each candidate as the truth")
for (truth in names(INJURY_CANDIDATES)) {
  P <- pats[!is.na(pats[[INJURY_CANDIDATES[[truth]]]]), ]
  sim <- simulate_site(P, calib, scenario(beta = beta, denominator = INJURY_GENERATOR[[truth]], base = "matched"), -1, 7)
  for (dsn in c("control_did", "unadjusted", "free_age_did")) {
    r <- fit_twoterm(causal_designs(TRUE) %>% filter(design == dsn), with_alt(sim$patients, truth), sim$panel, column = "y_strain")
    check(near(r$b1, 0) && near(r$b2, -beta) && near(r$b1_vtpbw, beta), paste0(truth, ", ", dsn, ": b1 = 0, b2 = -beta, b1 (VT/PBW) = beta"))
  }
  for (other in setdiff(names(INJURY_CANDIDATES), truth)) {
    h <- fit_h2h_slope(causal_designs(TRUE) %>% filter(design == "control_did"), sim$patients, sim$panel, truth, other, column = "y_strain")
    check(near(h$b_i, -beta) && near(h$b_j, 0), paste0(truth, " vs ", other, ": the truth carries it, the other is 0"))
  }
}
message("2. The pairwise floor")
pva_tlc <- fit_h2h_slope(causal_designs(TRUE) %>% filter(design == "unadjusted"), pats, complete_phases(pr), "pva", "ptlc")
check(pva_tlc$pair_sd < H2H_FLOOR && pva_tlc$verdict == "not identifiable", "alveolar volume vs TLC: not identifiable")
age <- fit_h2h_slope(causal_designs(TRUE) %>% filter(design == "free_age_did"), pats, complete_phases(pr), "pfvc", "pfvc_age25")
check(age$pair_sd < H2H_FLOOR, "PFVC vs PFVC at 25 with age freed: below the floor")
message("3. Valid ranges")
check(nrow(with_alt(pats, "ptlc")) < nrow(with_alt(pats, "pfvc")) && max(with_alt(pats, "ptlc")$age10) <= 8.0 + 1e-9,
      "TLC analyses use ages to 80 only; PFVC keeps everyone")
message("all injury tests passed")
