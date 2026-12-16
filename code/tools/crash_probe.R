# =============================================================================
# Find which library or call crashes R on the Mac (the "caught segfault ...
# address 0x8, cause 'invalid permissions'" in the cohort scripts, causal_triangulation.R and
# the former supplement/xsec_vt_reduction_timing.R), and which thread limit stops it
# =============================================================================
#
# Every crash so far has been in a script that uses data.table alongside arrow, and
# each went away when every threaded library was held to one thread. This probe
# narrows that down without patient data, in a minute or two:
#
#   1. It makes a small synthetic data set (patients and ventilator rows shaped like
#      the cohort tables) in a temporary folder.
#   2. It runs each step below in its own Rscript child process, so a step that
#      segfaults ends only that child and the probe carries on. Each step repeats its
#      work PBWPFVC_PROBE_REPS times (default 3), because thread crashes are races.
#   3. Every step runs first with the thread settings you launched it with (profile
#      "launched"; launch it without the single-thread export line to reproduce the
#      pipeline). A step that crashes is run once more the same way, to see whether the
#      crash repeats, and then under each narrow thread limit below, one at a time.
#   4. It prints a table of step x profile (ok / SEGFAULT / ABORT / ERROR / TIMEOUT),
#      the narrowest limit that stopped every crash, and the option to give the runner
#      (00_run_pipeline.R --thread_limit ...). The runner applies that limit inside each
#      step only; model fits still run in separate worker processes (--workers).
#   5. It prints sessionInfo(), BLAS/LAPACK, arrow's and data.table's thread counts, and
#      which OpenMP runtime each compiled package links (otool -L on the Mac): two
#      packages linking different libomp copies is a known cause of this kind of crash.
#
# Profiles (environment set before each child R starts, as the runner does):
#   launched      whatever the terminal exported (PBWPFVC_PROBE_CLEAN=1 ignores it)
#   datatable1    R_DATATABLE_NUM_THREADS=1                      data.table alone
#   arrow1        arrow::set_cpu_count(1) when arrow loads        arrow alone
#   omp1          OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1           every OpenMP library
#                                                                (data.table, fst, collapse,
#                                                                TMB) and arrow's default pool
#   blas1         VECLIB/OPENBLAS/MKL threads = 1                 BLAS/LAPACK
#   all1          all of the above                                the README workaround
#
# Steps (--list prints them): loading every package the repo uses; arrow parquet write,
# read, col_select and open_dataset; data.table's ordering, grouping, shift and rolling
# joins; the two in one process in both orders; repeated read + group + gc (allocator
# stress); dplyr/purrr on arrow data; fst and collapse; BLAS, glm with splines, glmnet,
# ranger, glmmTMB, nlme and a tiny JMbayes2 fit; a ggplot PDF; forked workers (mclapply,
# as joint_model/fit.R's placebo fits use) and PSOCK workers (as
# lib/parallel_common.R uses), each after arrow and data.table have started their
# threads; and a replica of the former xsec_vt_reduction_timing.R's reads (removed Dec 2026;
# the replica keeps the load pattern that crashed), data.table
# steps and models on the synthetic data.
#
# Usage (from the repository root, in a terminal WITHOUT the single-thread export line):
#   uvr run code/tools/crash_probe.R
#   uvr run code/tools/crash_probe.R -- --all_profiles        every step under every profile
#   uvr run code/tools/crash_probe.R -- --steps arrow_then_datatable,vt_reduction_replica
#   uvr run code/tools/crash_probe.R -- --list
#   uvr run code/tools/crash_probe.R -- --script 06_injury_slopes.R
#       reruns that repository script ON THE SITE'S REAL DATA (config/config.json) under
#       each profile in turn and reports which finish (--profiles datatable1,omp1 picks
#       some). It takes the script's own run time per profile and writes its usual outputs.
#       --modes probe,runner also starts it exactly as 00_run_pipeline.R does (no --vanilla,
#       so ./.Rprofile, ~/.Renviron and the site files load) and prints what those files
#       change; no_environ, no_init, no_site and vanilla start it that way minus one kind of
#       startup file each, to find the one that matters;
#       --repeat N runs each profile and mode N times, interleaved, for a crash that comes
#       and goes.
#   uvr run code/tools/crash_probe.R -- --real
#       the earlier real-data replay of causal_triangulation.R's reads, in one process
#       (PBWPFVC_PROBE_REPS passes); the last line printed names the step that crashed.
# Settings: PBWPFVC_PROBE_REPS (3), PBWPFVC_PROBE_SCALE (1 = about 3,000 patients and
#   250,000 ventilator rows; 3 triples it), PBWPFVC_PROBE_TIMEOUT (seconds per child, 300).
# Prints step names, counts and settings only. Synthetic data, except --script and --real,
# which read the site's tables as the pipeline does and print no rows.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name) {
  hit <- grep(paste0("^--", name, "(=|$)"), args)
  if (!length(hit)) return(NULL)
  a <- args[[hit[1]]]
  if (grepl("=", a)) return(sub("^[^=]*=", "", a))
  if (hit[1] < length(args)) args[[hit[1] + 1]] else ""
}
has_flag <- function(name) any(args == paste0("--", name))
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a

# --- the earlier real-data probe (causal_triangulation.R's reads, in one process) ----
if (has_flag("real")) {
  suppressPackageStartupMessages({ library(tidyverse); library(arrow); library(here) })
  source("utils/config.R")
  source(here::here("code", "lib", "biotrauma_grid.R"))
  source(here::here("code", "lib", "causal_common.R"))
  reps <- as.integer(Sys.getenv("PBWPFVC_PROBE_REPS", "5"))
  step <- function(what) { message(format(Sys.time(), "%H:%M:%S"), "  ", what); flush(stderr()) }
  step(paste0("arrow CPU threads ", arrow::cpu_count(), ", I/O threads ", arrow::io_thread_count(),
              "; data.table loaded: ", "data.table" %in% loadedNamespaces()))
  for (r in seq_len(reps)) {
    step(paste0("pass ", r, ": the patient tables"))
    patients <- load_causal_patients(config)
    for (f in both_cohorts(config, "cohort_labs_clean.parquet")) {
      step(paste0("pass ", r, ": read_parquet ", basename(dirname(f)), "/", basename(f)))
      labs <- read_parquet(f)
      step(paste0("pass ", r, ":   ", nrow(labs), " rows read"))
      rm(labs); invisible(gc())
    }
    step(paste0("pass ", r, ": the platelet panel"))
    panel <- load_causal_outcome(config, patients, "platelets")
    step(paste0("pass ", r, ":   ", nrow(panel), " rows"))
    step(paste0("pass ", r, ": the designs"))
    fits <- fit_all_designs(causal_designs(TRUE), patients, panel)
    step(paste0("pass ", r, ":   ", sum(!is.na(fits$estimate)), " designs fitted"))
  }
  step(paste0("no crash in ", reps, " passes; data.table loaded: ", "data.table" %in% loadedNamespaces()))
  quit(save = "no", status = 0)
}

# =============================================================================
# The probe proper. This parent process loads no package, so it cannot crash itself.
# =============================================================================
repo_root <- normalizePath(getwd())
if (!file.exists(file.path(repo_root, "code", "00_run_pipeline.R")))
  stop("Run from the repository root: uvr run code/tools/crash_probe.R")
rscript   <- file.path(R.home("bin"), "Rscript")
reps      <- as.integer(Sys.getenv("PBWPFVC_PROBE_REPS", "3"))
scale     <- as.numeric(Sys.getenv("PBWPFVC_PROBE_SCALE", "1"))
timeout_s <- as.numeric(Sys.getenv("PBWPFVC_PROBE_TIMEOUT", "300"))
work_dir  <- tempfile("crash_probe_")
dir.create(work_dir)
is_mac <- Sys.info()[["sysname"]] == "Darwin"

THREAD_ENV <- c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "R_DATATABLE_NUM_THREADS", "PBWPFVC_ARROW_THREADS")
PROFILES <- list(
  "launched" = NULL,
  datatable1 = c(R_DATATABLE_NUM_THREADS = "1"),
  arrow1     = c(PBWPFVC_ARROW_THREADS = "1"),
  omp1       = c(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1"),
  blas1      = c(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1"),
  all1       = c(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
                 VECLIB_MAXIMUM_THREADS = "1", R_DATATABLE_NUM_THREADS = "1", PBWPFVC_ARROW_THREADS = "1"))
# the runner's --thread_limit group for each profile (the runner limits arrow through the
# OpenMP variables, which arrow's thread pool reads, so arrow1 maps to omp)
PROFILE_GROUP <- c(datatable1 = "datatable", arrow1 = "omp", omp1 = "omp", blas1 = "blas", all1 = "all")
launched_env <- Sys.getenv(THREAD_ENV, unset = NA)
if (identical(Sys.getenv("PBWPFVC_PROBE_CLEAN"), "1")) launched_env[] <- NA

# Every child starts with this: the parent's library paths (uvr's project library), the
# repository as working directory, arrow held to one thread when the profile says so
# (a load hook, so arrow is loaded only by the steps that use it), and small helpers.
prologue <- sprintf('
.libPaths(%s)
setwd(%s)
options(warn = 1, readr.show_progress = FALSE)
REPS <- %d
DATA <- %s
if (nzchar(Sys.getenv("PBWPFVC_ARROW_THREADS"))) setHook(packageEvent("arrow", "onLoad"), function(...) {
  n <- as.integer(Sys.getenv("PBWPFVC_ARROW_THREADS"))
  arrow::set_cpu_count(n); try(arrow::set_io_thread_count(max(2L, n)), silent = TRUE)
})
need <- function(...) for (p in c(...)) if (!requireNamespace(p, quietly = TRUE)) {
  cat("PROBE_SKIP package not installed:", p, "\\n"); quit(save = "no", status = 0) }
say <- function(...) { message("  > ", ...); flush(stderr()) }
quiet_library <- function(...) for (p in c(...)) suppressPackageStartupMessages(library(p, character.only = TRUE))
',
  paste0("c(", paste(sprintf('"%s"', .libPaths()), collapse = ", "), ")"),
  sprintf('"%s"', repo_root), reps, sprintf('"%s"', work_dir))

# =============================================================================
# The steps. Each is R code run after the prologue; PROBE_OK is printed when it ends.
# =============================================================================
STEPS <- list()
add_step <- function(name, what, code) STEPS[[name]] <<- list(what = what, code = code)

add_step("load_packages", "load every package the repo uses, one after another", '
pk <- c("data.table", "arrow", "tidyverse", "splines", "survival", "nlme", "collapse", "fst", "glmnet",
        "ranger", "glmmTMB", "GLMMadaptive", "JMbayes2", "metafor", "ordinal", "EValue", "broom", "patchwork",
        "gt", "here", "jsonlite", "clifR", "rspiro")
for (p in pk) { say("library(", p, ")")
  if (requireNamespace(p, quietly = TRUE)) quiet_library(p) else say("  not installed") }
')

add_step("arrow_io", "arrow alone: write, read, col_select, open_dataset, repeated", '
need("arrow"); quiet_library("arrow")
tp <- readRDS(file.path(DATA, "timepoints.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  f <- file.path(DATA, paste0("arrow_io_", r, ".parquet"))
  write_parquet(tp, f)
  x <- read_parquet(f)
  y <- read_parquet(f, col_select = c("hospitalization_id", "recorded_dttm", "tidal_volume_set", "dp"))
  ds <- open_dataset(f); s <- names(ds$schema)
  z <- dplyr::collect(dplyr::filter(ds, tidal_volume_set > 400))
  stopifnot(nrow(x) == nrow(tp), ncol(y) == 4, nrow(z) > 0)
}
')

add_step("datatable_ops", "data.table alone: setorder, by-group, shift, rolling join, fwrite/fread", '
need("data.table"); quiet_library("data.table")
say("data.table threads: ", getDTthreads())
tp <- readRDS(file.path(DATA, "timepoints.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  d <- as.data.table(tp)
  setorder(d, hospitalization_id, recorded_dttm)
  d[, t_h := as.numeric(difftime(recorded_dttm, min(recorded_dttm), units = "hours")), by = hospitalization_id]
  d[, `:=`(previous_vt = shift(tidal_volume_set)), by = hospitalization_id]
  m <- d[!is.na(dp), .(hospitalization_id, t_h, dp)]
  setkey(m, hospitalization_id, t_h)
  q <- d[, .(hospitalization_id, query_t = t_h - 1e-6)]
  j <- m[q, on = .(hospitalization_id, t_h = query_t), roll = 6, .(dp)]
  g <- d[, .(n = .N, vt = median(tidal_volume_set, na.rm = TRUE)), by = hospitalization_id]
  big <- data.table(k = sample.int(1e5, 2e6, TRUE), v = runif(2e6)); setorder(big, k, v)
  s <- big[, .(m = mean(v), s = sum(v)), by = k]
  f <- file.path(DATA, "dt.csv"); fwrite(d, f); e <- fread(f)
  stopifnot(nrow(j) == nrow(d), nrow(e) == nrow(d))
}
')

add_step("arrow_then_datatable", "arrow read, then data.table on the result (the crashing scripts\' pattern)", '
need("arrow", "data.table"); quiet_library("arrow"); quiet_library("data.table")
f <- file.path(DATA, "tp.parquet"); write_parquet(readRDS(file.path(DATA, "timepoints.rds")), f)
for (r in seq_len(REPS)) { say("pass ", r)
  d <- as.data.table(read_parquet(f, col_select = c("hospitalization_id", "recorded_dttm", "mode_category",
                                                    "tidal_volume_set", "dp", "crs", "sf_ratio")))
  setorder(d, hospitalization_id, recorded_dttm)
  d[, t_h := as.numeric(difftime(recorded_dttm, min(recorded_dttm), units = "hours")), by = hospitalization_id]
  d[, `:=`(previous_vt = shift(tidal_volume_set)), by = hospitalization_id]
  m <- d[!is.na(dp), .(hospitalization_id, t_h, dp)]; setkey(m, hospitalization_id, t_h)
  j <- m[d[, .(hospitalization_id, q = t_h - 1e-6)], on = .(hospitalization_id, t_h = q), roll = 6, .(dp)]
  write_parquet(d, file.path(DATA, "tp_out.parquet"))
}
')

add_step("datatable_then_arrow", "data.table first (threads started), then arrow reads and writes", '
need("arrow", "data.table"); quiet_library("data.table")
big <- data.table(k = sample.int(1e5, 2e6, TRUE), v = runif(2e6)); setorder(big, k, v); s <- big[, .(m = mean(v)), by = k]
quiet_library("arrow")
tp <- readRDS(file.path(DATA, "timepoints.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  f <- file.path(DATA, paste0("dta_", r, ".parquet")); write_parquet(big, f); x <- as.data.table(read_parquet(f))
  setorder(x, k); x[, m := mean(v), by = k]
  write_parquet(tp, f); y <- read_parquet(f, col_select = c("hospitalization_id", "tidal_volume_set"))
}
')

add_step("interleaved_gc", "arrow read + data.table group + gc(), many times (allocator stress)", '
need("arrow", "data.table"); quiet_library("arrow"); quiet_library("data.table")
f <- file.path(DATA, "tp_gc.parquet"); write_parquet(readRDS(file.path(DATA, "timepoints.rds")), f)
for (r in seq_len(REPS * 5)) {
  if (r %% 5 == 1) say("pass ", r)
  d <- as.data.table(read_parquet(f)); setorder(d, hospitalization_id, -recorded_dttm)
  g <- d[, .(n = .N, last = recorded_dttm[1]), by = hospitalization_id]
  rm(d, g); invisible(gc())
}
')

add_step("tidyverse_on_arrow", "dplyr, tidyr, purrr and forcats on arrow-read data", '
need("arrow", "tidyverse"); quiet_library("tidyverse"); quiet_library("arrow")
f <- file.path(DATA, "pt.parquet"); write_parquet(readRDS(file.path(DATA, "patients.rds")), f)
for (r in seq_len(REPS)) { say("pass ", r)
  p <- read_parquet(f) %>% mutate(log_pfvc = log(pfvc), q = paste0("Q", ntile(log_pfvc, 4)),
                                  sex_category = fct_relevel(factor(sex_category), "Male"))
  s <- p %>% group_by(q, sex_category) %>% summarise(n = n(), m = mean(pbw), .groups = "drop")
  m <- map_dfr(1:20, function(i) tibble(i = i, b = coef(lm(log_pfvc ~ age_at_admission, data = p))[2]))
  w <- s %>% select(-m) %>% pivot_wider(names_from = sex_category, values_from = n)
}
')

add_step("fst_collapse", "fst write/read and collapse grouping (both OpenMP)", '
need("fst", "collapse"); quiet_library("fst"); quiet_library("collapse")
tp <- readRDS(file.path(DATA, "timepoints.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  f <- file.path(DATA, "tp.fst"); write_fst(tp, f); x <- read_fst(f, columns = c("hospitalization_id", "dp"))
  g <- collapse::fmedian(tp$tidal_volume_set, g = tp$hospitalization_id, na.rm = TRUE)
  s <- collapse::fsum(tp$dp, g = tp$hospitalization_id, na.rm = TRUE)
}
')

add_step("blas_glm", "BLAS/LAPACK (crossprod, solve) and glm with splines on patient-hours", '
library(splines)
tp <- readRDS(file.path(DATA, "timepoints.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  m <- matrix(rnorm(1500 * 1500), 1500); a <- crossprod(m); b <- solve(a + diag(1500)); ch <- chol(a + diag(1500))
  fit <- glm(event ~ ns(t_h, 3) + ns(vt, 3) + dp_high, family = binomial,
             data = data.frame(event = rbinom(nrow(tp), 1, 0.02), t_h = tp$t_h, vt = tp$tidal_volume_set / 70,
                               dp_high = tp$dp > 15 & !is.na(tp$dp)))
  stopifnot(fit$converged)
}
')

add_step("glmnet_ranger", "glmnet (cv) and ranger (all cores)", '
need("glmnet", "ranger")
n <- 20000; x <- matrix(rnorm(n * 30), n); y <- x[, 1] - x[, 2] + rnorm(n)
for (r in seq_len(REPS)) { say("pass ", r)
  cv <- glmnet::cv.glmnet(x, y, nfolds = 5)
  rf <- ranger::ranger(y ~ ., data = data.frame(y = y, x), num.trees = 100)
}
')

add_step("mixed_models", "glmmTMB (OpenMP via TMB) and nlme::lme", '
need("glmmTMB", "nlme")
tp <- readRDS(file.path(DATA, "timepoints.rds"))
d <- tp[!is.na(tp$crs), ]; d <- d[d$hospitalization_id %in% unique(d$hospitalization_id)[1:400], ]
d$lcrs <- log(d$crs); d$id <- factor(d$hospitalization_id)
for (r in seq_len(REPS)) { say("pass ", r)
  a <- glmmTMB::glmmTMB(lcrs ~ t_h + (1 | id), data = d)
  b <- nlme::lme(lcrs ~ t_h, random = ~ 1 | id, data = d, method = "ML")
}
')

add_step("jmbayes2_tiny", "a tiny JMbayes2 joint model, 2 chains on 2 cores", '
need("JMbayes2", "nlme", "survival")
quiet_library("JMbayes2")
long <- nlme::Orthodont; long$id <- as.integer(long$Subject)
surv <- data.frame(id = unique(long$id)); set.seed(1)
surv$time <- rexp(nrow(surv), 0.05); surv$status <- rbinom(nrow(surv), 1, 0.7)
surv$sex <- long$Sex[match(surv$id, long$id)]
lme_fit <- nlme::lme(distance ~ age, random = ~ age | id, data = long)
cox_fit <- survival::coxph(survival::Surv(time, status) ~ sex, data = surv, x = TRUE)
say("jm")
fit <- jm(cox_fit, lme_fit, time_var = "age", n_iter = 600L, n_burnin = 200L, n_chains = 2L, cores = 2L)
')

add_step("ggplot_pdf", "a ggplot saved as PDF", '
need("ggplot2"); quiet_library("ggplot2")
p <- readRDS(file.path(DATA, "patients.rds"))
for (r in seq_len(REPS)) { say("pass ", r)
  g <- ggplot(p, aes(pbw, pfvc, colour = sex_category)) + geom_point(size = 0.3) + facet_wrap(~ race_category)
  ggsave(file.path(DATA, "probe.pdf"), g, width = 6, height = 3)
}
')

add_step("fork_clean", "forked workers (mclapply) with nothing loaded: the control", '
r <- parallel::mclapply(1:8, function(i) { m <- matrix(rnorm(250000), 500); sum(solve(crossprod(m) + diag(500))) },
                        mc.cores = 4)
bad <- vapply(r, inherits, logical(1), "try-error")
if (any(bad)) stop("a forked worker failed: ", r[[which(bad)[1]]])
')

add_step("fork_after_threads", "forked workers (mclapply, as joint_model/fit.R) after arrow and data.table ran threads", '
need("arrow", "data.table"); quiet_library("arrow"); quiet_library("data.table")
f <- file.path(DATA, "tp_fork.parquet"); write_parquet(readRDS(file.path(DATA, "timepoints.rds")), f)
d <- as.data.table(read_parquet(f)); setorder(d, hospitalization_id, recorded_dttm)
d[, t_h2 := t_h - min(t_h), by = hospitalization_id]
for (r in seq_len(REPS)) { say("pass ", r)
  res <- parallel::mclapply(1:8, function(i) {
    x <- copy(d); setorder(x, -tidal_volume_set); g <- x[, .(m = mean(tidal_volume_set)), by = hospitalization_id]
    y <- read_parquet(f, col_select = c("hospitalization_id", "dp"))
    coef(lm(m ~ 1, data = g))
  }, mc.cores = 4)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("a forked worker failed: ", res[[which(bad)[1]]])
  if (any(vapply(res, is.null, logical(1)))) stop("a forked worker died without a result (crashed)")
}
')

add_step("psock_after_threads", "PSOCK workers (as lib/parallel_common.R) after arrow and data.table ran threads", '
need("arrow", "data.table"); quiet_library("arrow"); quiet_library("data.table")
source(file.path("code", "lib", "parallel_common.R"))
f <- file.path(DATA, "tp_psock.parquet"); write_parquet(readRDS(file.path(DATA, "timepoints.rds")), f)
d <- as.data.table(read_parquet(f)); setorder(d, hospitalization_id, recorded_dttm)
cl <- start_pbwpfvc_cluster(4, packages = c("arrow", "data.table"), exports = "f")
for (r in seq_len(REPS)) { say("pass ", r)
  res <- pbwpfvc_map(cl, 1:8, function(i) {
    x <- as.data.table(read_parquet(f)); setorder(x, hospitalization_id, -recorded_dttm)
    g <- x[, .(m = mean(tidal_volume_set, na.rm = TRUE)), by = hospitalization_id]
    c(threads = getDTthreads(), m = mean(g$m))
  })
}
parallel::stopCluster(cl)
say("data.table threads in each worker: ", res[[1]][["threads"]])
')

add_step("vt_reduction_replica", "the former xsec_vt_reduction_timing.R\'s reads, data.table steps and models", '
need("arrow", "data.table", "tidyverse")
suppressPackageStartupMessages({ library(tidyverse); library(arrow); library(splines); library(data.table) })
output_dir <- DATA
source(file.path("code", "lib", "biotrauma_grid.R"))   # sourced by the script before it reads
write_parquet(readRDS(file.path(DATA, "patients.rds")), file.path(DATA, "analysis_ungated_index.parquet"))
write_parquet(readRDS(file.path(DATA, "timepoints.rds")), file.path(DATA, "analysis_all_eligible_timepoints.parquet"))
for (r in seq_len(REPS)) { say("pass ", r, ": read the patients")
  patients <- read_parquet(file.path(DATA, "analysis_ungated_index.parquet"),
                           col_select = c("hospitalization_id", "pbw", "pfvc", "pbwpfvc", "age_at_admission",
                                          "sex_category", "race_category", "in_paper_cohort", "height_cm")) %>%
    mutate(sex_category = factor(sex_category, levels = c("Male", "Female")),
           race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
           age10 = age_at_admission / 10, log_pfvc = log(pfvc), pfvc_quartile = paste0("Q", ntile(log_pfvc, 4)),
           log_pfvc_sd = log_pfvc / sd(log_pfvc))
  say("read the timepoints")
  timepoints <- read_parquet(file.path(DATA, "analysis_all_eligible_timepoints.parquet"),
                             col_select = c("hospitalization_id", "recorded_dttm", "mode_category", "tidal_volume_set",
                                            "dp", "crs", "sf_ratio")) %>%
    filter(hospitalization_id %in% patients$hospitalization_id) %>% as.data.table()
  say("data.table: order, clock, reductions")
  setorder(timepoints, hospitalization_id, recorded_dttm)
  timepoints[, t_h := as.numeric(difftime(recorded_dttm, min(recorded_dttm), units = "hours")), by = hospitalization_id]
  timepoints <- timepoints[t_h < 72]
  timepoints[, volume_mode := tolower(mode_category) %in% c("assist control-volume control", "simv") & !is.na(tidal_volume_set)]
  timepoints[, `:=`(previous_vt = shift(tidal_volume_set), previous_volume_mode = shift(volume_mode)), by = hospitalization_id]
  timepoints[, reduction := volume_mode & previous_volume_mode %in% TRUE & (previous_vt - tidal_volume_set) >= 25]
  timepoints <- merge(timepoints, as.data.table(patients)[, .(hospitalization_id, pbw)], by = "hospitalization_id")
  say("data.table: rolling joins")
  pe <- timepoints[!is.na(dp) & !is.na(crs) & crs > 0, .(hospitalization_id, t_h, dp, log_crs = log(crs))]
  pe[, first_log_crs := log_crs[1], by = hospitalization_id]; setkey(pe, hospitalization_id, t_h)
  hours <- timepoints[, .(last_t_h = max(t_h)), by = hospitalization_id][, .(hour = seq(0, floor(last_t_h))), by = hospitalization_id]
  setkey(timepoints, hospitalization_id, t_h)
  state <- timepoints[hours[, .(hospitalization_id, t_h = as.numeric(hour))], on = .(hospitalization_id, t_h),
                      roll = Inf, mult = "last", .(hospitalization_id, hour = i.t_h, volume_mode, tidal_volume_set, pbw)]
  last_plateau <- pe[state[, .(hospitalization_id, q = hour - 1e-6)], on = .(hospitalization_id, t_h = q), roll = 6, .(dp)]
  state[, dp_trigger := factor(fcase(is.na(last_plateau$dp), "none", last_plateau$dp > 15, "high", default = "not high"))]
  state[, event := rbinom(.N, 1, 0.02)]
  say("hazard glm")
  frame <- merge(state[volume_mode %in% TRUE], as.data.table(patients)[, !"pbw"], by = "hospitalization_id") %>% as_tibble()
  fit <- glm(event ~ ns(hour, 3) + log_pfvc_sd + ns(tidal_volume_set / pbw, 3) + dp_trigger + ns(age10, 4) + sex_category,
             data = frame, family = binomial)
  if (requireNamespace("rspiro", quietly = TRUE)) {     # placebo_references() needs rspiro
    say("placebo formulas")
    pb <- placebo_formulas(patients, 50)
    idx <- cbind(placebo_references(patients), pb$indices(patients))
  } else say("placebo formulas skipped: rspiro not installed")
  say("figure")
  ggsave(file.path(DATA, "replica.pdf"), ggplot(frame[1:2000, ], aes(hour, tidal_volume_set)) + geom_point(), width = 4, height = 3)
}
')

# =============================================================================
# Running a child
# =============================================================================
with_profile <- function(profile, code) {
  old <- Sys.getenv(THREAD_ENV, unset = NA)
  on.exit(for (v in THREAD_ENV) if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, setNames(list(old[[v]]), v)))
  # start from the launched settings, then put the profile's limits on top
  for (v in THREAD_ENV) if (is.na(launched_env[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, setNames(list(launched_env[[v]]), v))
  if (length(PROFILES[[profile]])) do.call(Sys.setenv, as.list(PROFILES[[profile]]))
  code()
}

CRASHES <- c("SEGFAULT", "BUS ERROR", "ILLEGAL OP", "ABORT", "TIMEOUT")
classify <- function(status, out_lines, err_lines) {
  all_text <- c(out_lines, err_lines)
  if (any(grepl("^PROBE_SKIP", out_lines))) return("skipped")
  if (any(grepl("caught segfault", all_text)) || status %in% c(11L, 139L)) return("SEGFAULT")
  if (any(grepl("caught bus error", all_text)) || status %in% c(10L, 138L)) return("BUS ERROR")
  if (any(grepl("caught illegal operation", all_text)) || status %in% c(4L, 132L)) return("ILLEGAL OP")
  if (status %in% c(6L, 134L) || any(grepl("OMP: Error|libc\\+\\+abi", all_text))) return("ABORT")
  if (status == 124L) return("TIMEOUT")
  if (status == 0L && any(out_lines == "PROBE_OK")) return("ok")
  "ERROR"
}

run_child <- function(code, profile) {
  script <- tempfile("step_", tmpdir = work_dir, fileext = ".R")
  out <- tempfile("out_", tmpdir = work_dir); err <- tempfile("err_", tmpdir = work_dir)
  writeLines(c(prologue, code, 'cat("PROBE_OK\\n")'), script)
  t0 <- Sys.time()
  status <- with_profile(profile, function()
    suppressWarnings(system2(rscript, c("--vanilla", shQuote(script)), stdout = out, stderr = err, timeout = timeout_s)))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out_lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character()
  err_lines <- if (file.exists(err)) readLines(err, warn = FALSE) else character()
  result <- classify(as.integer(status), out_lines, err_lines)
  progress <- grep("^  > ", err_lines, value = TRUE)
  detail <- switch(result,
    ok = "",
    skipped = sub("^PROBE_SKIP ", "", grep("^PROBE_SKIP", out_lines, value = TRUE)[1]),
    ERROR = { e <- grep("Error", err_lines, value = TRUE); if (length(e)) e[length(e)] else tail(err_lines, 1) %||% "" },
    paste0("last step reached: ", if (length(progress)) sub("^  > ", "", tail(progress, 1)) else "start"))
  list(result = result, status = as.integer(status), secs = secs, detail = substr(trimws(detail %||% ""), 1, 100),
       out_lines = out_lines, stderr_tail = tail(err_lines, 12))
}

# =============================================================================
# --script: a repository script on the site's real data, under each profile
# =============================================================================
script_arg <- arg_value("script")
if (!is.null(script_arg)) {
  path <- if (file.exists(script_arg)) script_arg else file.path("code", script_arg)
  if (!file.exists(path)) stop("No such script: ", script_arg)
  profiles <- if (!is.null(arg_value("profiles"))) trimws(strsplit(arg_value("profiles"), ",")[[1]]) else names(PROFILES)
  if (!all(profiles %in% names(PROFILES))) stop("Profiles are: ", paste(names(PROFILES), collapse = ", "))
  # runner, minus one kind of startup file each: which one carries the crash
  RUNNER_FLAGS <- list(runner = character(), no_environ = "--no-environ", no_init = "--no-init-file",
                       no_site = "--no-site-file", vanilla = "--vanilla")
  modes <- if (!is.null(arg_value("modes"))) trimws(strsplit(arg_value("modes"), ",")[[1]]) else "probe"
  if (!all(modes %in% c("probe", names(RUNNER_FLAGS))))
    stop("--modes are probe, ", paste(names(RUNNER_FLAGS), collapse = ", "))
  n_repeat <- if (!is.null(arg_value("repeat"))) as.integer(arg_value("repeat")) else 1L

  # "runner" starts the script exactly as 00_run_pipeline.R does: Rscript without
  # --vanilla (so ~/.Rprofile, ~/.Renviron and site profiles load), the library path
  # inherited from the environment, the repository as working directory, status 0 = ok.
  # "probe" is the probe's own child: --vanilla, this process's library path set in code.
  run_as_runner <- function(profile, mode = "runner") {
    out <- tempfile("out_", tmpdir = work_dir); err <- tempfile("err_", tmpdir = work_dir)
    t0 <- Sys.time()
    status <- with_profile(profile, function() suppressWarnings(
      system2(rscript, c(RUNNER_FLAGS[[mode]], shQuote(path)), stdout = out, stderr = err, timeout = timeout_s)))
    out_lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character()
    err_lines <- if (file.exists(err)) readLines(err, warn = FALSE) else character()
    result <- classify(as.integer(status), c(out_lines, if (identical(as.integer(status), 0L)) "PROBE_OK"), err_lines)
    list(result = result, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
         detail = if (result == "ok") "" else substr(trimws(tail(err_lines, 1) %||% ""), 1, 100),
         stderr_tail = tail(err_lines, 12))
  }

  if (any(modes != "probe")) {
    # What the startup files change: a child started as the runner starts one against a
    # --vanilla child. Names of every variable and option that differ; values only for
    # the runtime ones (R_, OMP, KMP, DYLD, ARROW, BLAS, PATH), never anything else.
    snap <- tempfile("snap_", tmpdir = work_dir, fileext = ".R")
    writeLines(c('e <- Sys.getenv(); o <- options()',
                 'saveRDS(list(R = R.version.string, lib = .libPaths(), env = setNames(as.character(e), names(e)),',
                 '  opt = vapply(o, function(x) paste(format(x), collapse = " "), ""), ns = loadedNamespaces(),',
                 '  attached = search()), commandArgs(TRUE)[1])'), snap)
    take <- function(flags) { f <- tempfile(tmpdir = work_dir)
      system2(rscript, c(flags, shQuote(snap), shQuote(f)), stdout = FALSE, stderr = FALSE)
      if (file.exists(f)) readRDS(f) else NULL }
    v <- take("--vanilla"); r <- take(character())
    if (is.null(v) || is.null(r)) message("\n(The startup-file comparison could not run: a child exited early.)") else {
    shown <- "^(R_|OMP|KMP|DYLD|LD_|ARROW|OPENBLAS|VECLIB|MKL|PATH$|UVR)"
    diff_line <- function(n, a, b) if (grepl(shown, n)) sprintf("    %s: %s -> %s", n, if (is.na(a)) "(unset)" else a,
                                                                  if (is.na(b)) "(unset)" else b) else paste0("    ", n, " (value not shown)")
    message("\nWhat the startup files change (a --vanilla child -> a child started as the runner does):")
    message("  R: ", v$R, if (!identical(v$R, r$R)) paste0(" -> ", r$R) else " (same)")
    message("  library path: ", if (identical(v$lib, r$lib)) paste(r$lib, collapse = " | ") else
      paste0(paste(v$lib, collapse = " | "), "\n             -> ", paste(r$lib, collapse = " | ")))
    for (what in c("env", "opt")) {
      a <- v[[what]]; b <- r[[what]]; ns <- union(names(a), names(b))
      changed <- ns[vapply(ns, function(n) !identical(unname(a[n]), unname(b[n])), TRUE)]
      message("  ", if (what == "env") "environment variables" else "options", " changed: ", if (length(changed)) "" else "none")
      for (n in changed) message(diff_line(n, unname(a[n]), unname(b[n])))
    }
    extra_ns <- setdiff(r$ns, v$ns); extra_att <- setdiff(r$attached, v$attached)
    message("  packages loaded at start beyond --vanilla: ", if (length(extra_ns)) paste(extra_ns, collapse = " ") else "none")
    message("  attached at start beyond --vanilla: ", if (length(extra_att)) paste(extra_att, collapse = " ") else "none")
    }
    for (f in c("~/.Rprofile", "~/.Renviron", ".Rprofile", ".Renviron", file.path(R.home("etc"), "Rprofile.site"),
                file.path(R.home("etc"), "Renviron.site")))
      message(sprintf("  %-50s %s", f, if (file.exists(f)) "present" else "absent"))
    message("")
  }

  runs <- expand.grid(rep = seq_len(n_repeat), mode = modes, profile = profiles, stringsAsFactors = FALSE)
  runs <- runs[order(runs$rep), c("profile", "mode", "rep")]   # interleave, so drift hits every arm
  message("Running ", path, " on the site's data: ", nrow(runs), " runs (profiles ", paste(profiles, collapse = ", "),
          "; modes ", paste(modes, collapse = ", "), "; ", n_repeat, " each). Each takes the script's usual time.")
  rows <- list()
  for (k in seq_len(nrow(runs))) {
    p <- runs$profile[k]; m <- runs$mode[k]
    message(format(Sys.time(), "%H:%M:%S"), "  ", path, " [", p, ", ", m, ", run ", runs$rep[k], "] ...")
    r <- if (m != "probe") run_as_runner(p, m) else
      run_child(sprintf('sys.source(%s, envir = globalenv())', shQuote(normalizePath(path))), p)
    message("    ", r$result, sprintf(" (%.0f s)", r$secs), if (nzchar(r$detail)) paste0("  ", r$detail) else "")
    if (r$result != "ok") message(paste0("      | ", r$stderr_tail, collapse = "\n"))
    rows[[k]] <- data.frame(profile = p, mode = m, run = runs$rep[k], result = r$result, seconds = round(r$secs))
  }
  tab <- do.call(rbind, rows)
  print(tab, row.names = FALSE)
  if (nrow(tab) > 1) {
    cat("\nCrashes per profile and mode (out of runs):\n")
    print(tapply(tab$result != "ok", list(tab$profile, tab$mode), function(x) sprintf("%d/%d", sum(x), length(x))))
  }
  unlink(work_dir, recursive = TRUE)
  quit(save = "no", status = 0)
}

if (has_flag("list")) {
  for (n in names(STEPS)) cat(sprintf("  %-22s %s\n", n, STEPS[[n]]$what))
  quit(save = "no", status = 0)
}

# =============================================================================
# The synthetic data (base R only): patients and ventilator rows like the cohort tables
# =============================================================================
set.seed(20261214)
n_pat <- round(3000 * scale)
patients <- data.frame(hospitalization_id = sprintf("H%06d", seq_len(n_pat)),
                       age_at_admission = pmin(90, pmax(18, round(rnorm(n_pat, 60, 16)))),
                       sex_category = sample(c("Male", "Female"), n_pat, TRUE),
                       race_category = sample(c("WHITE", "BLACK", "OTHER"), n_pat, TRUE, prob = c(.6, .2, .2)),
                       in_paper_cohort = runif(n_pat) < 0.7, stringsAsFactors = FALSE)
patients$height_cm <- round(ifelse(patients$sex_category == "Male", rnorm(n_pat, 176, 7), rnorm(n_pat, 163, 7)), 1)
patients$pbw  <- ifelse(patients$sex_category == "Male", 50, 45.5) + 0.91 * (patients$height_cm - 152.4)
patients$pfvc <- exp(-10.4 + 2.2 * log(patients$height_cm) - 0.009 * patients$age_at_admission +
                       ifelse(patients$sex_category == "Male", 0.12, 0) + rnorm(n_pat, 0, 0.02))
patients$pbwpfvc <- patients$pbw / patients$pfvc
rows_per <- rpois(n_pat, 80) + 5
ids <- rep(patients$hospitalization_id, rows_per)
t_h <- unlist(lapply(rows_per, function(k) sort(runif(k, 0, 96))))
start <- as.POSIXct("2024-01-01", tz = "UTC") + rep(runif(n_pat, 0, 3e7), rows_per)
vt <- round(rep(patients$pbw * runif(n_pat, 5.5, 9), rows_per) - 30 * (t_h > 24) * rbinom(length(t_h), 1, 0.3), -1)
dp <- ifelse(runif(length(t_h)) < 0.2, round(rnorm(length(t_h), 13, 4), 1), NA)
timepoints <- data.frame(hospitalization_id = ids, recorded_dttm = start + t_h * 3600, t_h = t_h,
                         mode_category = sample(c("Assist Control-Volume Control", "SIMV", "Pressure Support/CPAP"),
                                                length(t_h), TRUE, prob = c(.7, .1, .2)),
                         tidal_volume_set = vt, dp = dp, crs = ifelse(is.na(dp), NA, vt / pmax(dp, 3)),
                         sf_ratio = ifelse(runif(length(t_h)) < 0.5, round(rnorm(length(t_h), 230, 50)), NA),
                         stringsAsFactors = FALSE)
saveRDS(patients, file.path(work_dir, "patients.rds"))
saveRDS(timepoints, file.path(work_dir, "timepoints.rds"))

# =============================================================================
# Run the steps
# =============================================================================
step_names <- names(STEPS)
if (!is.null(arg_value("steps"))) {
  step_names <- trimws(strsplit(arg_value("steps"), ",")[[1]])
  if (!all(step_names %in% names(STEPS)))
    stop("Unknown step(s): ", paste(setdiff(step_names, names(STEPS)), collapse = ", "), ". --list shows them.")
}
all_profiles <- has_flag("all_profiles")
launched_desc <- if (all(is.na(launched_env))) "no thread variables set" else
  paste(names(launched_env)[!is.na(launched_env)], launched_env[!is.na(launched_env)], sep = "=", collapse = " ")
message("=============================================================")
message("crash_probe: ", length(step_names), " steps, ", reps, " repeats each, ", n_pat, " synthetic patients, ",
        nrow(timepoints), " ventilator rows")
message("Launched with: ", launched_desc)
if (!all(is.na(launched_env)))
  message("NOTE: thread limits are already exported, so 'launched' may not reproduce the crash. ",
          "Use a fresh terminal without them, or set PBWPFVC_PROBE_CLEAN=1.")
message("=============================================================")

results <- list()
record <- function(step, profile, r, run = 1L)
  results[[length(results) + 1]] <<- data.frame(step = step, profile = profile, run = run, result = r$result,
                                                seconds = round(r$secs, 1), detail = r$detail, stringsAsFactors = FALSE)
first_failure_tail <- list()
show <- function(label, r) message(sprintf("    %-12s %s (%.1f s)%s", label, r$result, r$secs,
                                           if (nzchar(r$detail)) paste0("  ", r$detail) else ""))

for (s in step_names) {
  for (p in if (all_profiles) names(PROFILES) else "launched") {
    message(sprintf("%s  %-22s %s", format(Sys.time(), "%H:%M:%S"), s, STEPS[[s]]$what))
    r <- run_child(STEPS[[s]]$code, p)
    show(p, r); record(s, p, r)
    if (!r$result %in% c("ok", "skipped") && is.null(first_failure_tail[[s]])) first_failure_tail[[s]] <- r$stderr_tail
    if (!all_profiles && r$result %in% CRASHES) {
      r2 <- run_child(STEPS[[s]]$code, "launched"); record(s, "launched", r2, 2L); show("again", r2)
      for (q in setdiff(names(PROFILES), "launched")) { rq <- run_child(STEPS[[s]]$code, q); record(s, q, rq); show(q, rq) }
    }
  }
}
res <- do.call(rbind, results)

# =============================================================================
# The report
# =============================================================================
cat("\n==================== RESULTS ====================\n")
first_run <- res[res$run == 1L, ]
grid <- reshape(first_run[, c("step", "profile", "result")], idvar = "step", timevar = "profile", direction = "wide")
names(grid) <- sub("^result\\.", "", names(grid))
grid <- grid[match(step_names, grid$step), intersect(c("step", names(PROFILES)), names(grid)), drop = FALSE]
grid[is.na(grid)] <- "-"
print(grid, row.names = FALSE, right = FALSE)
if (!all_profiles) cat("(- = not run: only a step that crashes is rerun under the thread limits; --all_profiles runs all)\n")

again <- res[res$run == 2L, ]
if (nrow(again)) {
  cat("\nEach crashing step run a second time as launched:\n")
  print(again[, c("step", "result", "detail")], row.names = FALSE, right = FALSE)
}
errs <- first_run[first_run$result %in% c("ERROR", "skipped"), c("step", "profile", "result", "detail")]
if (nrow(errs)) {
  cat("\nR errors and skips (not crashes: a missing package, or a bug in the probe):\n")
  print(errs, row.names = FALSE, right = FALSE)
}
for (s in names(first_failure_tail)) {
  cat("\nLast lines from ", s, " (first failure):\n", sep = "")
  cat(paste0("  | ", first_failure_tail[[s]]), sep = "\n")
}

crash_steps <- unique(first_run$step[first_run$profile == "launched" & first_run$result %in% CRASHES])
cat("\n==================== READING ====================\n")
if (!length(crash_steps)) {
  cat("No step crashed with the launched settings (", launched_desc, ").\n", sep = "")
  cat("If the pipeline still crashes, raise the load (PBWPFVC_PROBE_SCALE=5 PBWPFVC_PROBE_REPS=6), or replay the\n",
      "crashing script on the real data, also as the runner starts it (site and user startup files):\n",
      "  uvr run code/tools/crash_probe.R -- --script 06_injury_slopes.R --modes probe,runner\n",
      "A crash only in runner mode points at a startup file; on macOS, check that no package links another\n",
      "R's libomp (MACHINE, below; the runner stops on this itself).\n", sep = "")
} else {
  cat("Crashed with the launched settings: ", paste(crash_steps, collapse = ", "), "\n", sep = "")
  limits <- setdiff(names(PROFILES), "launched")
  fixes <- vapply(limits, function(q) all(vapply(crash_steps, function(s)
    any(first_run$step == s & first_run$profile == q & first_run$result == "ok"), logical(1))), logical(1))
  cat("Thread limits that stopped every crash: ", if (any(fixes)) paste(limits[fixes], collapse = ", ") else "none", "\n", sep = "")
  narrow <- intersect(c("datatable1", "arrow1", "blas1", "omp1"), limits[fixes])   # narrowest first
  if (length(narrow)) {
    cat("Narrowest: ", narrow[1], ". Run the pipeline with\n  --thread_limit ", PROFILE_GROUP[[narrow[1]]],
        "\nso each step limits only that library's threads; model fits keep their worker processes.\n", sep = "")
  } else if (isTRUE(fixes[["all1"]])) {
    cat("Only limiting everything (all1) stopped it. Run the pipeline with --thread_limit all;\n",
        "model fits still run in parallel worker processes.\n", sep = "")
  } else cat("No thread limit stopped it, so it is probably not threading. Send this output.\n")
  if ("fork_after_threads" %in% crash_steps && !"psock_after_threads" %in% crash_steps)
    cat("Forked workers crash and PSOCK workers do not: joint_model/fit.R's placebo fits use mclapply (fork)\n",
        "and should move to PSOCK workers (lib/parallel_common.R).\n", sep = "")
}

# =============================================================================
# The machine: R, BLAS, threads, and which OpenMP each compiled package links
# =============================================================================
cat("\n==================== MACHINE ====================\n")
print(sessionInfo())
cat("\nBLAS:   ", extSoftVersion()[["BLAS"]], "\nLAPACK: ", La_library(), "\n", sep = "")
cat("Cores: ", parallel::detectCores(logical = TRUE), " logical, ", parallel::detectCores(logical = FALSE), " physical\n", sep = "")
info <- run_child('
if (requireNamespace("arrow", quietly = TRUE)) {
  cat("arrow ", as.character(packageVersion("arrow")), ": CPU threads ", arrow::cpu_count(), ", I/O threads ",
      arrow::io_thread_count(), ", memory pool ", arrow::default_memory_pool()$backend_name, "\\n", sep = "")
}
if (requireNamespace("data.table", quietly = TRUE)) {
  cat("data.table ", as.character(packageVersion("data.table")), ":\\n", sep = "")
  invisible(data.table::getDTthreads(verbose = TRUE))
}
', "launched")
cat(setdiff(info$out_lines, "PROBE_OK"), sep = "\n")
cat("\nOpenMP runtime linked by each compiled package (", if (is_mac) "otool -L" else "ldd", "):\n", sep = "")
tool <- if (is_mac) Sys.which("otool") else Sys.which("ldd")
for (p in c("data.table", "arrow", "fst", "fstcore", "collapse", "glmnet", "ranger", "glmmTMB", "TMB",
            "JMbayes2", "GLMMadaptive", "RcppArmadillo", "Matrix", "lme4")) {
  sos <- list.files(system.file("libs", package = p), pattern = "\\.so$", full.names = TRUE, recursive = TRUE)
  for (so in sos) {
    links <- if (nzchar(tool)) suppressWarnings(system2(tool, c(if (is_mac) "-L", shQuote(so)), stdout = TRUE, stderr = TRUE)) else character()
    omp <- unique(sub(" \\(compat.*$| \\(0x.*$", "", trimws(grep("omp", links, value = TRUE, ignore.case = TRUE))))
    cat(sprintf("  %-14s %s\n", p, if (length(omp)) paste(omp, collapse = "; ") else "links no OpenMP library (none, or static)"))
  }
}
unlink(work_dir, recursive = TRUE)
cat("\nSend everything from RESULTS down.\n")
