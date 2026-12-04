# parallel_common.R: model fits in separate R worker processes (PSOCK), not forks or
# threads, so the same code runs on Windows, macOS and Linux and avoids the in-process
# multithreading that crashed on Apple silicon (script 01 phase 2, script 03,
# causal_triangulation.R). Each worker runs with one BLAS/OpenMP thread.
#
# Workers: PBWPFVC_WORKERS (the runner's --workers), default min(4, physical cores - 1),
# at least 1. 1 runs everything in this process, as before.

pbwpfvc_workers <- function() {
  w <- suppressWarnings(as.integer(Sys.getenv("PBWPFVC_WORKERS", "")))
  if (is.na(w)) {
    cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
    if (!is.finite(cores) || is.na(cores)) cores <- 2L
    w <- min(4L, cores - 1L)
  }
  max(1L, w)
}

THREAD_VARS <- c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "R_DATATABLE_NUM_THREADS")

# Start `workers` R processes with this process's library paths and working directory,
# the given packages attached and the named objects copied over. NULL for one worker.
start_pbwpfvc_cluster <- function(workers, packages = character(), exports = character(), envir = parent.frame()) {
  if (workers <= 1) return(NULL)
  old <- Sys.getenv(THREAD_VARS, unset = NA)
  do.call(Sys.setenv, as.list(stats::setNames(rep("1", length(THREAD_VARS)), THREAD_VARS)))
  cl <- parallel::makePSOCKcluster(workers)
  for (v in THREAD_VARS) if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
  parallel::clusterCall(cl, function(paths, wd) { .libPaths(paths); setwd(wd); NULL }, .libPaths(), getwd())
  parallel::clusterCall(cl, function(pk) { for (p in pk) suppressPackageStartupMessages(library(p, character.only = TRUE)); NULL }, packages)
  if (length(exports)) parallel::clusterExport(cl, exports, envir = envir)
  cl
}

# lapply over the jobs, on the workers when there are any (load-balanced)
pbwpfvc_map <- function(cl, jobs, fun) if (is.null(cl)) lapply(jobs, fun) else parallel::parLapplyLB(cl, jobs, fun)
