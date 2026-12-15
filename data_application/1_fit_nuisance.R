# Stage 1: fits and saves the nuisance models for every method, cutoff and k.
# Rerunning resumes from the saved fits.
# Usage: Rscript 1_fit_nuisance.R [cores=3]

suppressMessages(library(parallel))

settings <- list(cores = "1")   # parallel fits; 3 fit in 15 GB
for (arg in commandArgs(trailingOnly = TRUE)) {
  kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (length(kv) != 2L || !kv[1] %in% names(settings)) stop("Unknown argument: ", arg)
  settings[[kv[1]]] <- kv[2]
}
source("common.R")
n_cores <- as.integer(settings$cores)
dat <- load_application_data()

# ---- The list of fits, in the order they are run ---------------------------
plan <- list()
add <- function(cutoff, adjustment, method, n_ac, rank) {
  plan[[length(plan) + 1L]] <<- list(cutoff = cutoff, adjustment = adjustment, method = method,
                                     n_ac = n_ac, rank = rank)
}
for (cc in cutoffs) {
  add(cc, "oracle", "Oracle", NA, 0)
  add(cc, "with_covariates", "Baseline", NA, 0)
  add(cc, "with_covariates", "Spatial coordinates", NA, 0)
  for (basis in c("IV-TPS", "IV-GL")) {
    m <- ncol(dat$bases[[basis]])
    n_ac0 <- reference_n_ac(dat$bases[[basis]], dat$a)
    for (q in seq.int(n_ac0, 1L)) add(cc, "with_covariates", basis, q, 1 + (n_ac0 - q))  # k_0, ..., k_max
    for (q in seq.int(n_ac0 + 1L, m)[n_ac0 < m]) add(cc, "with_covariates", basis, q, 1000 + q)  # k < k_0
  }
}
plan <- plan[order(vapply(plan, `[[`, 0, "rank"))]   # stable: cutoffs and methods keep their order

paths <- vapply(plan, fit_path, "")
todo <- which(!file.exists(paths))
message(sprintf("%d fits planned (%d already saved, %d to fit) in %s",
                length(plan), length(plan) - length(todo), length(todo), cache_dir))
for (basis in c("IV-TPS", "IV-GL")) {
  B <- dat$bases[[basis]]
  message(sprintf("  %s: k_0 = %d (n_ac0 = %d of m = %d)", basis,
                  ncol(B) - reference_n_ac(B, dat$a), reference_n_ac(B, dat$a), ncol(B)))
}

run_one <- function(i) {
  f <- plan[[i]]
  t0 <- proc.time()[["elapsed"]]
  out <- fit_and_save_nuisance(dat, f, paths[[i]])
  message(sprintf("[%d/%d] %s: %.1f min", match(i, todo), length(todo), fit_label(f),
                  (proc.time()[["elapsed"]] - t0) / 60))
  out
}
res <- mclapply(todo, function(i) tryCatch(run_one(i), error = function(e) {
  message("FAILED ", fit_label(plan[[i]]), ": ", conditionMessage(e)); NULL
}), mc.cores = n_cores, mc.preschedule = FALSE)

n_failed <- sum(vapply(res, is.null, logical(1)))
message(sprintf("Done: %d of %d fits saved%s", sum(file.exists(paths)), length(plan),
                if (n_failed) sprintf(" (%d failed; run again to retry)", n_failed) else ""))
