# =============================================================================
# Main blocked study on the level-balanced design, run in resumable chunks.
# The stored output/main_blocked.* come from klue_design()'s default
# (algorithm = "modfed"); this runner uses klue_design(algorithm = "swap") and
# writes beside them, so the two designs can be compared condition by condition.
# Same grid, seeds and settings as stage 1 of dev/run_blocked_baseline.R.
# One chunk per (K*, kappa) cell: 4 sigma x 20 replications = 80 conditions,
# 21 chunks. A chunk is saved when it finishes; a rerun skips saved chunks, so
# stopping the run costs at most the chunk in progress. Seeds are per condition
# (.cond_seed), so the results do not depend on chunking, restarts or
# KLUE_CORES. The design is built once and saved, and every chunk reads it.
# Launch, and relaunch after a stop, from analysis/:
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#   KLUE_CORES=5 nohup caffeinate -i Rscript dev/run_main_blocked_swap.R \
#     >> output/main_blocked_swap.log 2>&1 &
# Normal priority: on Apple silicon a niced run is kept on the efficiency cores.
# Progress: ls output/main_blocked_swap | wc -l (21 when done); stop now: pkill -f run_main_blocked_swap.R
# Between chunks, without losing work: echo 3 > output/main_blocked_swap.cores
#   sets the workers from the next chunk on (KLUE_CORES is the starting value);
#   touch output/main_blocked_swap.stop ends the run before the next chunk
#   (delete the file before relaunching).
# Writes: output/design_blocked_swap.rds, output/main_blocked_swap/*.rds and,
#   when all chunks are saved, output/main_blocked_swap.{rds,csv}.
# =============================================================================
suppressMessages(suppressWarnings(pkgload::load_all("klue", quiet = TRUE)))
source("studies/klue_studies.R")

OUT <- "output"; CH <- file.path(OUT, "main_blocked_swap")
STOPF  <- file.path(OUT, "main_blocked_swap.stop")
CORESF <- file.path(OUT, "main_blocked_swap.cores")
dir.create(CH, showWarnings = FALSE, recursive = TRUE)
n_cores <- if (nzchar(Sys.getenv("KLUE_CORES"))) as.integer(Sys.getenv("KLUE_CORES")) else klue:::.klue_cores()
options(klue.cores = n_cores)
options(klue.screen = FALSE)    # full-precision multistart, as for the stored main_blocked

stamp <- function(m) { cat(sprintf("[%s] %s\n", format(Sys.time(), "%d %b %H:%M:%S"), m)); flush.console() }
save_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp"); saveRDS(obj, tmp)
  if (!file.rename(tmp, path)) stop("could not move ", tmp, " to ", path)
}

dfile <- file.path(OUT, "design_blocked_swap.rds")
if (file.exists(dfile)) {
  design <- readRDS(dfile)
  stamp(sprintf("design read from %s (D-error %.4f)", basename(dfile), design$Derror))
} else {
  design <- klue_design(n_cards = 48L, n_blocks = 4L, algorithm = "swap")
  save_atomic(design, dfile)
  stamp(sprintf("design built: D-error %.4f, largest |corr| of the blocking column %.3f",
                design$Derror, design$block_cor))
}

SIGMA <- c(0.1, 0.15, 0.2, 0.25); KAPPA <- c(0.5, 0.75, 1.0, 1.25, 1.5); REPS <- 20L
cells <- rbind(data.frame(K = 1, kappa = 0), expand.grid(K = 2:5, kappa = KAPPA))
stamp(sprintf("%d of %d chunks already saved; %d cores", sum(file.exists(file.path(CH,
  sprintf("K%d_kappa%.2f.rds", cells$K, cells$kappa)))), nrow(cells), n_cores))
for (i in seq_len(nrow(cells))) {
  K <- cells$K[i]; kap <- cells$kappa[i]
  f <- file.path(CH, sprintf("K%d_kappa%.2f.rds", K, kap))
  if (file.exists(f)) next
  if (file.exists(STOPF)) {
    stamp("stop file found: run ended before the next chunk (delete output/main_blocked_swap.stop, then relaunch)")
    quit(save = "no")
  }
  if (file.exists(CORESF)) {
    nc <- suppressWarnings(as.integer(readLines(CORESF, n = 1L, warn = FALSE)))
    if (length(nc) != 1L || is.na(nc) || nc < 1L || nc > parallel::detectCores())
      stop("output/main_blocked_swap.cores must hold one whole number from 1 to ", parallel::detectCores())
    if (nc != n_cores) {
      n_cores <- nc; options(klue.cores = n_cores)
      stamp(sprintf("workers set to %d from main_blocked_swap.cores", n_cores))
    }
  }
  stamp(sprintf("chunk %d/%d: K* = %d, kappa = %.2f (%d workers)", i, nrow(cells), K, kap, n_cores))
  res <- klue_study_main(true_K_values = K, kappa_values = if (K == 1) KAPPA[1] else kap,
                         sigma_values = SIGMA, n_reps = REPS, design = design,
                         verbose = FALSE, n_cores = n_cores)
  if (nrow(res) != length(SIGMA) * REPS) stop("chunk ", basename(f), " returned ", nrow(res), " rows")
  save_atomic(res, f)
  stamp(sprintf("chunk %d/%d saved: BIC right in %d of %d", i, nrow(cells), sum(res$bic_correct), nrow(res)))
}

# --- combine, in the condition order of output/main_blocked.rds --------------
grid <- rbind(expand.grid(true_K = 1, kappa = 0, sigma = SIGMA, rep = seq_len(REPS)),
              expand.grid(true_K = 2:5, kappa = KAPPA, sigma = SIGMA, rep = seq_len(REPS)))
grid$condition <- seq_len(nrow(grid))
parts <- lapply(file.path(CH, sprintf("K%d_kappa%.2f.rds", cells$K, cells$kappa)), readRDS)
res <- do.call(rbind, parts); cols <- names(res)
res <- merge(grid, res[, setdiff(cols, "condition")], by = c("true_K", "kappa", "sigma", "rep"))
if (nrow(res) != nrow(grid)) stop("combined results cover ", nrow(res), " of ", nrow(grid), " conditions")
res <- res[order(res$condition), cols]; rownames(res) <- NULL
save_atomic(res, file.path(OUT, "main_blocked_swap.rds"))
write.csv(res, file.path(OUT, "main_blocked_swap.csv"), row.names = FALSE)
stamp(sprintf("all chunks combined: %d conditions", nrow(res)))

# --- the two designs side by side --------------------------------------------
old <- readRDS(file.path(OUT, "main_blocked.rds"))
acc <- function(d) aggregate(cbind(BIC = bic_correct, AIC = aic_correct, ICL = icl_correct) ~ true_K,
                             data = d, FUN = function(v) round(100 * mean(v), 1))
cat("\nSelection accuracy (%) by true K*, stored design (modfed):\n"); print(acc(old))
cat("\nSelection accuracy (%) by true K*, level-balanced design (swap):\n"); print(acc(res))
cat(sprintf("\nOverall BIC accuracy: %.1f%% (modfed) and %.1f%% (swap); K* = 1 over-selected by BIC: %.1f%% and %.1f%%\n",
            100 * mean(old$bic_correct), 100 * mean(res$bic_correct),
            100 * mean(old$selected_bic[old$true_K == 1] > 1), 100 * mean(res$selected_bic[res$true_K == 1] > 1)))
