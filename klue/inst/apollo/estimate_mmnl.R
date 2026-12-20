# One Apollo MMNL estimation, run by klue_mmnl() as a top-level script in its
# own R process (Rscript --vanilla <this file> <input .rds> <output .rds>).
# Apollo is written for top-level scripts: its analytic gradient finds
# apollo_probabilities in the global environment, and it leaves lastFuncParam
# and lastFuncGrad there. Here that global environment is this process's own,
# so the caller's workspace and random-number stream are untouched.
# apollo_beta, apollo_fixed and apollo_probabilities are global, as in Apollo's
# example scripts; the validated inputs stay local.
args <- commandArgs(trailingOnly = TRUE)
inp  <- readRDS(args[1])
.libPaths(inp$lib_paths)
suppressPackageStartupMessages(library(apollo))
apollo_beta          <- inp$start_beta
apollo_fixed         <- c()
apollo_probabilities <- inp$probabilities

# Apollo's warnings go back to the caller, which issues them again.
warns <- character(0)
model <- withCallingHandlers(local({
  inputs <- tryCatch(
    apollo_validateInputs(apollo_beta      = inp$start_beta,
                          apollo_fixed     = c(),
                          database         = inp$database,
                          apollo_control   = inp$control,
                          apollo_draws     = inp$draws,
                          apollo_randCoeff = inp$randCoeff),
    error = function(e) list(klue_error = paste0("apollo_validateInputs_error: ",
                                                 conditionMessage(e))))
  if (!is.null(inputs$klue_error)) inputs else tryCatch(
    apollo_estimate(apollo_beta          = inp$start_beta,
                    apollo_fixed         = c(),
                    apollo_probabilities = inp$probabilities,
                    apollo_inputs        = inputs,
                    estimate_settings    = inp$estimate_settings),
    error = function(e) list(klue_error = paste0("apollo_estimate_error: ",
                                                 conditionMessage(e))))
}), warning = function(w) {
  warns <<- c(warns, conditionMessage(w))
  invokeRestart("muffleWarning")
})

# The parts of Apollo's model that klue reads.
keep <- c("klue_error", "successfulEstimation", "code", "message", "nIter",
          "LLStart", "maximum", "estimate", "varcov", "robvarcov", "BIC")
saveRDS(list(model = model[intersect(keep, names(model))], warnings = warns), args[2])
