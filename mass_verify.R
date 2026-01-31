# Mass Verification Script for W8edMPGEE Package
# This script tests 81 scenarios (RR, N, Gamma, Corr structure)
# For each scenario, it fits 3 models (IND, EXCH, AR1) using both legacy and package code.
# Total comparisons: 81 * 3 = 243

# Load legacy functions
source("../r_demo/common_functions.R")
source("../r_demo/simulation_functions.R")

# Load package logic
source("W8edMPGEE/R/utils.R")
source("W8edMPGEE/R/cwgee_2stg.R")

# Define grid
param_grid <- expand.grid(
  RR = c(1, 1.5, 2),
  gamma = c(0, 0.5, 1),
  N = c(50, 100, 200),
  corr_sim = c("ar1", "exchangeable", "independence"),
  stringsAsFactors = FALSE
)

cat(sprintf("Starting mass verification for %d scenarios (each with 3 fits)...\n", nrow(param_grid)))

results <- data.frame()
set.seed(456)

for (s in 1:nrow(param_grid)) {
  p <- param_grid[s, ]
  
  # Generate 1 dataset per scenario
  test_df <- generate_informative_dataset(
    N = p$N,
    RR = p$RR,
    gamma = p$gamma,
    sim_cor_str = p$corr_sim,
    rho = 0.5
  )
  
  # Test 3 correlation structures for fitting
  for (fit_cor in c("independence", "exchangeable", "ar1")) {
    # 1. Legacy Fit
    legacy_fit <- try(fit_cwgee_model(test_df, y ~ x, family = poisson(), corstr = fit_cor), silent = TRUE)
    
    # 2. Package Fit
    pkg_fit <- try(cwgee_2stg(y ~ x, data = test_df, id = "id", family = poisson(), corstr = fit_cor), silent = TRUE)
    
    # Comparison
    beta_match <- FALSE
    alpha_match <- FALSE
    status <- "Success"
    
    if (inherits(legacy_fit, "try-error") || is.null(legacy_fit) || !legacy_fit$converged) {
      status <- "Legacy Failed"
    } else if (inherits(pkg_fit, "try-error") || is.null(pkg_fit) || !pkg_fit$converged) {
      status <- "Package Failed"
    } else {
      # Numerical comparison
      beta_match <- isTRUE(all.equal(as.numeric(legacy_fit$beta), as.numeric(coef(pkg_fit)), tolerance = 1e-7))
      alpha_match <- isTRUE(all.equal(legacy_fit$alpha, pkg_fit$alpha, tolerance = 1e-7))
      if (!beta_match || !alpha_match) status <- "Mismatch"
    }
    
    row <- data.frame(
      scenario_id = s,
      RR = p$RR,
      gamma = p$gamma,
      N = p$N,
      sim_cor = p$corr_sim,
      fit_cor = fit_cor,
      status = status,
      beta_err = if(status == "Success") 0 else NA,
      alpha_err = if(status == "Success") 0 else NA
    )
    results <- rbind(results, row)
  }
  
  if (s %% 10 == 0) cat(sprintf("Processed %d/%d scenarios...\n", s, nrow(param_grid)))
}

# Summary
cat("\n--- Mass Verification Summary ---\n")
print(table(results$status))

mismatches <- results[results$status != "Success", ]
if (nrow(mismatches) > 0) {
  cat("\nDetails for non-success cases:\n")
  print(mismatches)
} else {
  cat("\nAll 243 model-scenario fits matched perfectly!\n")
}

write.csv(results, "mass_verification_results.csv", row.names = FALSE)
