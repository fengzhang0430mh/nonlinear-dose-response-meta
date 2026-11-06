# A.2: RDSO operating characteristics
source("summary_processor3.R")

results_dir <- "results"  # change to "." if .RData files are here
file <- file.path(results_dir, paste0("res_", "2_200", ".Rdata"))
load(file)

true_vals <- c(10, 30, 15, 6, 1)
results <- res_2_200

# Exclude non-converged and ill-conditioned estimates
converged <- get_convergence_vector(results)
non_converged <- which(is.na(converged) | converged != 1)

hessian_excluded <- Check_ill_cond4(results, 1e-7)
excluded <- sort(unique(c(non_converged, hessian_excluded)))
excluded2 <- if(length(excluded ) > 0) -excluded  else TRUE
results_clean <- results[excluded2]


# Operating characteristics
performance_summary <- evaluate_performance(
  results_clean, true_vals
)

print(performance_summary)
cat("Excluded:", length(excluded), "/", length(results), "\n")

# Scenario settings for A.1–A.9
# The same performance evaluation procedure applies to all scenarios.
# Update the input file, result object, and true parameter values as needed.

# scenarios <- data.frame(
#   scenario = paste0("A.", 1:9),
#   suffix = c("2_100", "2_200", "2_500", "3_15", "3_20",
#              "4_10", "4_20", "5_2", "5_3"),
#   slope = c(15, 15, 15, 15, 15, 10, 20, 15, 15)
# )
