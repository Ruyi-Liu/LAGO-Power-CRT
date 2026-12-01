library(LAGO)
library(NlcOptim)
library(statmod)
library(openxlsx)

source("/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/Most recent Sep 22 2026/April 27 final with no nonconvergence and with shrinkage/Sep22 parallel-power function (with random center effect) no nonconvergence 2000 with shrinkage.R")

# ============================================================
# Fixed settings (same as simulation code)
# ============================================================

rho                 <- 0.05
OR                  <- c(1.05, 1.07)
baseline_event_rate <- 0.5
alpha               <- 0.05
outcome_goal        <- 0.7

x.min <- c(0, 0)
x.max <- c(5, 10)

cost_list_of_vectors <- list(
  c( 0.00000,  1.35787,  0.00000, -0.25767,  0.05726),
  c( 0.00000,  0.6819328913,  0.0000000000, -0.0327479204,  0.0036386578)
)

logit <- function(p) log(p/(1-p))
expit <- function(x) 1/(1+exp(-x))

compute_mu_marginal <- function(x, OR, baseline_event_rate, rho, Q = 30) {
  beta0     <- logit(baseline_event_rate)
  beta      <- log(OR)
  sigma_w2  <- pi^2 / 3
  sigma_b2  <- rho * sigma_w2 / (1 - rho)
  gh        <- gauss.quad.prob(Q, dist = "normal")
  eta_fixed <- beta0 + sum(beta * x)
  linpred   <- eta_fixed + sqrt(sigma_b2) * gh$nodes
  mu_vals   <- expit(linpred)
  as.numeric(mu_vals %*% gh$weights)
}

cost_total <- function(x, cost_list) {
  sum(mapply(
    function(xk, cf)
      cf[1] + cf[2]*xk + cf[3]*xk^2 + cf[4]*xk^3 + cf[5]*xk^4,
    xk = x,
    cf = cost_list
  ))
}

fn_obj <- function(x) cost_total(x, cost_list_of_vectors)

fn_constr <- function(x) {
  val <- outcome_goal - compute_mu_marginal(x, OR, baseline_event_rate, rho)
  list(c = val, ceq = NULL)
}

x0  <- (x.min + x.max) / 2
opt <- solnl(X = x0, objfun = fn_obj, confun = fn_constr, lb = x.min, ub = x.max)

x.init <- (x.min + x.max) / 2

# ============================================================
# Binary search function (from original code)
# ============================================================
solve_cluster_size_for_power <- function(target_power,
                                         n.sim = 1000,
                                         K,
                                         cv_intervention, rho,
                                         OR, baseline_event_rate, outcome_goal,
                                         x.min, x.max, x.init,
                                         cost_list_of_vectors,
                                         tol = 0.005,
                                         max_n = 1000,
                                         min_n = 10,
                                         test_type = "Comparing two proportions with DE correction",
                                         alpha = 0.05,
                                         n_cores = 1) {
  
  
  result_key <- switch(test_type,
                       "Joint test with DE correction" = "Joint_DE",
                       "Comparing two proportions with DE correction" = "Prop_DE",
                       "Unweighted EVD t-test" = "EVD_t",
                       stop("Invalid test_type."))
  
  cat("Running simulations for test type:", test_type, "\n\n")
  
  cat("Searching for the cluster size.", "\n\n")
  
  
  power_results <- list()  # storing power results for each n
  
  while ((max_n - min_n) > 1) {
    
    # cat("Current range: [", min_n, ",", max_n, "]","\n")
    
    n_try <- floor((min_n + max_n) / 2)
    
    cat("Trying n =", n_try, "\n")
    
    
    cache_key <- paste(cv_intervention, rho, paste(K, collapse = "+"),
                       n_try, n.sim, test_type, sep = "|")
    
    if (!is.null(power_cache[[cache_key]])) {
      
      power_n <- power_cache[[cache_key]]
      
    } else {
      
      res <- empirical_power_multistage(
        n.sim = n.sim,
        cv_intervention = cv_intervention,
        rho = rho,
        n = rep(n_try, length(K)),
        K = K,
        OR = OR,
        baseline_event_rate = baseline_event_rate,
        outcome_goal = outcome_goal,
        x.min = x.min, x.max = x.max, x.init = x.init,
        cost_list_of_vectors = cost_list_of_vectors,
        test_type = test_type,
        alpha = alpha,
        n_cores = n_cores)
      
      power_n <- unname(res[[result_key]])
      
      power_cache[[cache_key]] <<- power_n
      saveRDS(power_cache, cache_file)
    }
    
    
    cat("n =", n_try, "→ estimated power =", formatC(power_n, format = "f", digits = 4), "\n\n")
    
    power_results[[as.character(n_try)]] <- power_n
    
    
    # Early stop: slightly above target and within tolerance
    if (!is.na(power_n) && power_n >= target_power && abs(power_n - target_power) < tol) {
      cat("Early stopping criterion met: selected n to achieve power >=", target_power, "is", n_try,
          "with estimated power =", formatC(power_n, format="f", digits=4), "\n")
      
      return(n_try)
    }
    
    
    if (is.na(power_n)) {
      min_n <- n_try + 1
      next
    }
    
    if (power_n >= target_power) {
      max_n <- n_try
    } else {
      min_n <- n_try
    }
  }
  
  # Final check: summarize power results
  valid_n <- as.numeric(names(power_results))[!is.na(unlist(power_results)) & unlist(power_results) >= target_power]
  
  if (length(valid_n) > 0) {
    min_valid_n <- min(valid_n)
    power_achieved <- power_results[[as.character(min_valid_n)]]
    
    
    cat("Summary: Minimal n to achieve power >=", target_power, "is", min_valid_n, 
        "with estimated power =", formatC(power_achieved, format = "f", digits = 4), "\n")
    
    return(min_valid_n)
  } else {
    cat("Binary search exhausted. No valid n found in range.\n")
    return(NA)
  }
  
  
}


# ============================================================
# Scenario settings
# ============================================================


total_J_per_arm <- 30
min_n           <- 5
max_n           <- 200
target_power    <- 0.80

cv_cur          <- 1
sim_num         <- 2000

n_cores         <- 8



save_root   <- "/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/Most recent Sep 22 2026/April 27 final with no nonconvergence and with shrinkage/calculate required cluster size"
save_folder <- file.path(save_root, paste0("cv", cv_cur), paste0("ICC", rho))
dir.create(save_folder, recursive = TRUE, showWarnings = FALSE)

# power curve load：80% and 90% search
cache_file  <- file.path(save_root, "power_cache.rds")
power_cache <- if (file.exists(cache_file)) readRDS(cache_file) else list()


designs <- list(
  "Fixed CRT (no LAGO)" = c(total_J_per_arm),
  "2-stage 5:1"         = c(total_J_per_arm * 5/6, total_J_per_arm * 1/6),
  "2-stage 2:1"         = c(round(total_J_per_arm * 2/3), total_J_per_arm - round(total_J_per_arm * 2/3)),
  "2-stage 1:1"         = c(total_J_per_arm/2, total_J_per_arm/2),
  "2-stage 1:2"         = c(round(total_J_per_arm * 1/3), total_J_per_arm - round(total_J_per_arm * 1/3))
)


# ============================================================
# Run binary search for all five designs
# ============================================================
results_list <- vector("list", length(designs))
names(results_list) <- names(designs)

for (design_name in names(designs)) {
  
  K_cur <- designs[[design_name]]
  cat("============================================================\n")
  cat("Design:", design_name, "| K =", paste(K_cur, collapse = "+"),
      "| cv =", cv_cur, "\n")
  cat("============================================================\n")
  
  min_n_found <- solve_cluster_size_for_power(
    target_power         = target_power,
    n.sim                = sim_num,
    K                    = K_cur,
    cv_intervention      = cv_cur,
    rho                  = rho,
    OR                   = OR,
    baseline_event_rate  = baseline_event_rate,
    outcome_goal         = outcome_goal,
    x.min                = x.min,
    x.max                = x.max,
    x.init               = x.init,
    cost_list_of_vectors = cost_list_of_vectors,
    tol                  = 0,
    max_n                = max_n,
    min_n                = min_n,
    test_type            = "Comparing two proportions with DE correction",
    alpha                = alpha,
    n_cores              = n_cores
  )
  
  results_list[[design_name]] <- data.frame(
    cv              = cv_cur,
    ICC             = rho,
    total_J_per_arm = total_J_per_arm,
    design          = design_name,
    target_power    = target_power,
    min_n           = min_n_found,
    total_J_both_arms     = total_J_per_arm * 2,
    min_total_ss    = ifelse(is.na(min_n_found), NA,
                             total_J_per_arm * 2 * min_n_found)
  )
  
  # Save intermediate results after each design
  # write.csv(
  #   do.call(rbind, results_list[!sapply(results_list, is.null)]),
  #   file.path(save_folder, "binary_search_n_cv1_J24_power90.csv"),
  #   row.names = FALSE
  # )
  
  write.xlsx(
    do.call(rbind, results_list[!sapply(results_list, is.null)]),
    file.path(save_folder, paste0("binary_search_n_cv", cv_cur, "_ICC", rho, "_J", total_J_per_arm, "_power", target_power*100, ".xlsx")),
    rowNames = FALSE
  )
  
}

# ============================================================
# Combine and save results
# ============================================================
results_df <- do.call(rbind, results_list)
print(results_df)


write.xlsx(results_df,
           file.path(save_folder, paste0("binary_search_n_cv", cv_cur, "_ICC", rho, "_J", total_J_per_arm, "_power", target_power*100, ".xlsx")),
           rowNames = FALSE)


