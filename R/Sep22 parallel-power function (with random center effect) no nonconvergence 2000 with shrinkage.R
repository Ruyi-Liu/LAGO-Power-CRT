# Path to your local package R/ folder
r_dir <- "/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/LAGO_rand_effect/LAGO-R-Package-rand/R"

# List all R files
r_files <- list.files(r_dir, pattern = "\\.[Rr]$", full.names = TRUE)

# OPTIONAL: source in alphabetical order (usually fine)
r_files <- sort(r_files)

# Source them into the global environment
invisible(lapply(r_files, function(f) {
  message("Sourcing: ", basename(f))
  source(f, local = .GlobalEnv)
}))
library(parallel)


# --- Helpers ---

# quiet <- function(expr) {
#   # Silences output, messages, and warnings; returns the value of expr
#   tmp_out <- file(tempfile(), open = "wt")
#   tmp_msg <- file(tempfile(), open = "wt")
#   
#   # Make sure sinks close even if there's an error
#   on.exit({
#     try(sink(type = "message"), silent = TRUE)
#     try(sink(), silent = TRUE)
#     try(close(tmp_out), silent = TRUE)
#     try(close(tmp_msg), silent = TRUE)
#   }, add = TRUE)
#   
#   sink(tmp_out)                 # divert stdout (print/cat/Rprintf)
#   sink(tmp_msg, type = "message")  # divert message/warning stream
#   
#   res <- suppressWarnings(
#     withCallingHandlers(
#       expr,
#       message = function(m) invokeRestart("muffleMessage")
#     )
#   )
#   
#   # Unsink before returning
#   sink(type = "message")
#   sink()
#   res
# }

quiet <- function(expr) {
  res <- NULL
  invisible(capture.output({
    res <- suppressWarnings(suppressMessages(expr))
  }, type = "output"))
  res
}





# --- Multistage LAGO simulator with adaptive optimization ---
# Inputs:
#   n.sim            : number of Monte Carlo replications
#   cv_intervention  : CV for site-level jitter of intervention components
#   rho              : ICC 
#   n, K             : vectors (length S) of cluster sizes and #clusters per arm per stage
#   OR               : per-unit odds ratios for each intervention component (length nA)
#   baseline_event_rate : baseline event probability when all components are 0
#   outcome_goal            : minimum success probability constraint for optimization (on probability scale)
#   x.min, x.max     : vectors (length nA) lower/upper bounds per component
#   x.init           : vector (length nA) — mean intervention setting used in Stage 1
#   test_type        : one of
#                      "Joint test with DE correction",
#                      "Comparing two proportions with DE correction",
#                      "Unweighted EVD t-test"
#
# Returns: a named numeric vector of rejection rates across simulations.
empirical_power_multistage <- function(
    n.sim, cv_intervention, rho, n, K,
    OR, baseline_event_rate, outcome_goal, x.min, x.max, x.init,
    cost_list_of_vectors,
    test_type, alpha,
    n_cores = 1
) {
  stopifnot(length(n) == length(K))
  stopifnot(all(OR > 0), baseline_event_rate > 0, baseline_event_rate < 1)
  
  logit  <- function(p) log(p/(1-p))
  expit  <- function(x) exp(x)/(1+exp(x))
  
  
  S   <- length(K)                        # number of stages
  nA  <- length(x.init)                   # number of intervention components
  stopifnot(length(x.min) == nA, length(x.max) == nA, length(OR) == nA)
  
  
  
  # --- derive logit-scale parameters from user-friendly inputs ---
  BETA <- log(OR)
  beta_intercept <- logit(baseline_event_rate)
  
  
  A_names <- paste0("A", seq_len(nA))
  
  # variance terms on logit scale
  sigma_w_2 <- pi^2/3
  sigma_b_2 <- rho * sigma_w_2 / (1 - rho)
  
  # --- PARALLEL SETUP ---
  max_cores <- detectCores()
  if (n_cores > max_cores) {
    warning(sprintf("Requested %d cores but only %d available. Using %d cores.", 
                    n_cores, max_cores, max_cores))
    n_cores <- max_cores
  }
  
  
  run_single_sim <- function(rep_seed) {
    set.seed(rep_seed)
    mean_x_prev <- x.init
    
    cost_total_vec <- function(x_vec) {
      sum(mapply(
        function(xk, cf) cf[1] + cf[2]*xk + cf[3]*xk^2 + cf[4]*xk^3 + cf[5]*xk^4,
        xk = x_vec,
        cf = cost_list_of_vectors
      ))
    }
    cost_per_person_stage <- rep(NA_real_, S)
    
    
    try_error_count <- 0
    
    logit  <- function(p) log(p/(1-p))
    expit  <- function(x) exp(x)/(1+exp(x))
    
    # Initialize counters for this simulation
    rej_joint_DE <- 0
    rej_prop_DE  <- 0
    rej_EVD_t    <- 0
    
    p1_stage <- rep(NA_real_, S)  # NEW: treated-arm outcome rate by stage
    shrinkage_bool <- NA_real_    # NEW: 1 if shrinkage, 0 otherwise (per simulation)
    
    est_outcome_goal_s <- NA_real_
    
    # containers accumulating all stages
    y_all <- numeric(0)
    A_all <- NULL
    cluster_ind_all <- integer(0)
    
    # running cluster id offset (two arms per stage)
    cluster_offset <- 0
    
    
    for (s in seq_len(S)) {
      # -------- choose mean intervention for stage s --------
      if (s == 1) {
        mean_x <- x.init
      } else {
        # penalized optimization using previous cumulative fit
        # ---- LAGO optimization on cumulative data up to stage s-1 ----
        df_prev <- data.frame(y = y_all, A_all, cluster = cluster_ind_all)
        colnames(df_prev) <- c("y", A_names, "cluster")
        
        df_prev$center <- factor(df_prev$cluster)
        
        
        lago_res <- NULL
        
        mean_x <- try({
          lago_res <- quiet({
            lago_res <- lago_optimization(
              data                          = df_prev,
              outcome_name                  = "y",
              outcome_type                  = "binary",
              glm_family                    = "binomial",
              link                          = "logit",
              intervention_components       = A_names,
              intervention_lower_bounds     = x.min,
              intervention_upper_bounds     = x.max,
              outcome_goal                  = outcome_goal,
              outcome_goal_intention        = "maximize",
              optimization_method           = "numerical",
              cost_list_of_vectors          = cost_list_of_vectors,
              include_confidence_set        = FALSE,
              include_center_effects = FALSE,
              prev_recommended_interventions = x.init
            )
          })
          as.numeric(lago_res$rec_int)

        }, silent = TRUE)
        
        # mean_x <- tryCatch({
        #   lago_res <- lago_optimization(
        #     data                      = df_prev,
        #     outcome_name              = "y",
        #     outcome_type              = "binary",
        #     glm_family                = "binomial",
        #     link                      = "logit",
        #     intervention_components   = A_names,
        #     intervention_lower_bounds = x.min,
        #     intervention_upper_bounds = x.max,
        #     outcome_goal              = outcome_goal,
        #     outcome_goal_intention    = "maximize",
        #     optimization_method       = "numerical",
        #     cost_list_of_vectors      = cost_list_of_vectors,
        #     include_confidence_set    = FALSE,
        #     include_center_effects    = FALSE
        #   )
        #   as.numeric(lago_res$rec_int)
        # }, error = function(e) {
        #   message("lago_optimization ERROR: ", conditionMessage(e))
        #   rep(NA_real_, nA)
        # })
        
        
        
        # Fallback if LAGO fails for any reason
        if (inherits(mean_x, "try-error") || any(!is.finite(mean_x))) {
          print("try-error")
          # try_error_count <- try_error_count + 1
          # mean_x <- mean_x_prev
          cat("LAGO error message:", conditionMessage(attr(mean_x, "condition")), "\n")
          return(c(
            joint_DE = NA, prop_DE = NA, evd_t = NA,
            shrinkage = NA, est_outcome_goal_s = NA,
            try_errors = 1,
            setNames(rep(NA_real_, S), paste0("p1_stage", seq_len(S))),
            setNames(rep(NA_real_, S), paste0("cost_pp_stage", seq_len(S)))
          ))
        }
        # ---- end LAGO optimization ----
        
        
        est_outcome_goal_s <- if (!is.null(lago_res)) lago_res$est_outcome_goal else NA_real_
        shrinkage_bool <- as.numeric(is.finite(est_outcome_goal_s) && est_outcome_goal_s < outcome_goal - 1e-10)
        
        
        cat(sprintf("est_outcome_goal_s = %.12f (diff = %.3e)\n",
                    est_outcome_goal_s, est_outcome_goal_s - outcome_goal))
        cat("shrinkage_bool: ", shrinkage_bool, "\n")
        
      }
      
      # -------- simulate stage s --------
      # cluster IDs for both arms of this stage
      c_ind <- rep((cluster_offset + 1):(cluster_offset + 2*K[s]), each = n[s])
      cluster_offset <- max(c_ind)
      
      # random effects for intervention and control arms
      b_j_int     <- rnorm(K[s], mean = 0, sd = sqrt(sigma_b_2))
      b_j_control <- rnorm(K[s], mean = 0, sd = sqrt(sigma_b_2))
      
      # per-cluster intervention vectors and expanded per-individual matrix
      A_inter_clusters <- matrix(NA_real_, nrow = K[s], ncol = nA)
      A_expanded       <- matrix(0, nrow = 2*K[s]*n[s], ncol = nA)
      
      y_int     <- numeric(K[s]*n[s])
      y_control <- numeric(K[s]*n[s])
      
      pr <- numeric(2*K[s])
      
      for (i in seq_len(K[s])) {
        # site-level jitter around mean_x, truncated to [x.min, x.max]
        mu <- mean_x
        sdv <- cv_intervention * pmax(abs(mu), .Machine$double.eps)
        rv <- rnorm(nA, mean = mu, sd = sdv)
        A_inter_clusters[i, ] <- pmax(pmin(rv, x.max), x.min)
        
        pr[(2*i - 1)] <- expit(beta_intercept + sum(BETA * A_inter_clusters[i, ]) + b_j_int[i])
        pr[(2*i)]     <- expit(beta_intercept + b_j_control[i])
        
        idx <- ((i - 1)*n[s] + 1):(i*n[s])
        y_int[idx]     <- rbinom(n[s], 1, pr[(2*i - 1)])
        y_control[idx] <- rbinom(n[s], 1, pr[(2*i)])
        
        # replicate cluster-level A down to individuals (treatment arm rows only)
        A_expanded[idx, ] <- matrix(A_inter_clusters[i, ], nrow = n[s], ncol = nA, byrow = TRUE)
      }
      
      cost_per_person_stage[s] <- mean(apply(A_inter_clusters, 1, cost_total_vec))
      
      
      y_stage <- c(y_int, y_control)
      # For control-arm rows, A remains zeros (no intervention)
      p1_stage[s] <- mean(y_int)  # NEW: treated-arm outcome rate in stage s
      
      # accumulate
      y_all           <- c(y_all, y_stage)
      A_all           <- rbind(A_all, A_expanded)
      cluster_ind_all <- c(cluster_ind_all, c_ind)
      
      mean_x_prev <- mean_x
      
      } # end stages loop
    
    # if a fit failed, skip counting this replicate
    
    if (length(y_all) == 0) {
      return(c(joint_DE = NA, prop_DE = NA, evd_t = NA))
    }
    
    # ----- Final analysis at end of last stage: pool all data -----
    all.data <- data.frame(y = y_all, A_all, cluster = cluster_ind_all)
    colnames(all.data) <- c("y", A_names, "cluster")
    fit_all <- suppressWarnings(glm(reformulate(A_names, "y"), data = all.data, family = binomial))
    
    if (any(is.na(coef(fit_all)))) {
      return(c(joint_DE = NA, prop_DE = NA, evd_t = NA))
    }
    
    
    
    # estimates
    beta_hat          <- coef(fit_all)[-1]
    beta_intercept_ml <- coef(fit_all)[1]
    Vbeta             <- vcov(fit_all)[2:(nA+1), 2:(nA+1)]
    
    # cluster-size CV across all clusters (both arms, all stages)
    cluster_sizes_all <- rep(n, times = 2*K) # per cluster (not per-individual)
    m_bar <- mean(cluster_sizes_all)
    
    # ----- Donner-style ICC estimate using pooled data (intervention vs control) -----
    # Build vectors of outcomes by arm
    # (We already have y_int and y_control per stage; reconstruct from all.data)
    # Create a dataframe at individual level with arm labels by cluster parity within stage.
    # By construction: within each stage's block, odd cluster indices = intervention, even = control.
    df_ind <- all.data
    # arm inference: within stage, clusters were added in order int1, ctrl1, int2, ctrl2, ...
    # This parity pattern holds because we appended y_int then y_control in that order for each stage.
    # Create an arm indicator by checking whether within each stage block row came from first K[s]*n[s] rows (treatment)
    # Easiest: recreate cluster list per stage to map arm; but we can infer with duplication:
    
    
    # The previous attempt overcomplicated. Instead create arm_map cleanly:
    arm_map <- do.call(rbind, lapply(seq_len(S), function(s) {
      data.frame(
        cluster = (sum(2*K[seq_len(s-1)]) + 1):(sum(2*K[seq_len(s)])),
        arm     = c(rep(1, K[s]), rep(2, K[s]))
      )
    }))
    
    df_ind <- merge(df_ind, arm_map, by = "cluster", sort = FALSE)
    
    # cluster means by arm
    suppressWarnings({
      suppressMessages({
        library(dplyr)
      })
    })
    mean_by_cluster <- df_ind %>%
      group_by(cluster, arm) %>%
      summarise(mean_Y = mean(y), m = n(), .groups = "drop") %>%
      arrange(arm, cluster)
    
    # arm-wise vectors
    P_int <- mean_by_cluster$mean_Y[mean_by_cluster$arm == 1]
    P_ctl <- mean_by_cluster$mean_Y[mean_by_cluster$arm == 2]
    m_int <- mean_by_cluster$m[mean_by_cluster$arm == 1]
    m_ctl <- mean_by_cluster$m[mean_by_cluster$arm == 2]
    
    p1_hat <- mean(df_ind$y[df_ind$arm == 1])
    p0_hat <- mean(df_ind$y[df_ind$arm == 2])
    
    
    #sprintf("p1_hat = %s, p0_hat = %s", p1_hat, p0_hat)
    #cat("Estimated probabilities: p1_hat =", p1_hat, ", p0_hat =", p0_hat, "\n")
    
    
    M_1 <- sum(m_int); M_2 <- sum(m_ctl)
    K_total <- length(P_int) + length(P_ctl)
    M_total <- M_1 + M_2
    
    bar_m_A1 <- sum(m_int^2)/M_1
    bar_m_A2 <- sum(m_ctl^2)/M_2
    m_0 <- (M_total - bar_m_A1 - bar_m_A2) / (K_total - 2)
    
    MSC <- (sum(m_int * (P_int - p1_hat)^2) + sum(m_ctl * (P_ctl - p0_hat)^2)) / (K_total - 2)
    MSW <- (sum(m_int * P_int * (1 - P_int)) + sum(m_ctl * P_ctl * (1 - P_ctl))) / (M_total - K_total)
    est_rho <- (MSC - MSW) / (MSC + (m_0 - 1) * MSW)
    if (is.na(est_rho) || est_rho < 0) est_rho <- 0
    
    # ----- Tests (computed ONCE at the end) -----
    if (identical(test_type, "Joint test with DE correction")) {
      # Wald for all A components with DE correction using m_bar
      wald <- as.numeric(t(beta_hat) %*% solve(Vbeta, beta_hat))
      wald_DE <- wald / (1 + est_rho * (m_bar - 1))
      pval <- 1 - pchisq(wald_DE, df = nA)
      if (pval < alpha) rej_joint_DE <- 1
    } else if (identical(test_type, "Comparing two proportions with DE correction")) {
      # classic two-arm comparison with DE correction using pooled variances
      sigma2_1 <- (p1_hat * (1 - p1_hat)) / M_1
      sigma2_0 <- (p0_hat * (1 - p0_hat)) / M_2
      Z2 <- (p0_hat - p1_hat)^2 / ((sigma2_1 + sigma2_0) * (1 + est_rho * (m_bar - 1)))
      pval <- 1 - pchisq(Z2, df = 1)
      if (pval < alpha) rej_prop_DE <- 1
    } else if (identical(test_type, "Unweighted EVD t-test")) {
      # Cluster-level unweighted difference in means with Donner variance
      est_sigma2_int <- p1_hat * (1 - p1_hat)
      est_sigma2_ctl <- p0_hat * (1 - p0_hat)
      
      sigma_ik2 <- c(
        (est_sigma2_int / m_int) * (1 + est_rho * (m_int - 1)),
        (est_sigma2_ctl / m_ctl) * (1 + est_rho * (m_ctl - 1))
      )
      A_1 <- mean(P_int) - mean(P_ctl)
      J_one_arm <- length(P_int)  # = sum(K)
      B_1 <- (1 / J_one_arm)^2 * sum(sigma_ik2)
      
      t_stat <- A_1 / sqrt(B_1)
      df_t <- 2 * J_one_arm - 2
      pval <- 2 * (1 - pt(abs(t_stat), df = df_t))
      if (pval < alpha) rej_EVD_t <- 1
    } else {
      stop("Unsupported test_type. Choose one of the documented options.")
    }
    
    return(c(
      joint_DE = rej_joint_DE,
      prop_DE  = rej_prop_DE,
      evd_t    = rej_EVD_t,
      shrinkage = shrinkage_bool,
      est_outcome_goal_s = est_outcome_goal_s,
      try_errors = try_error_count,
      setNames(p1_stage, paste0("p1_stage", seq_len(S))),
      setNames(cost_per_person_stage, paste0("cost_pp_stage", seq_len(S)))
    ))
    
  }
  
  # --- RUN SIMULATIONS ---
  if (n_cores == 1) {
    # Sequential execution
    if (interactive()) {
      pb <- utils::txtProgressBar(min = 0, max = n.sim, style = 3)
      on.exit(try(close(pb), silent = TRUE), add = TRUE)
    }
    
    results_list <- vector("list", n.sim)
    for (i in seq_len(n.sim)) {
      results_list[[i]] <- run_single_sim(999 + i)
      if (exists("pb")) utils::setTxtProgressBar(pb, i)
    }
    
    if (exists("pb")) utils::setTxtProgressBar(pb, n.sim)
    
  } else {
    # Parallel execution
    cat(sprintf("Running %d simulations on %d cores...\n", n.sim, n_cores))
    
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    
    # Export helper functions from global environment
    clusterExport(cl, c("quiet"), envir = .GlobalEnv)
    
    # Export variables from function environment
    clusterExport(cl, c("S", "nA", "A_names", 
                        "BETA", "beta_intercept", "sigma_w_2", "sigma_b_2",
                        "K", "n", "x.init", "x.min", "x.max", "OR", 
                        "baseline_event_rate", "outcome_goal", "cost_list_of_vectors",
                        "test_type", "alpha", "cv_intervention", "rho",
                        "run_single_sim"),
                  envir = environment())
    
    
    clusterExport(cl, "r_files", envir = .GlobalEnv)
    
    clusterEvalQ(cl, {
      library(dplyr)
      library(lme4)
      library(cli)
      invisible(lapply(r_files, function(f) source(f, local = .GlobalEnv)))
    })
    
    
    results_list <- clusterApplyLB(cl, (999 + seq_len(n.sim)), function(seed) {
      tryCatch(
        run_single_sim(seed),
        error = function(e) NULL
      )
    })
    
    
  }
  
  
  n_valid <- function(L) sum(vapply(L, function(r) !is.null(r) && !is.na(r[1]), logical(1)))
  next_seed <- 999 + n.sim
  max_seed  <- 999 + 5 * n.sim      
  
  while (n_valid(results_list) < n.sim && next_seed < max_seed) {
    need  <- n.sim - n_valid(results_list)
    seeds <- (next_seed + 1):min(next_seed + need, max_seed)
    
    extra <- if (n_cores == 1) {
      lapply(seeds, function(s) tryCatch(run_single_sim(s), error = function(e) NULL))
    } else {
      clusterApplyLB(cl, seeds, function(seed) tryCatch(run_single_sim(seed), error = function(e) NULL))
    }
    
    results_list <- c(results_list, extra)
    next_seed    <- next_seed + length(seeds)
    cat(sprintf("  top-up: %d / %d valid\n",
                n_valid(results_list), n.sim, next_seed - 999))
  }
  
  # --- AGGREGATE RESULTS ---
  #results_matrix <- do.call(rbind, results_list)
  
  results_list <- Filter(Negate(is.null), results_list)
  results_matrix <- do.call(rbind, results_list)
  
  valid_results <- !is.na(results_matrix[, 1])
  
  actual_sim_counter <- min(sum(valid_results), n.sim)
  if (actual_sim_counter == 0) {
    stop("All simulations failed. Check your parameters.")
  }
  
  results_matrix <- head(results_matrix[valid_results, , drop = FALSE], n.sim)
  
  cat("Treated-arm outcome rate (mean across sims):\n")
  cat("  Stage 1:", round(mean(results_matrix[, "p1_stage1"]), 3), "\n")
  cat("  Stage 1 median :", round(median(results_matrix[, "p1_stage1"]), 3), "\n")
  if (S > 1) {
    #cat("  Stage 2:", round(mean(results_matrix[, "p1_stage2"]), 3), "\n")
    #cat("  Stage 2 median :", round(median(results_matrix[, "p1_stage2"]), 3), "\n")
    
    for (s in 2:S) {
      cat(sprintf("  Stage %d:", s), round(mean(results_matrix[, paste0("p1_stage", s)]), 3), "\n")
      cat(sprintf("  Stage %d median:", s), round(median(results_matrix[, paste0("p1_stage", s)]), 3), "\n")
    }
    
    p_shrink <- mean(results_matrix[, "shrinkage"] == 1, na.rm = TRUE)
    cat("Shrinkage probability:", round(p_shrink, 3), "\n")
    
    p1_s2_shrink    <- results_matrix[results_matrix[, "shrinkage"] == 1, "p1_stage2"]
    p1_s2_noshrink  <- results_matrix[results_matrix[, "shrinkage"] == 0, "p1_stage2"]
    
    cat("Stage 2 treated outcome mean (shrinkage=1):", round(mean(p1_s2_shrink,   na.rm = TRUE), 3), "\n")
    cat("Stage 2 treated outcome mean (shrinkage=0):", round(mean(p1_s2_noshrink, na.rm = TRUE), 3), "\n")
    cat("Stage 2 treated outcome median (shrinkage=1):", round(median(p1_s2_shrink,   na.rm = TRUE), 3), "\n")
    cat("Stage 2 treated outcome median (shrinkage=0):", round(median(p1_s2_noshrink, na.rm = TRUE), 3), "\n")
    
    cat("est_outcome_goal_s across sims:\n")
    cat("  mean  :", round(mean(results_matrix[, "est_outcome_goal_s"], na.rm = TRUE), 3), "\n")
    cat("  median:", round(median(results_matrix[, "est_outcome_goal_s"], na.rm = TRUE), 3), "\n")
    cat("  NA rate:", round(mean(is.na(results_matrix[, "est_outcome_goal_s"])), 3), "\n")
    
    mean_try_errors <- mean(results_matrix[, "try_errors"], na.rm = TRUE)
    cat("Avg try-errors per sim:", mean_try_errors, "\n")
    
    cat("Avg realized cost per treated individual:\n")
    #cat("  Stage 1:", round(mean(results_matrix[, "cost_pp_stage1"], na.rm = TRUE), 4), "\n")
    #cat("  Stage 2:", round(mean(results_matrix[, "cost_pp_stage2"], na.rm = TRUE), 4), "\n")
    for (s in 1:S) {
      cat(sprintf("  Stage %d:", s), round(mean(results_matrix[, paste0("cost_pp_stage", s)], na.rm = TRUE), 4), "\n")
    }
  
  }
  
  out <- list(
    S = S,
    ret_matrix = results_matrix,
    rho = rho,
    sims_used = actual_sim_counter,
    Joint_DE = mean(results_matrix[, "joint_DE"]),
    Prop_DE  = mean(results_matrix[, "prop_DE"]),
    EVD_t    = mean(results_matrix[, "evd_t"])
  )
  
  return(out)
}






