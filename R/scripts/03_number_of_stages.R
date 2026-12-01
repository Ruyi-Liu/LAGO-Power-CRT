# optimal stage allocation

library(LAGO)
library(openxlsx)

source("/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/Most recent Sep 22 2026/April 27 final with no nonconvergence and with shrinkage/Sep22 parallel-power function (with random center effect) no nonconvergence 2000 with shrinkage.R")

# ============================================================
# Planning parameters (same as the required-sample-size study)
# ============================================================

rho                 <- 0.05
OR                  <- c(1.05, 1.07)
baseline_event_rate <- 0.5
alpha               <- 0.05
outcome_goal        <- 0.7
cv_cur              <- 1

x.min  <- c(0, 0)
x.max  <- c(5, 10)
x.init <- (x.min + x.max) / 2

cost_list_of_vectors <- list(
  c( 0.00000,  1.35787,  0.00000, -0.25767,  0.05726),
  c( 0.00000,  0.6819328913,  0.0000000000, -0.0327479204,  0.0036386578)
)

save_root  <- "/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/Most recent Sep 22 2026/April 27 final with no nonconvergence and with shrinkage/calculate required cluster size"
stages_dir <- file.path(save_root, "stages_experiment")
dir.create(stages_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Experiment settings
# ============================================================
# Equal allocation across stages: K per stage = J_fix / S, so S must divide J_fix.
# S = 1 is the fixed CRT (no re-optimization).

J_fix   <- 24
n_fix   <- 30
S_grid  <- c(1, 2, 3, 4, 6, 8)

#sim_num <- 2000
sim_num <- 10000
n_cores <- 8

stopifnot(all(J_fix %% S_grid == 0))

# ============================================================
# Helper
# ============================================================

run_cfg <- function(K_vec, n_vec) {
  empirical_power_multistage(
    n.sim               = sim_num,
    cv_intervention     = cv_cur,
    rho                 = rho,
    n                   = n_vec,
    K                   = K_vec,
    OR                  = OR,
    baseline_event_rate = baseline_event_rate,
    outcome_goal        = outcome_goal,
    x.min               = x.min,
    x.max               = x.max,
    x.init              = x.init,
    cost_list_of_vectors = cost_list_of_vectors,
    test_type           = "Comparing two proportions with DE correction",
    alpha               = alpha,
    n_cores             = n_cores)
}

# ============================================================
# Scan the number of stages
# ============================================================

rej_list <- list()
rows     <- list()

# Reuse completed configurations from a previous run when the saved results are
# present, so that the figure can be redrawn without repeating the simulation.
# Set to FALSE to force a full re-run.
REUSE_SAVED <- TRUE

res_file <- file.path(stages_dir,
                      sprintf("stages_J%d_n%d_cv%s_ICC%s_nsim%d.rds",
                              J_fix, n_fix, cv_cur, rho, sim_num))

if (REUSE_SAVED && file.exists(res_file)) {
  prev     <- readRDS(res_file)
  rows     <- prev$rows
  rej_list <- prev$rej
  cat("Reusing saved results for S =", paste(names(rows), collapse = ", "), "\n")
}

for (S_cur in S_grid) {
  
  if (!is.null(rows[[as.character(S_cur)]])) {
    cat("SKIP (already done): S =", S_cur, "\n"); next
  }
  
  K_vec <- rep(J_fix / S_cur, S_cur)
  
  cat("\n==================== S =", S_cur,
      "| K =", paste(K_vec, collapse = "+"), "====================\n")
  
  res <- run_cfg(K_vec, rep(n_fix, S_cur))
  rm  <- res$ret_matrix
  
  rej_list[[as.character(S_cur)]] <- rm[, "prop_DE"]
  
  rows[[as.character(S_cur)]] <- data.frame(
    J            = J_fix,
    n            = n_fix,
    S            = S_cur,
    K_per_stage  = J_fix / S_cur,
    total_ss     = 2 * J_fix * n_fix,
    power        = res$Prop_DE,
    se_power     = sqrt(res$Prop_DE * (1 - res$Prop_DE) / res$sims_used),
    sims_used    = res$sims_used,
    p1_stage1    = mean(rm[, "p1_stage1"], na.rm = TRUE),
    p1_last      = mean(rm[, paste0("p1_stage", S_cur)], na.rm = TRUE),
    p_shrink_last = if (S_cur > 1) mean(rm[, "shrinkage"] == 1, na.rm = TRUE) else NA_real_,
    est_goal_last = if (S_cur > 1) mean(rm[, "est_outcome_goal_s"], na.rm = TRUE) else NA_real_,
    cv           = cv_cur,
    ICC          = rho,
    n_sim        = sim_num
  )
  
  stages_df <- do.call(rbind, rows)
  print(stages_df[, c("S", "K_per_stage", "power", "p1_stage1", "p1_last", "p_shrink_last")],
        row.names = FALSE)
  
  saveRDS(list(rows = rows, rej = rej_list), res_file)
}

# ============================================================
# Save
# ============================================================

stages_df <- do.call(rbind, rows)

write.xlsx(stages_df,
           file.path(stages_dir,
                     sprintf("stages_J%d_n%d_cv%s_ICC%s_nsim%d.xlsx",
                             J_fix, n_fix, cv_cur, rho, sim_num)),
           rowNames = FALSE)

# ============================================================
# Paired comparison: every S against the fixed CRT (S = 1)
# ============================================================

paired <- do.call(rbind, lapply(names(rej_list), function(k) {
  m <- min(length(rej_list[[k]]), length(rej_list[["1"]]))
  d <- rej_list[[k]][seq_len(m)] - rej_list[["1"]][seq_len(m)]
  data.frame(S = as.numeric(k),
             power = mean(rej_list[[k]]),
             diff_vs_fixed = mean(d),
             se_paired = sd(d)/sqrt(m))
}))

cat("\n==================== Summary ====================\n")
cat("Fixed CRT power =", round(stages_df$power[stages_df$S == 1], 4), "\n")
cat("Best K =", stages_df$S[which.max(stages_df$power)], "\n\n")
print(paired, row.names = FALSE)

# ============================================================
# Plot
# ============================================================

plot_stages <- function(y_by = 0.02) {
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  
  power_fixed <- stages_df$power[stages_df$S == 1]
  
  y_rng <- range(c(stages_df$power, 0.80))
  y_rng <- c(floor(y_rng[1]/y_by)*y_by, ceiling(y_rng[2]/y_by)*y_by)
  
  xi <- seq_along(stages_df$S)
  
  par(mar = c(6, 5, 2, 2) + 0.1)
  
  plot(xi, stages_df$power, type = "n",
       xlim = range(xi) + c(-0.3, 0.3), ylim = y_rng, axes = FALSE,
       xlab = "", ylab = "", main = "")
  
  abline(h = seq(y_rng[1], y_rng[2], by = y_by), col = "grey93")
  abline(h = power_fixed, lty = 2, col = "grey30")
  abline(h = 0.80,        lty = 3, col = "grey55")
  
  lines(xi, stages_df$power, type = "b", pch = 19, cex = 1.1)
  
  axis(1, at = xi, labels = stages_df$S)
  axis(1, at = xi, tick = FALSE, line = 1.0, cex.axis = 0.65, col.axis = "grey45",
       labels = sprintf("%d/stage", stages_df$K_per_stage))
  axis(2, at = seq(y_rng[1], y_rng[2], by = y_by),
       labels = sprintf("%.2f", seq(y_rng[1], y_rng[2], by = y_by)), las = 1)
  box()
  
  mtext("Number of stages", side = 1, line = 4)
  mtext("Empirical power", side = 2, line = 3.5)
  
  text(max(xi) + 0.3, 0.80,        "80% power", adj = c(1, 1.5), cex = 0.8, col = "grey40")
  text(max(xi) + 0.3, power_fixed, "Fixed CRT", adj = c(1, 1.5), cex = 0.8, col = "grey20")
}

plot_stem <- sprintf("stages_plot_J%d_n%d_cv%s_ICC%s_nsim%d",
                     J_fix, n_fix, cv_cur, rho, sim_num)

png(file.path(stages_dir, paste0(plot_stem, ".png")), width = 2100, height = 1500, res = 300)
plot_stages()
dev.off()

plot_stages()

cat("Plot saved to:", file.path(stages_dir, paste0(plot_stem, ".png")), "\n")