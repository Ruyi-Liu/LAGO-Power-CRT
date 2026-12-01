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

save_root <- "/Users/ruyi/Desktop/with_LAGO_with_random_center_effect/Most recent Sep 22 2026/April 27 final with no nonconvergence and with shrinkage/calculate required cluster size"
alloc_dir <- file.path(save_root, "allocation_experiment")
dir.create(alloc_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Experiment settings
# ============================================================

J_fix   <- 24
n_fix   <- 90
J1_grid <- 4:20

#sim_num <- 2000
sim_num <- 10000
n_cores <- 8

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
# Reference: fixed CRT (S = 1), same total sample size
# ============================================================

cat("\n==================== Fixed CRT reference ====================\n")
cat(sprintf("J = %d, n = %d, total sample size = %d\n", J_fix, n_fix, 2*J_fix*n_fix))

ref         <- run_cfg(J_fix, n_fix)
power_fixed <- ref$Prop_DE
rej_fixed   <- ref$ret_matrix[, "prop_DE"]

cat("Fixed CRT power =", round(power_fixed, 4), "\n")

# ============================================================
# Scan the first-stage allocation
# ============================================================

rej_list <- list()
rows     <- list()

for (J1 in J1_grid) {
  
  K_vec <- c(J1, J_fix - J1)
  
  cat("\n==================== lambda =", round(J1/J_fix, 3),
      "| K =", paste(K_vec, collapse = "+"), "====================\n")
  
  res <- run_cfg(K_vec, rep(n_fix, 2))
  rm  <- res$ret_matrix
  
  rej_list[[as.character(J1)]] <- rm[, "prop_DE"]
  
  rows[[as.character(J1)]] <- data.frame(
    J           = J_fix,
    n           = n_fix,
    J1          = J1,
    J2          = J_fix - J1,
    lambda      = J1 / J_fix,
    total_ss    = 2 * J_fix * n_fix,
    power       = res$Prop_DE,
    se_power    = sqrt(res$Prop_DE * (1 - res$Prop_DE) / res$sims_used),
    sims_used   = res$sims_used,
    p1_stage1   = mean(rm[, "p1_stage1"], na.rm = TRUE),
    p1_stage2   = mean(rm[, "p1_stage2"], na.rm = TRUE),
    p_shrink    = mean(rm[, "shrinkage"] == 1, na.rm = TRUE),
    est_goal    = mean(rm[, "est_outcome_goal_s"], na.rm = TRUE),
    power_fixed = power_fixed,
    cv          = cv_cur,
    ICC         = rho,
    n_sim       = sim_num
  )
  
  alloc_df <- do.call(rbind, rows)
  print(alloc_df[, c("lambda", "J1", "J2", "power", "p_shrink", "p1_stage2")],
        row.names = FALSE)
  
  saveRDS(list(rows = rows, rej = rej_list, rej_fixed = rej_fixed,
               power_fixed = power_fixed),
          file.path(alloc_dir,
                    sprintf("alloc_J%d_n%d_cv%s_ICC%s_nsim%d.rds",
                            J_fix, n_fix, cv_cur, rho, sim_num)))
}

# ============================================================
# Save
# ============================================================

alloc_df <- do.call(rbind, rows)

write.xlsx(alloc_df,
           file.path(alloc_dir,
                     sprintf("alloc_J%d_n%d_cv%s_ICC%s_nsim%d.xlsx",
                             J_fix, n_fix, cv_cur, rho, sim_num)),
           rowNames = FALSE)

# ============================================================
# Paired comparison against the best allocation
# ============================================================

best <- names(which.max(sapply(rej_list, mean)))

paired <- do.call(rbind, lapply(names(rej_list), function(k) {
  m <- min(length(rej_list[[k]]), length(rej_list[[best]]))
  d <- rej_list[[k]][seq_len(m)] - rej_list[[best]][seq_len(m)]
  data.frame(J1 = as.numeric(k), lambda = as.numeric(k)/J_fix,
             power = mean(rej_list[[k]]),
             diff_vs_best = mean(d), se_paired = sd(d)/sqrt(m))
}))

cat("\n==================== Summary ====================\n")
cat("Fixed CRT power =", round(power_fixed, 4), "\n")
cat("Best allocation: J1 =", best, " lambda =", round(as.numeric(best)/J_fix, 3), "\n\n")
print(paired, row.names = FALSE)

# ============================================================
# Plot
# ============================================================

plot_alloc <- function(y_by = 0.02) {
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op))
  
  y_rng <- range(c(alloc_df$power, power_fixed, 0.80))
  y_rng <- c(floor(y_rng[1]/y_by)*y_by, ceiling(y_rng[2]/y_by)*y_by)
  
  x_rng <- range(alloc_df$lambda) + c(-0.04, 0.04)
  
  par(mar = c(6, 5, 4, 2) + 0.1)
  
  plot(alloc_df$lambda, alloc_df$power, type = "n",
       xlim = x_rng, ylim = y_rng, axes = FALSE, xlab = "", ylab = "",
       main = sprintf("J = %d, n = %d, ICC = %s, cv = %s", J_fix, n_fix, rho, cv_cur))
  
  abline(h = seq(y_rng[1], y_rng[2], by = y_by), col = "grey93")
  
  abline(h = power_fixed, lty = 2, col = "grey30")
  abline(h = 0.80,        lty = 3, col = "grey55")
  
  lines(alloc_df$lambda, alloc_df$power, type = "b", pch = 19, cex = 1.1)
  
  axis(1, at = alloc_df$lambda, labels = sprintf("%.2f", alloc_df$lambda))
  axis(1, at = alloc_df$lambda, tick = FALSE, line = 1.2,
       labels = sprintf("%d:%d", alloc_df$J1, alloc_df$J2), cex.axis = 0.8)
  
  axis(2, at = seq(y_rng[1], y_rng[2], by = y_by),
       labels = sprintf("%.2f", seq(y_rng[1], y_rng[2], by = y_by)), las = 1)
  box()
  
  mtext(expression(lambda == J^(1) / J), side = 1, line = 4)
  mtext("Empirical power", side = 2, line = 3.5)
  
  legend("bottomright",
         legend = c("Two-stage LAGO", "Fixed CRT", "Power = 0.80"),
         lty = c(1, 2, 3), pch = c(19, NA, NA),
         col = c("black", "grey30", "grey55"), bty = "n", cex = 0.9)
}

plot_stem <- sprintf("alloc_plot_J%d_n%d_cv%s_ICC%s_nsim%d",
                     J_fix, n_fix, cv_cur, rho, sim_num)

png(file.path(alloc_dir, paste0(plot_stem, ".png")), width = 2100, height = 1500, res = 300)
plot_alloc()
dev.off()

plot_alloc()

cat("Plot saved to:", file.path(alloc_dir, paste0(plot_stem, ".png")), "\n")