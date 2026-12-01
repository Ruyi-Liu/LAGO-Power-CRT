get_outcome <- function(
    center_weights_for_outcome_goal,
    all_center_lvl_effects,
    beta,
    int_vector,
    center_cha_coeff_vec,
    center_cha,
    link,
    sigma2_b) {
  if (link == "logit") {
    if (sigma2_b > 0) {
      # marginal: integrate out cluster random effect via GH quadrature
      eta_fixed_per_center <- 
        all_center_lvl_effects +
        sum(beta * int_vector) +
        center_cha_coeff_vec * center_cha +
        ifelse(length(all_center_lvl_effects) > 1, -beta[1], 0)
      
      # center GH integral，then apply center weight
      gh <- statmod::gauss.quad.prob(30, dist = "normal")
      outcome <- sum(
        center_weights_for_outcome_goal *
          sapply(eta_fixed_per_center, function(eta) {
            as.numeric(rje::expit(eta + sqrt(sigma2_b) * gh$nodes) %*% gh$weights)
          })
      )
      
      #cat("sigma2_b:", sigma2_b, "\n")
    } else {
      # conditional (original behavior, sigma2_b = 0)
      outcome <- sum(
        center_weights_for_outcome_goal *
          rje::expit(
            all_center_lvl_effects +
              sum(beta * int_vector) +
              center_cha_coeff_vec * center_cha +
              ifelse(length(all_center_lvl_effects) > 1, -beta[1], 0)
          )
      )
    }
  } else {
    outcome <- sum(
      center_weights_for_outcome_goal *
        (
          all_center_lvl_effects +
            sum(beta * int_vector) +
            center_cha_coeff_vec * center_cha +
            ifelse(length(all_center_lvl_effects) > 1, -beta[1], 0)
        )
    )
  }

  return(outcome)
}
