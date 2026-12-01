outcome_model_fitting <- function(
    data,
    input_data_structure = "individual_level",
    outcome_name,
    family_object,
    intervention_components,
    weights,
    center_characteristics,
    additional_covariates,
    cluster_id = "center") {
  
  # Safety: make cluster a factor (recommended for (1|cluster))
  data[[cluster_id]] <- as.factor(data[[cluster_id]])
  
  # Build fixed effects part: x_ij terms only
  fixed_covariates <- c(
    intervention_components,
    if (!is.null(additional_covariates)) additional_covariates,
    if (!is.null(center_characteristics)) center_characteristics
  )
  
  fixed_part <- if (length(fixed_covariates) > 0) {
    paste(fixed_covariates, collapse = " + ")
  } else {
    "1"
  }
  
  # Add ONLY cluster-level random intercept
  rhs <- paste0(fixed_part, " + (1 | ", cluster_id, ")")
  formula <- as.formula(paste(outcome_name, "~", rhs))
  
  # Fit model: binary -> glmer
  model <- tryCatch(
    {
      if (!requireNamespace("lme4", quietly = TRUE)) {
        stop("Package 'lme4' is required. Please run install.packages('lme4').")
      }
      lme4::glmer(
        formula,
        data = data,
        family = family_object,
        weights = weights,
        control = lme4::glmerControl(optimizer = "bobyqa")
      )
    },
    error = function(e) {
      stop(paste("Error occurred during model fitting step:\n", e))
    }
  )
  
  
  # Convergence check for glmer
  conv_msg <- model@optinfo$conv$lme4$messages
  if (!is.null(conv_msg)) {
    stop(paste("Model may not have converged:\n", paste(conv_msg, collapse = "\n")))
  }
  
  
  fe <- lme4::fixef(model)
  
  
  #print(model)
  
  model_glm_like <- list(
    glmer_model = model,
    coefficients = fe,
    coef = fe,
    converged = is.null(model@optinfo$conv$lme4$messages)
  )
  
  class(model_glm_like) <- c("glm_like", class(model_glm_like))
  
  list(model = model_glm_like)
  
}