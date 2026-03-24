
# Capture the Slurm array task ID (default to 1 if not provided)
args <- commandArgs(trailingOnly = TRUE)
batch <- ifelse(length(args) > 0, as.numeric(args[1]), 1)

# Set up random seed for reproducibility
library(parallel)
RNGkind("L'Ecuyer-CMRG")
set.seed(69012365)  # Base seed
s <- .Random.seed
for (i in 1:batch) {
s <- nextRNGStream(s)
}
.GlobalEnv$.Random.seed <- s

#Print batch number (for debugging)
print(paste("Running batch:", batch))



setwd("/home/lsh1901704/")
library(rbmi)
library(dplyr)
library(rbmi)
library(rstan)
library(reshape2)
library(purrr)
library(mmrm)
library(MASS)
library(forcats)

iter <- 50

mean_impute_se <- mean_impute  <- 0

for (j in 1:iter) {
  
  # Simulation functions
  simulate_obesity_trial <- function(
    n, 
    prob_post_discontinuation_dropout_C = 0.9, 
    prob_post_discontinuation_dropout_T = 0.75, 
    prob_miss = 0){
    
    #- Simulate a 1:1 randomized obesity trial with n subjects per arm
    #- prob_post_discontinuation_dropout_C/T: probability of drop-out right after the ICE on control and intervention
    #- prob_miss: probability of other missing data
    
    #- Set simulation parameter
    
    # visit schedule
    time <- c(0, seq(4, 24, by = 4), seq(36, 72, by = 12))
    visit <- paste("week", time) 
    
    # mean trajectory (hypothetical)
    muC <- c(0, -1, -2, -2,  -2,  -2,  -3,  -3,  -3,  -3,  -2) 
    muT <- c(0, -3, -6, -8, -10, -12, -14, -16, -18, -19, -20)
    
    # Covariance (heterogeneous ante-dependence)
    sd_cov <- c(0, 2+(time[-1]-4)/68*8)
    rho    <- c(0, rep(0.9, 10))
    n_timepoints <- length(sd_cov)
    Sigma <- matrix(NA, nrow = n_timepoints, ncol = n_timepoints)
    for (i in 1:n_timepoints) {
      for (j in 1:n_timepoints) {
        if (i == j) {
          # The diagonal is the variance (standard deviation squared).
          Sigma[i, j] <- sd_cov[i]^2
        } else {
          # For off-diagonal elements, calculate the correlation.
          # The correlation is the product of the rhos between the two time points.
          
          # Determine the indices for the rhos to be multiplied.
          start_idx <- min(i, j)
          end_idx <- max(i, j) - 1
          
          # Calculate the product of the relevant rhos.
          # `prod()` will return 1 for an empty vector, which is correct for adjacent time points.
          correlation_product <- prod(rho[start_idx:end_idx])
          
          # Calculate the covariance.
          Sigma[i, j] <- sd_cov[i] * sd_cov[j] * correlation_product
        }
      }
    }
    
    # An artificially positive definite version of Sigma 
    Sigma2 <- Sigma
    Sigma2[1,1] <- 1E-6
    
    # Probabilit of treatment discontinuation 
    prob_discontinuation_C <- prob_discontinuation_T <- c(0, rep(0.03, 5), rep(0.07, 4))
    or_outcome_discontinuation <- exp(log(1.5)/10)
    
    # Set simulation parameters of the control group
    pars_c <- set_simul_pars(
      mu = muC,
      sigma = Sigma2,
      n = n,
      prob_ice1 = prob_discontinuation_C,
      or_outcome_ice1 = or_outcome_discontinuation,
      prob_post_ice1_dropout = prob_post_discontinuation_dropout_C,
      prob_miss = prob_miss
    )
    
    # Set simulation parameters of the intervention group
    pars_t <- set_simul_pars(
      mu = muT,
      sigma = Sigma2,
      n = n,
      prob_ice1 = prob_discontinuation_T,
      or_outcome_ice1 = or_outcome_discontinuation,
      prob_post_ice1_dropout = prob_post_discontinuation_dropout_T,
      prob_miss = prob_miss
    )
    
    # simulate data on control and intervention separately and join them together
    # (because rbmi::simulate_data does not pass on the strategy for simulation of the control arm)
    data_c <- rbmi:::generate_data_single(pars_c,strategy_obesity,pars_c)
    data_t <- rbmi:::generate_data_single(pars_t,strategy_obesity,pars_c)
    data <- rbind(data_c, data_t)
    n_visits <- length(pars_c$mu)
    unique_ids <- paste0("id_", seq.int(pars_c$n + pars_t$n))
    data$id <- factor(rep(unique_ids, each = n_visits), levels = unique_ids)
    data$group <- factor(rep(c(rep("Control", pars_c$n), rep("Intervention", 
                                                             pars_t$n)), each = n_visits), levels = c("Control", "Intervention"))
    
    data$visit <- rep(factor(visit, levels = visit), pars_c$n + pars_t$n)
    data$time <- rep(time, pars_c$n + pars_t$n)
    
    data$outcome[data$time==0] <- 0 # re-set to exact 0 (simulated version differs slightly from 0 due to Sigma2)
    data$outcome_noICE[data$time==0] <- 0 
    
    # Simulate weight
    data$weight_bl <- rep(exp(rnorm(pars_c$n + pars_t$n, mean=4.63, sd = 0.21)), each = n_visits)
    data$weight <- data$weight_bl*(data$outcome/100+1)
    
    data <- data %>% 
      rename(weight_pchange = outcome, weight_pchange_noICE = outcome_noICE) %>%
      dplyr::select(id, group, visit, time, weight_bl, weight_pchange_noICE, ind_ice1, dropout_ice1, weight, weight_pchange)
    
    return(data)
  }
  
  strategy_obesity <- function(pars_group, pars_ref, index_mar) {
    # "rbmi"-style definition of an imputation strategy the ICE treatment discontinuation (adapted from rbmi::strategy_CIR)
    if (all(index_mar)) {
      return(pars_group)
    } else if (all(!index_mar)) {
      return(pars_ref)
    }
    
    if (identical(pars_group, pars_ref)){ 
      # Strategy for control group
      mu <- pars_group$mu
      mu[!index_mar] <-0
    } else {
      # Strategy for intervention group
      visit <- c(0, 4, 8, 12, 16, 20, 24, 36, 48, 60, 72)/4
      effect_retained <- 0.4
      effect_retained_time <- 48/4
      k1 <- exp(log(effect_retained)/effect_retained_time) 
      k0 <- 1
      last_mar <- which(!index_mar)[1] - 1
      
      mu <- pars_group$mu
      last_mar <- which(!index_mar)[1] - 1
      increments_from_last_mar_ref <- pars_ref$mu[!index_mar] - pars_ref$mu[last_mar]
      
      # mu[!index_mar] <- pars_ref$mu[!index_mar] + (pars_group$mu[last_mar]-pars_ref$mu[last_mar])*k0*k1^(visit[!index_mar]-visit[last_mar])
      mu[!index_mar] <- (pars_group$mu[last_mar]-pars_ref$mu[last_mar])*k0*k1^(visit[!index_mar]-visit[last_mar])

    } 
    
    sigma <- rbmi:::compute_sigma(
      sigma_group = pars_group$sigma,
      sigma_ref = pars_ref$sigma,
      index_mar = index_mar
    )
    
    pars <- list(
      mu = mu,
      sigma = sigma
    )
    
    return(pars)
  }
  
  
  data <- simulate_obesity_trial(100)
  
  
  # Compute endpoint of interest: change from baseline
  data <- data %>%
    filter(time != "0" ) %>%
    mutate(across(where(is.factor), fct_drop))
  
  data %>%
    group_by(visit) %>% 
    summarise(
      freq_disc_ctrl = mean(ind_ice1[group == "Control"] == 1),
      freq_dropout_ctrl = mean(dropout_ice1[group == "Control"] == 1),
      freq_disc_interv = mean(ind_ice1[group == "Intervention"] == 1),
      freq_dropout_interv = mean(dropout_ice1[group == "Intervention"] == 1)
    )
  
  
  # Define key variables for the imputation and analysis models
  vars <- set_vars(
    subjid     = "id",
    visit      = "visit",
    outcome    = "weight_pchange",
    group      = "group",
    covariates = character(0)
  )
  
  vars_an <- vars
  #vars_an$covariates <- "outcome_bl"
  
  # Define imputation method
  method <- method_condmean(type = "jackknife", covariance = "ar1")
  
  # draw_obj <- rbmi::draws(
  #   data = data,
  #   data_ice = NULL,
  #   vars = vars,
  #   method = method,
  #   quiet = TRUE
  # )
  # 
  # impute_obj <- impute(
  #   draw_obj
  # )
  # 
  # ana_obj <- analyse(
  #   impute_obj,
  #   vars = vars_an
  # )
  # 
  # pool_obj_basicMAR <- pool(ana_obj)
  # pool_obj_basicMAR
  # 
  
  
  
  #derive variable "time_since_ice1" (time since ICE in months)
  data <- data %>%
    group_by(id) %>%
    mutate(
      # find the first visit where ind_ice1 == 1
      first_ice_time = if (any(ind_ice1 == 1)) min(time[ind_ice1 == 1]) else NA_real_,
      
      # find the last visit time where ind_ice1 == 0 *before* that first ICE
      last_noICE_before_ICE = case_when(
        any(ind_ice1 == 1) ~ max(time[ind_ice1 == 0 & time < first_ice_time]),
        TRUE               ~ max(time[ind_ice1 == 0])  # never had ICE: just last observed on-treatment time
      ),
      
      # time since that last no-ICE visit
      time_since_ice1 = time - last_noICE_before_ICE,
      
      # clamp anything before that to 0
      time_since_ice1 = ifelse(time_since_ice1 < 0, 0, time_since_ice1)
    ) %>%
    ungroup() %>%
    dplyr::select(-first_ice_time, -last_noICE_before_ICE)
  
  data$time_since_ice1 <- data$time_since_ice1/4  
  
  
  # derive variable "time_since_ice1" (time since ICE in months)
  #data <- data %>% 
  # group_by(id) %>% 
  # mutate(time_since_ice1 = cumsum(ind_ice1)*3)
  
  
  
  vars$covariates <- c("group*visit", "time_since_ice1*group")
  
  res_try <- try({
    
    draw_obj <- draws(
      data = data,
      data_ice = NULL,
      vars = vars,
      method = method,
      quiet = TRUE
    )
    
    impute_obj <- impute(draw_obj)
    ana_obj <- analyse(impute_obj, vars = vars_an)
    pool_obj_RD1 <- rbmi::pool(ana_obj)
    
    c(pool_obj_RD1$pars$`trt_week 72`$est,
      pool_obj_RD1$pars$`trt_week 72`$se)
    
  }, silent = TRUE)
  
  if (!inherits(res_try, "try-error")) {
    mean_impute[j]    <- res_try[1]
    mean_impute_se[j] <- res_try[2]
  } else {
 vars$covariates <- c("group*visit")
    
    draw_obj <- draws(
      data = data,
      data_ice = NULL,
      vars = vars,
      method = method,
      quiet = TRUE
    )
    
    impute_obj <- impute(draw_obj)
    ana_obj <- analyse(impute_obj, vars = vars_an)
    pool_obj_RD1 <- rbmi::pool(ana_obj)
    
    mean_impute[j]    <- pool_obj_RD1$pars$`trt_week 72`$est
    mean_impute_se[j] <- pool_obj_RD1$pars$`trt_week 72`$se 
    
  }  
}

res <- data.frame(mean_impute, mean_impute_se)

# Save results uniquely for each job instance
output_csv <- paste0("results_high_RD_marcel_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))