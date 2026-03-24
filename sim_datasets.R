# --- sim_generator.R ---

# Capture the Slurm array task ID
args <- commandArgs(trailingOnly = TRUE)
batch <- ifelse(length(args) > 0, as.numeric(args[1]), 1)

# Set up random seed for reproducibility (L'Ecuyer-CMRG for parallel streams)
library(parallel)
RNGkind("L'Ecuyer-CMRG")
set.seed(69012365)  # Base seed
s <- .Random.seed
for (i in 1:batch) {
  s <- nextRNGStream(s)
}
.GlobalEnv$.Random.seed <- s


# Output directory
out_dir <- "/home/lsh1901704/obesity/datasets/low_0_null"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)


# Load necessary library
#library(MASS) # For multivariate normal simulation
#library(tidyr)
library(dplyr)
library(rbmi)
library(rstan)

rstan_options(auto_write = TRUE)
rstan_options(cxx = "/opt/ohpc/pub/compiler/gcc/9.4.0/bin/g++")


if (!requireNamespace("reshape2", quietly = TRUE)) {
  install.packages("reshape2", repos = "https://cran.r-project.org")
}

library(reshape2)

setwd("/home/lsh1901704/")


# Parameters
#set.seed(123) # For reproducibility
MAR <- MAR_se <- causal <- causal_se <- k_0 <- k_0_se <- 0

iter <- 50


batch_data_list <- list()

for (j in 1:iter) {
  
  
  # Simulation functions
  simulate_obesity_trial <- function(
    n, 
    prob_post_discontinuation_dropout_C = 0.5, 
    prob_post_discontinuation_dropout_T = 0.4, 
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
    muT <- c(0, -1, -2, -2,  -2,  -2,  -3,  -3,  -3,  -3,  -2)     
    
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
  #############################################################################
  #############################################################################
  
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
      effect_retained_time <- 12
      k0 <-1
      k1 <- exp(log(effect_retained)/effect_retained_time) 
      
      last_mar <- which(!index_mar)[1] - 1
      mu <- pars_group$mu
      last_mar <- which(!index_mar)[1] - 1
      increments_from_last_mar_ref <- pars_ref$mu[!index_mar] - pars_ref$mu[last_mar]
      
      #  mu[!index_mar] <- pars_ref$mu[!index_mar] + (pars_group$mu[last_mar]-pars_ref$mu[last_mar])*k0
      #    mu[!index_mar] <- pars_ref$mu[!index_mar] +  (pars_group$mu[last_mar]-pars_ref$mu[last_mar])*k0*k1^(visit[!index_mar]-visit[last_mar]) 
        mu[!index_mar] <-  (pars_group$mu[last_mar]-pars_ref$mu[last_mar])*k0*k1^(visit[!index_mar]-visit[last_mar]) 
      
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
    
  
  sim_data <- simulate_obesity_trial(500)
  
      
 print(j)

# Store the processed dataset for this iteration
  batch_data_list[[j]] <- sim_data 
  if(j %% 10 == 0) print(paste("Iteration", j, "complete"))
}

# Save all 50 datasets as one batch file
save_path <- file.path(out_dir, paste0("batch_", batch, "_datasets.rds"))
saveRDS(batch_data_list, file = save_path)
print(paste("Batch", batch, "saved to", save_path))
