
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

# Print batch number (for debugging)
print(paste("Running batch:", batch))

# Load necessary library
library(MASS) 
library(tidyr)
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

# Load the pre-generated datasets for this batch
# Assuming the file is named: batch_X_datasets.rds
data_list <- readRDS(paste0("/home/lsh1901704/pioneer/datasets/dim/batch_", batch, "_datasets.rds"))

# Parameters
MAR <- MAR_se <- causal <- causal_se <- k_0 <- k_0_se <- mean_impute_se  <- jackknife_se <- boot_se <- mean_impute <- jackknife_se <- mean_a <- mean_p <-  numeric(length(data_list))

mean_a_boot <- mean_p_boot <-  numeric(length(data_list))


iter <- length(data_list)

for (j in 1:iter) {
  
  # Use the data from the list
  data_discont <- data_list[[j]]  
  
  
  # _______________________________________
  # 2.introduce monotone MCAR
  # _______________________________________
  # Introduce monotone MCAR in 10% of discontinuers in the Treatment group
  discont_treatment_ids <- unique(data_discont$id[data_discont$groupx == "Treatment" & data_discont$Discontinue == 1])
  n_mcar <- ceiling(length(discont_treatment_ids) * 0.289)
  #set.seed(123)  # Reproducible random selection
  mcar_ids <- sample(discont_treatment_ids, n_mcar)
  
  for (i in mcar_ids) {
    person_data <- data_discont[data_discont$id == i, ]
    r_time <- max(person_data$r)
    if (r_time < 5) {  # If r_time == 5, no future visits exist
      mcar_visitn <- (r_time + 1):5
      data_discont$y_mar[data_discont$id == i & data_discont$visitn %in% mcar_visitn] <- NA
    }
  }
  
  
  # Introduce monotone MCAR in 10% of discontinuers in the Control group
  discont_ctrl_ids <- unique(data_discont$id[data_discont$groupx == "Control" & data_discont$Discontinue == 1])
  n_mcar <- ceiling(length(discont_ctrl_ids) * 0.243)
  #set.seed(123)  # Reproducible random selection
  mcar_ctrl_ids <- sample(discont_ctrl_ids, n_mcar)
  
  for (i in mcar_ctrl_ids) {
    person_data <- data_discont[data_discont$id == i, ]
    r_time <- max(person_data$r)
    if (r_time < 5) {  # If r_time == 5, no future visits exist
      mcar_visitn <- (r_time + 1):5
      data_discont$y_mar[data_discont$id == i & data_discont$visitn %in% mcar_visitn] <- NA
    }
  }
  
  
  data_discont <- data_discont[data_discont$visitn > 0, ]
  data_wide <- data_discont %>%
    dplyr::select(id, groupx, visitn, y_mar, baseline_var, Discontinue,r) %>%
    pivot_wider(names_from = visitn, values_from = y_mar, names_prefix = "Y") %>%
    rename(ID = id, Arm = groupx, Y0 = baseline_var)
  
  
  # missingness indicator
  data_wide <- data_wide %>%
    mutate(
      MCAR_Indicator = if_else(is.na(Y1) | is.na(Y2) | is.na(Y3) | is.na(Y4) | is.na(Y5), 1, 0)
    )
  
  data <- data_wide
  
  mod <- rstan::stan_model(file = "/home/lsh1901704/stan_pioneer_delta.stan")
  N <- nrow(data)
  
  B <- 200  # number of bootstrap samples
  theta_boot <- numeric(B)
  
  for (b in 1:B) {
    #  set.seed(1000 + b)  # optional, for reproducibility
    
    boot_indices <- sample(1:N, size = N, replace = TRUE)
    data_boot <- data[boot_indices, ]
    
    # Recalculate all data-dependent inputs using data_boot
    treatVec <- as.numeric(data_boot$Arm == "Treatment")
    discontVec <- as.numeric(data_boot$Discontinue)
    
     discontInd <- which(data_boot$Discontinue == 1 & data_boot$Arm == "Treatment")
    discontonlyInd <- which(data_boot$Discontinue == 1 & data_boot$MCAR_Indicator != 1 & data_boot$Arm == "Treatment")
    discontonlyInd_c <- which(data_boot$Discontinue == 1 & data_boot$MCAR_Indicator != 1 & data_boot$Arm == "Control")
    missInd <- which(data_boot$MCAR_Indicator == 1 & data_boot$Arm == "Treatment")
    missInd_c <- which(data_boot$MCAR_Indicator == 1 & data_boot$Arm == "Control")
    nondiscontmissInd <- which(data_boot$MCAR_Indicator != 1 & data_boot$Discontinue != 1)
    
    
    week_levels <- c( 4, 8, 14, 20, 26)/4
    
    
    yVec <- as.matrix(data_boot[, c("Y1", "Y2", "Y3", "Y4", "Y5")])
    yVec[is.na(yVec)] <- 1000
    
    t_indiv <- ifelse((data_boot$Discontinue == 1 & data_boot$Arm == "Treatment") |
                        (data_boot$Discontinue == 1 & data_boot$Arm == "Control"), 
                      data_boot$r, 5)
    
    numMisPerT <- table(factor(data_boot$r[data_boot$Arm == "Treatment"], levels = 0:4))
    numMisPerC <- table(factor(data_boot$r[data_boot$Arm == "Control"], levels = 0:4))
    numMisPerT <- numMisPerT[c("1", "2", "3", "4", "0")]
    numMisPerC <- numMisPerC[c("1", "2", "3", "4", "0")]
    
    #datForStan$discontonly_index <- as.integer(c(discontonlyInd))
    
    
    datForStan <- list(
      K = 5,
      J = 1,
      N = nrow(data_boot),
      t = 1,
      x = as.matrix(data_boot$Y0),
      y = yVec,
      W = treatVec,
      discont_index = discontInd,
      miss_index = missInd,
      miss_index_c = missInd_c,
      discontonly_index = as.array(discontonlyInd),
      discontonly_index_c = as.array(discontonlyInd_c),
      nondiscontmiss_index = nondiscontmissInd,
      num_discont = length(discontInd),
      num_miss = length(missInd),
      num_miss_c = length(missInd_c),
      num_discontonly = length(discontonlyInd),
      num_discontonly_c = length(discontonlyInd_c),
      num_nondiscontmiss = length(nondiscontmissInd),
      Z = discontVec,
      priorMiss = rep(1, 5),
      numMissPer0 = as.vector(numMisPerC),
      numMissPer1 = as.vector(numMisPerT),
      t_indiv = t_indiv,
      t_grid  = c( 4, 8, 14, 20, 26)/4 # NEW
      
    )
        
    
  #  datForStan$k_0 <- 1
    
    init_fun <- function() {
      K <- datForStan$K; J <- datForStan$J
      list(
        #beta   = matrix(0, nrow = K, ncol = J),
        L      = diag(K),                 # identity is a valid Cholesky of a corr matrix
        tau    = rep(1, K),                  # positive scales
        alpha0 = rep(7, K),
        alpha1 = rep(7, K),
        d_0    = -0.5, 
        d_1    = -0.5,                       # strictly inside (0,1)
        propMisPer0 = rep(1/K, K),           # valid simplices
        propMisPer1 = rep(1/K, K)
      )
    }
      
    fit <- rstan::optimizing(mod,
                             data = datForStan,
                             as_vector = FALSE,
                             init = init_fun
    )
    
  params <- fit$par
    y_pred <- yVec
    Sigma <- params$Sigma
    beta <- params$beta
    alpha0 <- params$alpha0
    alpha1 <- params$alpha1
    d_0 <- params$d_0
    #k_0 <- 1
    d_1 <- params$d_1
    x <- datForStan$x
    W <- datForStan$W
    t_indiv <- datForStan$t_indiv    
  #  k_1x[b] <- params$k_1
  #  k_0x[b] <- params$k_0
    
     for (n in 1:nrow(data_boot)) {
      week_levels <- datForStan$t_grid
      t_n <- t_indiv[n]
      post_n <- 5 - t_n
      x_n <- x[n, , drop = FALSE]
      y_obs <- yVec[n, 1:t_n, drop = FALSE]
      
      y_pred[n, 1:t_n] <- as.vector(y_obs)
      
      post_visits <- (t_n+1):5
      
      if (n %in% missInd && post_n > 0) {
        Sigma_11 <- Sigma[1:t_n, 1:t_n, drop = FALSE]
        Sigma_21 <- Sigma[(t_n + 1):5, 1:t_n, drop = FALSE]
        Sigma_12 <- t(Sigma_21)
        Sigma_22 <- Sigma[(t_n + 1):5, (t_n + 1):5, drop = FALSE]
        Sigma_11_inv <- solve(Sigma_11)
        
        mu_obs <- if (W[n] == 1) alpha1[1:t_n] else alpha0[1:t_n]
       # mu_obs <- mu_obs + as.vector(beta[1:t_n, , drop = FALSE] * as.numeric(x_n))
        mu_miss <- if (W[n] == 1) alpha1[(t_n + 1):5] else alpha0[(t_n + 1):5]
       # mu_miss <- mu_miss + as.vector(beta[(t_n + 1):5, , drop = FALSE] * as.numeric(x_n))
        
        mu_post <- (mu_miss + (as.vector(Sigma_21 %*% Sigma_11_inv %*% (as.vector(y_obs) - mu_obs)))) + d_1
          
        
        y_pred[n, (t_n + 1):5] <- mu_post
      }
      
      if (n %in% missInd_c && post_n > 0) {
        Sigma_11 <- Sigma[1:t_n, 1:t_n, drop = FALSE]
        Sigma_21 <- Sigma[(t_n + 1):5, 1:t_n, drop = FALSE]
        Sigma_12 <- t(Sigma_21)
        Sigma_22 <- Sigma[(t_n + 1):5, (t_n + 1):5, drop = FALSE]
        Sigma_11_inv <- solve(Sigma_11)
        
        mu_obs <- if (W[n] == 1) alpha1[1:t_n] else alpha0[1:t_n]
       # mu_obs <- mu_obs + as.vector(beta[1:t_n, , drop = FALSE] * as.numeric(x_n))
        mu_miss <- if (W[n] == 1) alpha1[(t_n + 1):5] else alpha0[(t_n + 1):5]
       # mu_miss <- mu_miss + as.vector(beta[(t_n + 1):5, , drop = FALSE] * as.numeric(x_n))
        
        mu_post <- mu_miss + as.vector(Sigma_21 %*% Sigma_11_inv %*% (as.vector(y_obs) - mu_obs)) + d_0
        
        y_pred[n, (t_n + 1):5] <- mu_post
      }
    }
    
    y_pred_df <- as.data.frame(y_pred)
    colnames(y_pred_df) <- paste0("y_pred_", 1:5)
    y_pred_df$ID <- seq_len(nrow(data_boot))
    data_boot$ID <- seq_len(nrow(data_boot))
    data_comb <- full_join(data_boot, y_pred_df, by = "ID")
    
    lm_fit <- lm(y_pred_5 ~ as.factor(Arm) , data = data_comb)
    theta_boot[b] <- coef(lm_fit)[2]
    mean_a_boot[b] <- coef(lm_fit)[2] + coef(lm_fit)[1]
    mean_p_boot[b] <- coef(lm_fit)[1]
    
    
    print(paste("Bootstrap Iteration:", b))
  }
theta_hat <- mean(theta_boot)
mean_impute_se[j] <- sd(theta_boot)
mean_impute[j] <- theta_hat
mean_a[j] <- mean(mean_a_boot)
mean_p[j] <- mean(mean_p_boot)

print(j)

}  


res <- data.frame(mean_impute,mean_impute_se, mean_a, mean_p)
# Save results uniquely for each job instance
output_csv <- paste0("results_high_boot1_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))