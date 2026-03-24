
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

 #ensure rstan options
options(mc.cores = 4)                 # adjust if needed
rstan_options(auto_write = TRUE)
rstan_options(threads_per_chain = 1)

# make sure R uses the same TMPDIR
#Sys.setenv(TMPDIR = Sys.getenv("TMPDIR", "/mnt/users/b/br/brendah/obesity/tmp"))
# set LANG in R too
#Sys.setenv(LANG = "en_US.UTF-8")


# If this line exists, delete or comment it out:
# rstan_options(cxx = "/opt/ohpc/pub/compiler/gcc/9.4.0/bin/g++")

library(reshape2)

setwd("/home/lsh1901704/")

# Load the pre-generated datasets for this batch
# Assuming the file is named: batch_X_datasets.rds
data_list <- readRDS(paste0("/home/lsh1901704/obesity/datasets/high_0/batch_", batch, "_datasets.rds"))

# Result storage
MAR <- MAR_se <- causal <- causal_se <- k_0 <- k_0_se <- mean_impute_se  <- jackknife_se <- boot_se <- mean_impute <- jackknife_se <- mean_a <- mean_p <-  numeric(length(data_list))

mean_a_boot <- mean_p_boot <-  numeric(length(data_list))


iter <- length(data_list)

for (j in 1:iter) {
  
  sim_data <- data_list[[j]]

sim_data2 <- sim_data %>%
  # 1) drop the string visit label
  dplyr::select(-visit) %>%
  group_by(id) %>%
  # 2) new variables
  mutate(
    # last time point with ind_ice1 == 0 (per id)
    r = {
      idx0 <- which(ind_ice1 == 0)
      if (length(idx0) > 0) max(time[idx0]) else NA_real_
    },
    # any discontinuation (any 1 in ind_ice1) per id
    Discontinue = as.integer(any(ind_ice1 == 1, na.rm = TRUE)),
    # any NA in weight_pchange per id
    MCAR_Indicator = as.integer(any(dropout_ice1 == 1, na.rm = TRUE))
  ) %>%
  ungroup() %>%
  # 3) rename variables
  rename(
    visit = time,
    groupx = group,
    y_bl = weight_bl,
    y = weight_pchange
  )

data_wide <- sim_data2 %>%
  dplyr::select(id, groupx, visit, y, y_bl, MCAR_Indicator,r, Discontinue) %>%
  pivot_wider(names_from = visit, values_from = y, names_prefix = "Y") %>%
  rename(ID = id, Arm = groupx)



data <- data_wide

data$Y0 <- data$y_bl

mod <- rstan::stan_model(file = "/home/lsh1901704/stan_obesity_post_ice_II.stan")

N <- nrow(data)

B <- 200  # number of bootstrap samples
theta_boot <- numeric(B)

for (b in 1:B) {
  #  set.seed(1000 + b)  # optional, for reproducibility
  
  boot_indices <- sample(1:N, size = N, replace = TRUE)
  data_boot <- data[boot_indices, ]
  #data_boot <- data
  
  # Recalculate all data-dependent inputs using data_boot
  treatVec <- as.numeric(data_boot$Arm == "Intervention")
  discontVec <- as.numeric(data_boot$Discontinue)
  
  discontInd <- which(data_boot$Discontinue == 1 & data_boot$Arm == "Intervention")
  discontonlyInd <- which(data_boot$Discontinue == 1 & data_boot$MCAR_Indicator != 1 & data_boot$Arm == "Intervention")
  discontonlyInd_c <- which(data_boot$Discontinue == 1 & data_boot$MCAR_Indicator != 1 & data_boot$Arm == "Control")
  missInd <- which(data_boot$MCAR_Indicator == 1 & data_boot$Arm == "Intervention")
  missInd_c <- which(data_boot$MCAR_Indicator == 1 & data_boot$Arm == "Control")
  nondiscontmissInd <- which(data_boot$MCAR_Indicator != 1 & data_boot$Discontinue != 1)
  
  yVec <- as.matrix(data_boot[, c("Y4", "Y8", "Y12", "Y16", "Y20", "Y24", "Y36", "Y48", "Y60", "Y72")])
  yVec[is.na(yVec)] <- 1000
  
  t_indiv <- ifelse((data_boot$Discontinue == 1 & data_boot$Arm == "Intervention") |
                      (data_boot$MCAR_Indicator == 1 & data_boot$Arm == "Control"), 
                    data_boot$r, 72)
  
  week_levels <- c(4, 8, 12, 16, 20, 24, 36, 48, 60, 72)
  t_indiv_2 <- match(t_indiv, week_levels)
  
  r_idx <- match(data_boot$r, week_levels)       # 1..10 or NA
 # r_idx[is.na(r_idx)] <- 10                      # map NA -> final time (72)
  r_idx <- r_idx %% 10                     # 1..9 -> 1..9, 10 -> 0
  
  numMisPerT <- table(factor(r_idx[data_boot$Arm=="Intervention"], levels = 0:9))
  numMisPerC <- table(factor(r_idx[data_boot$Arm=="Control"],       levels = 0:9))
  
  # Reorder to 1..9, then 0 (your Stan order), and coerce to int[]
  ord <- c("1","2","3","4","5","6","7","8","9","0")
  numMisPerT <- as.integer(unname(numMisPerT[ord]))
  numMisPerC <- as.integer(unname(numMisPerC[ord]))
  
  
  #datForStan$discontonly_index <- as.integer(c(discontonlyInd))
  
  
  datForStan <- list(
    K = 10,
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
    priorMiss = rep(1, 10),
    numMissPer0 = as.vector(numMisPerC),
    numMissPer1 = as.vector(numMisPerT),
    t_indiv = t_indiv_2,
    t_grid  = c(4, 8, 12, 16, 20, 24, 36, 48, 60, 72)/4  # NEW
  )
   #  datForStan$k_0 <- 1
  #  datForStan$k_1 <- 1
  
  init_fun <- function() {
    K <- datForStan$K; J <- datForStan$J
    list(
      #beta   = matrix(0, nrow = K, ncol = J),
      L      = diag(K),                 # identity is a valid Cholesky of a corr matrix
      tau    = rep(1, K),                  # positive scales
      alpha0 = rep(-2, K),
      alpha1 = rep(-14, K),
      k_0    = 0.9,                        # strictly inside (0,1)
      k_1    = 0.9,
      propMisPer0 = rep(1/K, K),           # valid simplices
      propMisPer1 = rep(1/K, K)
    )
  
  }
  
  
  fit <- rstan::optimizing(mod,
                           data = datForStan,
                           as_vector = FALSE,
                           init = init_fun)
  
  params <- fit$par
  y_pred <- yVec
  Sigma <- params$Sigma
  #beta <- params$beta
  alpha0 <- params$alpha0
  alpha1 <- params$alpha1
  k_0 <- params$k_0
  k_1 <- params$k_1
  x <- datForStan$x
  W <- datForStan$W
  t_indiv <- datForStan$t_indiv
  #   k_0 <- 1
  #  k_1 <- 1
  
  for (n in 1:nrow(data_boot)) {
    t_n <- t_indiv[n]
    post_n <- 10 - t_n
    x_n <- x[n, , drop = FALSE]
    y_obs <- yVec[n, 1:t_n, drop = FALSE]
    
    y_pred[n, 1:t_n] <- as.vector(y_obs)
    
    post_visits <- (t_n+1):10
    
    if (n %in% missInd && post_n > 0) {
    week_levels <- datForStan$t_grid
      Sigma_11 <- Sigma[1:t_n, 1:t_n, drop = FALSE]
      Sigma_21 <- Sigma[(t_n + 1):10, 1:t_n, drop = FALSE]
      Sigma_12 <- t(Sigma_21)
      Sigma_22 <- Sigma[(t_n + 1):10, (t_n + 1):10, drop = FALSE]
      Sigma_11_inv <- solve(Sigma_11)
      
      mu_obs <- if (W[n] == 1) alpha1[1:t_n] else alpha0[1:t_n]
      # mu_obs <- mu_obs + as.vector(beta[1:t_n, , drop = FALSE] * as.numeric(x_n))
      mu_miss <- if (W[n] == 1) alpha0[(t_n + 1):10] else alpha0[(t_n + 1):10]
      # mu_miss <-  as.vector(beta[(t_n + 1):10, , drop = FALSE] * as.numeric(x_n))
      
      mu_post <- (0 + (as.vector(Sigma_21 %*% Sigma_11_inv %*% (as.vector(y_obs) - mu_obs)))) +
        (k_0*(k_1^((week_levels[post_visits]) - week_levels[t_n]))) * (alpha1[t_n] - alpha0[t_n])
    #  k_0 * (alpha1[t_n] - alpha0[t_n])
      y_pred[n, (t_n + 1):10] <- mu_post
    }
    
    if (n %in% missInd_c && post_n > 0) {
      Sigma_11 <- Sigma[1:t_n, 1:t_n, drop = FALSE]
      Sigma_21 <- Sigma[(t_n + 1):10, 1:t_n, drop = FALSE]
      Sigma_12 <- t(Sigma_21)
      Sigma_22 <- Sigma[(t_n + 1):10, (t_n + 1):10, drop = FALSE]
      Sigma_11_inv <- solve(Sigma_11)
      
      mu_obs <- if (W[n] == 1) alpha1[1:t_n] else alpha0[1:t_n]
     # mu_obs <- mu_obs + as.vector(beta[1:t_n, , drop = FALSE] * as.numeric(x_n))
      mu_miss <- if (W[n] == 1) alpha1[(t_n + 1):10] else alpha0[(t_n + 1):10]
     # mu_miss <- mu_miss + as.vector(beta[(t_n + 1):10, , drop = FALSE] * as.numeric(x_n))
      
      mu_post <- 0 + as.vector(Sigma_21 %*% Sigma_11_inv %*% (as.vector(y_obs) - mu_obs))
      
      y_pred[n, (t_n + 1):10] <- mu_post
    }
  }
  
  y_pred_df <- as.data.frame(y_pred)
  colnames(y_pred_df) <- paste0("y_pred_", 1:10)
  y_pred_df$ID <- seq_len(nrow(data_boot))
  data_boot$ID <- seq_len(nrow(data_boot))
  data_comb <- full_join(data_boot, y_pred_df, by = "ID")
  
  lm_fit <- lm(y_pred_10 ~ as.factor(Arm) , data = data_comb)
   theta_boot[b] <- coef(lm_fit)[2]
    mean_a_boot[b] <- coef(lm_fit)[2] + coef(lm_fit)[1]
    mean_p_boot[b] <- coef(lm_fit)[1]

   # print(paste("Bootstrap Iteration:", b))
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
output_csv <- paste0("results_high_boot_marcel_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))