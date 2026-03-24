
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


# Load necessary library
library(MASS) # For multivariate normal simulation
library(tidyr)
library(dplyr)
library(rbmi)
library(rstan)
library(cmdstanr)

rstan_options(auto_write = TRUE)
rstan_options(cxx = "/opt/ohpc/pub/compiler/gcc/9.4.0/bin/g++")


if (!requireNamespace("reshape2", quietly = TRUE)) {
  install.packages("reshape2", repos = "https://cran.r-project.org")
}

library(reshape2)

setwd("/home/lsh1901704/")
# Required libraries
library(rbmi)
library(rstan)
library(dplyr)
library(purrr)
library(mmrm)
library(tidyr)
library(MASS)  # For mvrnorm()


# Load the pre-generated datasets for this batch
# Assuming the file is named: batch_X_datasets.rds
data_list <- readRDS(paste0("/home/lsh1901704/obesity/datasets/high/batch_", batch, "_datasets.rds"))

# Result storage
mean_impute_se <- mean_impute   <- causal <- causal_se <- k_0 <- k_0_se <- k_1 <- k_1_se <- mean_a <- mean_p <- 0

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
      MCAR_Indicator = as.integer(any(is.na(weight_pchange)))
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
data$Y0_c <- data$Y0 - mean(data$Y0, na.rm = TRUE)
    
    # Recalculate all data-dependent inputs using data
    treatVec <- as.numeric(data$Arm == "Intervention")
    discontVec <- as.numeric(data$Discontinue)
    
    discontInd <- which(data$Discontinue == 1 & data$Arm == "Intervention")
    discontonlyInd <- which(data$Discontinue == 1 & data$MCAR_Indicator != 1 & data$Arm == "Intervention")
    discontonlyInd_c <- which(data$Discontinue == 1 & data$MCAR_Indicator != 1 & data$Arm == "Control")
    missInd <- which(data$MCAR_Indicator == 1 & data$Arm == "Intervention")
    missInd_c <- which(data$MCAR_Indicator == 1 & data$Arm == "Control")
    nondiscontmissInd <- which(data$MCAR_Indicator != 1 & data$Discontinue != 1)
    
    
    yVec <- as.matrix(data[, c("Y4", "Y8", "Y12", "Y16", "Y20", "Y24", "Y36", "Y48", "Y60", "Y72")])
    yVec[is.na(yVec)] <- 1000
    
    t_indiv <- ifelse((data$Discontinue == 1 & data$Arm == "Intervention") |
                        (data$MCAR_Indicator == 1 & data$Arm == "Control"), 
                      data$r, 72)
    
    week_levels <- c(4, 8, 12, 16, 20, 24, 36, 48, 60, 72)
    t_indiv_2 <- match(t_indiv, week_levels)
    
    
    r_idx  <- match(data$r, week_levels)           # 1..10
    r_idx  <- r_idx %% 10                     # 1..9 -> 1..9, 10 -> 0
    
    numMisPerT <- table(factor(r_idx[data$Arm=="Intervention"], levels = 0:9))
    numMisPerC <- table(factor(r_idx[data$Arm=="Control"],       levels = 0:9))
    
    # Reorder to 1..9, then 0 (your Stan order), and coerce to int[]
    ord <- c("1","2","3","4","5","6","7","8","9","0")
    numMisPerT <- as.integer(unname(numMisPerT[ord]))
    numMisPerC <- as.integer(unname(numMisPerC[ord]))
    #datForStan$discontonly_index <- as.integer(c(discontonlyInd))
    
    
    datForStan <- list(
      K = 10,
      J = 1,
      N = nrow(data),
      t = 1,
      x = as.matrix(data$Y0),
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
     #priorMiss = c(2.6034, 2.1898, 2.0129, 1.7165, 1.4955, 2.8381, 2.3618, 2.1722, 1.9522, 29.6577),
      #priorMiss = rep(1, 10),
      priorMiss = c(2.666, 2.312, 2.114, 1.891, 1.733, 3.698, 3.289, 2.981, 2.799, 76.516),
      numMissPer0 = as.vector(numMisPerC),
      numMissPer1 = as.vector(numMisPerT),
      t_indiv = t_indiv_2,
      t_grid  = c(4, 8, 12, 16, 20, 24, 36, 48, 60, 72)/4 # NEW
    )
        
  #  datForStan$k_0 <- 1.0    # e.g., full retained effect at discontinuation

    init_fun <- function() {
    K <- datForStan$K; J <- datForStan$J
    list(
      #beta   = matrix(0, nrow = K, ncol = J),
      L      = diag(K),                 # identity is a valid Cholesky of a corr matrix
      tau    = rep(1, K),                  # positive scales
      alpha0 = rep(-2, K),
      alpha1 = rep(-14, K),
     # k_0    = 0.9,                        # strictly inside (0,1)
      k_1    = 0.9,
      propMisPer0 = rep(1/K, K),           # valid simplices
      propMisPer1 = rep(1/K, K)
    )
  
  }


    fit <- stan(file = "/home/lsh1901704/stan_obesity.stan", data = datForStan, 
            iter = 1000, chains = 1,
            #control = list(max_treedepth = 15, adapt_delta = 0.99),
            warmup = 300, init = init_fun
           )

    
    matrix_of_draws <- data.frame(as.matrix(fit))
    #lm_fit <- summary(lm(Y5 ~ as.factor(Arm) + Y0, data = data))
    
    
    causal[j] <- mean(matrix_of_draws$causal_J2R)
    causal_se[j] <- sd(matrix_of_draws$causal_J2R)
    k_0[j] <- mean(matrix_of_draws$k_0)
    k_0_se[j] <- sd(matrix_of_draws$k_0)
    k_1[j] <- mean(matrix_of_draws$k_1)
    k_1_se[j] <- sd(matrix_of_draws$k_1)
    mean_a[j] <- mean(matrix_of_draws$causal_J2R) + mean(matrix_of_draws$alpha0.10)
    mean_p[j] <- mean(matrix_of_draws$alpha0.10)

    
    print(j)
  }
  
res <- data.frame(causal, causal_se, k_0, k_0_se, k_1, k_1_se, mean_a, mean_p)


# Save results uniquely for each job instance
output_csv <- paste0("results_high_bayes1_91_marcel2_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))