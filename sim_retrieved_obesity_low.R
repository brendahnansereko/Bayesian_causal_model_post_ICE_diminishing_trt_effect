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
library(tidyverse)

 #ensure rstan options
options(mc.cores = 4)                 # adjust if needed
rstan_options(auto_write = TRUE)
rstan_options(threads_per_chain = 1)

# make sure R uses the same TMPDIR
#Sys.setenv(TMPDIR = Sys.getenv("TMPDIR", "/mnt/users/b/br/brendah/obesity/tmp"))
# set LANG in R too
Sys.setenv(LANG = "en_US.UTF-8")


# If this line exists, delete or comment it out:
# rstan_options(cxx = "/opt/ohpc/pub/compiler/gcc/9.4.0/bin/g++")

library(reshape2)

setwd("/home/lsh1901704/")

# Load the pre-generated datasets for this batch
# Assuming the file is named: batch_X_datasets.rds
data_list <- readRDS(paste0("/home/lsh1901704/obesity/datasets/low_0_null/batch_", batch, "_datasets.rds"))

# Result storage
mean_impute_se <- mean_impute   <- causal <- causal_se <- k_0 <- k_0_se <- k_1 <- k_1_se <- 0
mean_a <- mean_p <- mean_a_2 <- mean_p_2 <-   0


iter <- length(data_list)

for (j in 1:iter) {
  
  sim_data <- data_list[[j]]
  
  data <- sim_data  
  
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
  
  
  data <- data %>%
    mutate(visit = fct_drop(visit))  # Drop unused levels from visitn
  
  #derive variable "time_since_ice1" (time since ICE in months)
  data <- data %>%
    group_by(id) %>%
    mutate(
      # find the first visit where ind_ice1 == 1
      first_offtrt_visit = if (any(ind_ice1 == 1)) min(time[ind_ice1 == 1]) else 72
    ) %>%
    ungroup() 
  
  #expand the data by adding rows with NAs for the visits that patients were missing:
  expandedData <- expand_locf(
    data,
    id = levels(data$id),
    visit = levels(data$visit),
    vars = c("group"),
    group = c("id"),
    order = c("id", "visit")
  )
  
  
  expandedData <- expandedData[expandedData$visit != "0", ]
  # Create another data frame that records, for each patient,
  # the first visit after the  (ICE) occurred and the imputation approach for missing data after
  # the ICE.

  
  
   # Then proceed with the conversion and filtering
  ice_info_jr <- data %>%
    group_by(id) %>%
    filter(ind_ice1 == 1) %>% # select visits with ICEs
    mutate(strategy = ifelse(group == "Intervention", "JR", "MAR")) %>%
    summarise(
      visit = visit[1], # Select first visit affected by the ICE
      strategy = strategy[1]
    )

  
  # Impute and analyse - The following code is for using Stan to fit the Bayesian model:
  draw_obj <- draws(
    data = expandedData,
    data_ice = ice_info_jr,
    vars = set_vars(
      outcome = "weight_pchange",
      visit = "visit",
      subjid = "id",
      group = "group",
      covariates = c("group*visit")),
    method = method_bayes(control=control_bayes(warmup=300,thin=1),
                          n_samples = 5000,
                          same_cov = TRUE
                          #seed = 484381136
    ))
  
  # now thin the draws for the imputation methods
  thinnedDraws <- draw_obj
  # take every 50th draw
  thinnedDraws$samples <- thinnedDraws$samples[seq(50, length(thinnedDraws$samples), by = 50)]
  # now modify method accordingly as if we had thinned in the first place
  thinnedDraws$method$n_samples <- length(thinnedDraws$samples)
  thinnedDraws$method$control$thin <- 50
  class(thinnedDraws$samples) <- c("sample_list", "list")
  
  #____________________________________________________
  #        RBI imputation analysis - JR
  #____________________________________________________
  
  jrImps <- impute(thinnedDraws,
                   references = c("Intervention" = "Control", "Control" = "Control"),
                   update_strategy = ice_info_jr)
  ancovaVars <- set_vars(
    subjid = "id",
    outcome = "weight_pchange",
    visit = "visit",
    group = "group")
  jrMIFits <- analyse(
    imputations = jrImps,
    vars = ancovaVars
  )
  jrMIResults <- pool(jrMIFits)
  jrMIResults
  

  
  mean_impute[j] <-  jrMIResults$pars$`trt_week 72`$est
  
  mean_impute_se[j] <- jrMIResults$pars$`trt_week 72`$se
  
  mean_a[j]    <- jrMIResults$pars$`lsm_alt_week 72`$est
  mean_p[j]    <- jrMIResults$pars$`lsm_ref_week 72`$est

  print(j)
}

#Data sets
res <- as.data.frame( cbind(mean_impute, mean_impute_se, mean_a, mean_p))

write.csv(res, paste0("res_low_JR", batch, ".csv"))


