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
library(mitools)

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
data_list <- readRDS(paste0("/home/lsh1901704/obesity/datasets/high_0_null/batch_", batch, "_datasets.rds"))

# Result storage
mean_impute_se <- mean_impute   <- causal <- causal_se <- k_0 <- k_0_se <- k_1 <- k_1_se <- mean_impute_2 <- mean_impute_se_2 <- 0
mean_a <- mean_p <- mean_a_2 <- mean_p_2 <-   0

n_samples <- 100
control <- control_bayes(warmup = 1000,  thin = 5, chains=1)

iter <- length(data_list)

for (j in 1:iter) {
  
  sim_data <- data_list[[j]]
  
  # Remove baseline visit corresponding to a weight loss of 0% (required for fitting the models below)
  sim_data <- sim_data %>% 
    filter(visit != "week 0") %>%
    mutate(
      visit = factor(visit, levels = unique(visit))
    )
  
  ## Exploratory functions for fitting MI2-type (fit_MI2) and Wang-type (fit_Wang) RD models as well as jump-to-reference models (fit_JR) 
  ## with the rbmi R package to simulated weight management trial data 
  
  fit_MI2 <- function(
    data = sim_data, cut_off = 5, add_time_from_ice = FALSE, 
    n_samples = 100, control = control_bayes(warmup = 100,  thin = 10, chains=1)){
    
    ##- Fit a MI2-type retrieved drop-out (RD) model using rbmi 
    ##- Prior to model fitting, visits-by-treatment-by-ICE indicator variables are merged until at least cut_off observations inform each regression parameter
    ##- If add_time_from_ice == TRUE, then an additional time_from_ice*group interaction is added to the imputation model (where time_from_ice is a numeric covariate)
    
    # Define possible visit patterns for merging (implicit pattern "6" is omitting ICE indicators altogether)
    pattern_list <- list(
      time_pattern_1 = list(4, 8, 12, 16, 20, 24, 36, 48, 60, 72),
      time_pattern_2 = list(c(4, 8, 12), c(16, 20, 24), 36, 48, 60, 72),
      time_pattern_3 = list(c(4, 8, 12, 16, 20, 24), c(36, 48), c(60, 72)),
      time_pattern_4 = list(c(4, 8, 12, 16, 20, 24, 36), c(48, 60, 72)),
      time_pattern_5 = list(c(4, 8, 12, 16, 20, 24, 36, 48, 60, 72))
    )
    
    id_per_pattern <- function(data, time_pattern) {
      # determine number of subjects with at least one observation with a visit within each time-pattern
      map_dfr(seq_along(time_pattern), function(i) {
        time_vector <- time_pattern[[i]]
        data %>%
          filter(time %in% time_vector) %>%
          summarise(
            n_unique_pat_id = n_distinct(id)
          ) %>%
          mutate(
            Time_Window = paste("Window", i),
            .before = 1
          )
      })
    }
    
    # Create time-varying ICE indicators for the merged visits 
    arms <- c("Control", "Intervention")
    detected_patterns <- c() 
    pattern_names <- names(pattern_list)
    
    for (arm in arms) {
      # Select RD data from current arm
      d_rd_arm <- data %>%
        filter(group == arm, ind_ice1 == 1, !is.na(weight_pchange))
      
      # find the index of the first pattern where all window counts > cut_off
      pattern_index <- map_lgl(pattern_list, function(current_pattern) {
        all(id_per_pattern(d_rd_arm, current_pattern)$n_unique_pat_id > cut_off)
      }) %>% which() %>% first()
      
      # Check if a pattern was found
      if (!is.na(pattern_index)) {
        # Get the actual pattern list
        time_pattern_arm <- pattern_list[[pattern_index]]
        
        # Store the detected pattern number (index) for the current arm
        detected_patterns[arm] <- pattern_index
        
        # Create the indicator covariates
        for (i in 1:length(time_pattern_arm)) {
          window <- time_pattern_arm[[i]]
          col_name <- paste("ind_ice1", tolower(arm), i, sep = "_")
          data[[col_name]] <- with(data, as.numeric((time %in% window) & (ind_ice1 == 1) & (group == arm)))
        }
      } else {
        detected_patterns[arm] <- 6 
      }
    }
    
    # Variables for analysis model 
    vars_analysis <- set_vars(
      subjid = "id",
      visit = "visit",
      outcome = "weight_pchange",
      group = "group",
      covariates = "weight_bl")
    
    # Variables for imputation model
    if (add_time_from_ice == FALSE){
      
      vars_imputation <- set_vars(
        subjid = "id",
        visit = "visit",
        outcome = "weight_pchange",
        group = "group",
        covariates = c("weight_bl*visit", "group*visit", 
                       str_subset(names(data),"^ind_ice1_.*_*$"))
      )
    }
    
    if (add_time_from_ice == TRUE){ 
      
      # Create numeric variable time_from_ice
      data <- data %>%
        group_by(id) %>%
        mutate(
          time_of_ice = if (all(ind_ice1 == 0)) {
            NA_real_
          } else {
            first_event_time <- min(time[ind_ice1 == 1])
            max(time[ind_ice1 == 0 & time < first_event_time], 0) # gives 0 if ind_ice1==1 at first follow-up visit 
          }
        ) %>%
        ungroup() %>%
        mutate(time_from_ice = ifelse(!is.na(time_of_ice), pmax(0, time-time_of_ice), 0))
      
      # add group*time_from_ice to imputation model
      vars_imputation <- set_vars(
        subjid = "id",
        visit = "visit",
        outcome = "weight_pchange",
        group = "group",
        covariates = c("weight_bl*visit", "group*visit", "group*time_from_ice",
                       str_subset(names(data),"^ind_ice1_.*_*$"))
      )
    }
    
    # Fit MI2 type imputation model with merged visits, impute, pool, and analyze 
    method <- method_bayes(
      n_samples = n_samples,   
      same_cov = TRUE,
      control = control)
    
    draw_obj <- tryCatch( # errors occur if fitting MMRM to original dataset fails
      {
        draws(
          data = data,
          data_ice = NULL,
          vars = vars_imputation,
          method = method,
          quiet = TRUE
        )
      },
      error = function(e) {
        return(NA)
      }
    )  
    
    if (!identical(draw_obj, NA)) {
      
      impute_obj <- impute(
        draw_obj
      )
      
      ana_obj <- analyse(
        impute_obj,
        fun = ancova,
        vars = vars_analysis
      )
      
      pool_obj_MI2 <- pool(ana_obj)
      
      result <- list("detected_patterns" = detected_patterns, "result" = pool_obj_MI2)
      
    } else { # draws failed (due to issues with fitting the initial MMRM)
      
      result <- list("detected_patterns" = detected_patterns, "result" = NA)
      
    }
    
    result
  }
  
result_MI2 <- fit_MI2(
    data = sim_data, cut_off = 5, add_time_from_ice = FALSE, 
    n_samples = n_samples, control =  control)


result_MI2_ext <- fit_MI2(
  data = sim_data, cut_off = 5, add_time_from_ice = TRUE, 
  n_samples = n_samples, control =  control)

mean_impute[j]    <- result_MI2$result$pars$`trt_week 72`$est
mean_impute_se[j] <- result_MI2$result$pars$`trt_week 72`$se 
mean_a[j]    <- result_MI2$result$pars$`lsm_alt_week 72`$est
mean_p[j]    <- result_MI2$result$pars$`lsm_ref_week 72`$est


mean_impute_2[j]    <- result_MI2_ext$result$pars$`trt_week 72`$est
mean_impute_se_2[j] <- result_MI2_ext$result$pars$`trt_week 72`$se 
mean_a_2[j]    <- result_MI2_ext$result$pars$`lsm_alt_week 72`$est
mean_p_2[j]    <- result_MI2_ext$result$pars$`lsm_ref_week 72`$est

print(j)

}



res <- data.frame(mean_impute, mean_impute_se, mean_impute_2, mean_impute_se_2, mean_a,mean_p,mean_a_2,mean_p_2)

# Save results uniquely for each job instance
output_csv <- paste0("results_high_RD_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))