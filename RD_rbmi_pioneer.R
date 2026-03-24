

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

m <- 100

iter <- length(data_list)

for (j in 1:iter) {
  
  # Use the data from the list
  data_discont <- data_list[[j]]  
    
  
  
  # _______________________________________
  # 2.introduce monotone MCAR
  # _______________________________________
  # Introduce monotone MCAR in 10% of discontinuers in the Treatment group
  discont_treatment_ids <- unique(data_discont$id[data_discont$groupx == "Treatment" & data_discont$Discontinue == 1])
  n_mcar <- ceiling(length(discont_treatment_ids) * 0.913)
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
  n_mcar <- ceiling(length(discont_ctrl_ids) * 0.861)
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
  
  data <- subset(data_discont, select = c("id","visit","group","y_bl","y_mar","ontrt","Discontinue"))
  
  data$visit <- droplevels(data$visit)
  
  
  data$offtrt <- ifelse(data$ontrt == 1, 0, 1)
  
  # derive variable "time_since_ice1" (time since ICE in months)
  data <- data %>% 
    group_by(id) %>% 
    mutate(time_since_ice1 = cumsum(offtrt)*3)
  
  
  
  # Define key variables for the imputation and analysis models
  # Define key variables for the imputation and analysis models
  vars <- set_vars(
    subjid = "id",
    visit = "visit",
    outcome = "y_mar",
    group = "group",
    covariates = c("y_bl*visit", "group*visit")
  )
  
  vars_an <- vars
  vars_an$covariates <- "y_bl"
  
  
  # Define imputation method
  method <- method_condmean(type = "jackknife")
  
  
  vars$covariates <- c("y_bl*visit", "group*visit", "time_since_ice1*group")
  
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
    
       c(pool_obj_RD1$pars$`trt_5`$est,
      pool_obj_RD1$pars$`trt_5`$se,
      pool_obj_RD1$pars$`lsm_ref_5`$est,
      pool_obj_RD1$pars$`lsm_alt_5`$est)
    
  }, silent = TRUE)
  
  if (!inherits(res_try, "try-error")) {
    mean_impute[j]    <- res_try[1]
    mean_impute_se[j] <- res_try[2]
    mean_p[j]    <- res_try[3]
    mean_a[j] <- res_try[4]
 #use a simpler model without ICE 
    } else {
    
    vars$covariates <- c("y_bl*visit", "group*visit", "Discontinue*group")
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
    
    mean_impute[j]    <- pool_obj_RD1$pars$`trt_5`$est
    mean_impute_se[j] <- pool_obj_RD1$pars$`trt_5`$se
    mean_p[j]    <- pool_obj_RD1$pars$`lsm_ref_5`$est
    mean_a[j] <- pool_obj_RD1$pars$`lsm_alt_5`$est
  }
  
}

res <- data.frame(mean_impute, mean_impute_se, mean_a, mean_p)

# Save results uniquely for each job instance
output_csv <- paste0("results_high_RD_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))