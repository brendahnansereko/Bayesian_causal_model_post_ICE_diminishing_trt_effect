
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
library(mice)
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
MAR <- MAR_se <- causal <- causal_se <- k_0 <- k_0_se <- mean_impute_se  <- jackknife_se <- boot_se <- mean_impute <- jackknife_se <- mean_a <- mean_p <-  numeric(length(data_list))

iter <- length(data_list)

for (j in 1:iter) {
  
  sim_data <- data_list[[j]]
    

sim_data2 <- sim_data %>%
  dplyr::select(-visit) %>%
  group_by(id) %>%
  mutate(
    r = { idx0 <- which(ind_ice1 == 0); if (length(idx0) > 0) max(time[idx0]) else NA_real_ },
    Discontinue = as.integer(any(ind_ice1 == 1, na.rm = TRUE)),
    MCAR_Indicator = as.integer(any(dropout_ice1 == 1, na.rm = TRUE))
  ) %>%
  ungroup() %>%
  rename(
    visit = time,
    groupx = group,
    y_bl = weight_bl,
    y = weight_pchange
  )

data_wide <- sim_data2 %>%
  dplyr::select(id, groupx, visit, y, Discontinue, r, y_bl) %>%
  tidyr::pivot_wider(names_from = visit, values_from = y, names_prefix = "Y") %>%
  rename(ID = id, group = groupx) %>%
  dplyr::select(-ID, -Y0)

data_wide$r <- data_wide$r / 4


# user settings
m <- 50
maxit <- 5
baseline_covs <- c("y_bl")   # adjust if you want extra baseline predictors
targets <- NULL              # NULL => all Y* columns

# 2. Setup Predictor Matrix
# We use 'group', 'r', and the 'Previous Y' as predictors.
y_cols <- grep("^Y", colnames(data_wide), value = TRUE)
pred.mat <- matrix(0, nrow = ncol(data_wide), ncol = ncol(data_wide))
rownames(pred.mat) <- colnames(pred.mat) <- colnames(data_wide)

for (i in seq_along(y_cols)) {
  target <- y_cols[i]
  pred.mat[target, "group"] <- 1
  pred.mat[target, "r"] <- 1
  if (i > 1) pred.mat[target, y_cols[i-1]] <- 1
}

# 3. Split Data
data_dis <- subset(data_wide, Discontinue == 1)
data_non <- subset(data_wide, Discontinue == 0)

# 4. Clean Predictor Matrix (Remove constant columns in subset)
# This prevents the 'loggedEvents' for constant/collinear variables
varying_cols <- colnames(data_dis)[sapply(data_dis, function(x) length(unique(na.omit(x))) > 1)]
current_pred <- pred.mat
current_pred[, !colnames(data_wide) %in% varying_cols] <- 0

# 5. Impute Discontinuers
meth <- setNames(rep("", ncol(data_wide)), colnames(data_wide))
meth[y_cols] <- "norm"



# 1) Try default mice() on discontinuers
message("Running default mice() on discontinuers (norm) ...")
imp_dis_try <- mice(data = data_dis, predictorMatrix = current_pred,
                    method = "norm", m = m, maxit = maxit, printFlag = FALSE)

# check logged events
le <- imp_dis_try[["loggedEvents"]]
#if (!is.null(le) && nrow(le) > 0) {

if (sum(!is.na(data_dis$Y72) & data_dis$group=="Control" ) <= 2) {
  
  message("Logged events detected (switching to placebo-completers fallback).")
  # 2) Placebo-only mice
  # Subsets
  m <- 50  # number of imputations (keeps your original choice)
  
  # Subsets
  placebo_all    <- subset(data_wide, group == "Control")
  interv_non_miss <- subset(data_wide, group == "Intervention" & !is.na(Y72)) # no missing per your comment
  interv_miss     <- subset(data_wide, group == "Intervention" & is.na(Y72)) # targets for Y72 imputation
  placebo_completers_full <- placebo_all[complete.cases(placebo_all), , drop = FALSE]
  
  pred.mat.active  <-matrix(c(
    0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,0,0,0,0,0,0,0,0,0,0,
    0,0,0,1,0,0,0,0,0,0,0,0,0,
    0,0,0,1,1,0,0,0,0,0,0,0,0,
    0,0,0,1,1,1,0,0,0,0,0,0,0,
    0,0,0,1,1,1,1,0,0,0,0,0,0,
    0,0,0,1,1,1,1,1,0,0,0,0,0,
    0,0,0,1,1,1,1,1,1,0,0,0,0,
    0,0,0,1,1,1,1,1,1,1,0,0,0,
    0,0,0,1,1,1,1,1,1,1,1,0,0,
    0,0,0,1,1,1,1,1,1,1,1,1,0
  ),ncol=13,byrow=TRUE)
  
  
  # run mice only on placebo (MAR)
  imp_placebo <- mice(data = placebo_all, predictorMatrix = pred.mat.active, m = m, maxit = 20, printFlag = FALSE)
  
  
  # ---------- Imputation: Active arm for Y72 imputation for intervention discontinuers using placebo completers only ----------
  # df for mice: placebo completers (observed Y5) + intervention discontinuers with missing Y5
  # interv_missing <- interv_disc[is.na(interv_disc$Y5), , drop = FALSE]
  df_mice <- bind_rows(placebo_completers_full, interv_miss)
  
  # methods: only impute dep_col
  methods <- rep("", ncol(df_mice))
  names(methods) <- names(df_mice)
  methods["Y72"] <- "norm"    # or "pmm" if preferred
  
  # predictor matrix: only use pred_col to predict dep_col
  pred.mat.active <- matrix(0, nrow = ncol(df_mice), ncol = ncol(df_mice),
                            dimnames = list(names(df_mice), names(df_mice)))
  pred.mat.active["Y72", "y_bl"] <- 1
  
  # run mice on the reduced dataset
  imp_active <- mice(df_mice, method = methods, predictorMatrix = pred.mat.active, m = m, maxit = 10, printFlag = FALSE)
  
  
  
  # Prepare container for completed datasets
  combined_imputations <- vector("list", m)
  
  for (k in 1:m) {
    
    combined_imputations[[k]] <- rbind(
      complete(imp_placebo, k),
      complete(imp_active,  k)[complete(imp_active,  k)$group == "Intervention", ],
      interv_non_miss
    )
  }
  
  # Analysis & pooling
  fits <- lapply(combined_imputations, function(d) lm(Y72 ~ group, data = d))
  pooled <- MIcombine(fits)
  
  } else {
  message("No logged events found - using default mice() result on discontinuers.")
  # combine completed discontinuers + non-discontinuers from imp_dis_try
  completed_list <- lapply(1:m, function(i) bind_rows(complete(imp_dis_try, i), data_non))
  fits <- lapply(completed_list, function(d) lm(Y72 ~ group, data = d))
  pooled <- MIcombine(fits)
  print(pooled)
  }

mean_impute[j]    <- as.numeric(pooled$coefficients[2])
mean_impute_se[j] <- sqrt(diag(pooled$variance))[2]
  mean_a[j] <- as.numeric(pooled$coefficients[2]) + as.numeric(pooled$coefficients[1])
  mean_p[j] <- as.numeric(pooled$coefficients[1])

}


res <- data.frame(mean_impute,mean_impute_se, mean_a, mean_p)


# Save results uniquely for each job instance
output_csv <- paste0("results_high_FDA_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))