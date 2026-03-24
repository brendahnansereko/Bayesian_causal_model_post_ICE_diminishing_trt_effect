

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
library(mitools)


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
  data_wide <- data_discont %>%
    dplyr::select(id, groupx, visitn, y_mar, baseline_var, Discontinue,r) %>%
    pivot_wider(names_from = visitn, values_from = y_mar, names_prefix = "Y") %>%
    rename(ID = id, group = groupx, y_bl = baseline_var)
  
  
  #data_wide$r <- as.factor(data_wide$r)
  data_wide$group <- as.factor(data_wide$group)
  # 2. Setup Predictor Matrix
  # We use 'group', 'r', and the 'Previous Y' as predictors.
  y_cols <- grep("^Y", colnames(data_wide), value = TRUE)
  pred.mat <- matrix(0, nrow = ncol(data_wide), ncol = ncol(data_wide))
  rownames(pred.mat) <- colnames(pred.mat) <- colnames(data_wide)
  
  for (i in seq_along(y_cols)) {
    target <- y_cols[i]
    pred.mat[target, "group"] <- 1
    pred.mat[target, "r"] <- 1
    pred.mat[target, "y_bl"] <- 1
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
  
  imp_dis_1 <- mice(data_dis, predictorMatrix = current_pred, method = meth, 
                  m = m, maxit = 5, printFlag = FALSE)
  
  
  
  if (sum(!is.na(data_dis$Y5) & data_dis$group=="Treatment" ) <= 2 ) {
      # number of imputations (keeps your original choice)
    data_wide_2 <- subset(data_wide, select = c(group,Discontinue,y_bl,Y1, Y2, Y3,Y4, Y5))
    

    # Subsets
    placebo_all    <- subset(data_wide_2, group == "Control")
    interv_non_miss <- subset(data_wide_2, group == "Treatment" & !is.na(Y5)) # no missing per your comment
    interv_miss     <- subset(data_wide_2, group == "Treatment" & is.na(Y5)) # targets for Y72 imputation
    placebo_completers_full <- placebo_all[complete.cases(placebo_all), , drop = FALSE]
    
    pred.mat.placebo  <-matrix(c(
      0,0,0,0,0,0,0,0,
      0,0,0,0,0,0,0,0,
      0,0,0,0,0,0,0,0,
      0,0,0,0,0,0,0,0,
      0,1,1,1,0,0,0,0,
      0,1,1,0,1,0,0,0,
      0,1,1,0,0,1,0,0,
      0,1,1,0,0,0,1,0
    ),ncol=8,byrow=TRUE)
    
    
    # run mice only on placebo (MAR)
    imp_placebo <- mice(data = placebo_all, predictorMatrix = pred.mat.placebo, m = m, maxit = 20, printFlag = FALSE,
                        method = "norm")
    
    
    # ---------- Imputation: Active arm for Y72 imputation for intervention discontinuers using placebo completers only ----------
    # df for mice: placebo completers (observed Y5) + intervention discontinuers with missing Y5
    # interv_missing <- interv_disc[is.na(interv_disc$Y5), , drop = FALSE]
    df_mice <- bind_rows(placebo_completers_full, interv_miss)
    
    # methods: only impute dep_col
    methods <- rep("", ncol(df_mice))
    names(methods) <- names(df_mice)
    methods["Y5"] <- "norm"    # or "pmm" if preferred
    
    # predictor matrix: only use pred_col to predict dep_col
    pred.mat.active <- matrix(0, nrow = ncol(df_mice), ncol = ncol(df_mice),
                              dimnames = list(names(df_mice), names(df_mice)))
    pred.mat.active["Y5", "y_bl"] <- 1
    
    # run mice on the reduced dataset
    imp_active <- mice(df_mice, method = methods, predictorMatrix = pred.mat.active, m = m, maxit = 10, printFlag = FALSE)
    
    
    
    # Prepare container for completed datasets
    combined_imputations <- vector("list", m)
    
    for (k in 1:m) {
      
      combined_imputations[[k]] <- rbind(
        complete(imp_placebo, k),
        complete(imp_active,  k)[complete(imp_active,  k)$group == "Treatment", ],
        interv_non_miss
      )
    }
    
    # Analysis & pooling
    #fits <- lapply(combined_imputations, function(d) lm(Y5 ~ group + y_bl, data = d))
    fits <- lapply(combined_imputations, function(d) lm(Y5 ~ group , data = d))
    pooled <- MIcombine(fits)
    mean_impute[j]    <- as.numeric(pooled$coefficients[2])
    mean_impute_se[j] <- sqrt(diag(pooled$variance))[2]
     mean_a[j] <- as.numeric(pooled$coefficients[2]) + as.numeric(pooled$coefficients[1])
      mean_p[j] <- as.numeric(pooled$coefficients[1])

  
  } else {
    
    message("No logged events found - using default mice() result on discontinuers.")
    # combine completed discontinuers + non-discontinuers from imp_dis_try
    completed_list <- lapply(1:m, function(i) bind_rows(complete(imp_dis_1, i), data_non))
    #fits <- lapply(completed_list, function(d) lm(Y5 ~ group + y_bl, data = d))
     fits <- lapply(completed_list, function(d) lm(Y5 ~ group , data = d))

    pooled <- MIcombine(fits)
     
  }
  
  mean_impute[j] <- as.numeric(pooled$coefficients[2])
  mean_impute_se[j] <- sqrt(diag(pooled$variance))[2]
  
  message(paste("Iteration", j, "complete."))

  mean_a[j] <- as.numeric(pooled$coefficients[2]) + as.numeric(pooled$coefficients[1])
  mean_p[j] <- as.numeric(pooled$coefficients[1])

}

res <- data.frame(mean_impute,mean_impute_se, mean_a, mean_p)

# Save results uniquely for each job instance
output_csv <- paste0("results_high_FDA_miss_batch_", batch, ".csv")


write.csv(res, output_csv)
#save(res, file = output_rdata)

#print(paste("Results saved to:", output_csv, "and", output_rdata))