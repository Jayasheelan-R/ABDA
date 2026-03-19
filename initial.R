library(tidyverse)
library(brms)
library(cmdstanr)
library(bayesplot)
library(loo)
library(posterior)

options(brms.backend = "cmdstanr")
set.seed(123)

# folders
dir.create("models", showWarnings = FALSE)
dir.create("trace", showWarnings = FALSE)
dir.create("conditional_effects", showWarnings = FALSE)
dir.create("ppc", showWarnings = FALSE)
dir.create("diagnostics", showWarnings = FALSE)

# load data
data_raw <- read_csv(
  "/Users/jayasheelan/Desktop/hospital_bayes/train_data.csv",
  show_col_types = FALSE
)

parse_stay <- function(x){
  
  x <- trimws(as.character(x))
  
  if(grepl("^More", x, ignore.case = TRUE)){
    return(c(101,150))
  }
  
  m <- stringr::str_match(x,"([0-9]+)-([0-9]+)")
  
  if(any(is.na(m))){
    return(c(NA,NA))
  }
  
  as.numeric(m[2:3])
}

bounds <- t(vapply(data_raw$Stay, parse_stay, numeric(2)))
colnames(bounds) <- c("los_lo","los_hi")

# preprocessing
data <- data_raw %>%
  bind_cols(as.data.frame(bounds)) %>%
  mutate(
    
    los_mid = (los_lo + los_hi)/2,
    
    Stay_ord = factor(Stay, ordered = TRUE),
    
    age = as.numeric(factor(Age, ordered = TRUE)),
    
    severity = as.numeric(factor(`Severity of Illness`, ordered = TRUE)),
    
    admission_type = factor(`Type of Admission`),
    
    hospital = factor(Hospital_code),
    
    unit = factor(Department),
    
    admission_deposit = as.vector(scale(Admission_Deposit))
    
  ) %>%
  filter(!is.na(los_mid), los_mid > 0) %>%
  sample_n(min(n(),40000))

# MODEL FITTING

cat("\n--- Fitting Model 1 ---\n")

m1 <- brm(
  los_mid ~ age + severity + admission_type + admission_deposit,
  data = data,
  family = lognormal(),
  chains = 4,
  iter = 2000,
  cores = 4,
  control = list(adapt_delta = 0.95)
)

saveRDS(m1,"models/m1.rds")


cat("\n--- Fitting Model 2 ---\n")

m2 <- brm(
  los_mid ~ age + severity + admission_type + admission_deposit +
    (1|hospital),
  data = data,
  family = lognormal(),
  chains = 4,
  iter = 2000,
  cores = 4,
  control = list(adapt_delta = 0.96)
)

saveRDS(m2,"models/m2.rds")


cat("\n--- Fitting Model 3 ---\n")

m3 <- brm(
  los_mid ~ age + severity + admission_type + admission_deposit +
    (1|hospital) + (1|unit),
  data = data,
  family = lognormal(),
  chains = 4,
  iter = 2500,
  cores = 4,
  control = list(adapt_delta = 0.98)
)

saveRDS(m3,"models/m3.rds")


cat("\n--- Fitting Model 4 ---\n")

m4 <- brm(
  los_mid ~ age + severity + admission_type + admission_deposit +
    (1|hospital) + (1|unit),
  data = data,
  family = Gamma(link="log"),
  chains = 4,
  iter = 2500,
  cores = 4,
  control = list(adapt_delta = 0.99)
)

saveRDS(m4,"models/m4.rds")


cat("\n--- Fitting Model 5 (Ordinal) ---\n")

m5 <- brm(
  Stay_ord ~ age + severity + admission_type + admission_deposit +
    (1|hospital) + (1|unit),
  data = data,
  family = cumulative("logit"),
  chains = 4,
  iter = 2000,
  cores = 4,
  control = list(adapt_delta = 0.95)
)

saveRDS(m5,"models/m5.rds")

cat("\nAll models finished.\n")


# DIAGNOSTICS + PLOTS

m1 <- readRDS("models/m1.rds")
m2 <- readRDS("models/m2.rds")
m3 <- readRDS("models/m3.rds")
m4 <- readRDS("models/m4.rds")
m5 <- readRDS("models/m5.rds")

save_trace <- function(model,name){
  
  png(paste0("trace/",name,".png"),width=1200,height=800)
  
  print(
    mcmc_trace(
      as_draws_array(model),
      pars = vars(starts_with("b_"))
    )
  )
  
  dev.off()
}


save_conditional <- function(model,name){
  
  ce <- conditional_effects(model)
  
  plots <- plot(ce, plot = FALSE)
  
  for(i in seq_along(plots)){
    
    ggsave(
      paste0("conditional_effects/ce_",name,"_",i,".png"),
      plots[[i]],
      width = 7,
      height = 5
    )
    
  }
}


save_ppc <- function(model,name,ordinal=FALSE){
  
  png(paste0("ppc/ppc_",name,".png"),width=1000,height=700)
  
  if(ordinal){
    print(pp_check(model,type="bars"))
  } else {
    print(pp_check(model))
  }
  
  dev.off()
}

# Trace plots
save_trace(m1,"trace_m1")
save_trace(m2,"trace_m2")
save_trace(m3,"trace_m3")
save_trace(m4,"trace_m4")
save_trace(m5,"trace_m5")

# Conditional effects
save_conditional(m1,"m1")
save_conditional(m2,"m2")
save_conditional(m3,"m3")
save_conditional(m4,"m4")
save_conditional(m5,"m5")

# Posterior predictive checks
save_ppc(m1,"m1")
save_ppc(m2,"m2")
save_ppc(m3,"m3")
save_ppc(m4,"m4")
save_ppc(m5,"m5",TRUE)

# ordinal thresholds
png("ordinal_thresholds.png",width=900,height=600)
plot(m5,pars="^b_")
dev.off()

# random hospital effects
png("random_effects_hospital.png",width=900,height=600)
plot(ranef(m3)$hospital)
dev.off()


# VARIANCE DECOMPOSITION


sink("diagnostics/variance_decomposition.txt")
print(VarCorr(m3))
sink()



# LOO MODEL COMPARISON


cat("\nRunning LOO comparison...\n")

loo1 <- loo(m1)
loo2 <- loo(m2)
loo3 <- loo(m3)
loo4 <- loo(m4)

loo_comp <- loo_compare(loo1,loo2,loo3,loo4)

sink("diagnostics/loo_comparison.txt")
print(loo_comp)
sink()

print(loo_comp)