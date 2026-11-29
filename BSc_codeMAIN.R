# libraries
library(bgms)
library(ggplot2)

# load data 
data <- readRDS("/Users/annalenawag/Documents/BSc_thesis/BSc_git/decoy_data_3.RDS")

# missing: check package in r version

# -----------------------
# 1. Functions
# -----------------------

#' Calculate posterior distribution
#'
#' Given raw cluster allocations as input the function will return posterior 
#' probailities for different cluster counts
#' @param allocations List with one cluster allocations matrix per chain 
#' @return Returns table with posterior probability distribution of the number of 
#' occupied blocks similar to fit$posterior_num_blocks 

calculate_posterior <- function(fit) {
  
  # get cluster allocations from raw MCMC samples
  alloc <- fit$raw_samples$allocations
  
  # stack matrices of different chains -> table where: row = posterior draw, column = varaible
  if (is.list(alloc)) alloc <- do.call(rbind, alloc)
  
  # count occupied clusters 
  occupied <- apply(alloc, 1, function(z) length(unique(z)))
  
  # caclualte probailities
  prob_occupied <- prop.table(
    table(factor(occupied, levels = seq_len(ncol(alloc))))
  )
  
  return(prob_occupied)

}

# -----------------------
# 2. fit BGM models
# -----------------------

# set up the prior grid
grid <- expand.grid(
  lambda = c(3, 4, 5),
  epsilon = c(1, 3, 5)
)

# define starting values
fits <- vector("list", nrow(grid))
names(fits) <- paste0("l", grid$lambda, "_e", grid$epsilon)
n_chains <- 4
n_cores <- 4

# loop through grid values
for (i in seq_len(nrow(grid))) {
  
  # estimate bgm network 
  fits[[i]] <- bgm(
    x = data, 
    variable_type = "ordinal",
    edge_selection = TRUE,
    edge_prior = sbm_prior(
      lambda = grid$lambda[i],
      dirichlet_alpha = grid$epsilon[i]),
    interaction_prior = normal_prior(scale=1), 
    iter = 25000,
    warmup = 5000,
    chains = n_chains,
    cores = n_cores,
    na_action = "listwise",
    seed = 208
  )
  
  # results 
  saveRDS(fits, "sbm_grid_fits.rds")

}

# check convergence 
sapply(fits, function (f) max(sapply(extract_rhat(f), max, na.rm = TRUE))) # all rhat should be below 1.01

# -----------------------
# 3. SUMMARY STATS
# -----------------------

# posterior summaries with MCSE, ESS and R-hat
summaries <- lapply(fits, summary)

# edge results and SBM allocations for every model
results <- lapply(fits, function(f) {
  
  # extract posterior mean matrix
  est <- coef(f)
  
  # retrieve posterior summary
  sbm <- extract_sbm(f)
  
  list(
    pairwise = est$pairwise,
    inclusion_prob = est$indicator,
    log_odd = extract_log_odds(f),
    inclusion_bf = extract_inclusion_bf(f),
    verdicts = verdicts(f, evidence_threshold = 10),
    mean_allocations = sbm$posterior_mean_allocations,
    mode_allocations = sbm_posterior_mode_allocations,
    coclustering = sbm$posterior_mean_coclustering_matrix,
    blocks = sbm$posterior_num_blocks
  )
})

# -----------------------
# 4. OCCUPIED BLOCKS
# -----------------------

# calculate posterior distributions for occupied blocks
occupied <- lapply(fits, calculate_posterior)

# calculate posterior mean and mode for the number of occupied blocks
occupied_summary <- do.call(rbind, lapply(occupied, function(x) {
  
  # turn table into numbers
  prob <- as.numeric(x)
  
  # create block counts
  K <- seq_along(prob)
  
  # calculate posterior mean, mode and probability of mode
  data.frame(mean_K = sum(K * prob), mode_K = which.max, mode_prob = max(prob))
  
}))

# add grid labels (i.e. l4_e2) to summaries
occupied_summary <- cbind(grid, occupied_summary)

# -----------------------
# 5. PLOTTING the results
# -----------------------