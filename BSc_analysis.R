# 0. Set up ====================================================================

## 0.1 packages ----------------------------------------------------------------
library(bgms)
library(easybgm)
library(ggplot2)
library(pheatmap)
library(mclust)

## 0.2 choices -----------------------------------------------------------------

run_fits <- TRUE
use_data <- "decoy"

## 0.3 paths -------------------------------------------------------------------

data_file <- c(decoy="decoy_data_3.RDS", real = "real_data.RDS")[[use_data]]
fits_dir <- c(decoy = "fits", real = "fits_real")[[use_data]]

### directories for data output
data_dir <- "data"
output_dir <- "output"
fig_dir  <- "figures"

### create directories if they do not already exist
for (d in c(fits_dir, output_dir, fig_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

## 0.4 data --------------------------------------------------------------------

dat <- readRDS(file.path(data_dir, data_file))
symptoms <- colnames(dat)

# 1. FUNCTIONS =================================================================

## 1.1 own functions -----------------------------------------------------------

#' fit_gridcell
#'
#' Fits one bgm to given prior settings for lambda and epsilon using the easybgm
#' package
#'
#' @param data data frame with the ordinal symptom scores
#' @param lambda grid value for hyperparameter lambda
#' @param eps grid value for hyperparameter epsilon
#' @param beta name of the Beta setting: "Uniform", "Weak" or "Strong"
#'
#' @return one object of class easybgm

fit_gridcell <- function(data, lambda, eps, beta) {

  b <- beta_priors[[as.character(beta)]]

  fit <- easybgm(data = data,
                 type = "ordinal",
                 package = "bgms",
                 interaction_prior = normal_prior(scale = 1),
                 edge_prior = sbm_prior(alpha = b$alpha,
                                        beta = b$beta,
                                        alpha_between = b$alpha_between,
                                        beta_between = b$beta_between,
                                        dirichlet_alpha = eps,
                                        lambda = lambda),
                 iter = 25000,
                 warmup = 5000,
                 chains = 4,
                 save = TRUE,
                 seed = 208,
                 update_method = "adaptive-metropolis"
                 )
  fit
}

#' summarise_numberof
#'
#' Summarises prior and posterior distribution of number of blocks/clusters of one
#' model
#'
#' @param quantity "Blocks" or "Clusters"
#' @param prior prior probability distribution
#' @param post posterior probability distribution
#' @param n_draws number of posterior draws (for bounds)
#'
#' @return dataframe with: prior and posterior mean, posterior mode, prior and
#' posterior probability of 3, bf_10 and bf_3_4. Bounds are NA, unless BF is
#' infinite or 0

summarise_numberof <- function(quantity, prior, post, n_draws = NA) {

  bf_10  <- odds_ratio_bf(1 - post[1], post[1], 1 - prior[1], prior[1], n_draws)
  bf_3_4 <- odds_ratio_bf(post[3], post[4], prior[3], prior[4], n_draws)

  data.frame(quantity     = quantity,
             prior_mean   = sum(seq_along(prior) * prior),
             post_mean    = sum(seq_along(post) * post),
             post_mode    = which.max(post),
             prior_prob_3 = prior[3],
             post_prob_3  = post[3],
             bf_10        = bf_10$bf,
             bf_10_bound  = bf_10$bound,
             bf_3_4       = bf_3_4$bf,
             bf_3_4_bound = bf_3_4$bound
             )
}

#' summarise_model()
#'
#' summarises all clustering results of one model
#'
#' @param m model name
#'
#' @return data frame with two rows (blocks, clusters) that contains: the output
#' of summarise_numberof and the adjusted Rand index vs Hoorelbeke (clusters only)

summarise_model <- function(m) {

  o <- occ[[m]]

  blocks   <- summarise_numberof("Blocks", o$prior_k, o$post_k)
  clusters <- summarise_numberof("Clusters", o$table$prior, o$table$posterior, o$n_draws)

  data.frame(model = m,
             rbind(blocks, clusters),
             ari_hoorelbeke = c(NA, adjustedRandIndex(all_alloc[, m],
                                                      ref_hoorelbeke))
             )
}

#' get_distribution
#'
#' Prior and posterior probability of every number of blocks and clusters
#'
#' @param m model name
#'
#' @return data frame with one row per number (1-17), for blocks and for clusters

get_distribution <- function(m) {

  o      <- occ[[m]]
  number <- o$table$clusters

  rbind(data.frame(model = m,
                   quantity = "Blocks",
                   number = number,
                   prior = o$prior_k[number],
                   posterior = o$post_k[number]),
        data.frame(model = m,
                   quantity = "Clusters",
                   number = number,
                   prior = o$table$prior,
                   posterior = o$table$posterior)
        )
}

#' save_csv
#'
#' Saves a dataframe as csv file without rownames
#'
#' @param df dataframe
#' @param dir folder
#' @param name file name

save_csv <- function(df, dir, name) {
  write.csv(df, file.path(dir, name), row.names = FALSE)
}

## 1.2 source functions from script by supervisor ------------------------------
source("T_functions.R")


# 2. SET UP ====================================================================

## 2.1 Beta prior on edge inclusion --------------------------------------------

beta_priors <- list(
  Uniform = list(alpha = 1, beta = 1,
                 alpha_between = 1, beta_between = 1),
  Weak    = list(alpha = 3, beta = 1,
                 alpha_between = 1, beta_between = 3),
  Strong  = list(alpha = 8, beta = 1,
                 alpha_between = 1, beta_between = 8)
)

default_beta <- "Weak"

### labels for plots
beta_labels <- c(Uniform = "Uniform (1,1) (1,1)",
                 Weak    = "Moderate (3,1) (1,3)",
                 Strong  = "Informative (8,1) (1,8)")

## 2.2 main setting ------------------------------------------------------------

main_lambda <- 2
main_eps    <- 1
main_model  <- paste0("l", main_lambda, "_e", main_eps, "_", default_beta)

## 2.3 sensitivity analysis: lambda x epsilon (9 models) -----------------------

grid <- expand.grid(
  lambda  = c(1, 2, 3, 4),
  epsilon = c(0.33, 1, 3)
)
grid$beta  <- default_beta
grid$model <- paste0("l", grid$lambda, "_e", grid$epsilon, "_", grid$beta)

## 2.4 Beta check at the main setting (2 extra models) -------------------------

beta_grid <- data.frame(lambda  = main_lambda,
                        epsilon = main_eps,
                        beta    = c("Uniform", "Strong"),
                        stringsAsFactors = FALSE)

beta_grid$model <- paste0("l", beta_grid$lambda, "_e", beta_grid$epsilon, "_", beta_grid$beta)
beta_models <- setNames(paste0("l", main_lambda, "_e", main_eps, "_", names(beta_priors)),
                        names(beta_priors))

## 2.5 all settings (11 models) ------------------------------------------------

settings <- rbind(grid, beta_grid)

### beta as factor so characters are correctly ordered
grid$beta     <- factor(grid$beta, levels = names(beta_priors))
settings$beta <- factor(settings$beta, levels = names(beta_priors))


## 2.6 clusters found by Hoorelbeke -------------------------------------------

ref_hoorelbeke <- c(1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 1, 1)

## 2.7 descriptives -----------------------------------------------------------

dat_df     <- as.data.frame(dat)
categories <- sort(unique(unlist(dat_df)))

descriptives <- data.frame(
  symptom   = symptoms,
  mean      = sapply(dat_df, mean, na.rm = TRUE),
  sd        = sapply(dat_df, sd, na.rm = TRUE),
  n_missing = sapply(dat_df, function(x) sum(is.na(x))),
  t(sapply(dat_df, function(x) table(factor(x, levels = categories)))), # n per category
  check.names = FALSE
)

cat("N total:", nrow(dat_df), "| N complete cases:", sum(complete.cases(dat_df)), "\n")
save_csv(descriptives, output_dir, "Descriptives.csv")

# 3. FIT MODELS ================================================================

if (run_fits) {

  for (i in seq_len(nrow(settings))) {

    file_i <- file.path(fits_dir, paste0(settings$model[i], ".rds"))

    fit_i <- fit_gridcell(data   = dat,
                          lambda = settings$lambda[i],
                          eps    = settings$epsilon[i],
                          beta   = settings$beta[i]
    )

    saveRDS(fit_i, file_i)

    rm(fit_i); gc()
  }
}

# 4. LOAD FITS AND CHECK CONVERGENCE ===========================================

## 4.1 load fits ---------------------------------------------------------------

fits <- lapply(settings$model, function(m) {
  readRDS(file.path(fits_dir, paste0(m, ".rds")))
})

names(fits) <- settings$model

bgm_fits <- lapply(fits, function(f) f$packagefit)

## 4.2 convergence -------------------------------------------------------------

### largest rhat per model
max_rhat <- sapply(bgm_fits, function (f) {
  max(sapply(extract_rhat(f), max, na.rm = TRUE))
})

convergence <- data.frame(settings,
                          max_rhat,
                          row.names = NULL)

print(convergence[convergence$max_rhat > 1.01, ])
save_csv(convergence, output_dir, "convergence.csv")

# 5. RESULTS: ALL MODELS =======================================================

## 5.1 occupied blocks ---------------------------------------------------------

occ <- lapply(fits, function(f) {

  capture.output(x <- occupied_cluster_summary(f))
  x

})

## 5.2 allocations -------------------------------------------------------------

all_alloc <- sapply(fits, function(f) as.vector(f$sbm$posterior_mode_allocations))
all_alloc <- apply(all_alloc, 2, function(x) match(x, unique(x))) # renumber clusters

## 5.3 co-clustering -----------------------------------------------------------

coclust <- lapply(fits, function(f) {

  x <- as.matrix(f$sbm$posterior_mean_coclustering_matrix)
  dimnames(x) <- list(symptoms, symptoms)
  x

})

## 5.4 summary: one row for blocks one for clusters per model ------------------

res_all <- merge(settings,
                 do.call(rbind, lapply(settings$model, summarise_model)),
                 by = "model")

## 5.5 prior and posterior distributions ---------------------------------------

dist_all <- merge(settings,
                  do.call(rbind, lapply(settings$model, get_distribution)),
                  by = "model")

## 5.6 main setting ------------------------------------------------------------

### number of clusters
main_clusters <- res_all[res_all$model == main_model & res_all$quantity == "Clusters", ]

main_summary <- data.frame(
  post_mode      = main_clusters$post_mode,      # most likely number of clusters
  post_prob_mode = occ[[main_model]]$table$posterior[main_clusters$post_mode],
  post_prob_3    = main_clusters$post_prob_3,    # probability of three clusters
  bf_10          = main_clusters$bf_10,          # more than one vs one cluster
  bf_10_bound    = main_clusters$bf_10_bound,    # use this if bf_10 is Inf or 0
  ari_hoorelbeke = main_clusters$ari_hoorelbeke  # 1 = same clusters as Hoorelbeke
)

print(main_summary)
save_csv(main_summary, output_dir, "Main_summary.csv")

### symptom allocations
main_alloc <- data.frame(symptom    = symptoms,
                         cluster    = all_alloc[, main_model],
                         hoorelbeke = ref_hoorelbeke)

print(main_alloc)
save_csv(main_alloc, output_dir, "Main_allocations.csv")

### edge-level results: inclusion probabilities, inclusion BFs, estimates
main_edges <- summary(fits[[main_model]])$parameters
save_csv(main_edges, output_dir, "Main_edges.csv")

# 6. OUTPUT: SENSITIVITY ANALYSIS ==============================================

## 6.1 save overall results: all models, blocks vs clusters --------------------

save_csv(res_all, output_dir, "PriorSens_summary.csv")
save_csv(dist_all, output_dir, "PriorSens_PosteriorDist.csv")

## 6.2 node allocations --------------------------------------------------------

sens_alloc <- data.frame(symptom = symptoms,
                         hoorelbeke = ref_hoorelbeke,
                         all_alloc,
                         check.names = FALSE
                         )

save_csv(sens_alloc, output_dir, "PriorSens_allocations.csv")

## 6.3 co-clustering -----------------------------------------------------------

saveRDS(coclust, file.path(output_dir, "PriorSens_coclustering.rds"))

## 6.4 range of the results (9 grid models) -----------------------------------

sens_range <- do.call(rbind, lapply(c("Blocks", "Clusters"), function(q) {

  x <- res_all[res_all$quantity == q & res_all$model %in% grid$model, ]

  data.frame(quantity        = q,
             post_mean_min   = min(x$post_mean),
             post_mean_max   = max(x$post_mean),
             post_mode_min   = min(x$post_mode),
             post_mode_max   = max(x$post_mode),
             n_mode_3        = sum(x$post_mode == 3), # in how many of the 9 models
             post_prob_3_min = min(x$post_prob_3),
             post_prob_3_max = max(x$post_prob_3)
  )
}))

save_csv(sens_range, output_dir, "PriorSens_range.csv")

## 6.5 Beta check at the main setting ------------------------------------------

beta_check <- res_all[res_all$model %in% beta_models & res_all$quantity == "Clusters",
                      c("model", "beta", "post_mean", "post_mode", "post_prob_3",
                        "bf_10", "bf_10_bound", "bf_3_4", "bf_3_4_bound")]
beta_check <- beta_check[order(beta_check$beta), ]

beta_check$ari_default <- sapply(beta_check$model, function(m) {
  adjustedRandIndex(all_alloc[, m], all_alloc[, main_model])
})

print(beta_check)
save_csv(beta_check, output_dir, "BetaCheck_summary.csv")

### individual symptom allocations
beta_alloc <- data.frame(symptom = symptoms, all_alloc[, beta_models], check.names = FALSE)
names(beta_alloc)[-1] <- names(beta_models)

save_csv(beta_alloc, output_dir, "BetaCheck_allocations.csv")


# 7. PLOTS =====================================================================

## 7.0 plot set up -------------------------------------------------------------

### colours
magenta <- "#C4156F"; orange <- "#F08C1E"; turquoise <- "#0E9088"
dark_blue <- "#2340A0"; purple <- "#6A3FC0"; pink <- "#F07AB8"

col_eps     <- c("0.33" = turquoise, "1" = magenta, "3" = dark_blue)
col_beta    <- c(Uniform = turquoise, Weak = magenta, Strong = purple)
col_quant   <- c(Blocks = orange, Clusters = magenta)
col_cluster <- c(magenta, orange, turquoise, dark_blue, pink, "#9F8CF2", purple, "grey70")

theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), legend.position = "bottom"))

### theme for the co-clustering heatmaps
theme_heat <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
                    axis.text.y = element_text(size = 6),
                    panel.grid  = element_blank())

### shows a ggplot and saves it as pdf
save_fig <- function(plot, dir, name, width = 7, height = 5) {
  print(plot)
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width, height = height)
}

### co-clustering matrices in long format for ggplot; diagonal left out
cocl_to_long <- function(models) {
  do.call(rbind, lapply(models, function(m) {
    x <- coclust[[m]]
    diag(x) <- NA
    d <- setNames(as.data.frame(as.table(x)), c("symptom_1", "symptom_2", "prob"))
    d$symptom_1 <- factor(d$symptom_1, levels = rev(symptoms))
    data.frame(model = m, d)
  }))
}

### results of the 9 grid models (epsilon as factor for the colours)
res_grid     <- transform(res_all[res_all$model %in% grid$model, ], epsilon = factor(epsilon))
res_clusters <- res_grid[res_grid$quantity == "Clusters", ]

### distributions
max_number <- 10 # largest number on the x-axis; increase if bars are missing
dist_plot  <- dist_all[dist_all$number <= max_number, ]
dist_grid  <- dist_plot[dist_plot$model %in% grid$model, ]

## 7.1 MAIN SETTING ------------------------------------------------------------

## fig1: main setting, co-clustering probabilities
### symptoms are sorted by cluster

main_cocl <- coclust[[main_model]]
diag(main_cocl) <- NA # a symptom always clusters with itself
main_order <- order(main_alloc$cluster)

pheatmap(
  main_cocl[main_order, main_order],
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  color           = colorRampPalette(c("white", magenta))(100),
  breaks          = seq(0, 1, length.out = 101),
  na_col          = "grey90",
  display_numbers = TRUE,
  number_color    = "black",
  filename        = file.path(fig_dir, "fig1_main_coclustering.pdf"),
  width = 8, height = 7.5
)

## fig2 and fig3: main setting, edge evidence and network (easybgm plots)

pdf(file.path(fig_dir, "fig2_main_edgeevidence.pdf"), width = 7, height = 7)
plot_edgeevidence(fits[[main_model]], evidence_thresh = 10)
dev.off()

pdf(file.path(fig_dir, "fig3_main_network.pdf"), width = 7, height = 7)
plot_network(fits[[main_model]])
dev.off()

## 7.1 MAIN: sensitivity of the number of clusters -----------------------------

## fig4: posterior mean number of clusters

fig4 <- ggplot(res_clusters, aes(x = lambda, colour = epsilon, group = epsilon)) +
  geom_line(aes(y = prior_mean), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = post_mean), linewidth = 0.8) +
  geom_point(aes(y = post_mean, shape = epsilon), size = 2.5) +
  scale_x_continuous(breaks = unique(grid$lambda)) +
  scale_colour_manual(values = col_eps) +
  labs(x = expression(lambda), y = "Mean number of clusters",
       colour = expression(epsilon), shape = expression(epsilon),
       caption = "Solid lines: posterior mean. Dashed lines: prior mean.")

save_fig(fig1, fig_dir, "fig4_clusters_mean", width = 6, height = 4.5)

## fig5: posterior distribution of the number of clusters

fig5 <- ggplot(dist_grid[dist_grid$quantity == "Clusters", ], aes(x = number)) +
  geom_col(aes(y = posterior), fill = magenta, width = 0.7) +
  geom_line(aes(y = prior), linetype = "dashed", colour = "grey40") +
  facet_grid(lambda ~ epsilon,
             labeller = label_bquote(rows = lambda == .(lambda),
                                     cols = epsilon == .(epsilon))) +
  scale_x_continuous(breaks = seq(1, max_number, by = 2)) +
  labs(x = "Number of clusters", y = "Probability",
       caption = "Bars: posterior. Dashed lines: prior.")

save_fig(fig5, fig_dir, "fig5_clusters_distribution", width = 8, height = 6.5)

## 7.2 MAIN: sensitivity of the symptom groupings ------------------------------

## fig6: cluster allocation of individual symptoms across models

alloc_long <- data.frame(symptom = rep(symptoms, times = nrow(grid)),
                         model   = rep(grid$model, each = length(symptoms)),
                         cluster = factor(as.vector(all_alloc[, grid$model])))
alloc_long <- merge(alloc_long, grid, by = "model")
alloc_long$symptom <- factor(alloc_long$symptom, levels = rev(symptoms)) # questionnaire order

fig6 <- ggplot(alloc_long, aes(x = factor(epsilon), y = symptom, fill = cluster)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = cluster), size = 3) +
  facet_grid(~ lambda, labeller = label_bquote(cols = lambda == .(lambda))) +
  scale_fill_manual(values = col_cluster) +
  labs(x = expression(epsilon), y = NULL, fill = "Cluster",
       caption = "Cluster numbers are arbitrary: compare which symptoms share a colour within a column.")

save_fig(fig6, fig_dir, "fig6_allocations", width = 8, height = 6)

## fig7: co-clustering probabilities of the 9 models

cocl_grid <- merge(cocl_to_long(grid$model), grid, by = "model")

fig7 <- ggplot(cocl_grid, aes(x = symptom_2, y = symptom_1, fill = prob)) +
  geom_tile() +
  facet_grid(lambda ~ epsilon,
             labeller = label_bquote(rows = lambda == .(lambda),
                                     cols = epsilon == .(epsilon))) +
  scale_fill_gradient(low = "white", high = magenta, limits = c(0, 1),
                      na.value = "grey90") +
  coord_equal() +
  labs(x = NULL, y = NULL, fill = "Probability of\nsharing a cluster") +
  theme_heat

save_fig(fig7, fig_dir, "fig7_coclustering", width = 10, height = 10.5)

## 7.3 EXPLORATORY: blocks vs clusters -----------------------------------------

## fig8: posterior mean number of blocks and clusters

fig8<- ggplot(res_grid, aes(x = lambda, colour = quantity)) +
  geom_line(aes(y = prior_mean), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = post_mean), linewidth = 0.8) +
  geom_point(aes(y = post_mean, shape = quantity), size = 2.5) +
  facet_wrap(~ epsilon, labeller = label_bquote(epsilon == .(epsilon))) +
  scale_x_continuous(breaks = unique(grid$lambda)) +
  scale_colour_manual(values = col_quant) +
  labs(x = expression(lambda), y = "Mean number", colour = NULL, shape = NULL,
       caption = "Solid lines: posterior mean. Dashed lines: prior mean.")

save_fig(fig8, fig_dir, "fig8_blocks_vs_clusters", width = 8, height = 4)

## fig9: mean number of empty blocks (= mean blocks - mean clusters)

gap_cols <- c("model", "lambda", "epsilon", "prior_mean", "post_mean")

gap_data <- merge(res_grid[res_grid$quantity == "Blocks", gap_cols],
                  res_grid[res_grid$quantity == "Clusters", gap_cols],
                  by = c("model", "lambda", "epsilon"),
                  suffixes = c("_blocks", "_clusters"))

gap_data$prior_gap <- gap_data$prior_mean_blocks - gap_data$prior_mean_clusters
gap_data$post_gap  <- gap_data$post_mean_blocks - gap_data$post_mean_clusters

fig9 <- ggplot(gap_data, aes(x = lambda, colour = epsilon, group = epsilon)) +
  geom_line(aes(y = prior_gap), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = post_gap), linewidth = 0.8) +
  geom_point(aes(y = post_gap, shape = epsilon), size = 2.5) +
  scale_x_continuous(breaks = unique(grid$lambda)) +
  scale_colour_manual(values = col_eps) +
  labs(x = expression(lambda), y = "Mean number of empty blocks",
       colour = expression(epsilon), shape = expression(epsilon),
       caption = "Solid lines: posterior. Dashed lines: prior.")

save_fig(fig9, fig_dir, "fig9_empty_blocks", width = 6, height = 4.5)

## 7.4 BETA CHECK at the main setting ------------------------------------------
### lambda = 2, epsilon = 1; Uniform vs Weak (default) vs Strong

## figB1: distribution of the number of blocks and clusters
### the prior does not depend on Beta, so one dashed line per panel

beta_dist <- dist_plot[dist_plot$model %in% beta_models, ]

figB1 <- ggplot(beta_dist, aes(x = number)) +
  geom_col(aes(y = posterior, fill = beta), position = position_dodge(width = 0.8),
           width = 0.7) +
  geom_line(data = beta_dist[beta_dist$beta == default_beta, ],
            aes(y = prior), linetype = "dashed", colour = "grey40") +
  facet_wrap(~ quantity) +
  scale_x_continuous(breaks = seq(1, max_number, by = 2)) +
  scale_fill_manual(values = col_beta, labels = beta_labels) +
  labs(x = "Number", y = "Probability", fill = "Beta prior",
       caption = "Bars: posterior. Dashed lines: prior.")

save_fig(figB1, fig_dir, "figB1_distribution", width = 8, height = 4)

## figB2: cluster allocation of the symptoms per Beta setting

beta_alloc_long <- data.frame(
  symptom = factor(rep(symptoms, times = length(beta_models)), levels = rev(symptoms)),
  beta    = factor(rep(names(beta_models), each = length(symptoms)),
                   levels = names(beta_priors)),
  cluster = factor(as.vector(all_alloc[, beta_models]))
)

figB2 <- ggplot(beta_alloc_long, aes(x = beta, y = symptom, fill = cluster)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = cluster), size = 3) +
  scale_x_discrete(labels = beta_labels) +
  scale_fill_manual(values = col_cluster) +
  labs(x = "Beta prior", y = NULL, fill = "Cluster",
       caption = "Cluster numbers are arbitrary: compare which symptoms share a colour within a column.")

save_fig(figB2, fig_dir, "figB2_allocations", width = 5.5, height = 6)

## figB3: co-clustering probabilities per Beta setting
cocl_beta <- merge(cocl_to_long(beta_models), settings, by = "model")

figB3 <- ggplot(cocl_beta, aes(x = symptom_2, y = symptom_1, fill = prob)) +
  geom_tile() +
  facet_wrap(~ beta, labeller = as_labeller(beta_labels)) +
  scale_fill_gradient(low = "white", high = magenta, limits = c(0, 1),
                      na.value = "grey90") +
  coord_equal() +
  labs(x = NULL, y = NULL, fill = "Probability of\nsharing a cluster") +
  theme_heat

save_fig(figB3, fig_dir, "figB3_coclustering", width = 12, height = 5.5)

## 7.5 APPENDIX ----------------------------------------------------------------

## figA1: convergence (all 11 models)

conv_data <- convergence
conv_data$model <- factor(conv_data$model, levels = rev(settings$model))

figA1 <- ggplot(conv_data, aes(x = max_rhat, y = model)) +
  geom_vline(xintercept = 1.01, linetype = "dashed", colour = orange) +
  geom_point(size = 2.5, colour = magenta) +
  labs(x = "Largest R-hat", y = NULL, caption = "Dashed line: R-hat = 1.01.")

save_fig(figA1, fig_dir, "figA1_convergence", width = 7, height = 5)

## figA2: posterior mode for number of clusters

figA2 <- ggplot(res_clusters, aes(x = factor(lambda), y = epsilon, fill = post_mode)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_label(aes(label = post_mode), fill = "white", size = 3.5) +
  scale_fill_gradient(low = col_low, high = col_high, guide = "none") +
  coord_equal() +
  labs(x = expression(lambda), y = expression(epsilon),
       caption = "Most probable number of clusters (posterior mode).")

save_fig(figA2, fig_dir, "figA2_posteriormode", width = 5, height = 5)

## figA3: Bayes factors

### figA3a: lines
bf_long <- rbind(
  data.frame(res_grid[, c("lambda", "epsilon", "quantity")], test = "More than 1 vs 1",
             bf = res_grid$bf_10, bound = res_grid$bf_10_bound),
  data.frame(res_grid[, c("lambda", "epsilon", "quantity")], test = "3 vs 4",
             bf = res_grid$bf_3_4, bound = res_grid$bf_3_4_bound)
)
bf_long$test <- factor(bf_long$test, levels = c("More than 1 vs 1", "3 vs 4"))

bf_long$type <- "Estimate"
bf_long$type[is.infinite(bf_long$bf)] <- "Lower bound"
bf_long$type[bf_long$bf %in% 0]       <- "Upper bound"
bf_long$value <- ifelse(bf_long$type == "Estimate", bf_long$bf, bf_long$bound)

figA3a <- ggplot(bf_long, aes(x = lambda, y = value, colour = epsilon)) +
  geom_hline(yintercept = 1, colour = "grey40") +
  geom_hline(yintercept = c(0.1, 10), linetype = "dashed", colour = "grey60") +
  geom_line(aes(group = epsilon), linewidth = 0.6, na.rm = TRUE) +
  geom_point(aes(shape = type), size = 3, na.rm = TRUE) +
  facet_grid(test ~ quantity, scales = "free_y") +
  scale_x_continuous(breaks = unique(grid$lambda)) +
  scale_y_log10() +
  scale_colour_manual(values = col_eps) +
  scale_shape_manual(values = c("Estimate" = 16, "Lower bound" = 2, "Upper bound" = 6)) +
  labs(x = expression(lambda), y = "Bayes factor (log scale)",
       colour = expression(epsilon), shape = NULL,
       caption = "Solid line: BF = 1. Dashed lines: strong evidence (BF > 10 or BF < 0.1).")

save_fig(figA3a, fig_dir, "figA3a_BF_lines", width = 7, height = 6)

### figA3b: heatmap
bf_data <- res_grid

### if the BF is Inf or 0, use the bound
use_bound <- is.infinite(bf_data$bf_10) | bf_data$bf_10 %in% 0
bf_data$value <- ifelse(use_bound, bf_data$bf_10_bound, bf_data$bf_10)

### text in the cells: bounds get > or <
bf_data$label <- as.character(signif(bf_data$value, 2))
bf_data$label[use_bound] <- paste(ifelse(bf_data$bf_10[use_bound] == 0, "<", ">"),
                                  bf_data$label[use_bound])
bf_data$label[is.na(bf_data$value)] <- as.character(bf_data$bf_10[is.na(bf_data$value)])

figA3b <- ggplot(bf_data, aes(x = factor(lambda), y = epsilon, fill = log10(value))) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_label(aes(label = label), fill = "white", size = 3) +
  facet_wrap(~ quantity) +
  scale_fill_gradient2(low = dark_blue, mid = "white", high = magenta, midpoint = 0) +
  coord_equal() +
  labs(x = expression(lambda), y = expression(epsilon), fill = "log10(BF)",
       caption = "Magenta: evidence for more than one. Blue: evidence for one.")

save_fig(figA3b, fig_dir, "figA3b_BF10_heatmap", width = 8, height = 5)

## figA4: agreement between the 9 models (pairwise ARI)

models <- grid$model[order(grid$lambda, grid$epsilon)]

ari_matrix <- sapply(models, function(a) {
  sapply(models, function(b) adjustedRandIndex(all_alloc[, a], all_alloc[, b]))
})

pheatmap(
  ari_matrix,
  cluster_rows    = FALSE,
  cluster_cols    = FALSE,
  color           = colorRampPalette(c("white", magenta))(100),
  breaks          = seq(0, 1, length.out = 101),
  display_numbers = TRUE,
  number_color    = "black",
  filename        = file.path(fig_dir, "figA4_ARI_models.pdf"),
  width = 9, height = 8
)

## figA5: ARI vs Hoorelbeke

figA5 <- ggplot(res_clusters, aes(x = factor(lambda), y = epsilon, fill = ari_hoorelbeke)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_label(aes(label = sprintf("%.2f", ari_hoorelbeke)), fill = "white", size = 3.5) +
  scale_fill_gradient(low = pink, high = magenta, guide = "none") +
  coord_equal() +
  labs(x = expression(lambda), y = expression(epsilon),
       caption = "Adjusted Rand index with the clusters of Hoorelbeke et al.")

save_fig(figA5, fig_dir, "figA5_ARI_hoorelbeke", width = 5, height = 5)

## figA6: distributions of blocks and clusters (9 grid models)

figA6 <- ggplot(dist_grid, aes(x = number, colour = quantity, fill = quantity)) +
  geom_col(aes(y = posterior), position = position_dodge(width = 0.8),
           width = 0.7, colour = NA) +
  geom_line(aes(y = prior), linetype = "dashed", linewidth = 0.5) +
  facet_grid(lambda ~ epsilon,
             labeller = label_bquote(rows = lambda == .(lambda),
                                     cols = epsilon == .(epsilon))) +
  scale_x_continuous(breaks = seq(1, max_number, by = 2)) +
  scale_colour_manual(values = col_quant) +
  scale_fill_manual(values = col_quant) +
  labs(x = "Number of blocks / clusters", y = "Probability",
       colour = NULL, fill = NULL,
       caption = "Bars: posterior. Dashed lines: prior.")

save_fig(figA6, fig_dir, "figA6_distributions", width = 8, height = 6.5)

# 8. SESSION INFO ==============================================================

writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))