################################################################################
#### correlation of log2FC: AGMC vs CTR and ALS vs CTR, across all proteins

if (!exists("save_fig")) save_fig <- function(filename, plot, ...) ggsave(filename, plot, ...)

fluids <- c("PLASMA", "SERUM", "CSF")
fc_dir <- "plots/logFC_correlation/"
dir.create(fc_dir, recursive = TRUE, showWarnings = FALSE)

get_fc <- function(version) {
  bind_rows(lapply(fluids, function(f) {
    DE_results[[f]][[version]] %>%
      select(Target, UniProtID, Fluid, log2FC_ALS_CTR, log2FC_PGMC_CTR)
  })) %>%
    mutate(Fluid = factor(Fluid, levels = fluids))
}
fc_list <- list(unadjusted = get_fc("standard"),
                adjusted = get_fc("standard_adj"))

# AGMC and ALS are both compared with the same controls,
perm_null <- function(fluid, adjusted, n_perm = 1000, seed = 123) {
  set.seed(seed)
  val <- ifelse(adjusted, "NPQ_adj", "NPQ")
  d <- if (adjusted) results_ALL[[fluid]]$data_adjusted else
    results_ALL[[fluid]]$data %>% filter(SampleMatrixType == fluid)
  w <- d %>%
    filter(type %in% c("ALS", "CTR", "PGMC"), !is.na(.data[[val]])) %>%
    select(SampleName, type, Target, all_of(val)) %>%
    pivot_wider(names_from = Target, values_from = all_of(val))
  m <- as.matrix(w[, setdiff(names(w), c("SampleName", "type"))])
  type <- as.character(w$type)
  
  fc <- function(g) {
    ctr <- colMeans(m[g == "CTR", , drop = FALSE], na.rm = TRUE)
    cbind(als = colMeans(m[g == "ALS", , drop = FALSE], na.rm = TRUE) - ctr,
          pgmc = colMeans(m[g == "PGMC", , drop = FALSE], na.rm = TRUE) - ctr)
  }
  replicate(n_perm, {
    x <- fc(sample(type))
    cor(x[, "als"], x[, "pgmc"], use = "complete.obs")
  })
}

fc_stats <- list()
perm_r <- list()
for (version in names(fc_list)) {
  for (f in fluids) {
    d <- fc_list[[version]] %>% filter(Fluid == f) %>% filter(!is.na(log2FC_ALS_CTR), !is.na(log2FC_PGMC_CTR))
    ct <- cor.test(d$log2FC_PGMC_CTR, d$log2FC_ALS_CTR, method = "pearson")
    cs <- suppressWarnings(cor.test(d$log2FC_PGMC_CTR, d$log2FC_ALS_CTR, method = "spearman", exact = FALSE))
    null <- perm_null(f, adjusted = (version == "adjusted"))
    perm_r[[paste(version, f)]] <- null
    fc_stats[[paste(version, f)]] <- data.frame(
      version = version, fluid = f, n_proteins = nrow(d),
      pearson_r = unname(ct$estimate), ci_low = ct$conf.int[1], ci_high = ct$conf.int[2], p_pearson = ct$p.value,
      spearman_rho = unname(cs$estimate), p_spearman = cs$p.value,
      slope_ALS_on_AGMC = unname(coef(lm(log2FC_ALS_CTR ~ log2FC_PGMC_CTR, data = d))[2]),
      null_r_mean = mean(null),
      p_perm = (1 + sum(null >= unname(ct$estimate))) / (length(null) + 1))
  }
}
fc_stats <- bind_rows(fc_stats)
rownames(fc_stats) <- NULL
print(fc_stats, digits = 3)
writexl::write_xlsx(fc_stats, "results/logFC_correlation_AGMC_vs_ALS.xlsx")

# scatter plots
plot_fc <- function(version) {
  d <- fc_list[[version]] %>% filter(!is.na(log2FC_ALS_CTR), !is.na(log2FC_PGMC_CTR))
  st <- fc_stats %>% filter(version == !!version)
  strip <- setNames(sprintf("%s (%d proteins)\nPearson r = %.2f, Spearman rho = %.2f\npermutation p = %s",
                            st$fluid, st$n_proteins, st$pearson_r, st$spearman_rho, signif(st$p_perm, 2)),
                    st$fluid)
  d$panel <- factor(strip[as.character(d$Fluid)], levels = strip[fluids])
  
  lab <- d %>%
    group_by(panel) %>%
    slice_max(sqrt(log2FC_PGMC_CTR^2 + log2FC_ALS_CTR^2), n = 8) %>%
    ungroup()
  
  ggplot(d, aes(x = log2FC_PGMC_CTR, y = log2FC_ALS_CTR)) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_vline(xintercept = 0, color = "grey70") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "darkgrey") +
    geom_point(color = "#ad5291", alpha = 0.6, size = 2) +
    geom_smooth(method = "lm", formula = y ~ x, color = "#6F8EB2", fill = "#6F8EB2", alpha = 0.15) +
    ggrepel::geom_text_repel(data = lab, aes(label = Target), size = 3, max.overlaps = Inf) +
    facet_wrap(~ panel, ncol = 3, scales = "free") +
    theme_classic(base_size = 12) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9)) +
    labs(x = "log2FC AGMC vs CTR", y = "log2FC ALS vs CTR",
         title = paste0("log2 fold changes against controls (", version, ")"))
}

for (version in names(fc_list)) {
  p <- plot_fc(version)
  print(p)
  save_fig(paste0(fc_dir, "logFC_AGMC_vs_ALS_", version, ".pdf"), p, width = 15, height = 5.5)
}

# observed correlation against the permutation null
null_df <- bind_rows(lapply(names(perm_r), function(k) {
  data.frame(key = k, r = perm_r[[k]])
})) %>%
  left_join(fc_stats %>% mutate(key = paste(version, fluid)), by = "key")

p_null <- ggplot(null_df, aes(x = r)) +
  geom_histogram(bins = 40, fill = "grey80", color = "white") +
  geom_vline(aes(xintercept = pearson_r), color = "#ad5291", linewidth = 1) +
  facet_grid(version ~ fluid) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold")) +
  labs(x = "Pearson r of the log2FC (shuffled group labels)", y = "Permutations",
       title = "Observed correlation (purple) against the permutation null")
print(p_null)
save_fig(paste0(fc_dir, "logFC_correlation_permutation_null.pdf"), p_null, width = 10, height = 5)