################################################################################
#### disease group x biofluid interaction
# mixed model with a random intercept per individual (repeated samples within a person)
# main: all individuals with plasma, serum and/or CSF
# sensitivity: only individuals with plasma, serum and CSF

library(lme4)
if (!exists("save_fig")) save_fig <- function(filename, plot, ...) ggsave(filename, plot, ...)

fluids <- c("PLASMA", "SERUM", "CSF")
int_dir <- "plots/interaction_group_fluid/"
dir.create(int_dir, recursive = TRUE, showWarnings = FALSE)

df_all <- results_ALL$PLASMA$data %>%
  filter(type %in% c("ALS", "CTR", "PGMC"), SampleMatrixType %in% fluids)

# individuals with all three fluids
ids3 <- df_all %>%
  distinct(ParticipantCode, SampleMatrixType) %>%
  count(ParticipantCode) %>%
  filter(n == 3) %>%
  pull(ParticipantCode)

# proteins measured in all three fluids (APOE and CRP are not usable in CSF)
targets3 <- df_all %>%
  distinct(Target, SampleMatrixType) %>%
  count(Target) %>%
  filter(n == 3, !Target %in% c("APOE", "CRP")) %>%
  pull(Target)

# covariates get their own slope in each fluid (same as adjusting per fluid)
df_base <- df_all %>%
  filter(Target %in% targets3, !is.na(NPQ)) %>%
  mutate(fluid = factor(SampleMatrixType, levels = fluids),
         type = factor(type, levels = c("CTR", "ALS", "PGMC")),
         age = as.numeric(scale(age)), sex = factor(sex), center = factor(center))

datasets <- list("main (all individuals)" = df_base,
                 "sensitivity (3 fluids)" = df_base %>% filter(ParticipantCode %in% ids3))

for (a in names(datasets)) {
  message(a, ": ", n_distinct(datasets[[a]]$ParticipantCode), " individuals, ",
          n_distinct(datasets[[a]]$SampleName), " samples, ", length(targets3), " proteins")
  print(datasets[[a]] %>% distinct(SampleName, type, fluid) %>% count(type, fluid))
}

covs_all <- c("age", "sex", "center")

fit_models <- function(d, groups) {
  d <- d %>% filter(type %in% groups) %>% mutate(type = droplevels(type), center = droplevels(center), sex = droplevels(sex))
  covs <- covs_all[sapply(d[covs_all], function(x) n_distinct(x[!is.na(x)]) > 1)]
  d <- d[complete.cases(d[, covs, drop = FALSE]), ]
  cov_str <- if (length(covs) > 0) paste0(" + (", paste(covs, collapse = " + "), ") * fluid") else ""
  # interaction model against the model without type x fluid
  m1 <- lmer(as.formula(paste("NPQ ~ type * fluid", cov_str, "+ (1 | ParticipantCode)")), data = d, REML = FALSE)
  m0 <- lmer(as.formula(paste("NPQ ~ type + fluid", cov_str, "+ (1 | ParticipantCode)")), data = d, REML = FALSE)
  list(m1 = m1, m0 = m0, d = d)
}

test_interaction <- function(d, groups) {
  m <- fit_models(d, groups)
  a <- anova(m$m0, m$m1)
  data.frame(n_individuals = n_distinct(m$d$ParticipantCode), n_samples = nrow(m$d),
             chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2],
             sd_individual = attr(VarCorr(m$m1)$ParticipantCode, "stddev"),
             sd_residual = sigma(m$m1))
}

comparisons <- list("all groups" = c("CTR", "ALS", "PGMC"),
                    "ALS vs CTR" = c("CTR", "ALS"),
                    "AGMC vs CTR" = c("CTR", "PGMC"))

int_res <- list()
for (a in names(datasets)) {
  for (cmp in names(comparisons)) {
    for (tg in targets3) {
      r <- tryCatch(test_interaction(datasets[[a]] %>% filter(Target == tg), comparisons[[cmp]]),
                    error = function(e) { message(tg, " (", a, ", ", cmp, "): ", conditionMessage(e)); NULL })
      if (!is.null(r)) int_res[[paste(a, cmp, tg)]] <- cbind(analysis = a, comparison = cmp, Target = tg, r)
    }
  }
}
int_res <- bind_rows(int_res)
rownames(int_res) <- NULL
int_res <- int_res %>%
  group_by(analysis, comparison) %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%
  ungroup() %>%
  arrange(analysis, comparison, p)

print(int_res %>% group_by(analysis, comparison) %>%
        summarise(n_tested = n(), n_p05 = sum(p < 0.05), n_fdr10 = sum(p_adj < 0.1), .groups = "drop"))

# main and sensitivity side by side
int_wide <- int_res %>%
  mutate(analysis = ifelse(grepl("^main", analysis), "main", "sens3")) %>%
  select(analysis, comparison, Target, p, p_adj) %>%
  pivot_wider(names_from = analysis, values_from = c(p, p_adj)) %>%
  arrange(comparison, p_main)
writexl::write_xlsx(list(all = int_res, main_vs_sensitivity = int_wide),
                    "results/interaction_group_by_fluid.xlsx")

# p-value distribution
p_hist <- ggplot(int_res, aes(x = p)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey80", color = "white") +
  facet_grid(analysis ~ comparison) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold")) +
  labs(x = "p-value of the group x fluid interaction", y = "Proteins")
print(p_hist)
save_fig(paste0(int_dir, "interaction_pvalue_distribution.pdf"), p_hist, width = 10, height = 6)

# main against sensitivity
p_cmp <- ggplot(int_wide, aes(x = -log10(p_main), y = -log10(p_sens3))) +
  geom_abline(linetype = "dashed", color = "darkgrey") +
  geom_hline(yintercept = -log10(0.05), color = "grey80") +
  geom_vline(xintercept = -log10(0.05), color = "grey80") +
  geom_point(color = "#ad5291", alpha = 0.7, size = 2) +
  ggrepel::geom_text_repel(data = int_wide %>% group_by(comparison) %>% slice_min(p_main, n = 5) %>% ungroup(),
                           aes(label = Target), size = 3, max.overlaps = Inf) +
  facet_wrap(~ comparison) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold")) +
  labs(x = "-log10 p, main (all individuals)", y = "-log10 p, sensitivity (3 fluids)",
       title = "Group x fluid interaction (all IDs vs IDs w/ 3 fuids)",
       subtitle = "P-value = 0.05")
print(p_cmp)
save_fig(paste0(int_dir, "interaction_main_vs_sensitivity.pdf"), p_cmp, width = 11, height = 4)

# proteins with the strongest interaction (all groups), for each analysis
group_cols <- c(CTR = "#6F8EB2", ALS = "#B2936F", PGMC = "#ad5291")

# NPQ adjusted for the fluid-specific covariate effects of the full model (group effects kept)
adj_npq <- function(d, tg) {
  m <- fit_models(d %>% filter(Target == tg), c("CTR", "ALS", "PGMC"))
  X <- getME(m$m1, "X")
  cc <- grepl("(^|:)(age|sex|center)", colnames(X))
  Xc <- X[, cc, drop = FALSE]
  for (f in levels(m$d$fluid)) {
    i <- m$d$fluid == f
    Xc[i, ] <- sweep(Xc[i, , drop = FALSE], 2, colMeans(Xc[i, , drop = FALSE]))
  }
  m$d$NPQ_adj <- m$d$NPQ - as.vector(Xc %*% fixef(m$m1)[cc])
  m$d
}

plot_top_proteins <- function(a, file) {
  res <- int_res %>% filter(analysis == a, comparison == "all groups")
  top_t <- res %>% slice_min(p, n = 12) %>% pull(Target)
  d <- bind_rows(lapply(top_t, function(tg) adj_npq(datasets[[a]], tg)))
  lab <- setNames(sprintf("%s\ninteraction p = %s", top_t, signif(res$p[match(top_t, res$Target)], 2)), top_t)
  d$panel <- factor(lab[d$Target], levels = lab)
  p <- ggplot(d, aes(x = fluid, y = NPQ_adj, fill = type)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8), size = 0.8, alpha = 0.5) +
    facet_wrap(~ panel, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = group_cols, labels = c(CTR = "CTR", ALS = "ALS", PGMC = "AGMC"), name = NULL) +
    theme_bw(base_size = 11) +
    theme(strip.text = element_text(size = 8, face = "bold"), legend.position = "bottom") +
    labs(x = NULL, y = "NPQ (adjusted for age, sex and center within each fluid)",
         title = "Proteins with the strongest group x fluid interaction",
         subtitle = paste0(a, ": n = ", n_distinct(datasets[[a]]$ParticipantCode), " individuals"))
  print(p)
  save_fig(paste0(int_dir, file), p, width = 14, height = 10)
}

plot_top_proteins("main (all individuals)", "interaction_top_proteins_main.pdf")
plot_top_proteins("sensitivity (3 fluids)", "interaction_top_proteins_sensitivity_3fluids.pdf")