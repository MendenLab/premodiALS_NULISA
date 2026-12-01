################################################################################
#### leave-one-genotype-out ML framework
# first: thhe whole pipeline redone in each training set Lasso (protein selection, signature size, final model)
# asecond: the fixed plasma signatures refitted in each training set
# final models: proteins only (no age and sex), ridge as in the proteins-only ROC

if (!exists("save_fig")) save_fig <- function(filename, plot, ...) ggsave(filename, plot, ...)

geno_dir <- "plots/CNS_IMMUNE_panels/ML/Genotype_sensitivity/"
dir.create(geno_dir, recursive = TRUE, showWarnings = FALSE)

# genotype of the ALS, no mutation listed = sporadic 
geno_lookup <- disease_duration %>%
  filter(type == "ALS" & ParticipantCode %in% protein_data_IDs$ParticipantCode) %>%
  distinct(ParticipantCode, mutation) %>%
  mutate(geno = case_when(is.na(mutation) ~ "sporadic",
                          mutation %in% c("C9orf72", "SOD1", "TARDBP") ~ mutation,
                          TRUE ~ "Others"))
print(table(geno_lookup$geno))   

# discovery samples with genotype
tr <- train_df
tr$SampleName <- train_wide$SampleName
tr <- tr %>%
  left_join(protein_data_IDs %>% select(SampleName, ParticipantCode) %>% distinct(), by = "SampleName") %>%
  left_join(geno_lookup %>% select(ParticipantCode, geno), by = "ParticipantCode") %>%
  mutate(geno = ifelse(status == 0, "CTR", ifelse(is.na(geno), "unknown", geno)))
print(table(tr$geno))   # unknown = ALS not in the genotype table, only in the all ALS set

# PGMC samples, scaled as in the discovery data
pgmc <- sig_runs[[1]]$results %>%
  left_join(protein_data_IDs %>% select(SampleName, ParticipantCode, type) %>% distinct(), by = "SampleName") %>%
  filter(type == "PGMC")

carriers <- c("C9orf72", "SOD1", "TARDBP", "Others")
all_g <- c("sporadic", carriers, "unknown")

# which ALS genotypes are in the training data (controls always in)
model_sets <- list("all ALS" = all_g,
                   "sporadic only" = "sporadic",
                   "carriers only" = carriers,
                   "without C9orf72" = setdiff(all_g, "C9orf72"),
                   "without SOD1" = setdiff(all_g, "SOD1"),
                   "without TARDBP" = setdiff(all_g, "TARDBP"),
                   "without Others" = setdiff(all_g, "Others"))

fit_ridge <- function(d, prots) {
  x <- scale(as.matrix(d[, prots, drop = FALSE]))
  ctr <- attr(x, "scaled:center"); scl <- attr(x, "scaled:scale")
  if (length(prots) < 2) {
    m <- glm(y ~ x, data = data.frame(y = d$status, x = x[, 1]), family = binomial)
    w <- setNames(unname(coef(m)[2]), prots)
    score <- function(new) as.numeric(predict(m, newdata = data.frame(x = scale(as.matrix(new[, prots, drop = FALSE]), ctr, scl)[, 1]), type = "link"))
  } else {
    set.seed(123)
    cvm <- cv.glmnet(x, d$status, family = "binomial", alpha = 0)
    w <- as.matrix(coef(cvm, s = "lambda.min"))[prots, 1]
    score <- function(new) as.numeric(predict(cvm, scale(as.matrix(new[, prots, drop = FALSE]), ctr, scl), s = "lambda.min", type = "link"))
  }
  list(score = score, w = w)
}

################################################################################
#### fiirst: redo the whole pipeline in each training set
bs_geno <- 500   
n_rank <- 10     

derive_signature <- function(keep, label) {
  d <- tr %>%
    filter(geno == "CTR" | geno %in% keep) %>%
    select(-SampleName, -ParticipantCode, -geno)
  ml <- runML_with_lasso(d, bs_count = bs_geno)
  imp <- feature_importance(ml, plot_path = FALSE, number = 20)
  ranked <- imp$protein[order(-imp$avg_coef)][1:n_rank]
  opt <- find_optimal_signature_CNS_IMMUNE(data_all = d, ranked_proteins = ranked, fluid = "PLASMA",
                                           output_prefix = paste0(geno_dir, "size_selection_",
                                                                  gsub("[^A-Za-z0-9]+", "_", label), "_"))
  list(imp = imp, ranked = ranked, prots = opt$optimal_proteins)
}

# all ALS: the run of the main analysis (lasso weights table and signature already made)
orig_sig <- lasso_optimal_protein_signature_plasma_both$optimal_proteins
imp_main <- as.data.frame(readxl::read_excel("results/weights_lm_CNS_IMMUNE_PLASMA_ALS_CTR.xlsx"))

derived <- list()
derived[["all ALS"]] <- list(imp = imp_main,
                             ranked = lasso_optimal_protein_signature_plasma_both$performance_table$protein_added,
                             prots = orig_sig)

# the other training sets: whole pipeline again
for (ms in setdiff(names(model_sets), "all ALS")) {
  derived[[ms]] <- tryCatch(derive_signature(model_sets[[ms]], ms),
                            error = function(e) { message(ms, ": ", conditionMessage(e)); NULL })
}
derived <- Filter(Negate(is.null), derived)
derived <- derived[names(model_sets)[names(model_sets) %in% names(derived)]]

# selected proteins of each training set against the original signature and the all-ALS one
sig_tab <- bind_rows(lapply(names(derived), function(ms) {
  p <- derived[[ms]]$prots
  data.frame(model = ms, n_proteins = length(p),
             proteins = paste(p, collapse = ", "),
             shared_with_original = length(intersect(p, orig_sig)),
             jaccard_vs_all_ALS = length(intersect(p, derived[["all ALS"]]$prots)) /
               length(union(p, derived[["all ALS"]]$prots)),
             NEFL = "NEFL_CNS" %in% p, pTau181 = "pTau-181_CNS" %in% p)
}))
print(sig_tab)
write.csv(sig_tab, paste0(geno_dir, "genotype_derived_signatures_", fluid, ".csv"), row.names = FALSE)

# final model of each derived signature, proteins only, in its own training set
der_out <- list()
for (ms in names(derived)) {
  prots <- derived[[ms]]$prots
  d <- tr %>% filter(geno == "CTR" | geno %in% model_sets[[ms]])
  m <- fit_ridge(d, prots)
  
  ok <- complete.cases(ext_wide[, prots, drop = FALSE])
  r <- roc(ext_wide$status[ok], m$score(ext_wide[ok, ]), levels = c(0, 1), direction = "<", quiet = TRUE)
  ci <- as.numeric(ci.auc(r))
  
  held <- tr %>% filter(status == 1, !geno %in% model_sets[[ms]])
  pg <- pgmc %>% mutate(score = m$score(pgmc)) %>%
    group_by(ParticipantCode) %>% summarise(score = max(score), .groups = "drop")
  
  der_out[[ms]] <- list(
    summary = data.frame(model = ms, n_als = sum(d$status == 1), n_ctr = sum(d$status == 0),
                         n_proteins = length(prots),
                         auc_maxomod = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3],
                         n_heldout_als = nrow(held),
                         heldout_als_score_pos = if (nrow(held) > 0) mean(m$score(held) > 0) else NA,
                         pgmc_selected = sum(pg$score > 0), n_pgmc = nrow(pg)),
    pgmc = data.frame(model = ms, pg))
}
der_summ <- bind_rows(lapply(der_out, `[[`, "summary"))
der_pg <- bind_rows(lapply(der_out, `[[`, "pgmc"))
der_ref <- der_pg %>% filter(model == "all ALS") %>% select(ParticipantCode, ref = score)
der_summ <- der_pg %>%
  left_join(der_ref, by = "ParticipantCode") %>%
  group_by(model) %>%
  summarise(spearman_pgmc_vs_all = cor(score, ref, method = "spearman", use = "complete.obs")) %>%
  right_join(der_summ, by = "model")
print(der_summ, digits = 3)
write.csv(der_summ, paste0(geno_dir, "genotype_derived_summary_", fluid, ".csv"), row.names = FALSE)
write.csv(der_pg, paste0(geno_dir, "genotype_derived_PGMC_scores_", fluid, ".csv"), row.names = FALSE)

# selection frequency of the proteins in the lasso bootstrap, final signature marked
freq_df <- bind_rows(lapply(names(derived), function(ms) {
  data.frame(model = ms, derived[[ms]]$imp[, c("protein", "freq")],
             in_signature = derived[[ms]]$imp$protein %in% derived[[ms]]$prots)
}))
prot_order <- freq_df %>% group_by(protein) %>% summarise(m = mean(freq)) %>% arrange(m) %>% pull(protein)
freq_df$protein <- factor(freq_df$protein, levels = prot_order)
freq_df$model <- factor(freq_df$model, levels = names(model_sets))

p_freq <- ggplot(freq_df, aes(x = model, y = protein, fill = freq)) +
  geom_tile(color = "white") +
  geom_point(data = freq_df %>% filter(in_signature), shape = 16, size = 2, color = "black") +
  scale_fill_gradient(low = "#F7F0F5", high = "#4A1238", name = "Selected in\nbootstraps (%)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, title = "Proteins selected in each training set",
       subtitle = "Dot = in the final signature of that training set")
print(p_freq)
save_fig(paste0(geno_dir, "derived_selection_frequency_", fluid, ".pdf"), p_freq,
         width = 8, height = 0.3 * length(prot_order) + 3)

# AUC on MAXOMOD of the derived signatures
der_summ$model <- factor(der_summ$model, levels = rev(names(model_sets)))
p_auc_der <- ggplot(der_summ, aes(x = auc_maxomod, y = model)) +
  geom_vline(xintercept = der_summ$auc_maxomod[der_summ$model == "all ALS"], color = "grey85") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), color = "#6F8EB2") +
  theme_classic(base_size = 12) +
  labs(x = "AUC on MAXOMOD (95% CI)", y = NULL,
       title = "Signature derived again in each training set, proteins only")
print(p_auc_der)
save_fig(paste0(geno_dir, "derived_AUC_MAXOMOD_", fluid, ".pdf"), p_auc_der, width = 7, height = 4)

# PGMC scores against the model derived on all ALS
cmp_der <- der_pg %>%
  filter(model != "all ALS") %>%
  left_join(der_ref, by = "ParticipantCode")
p_pgmc_der <- ggplot(cmp_der, aes(x = ref, y = score)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(color = "#ad5291", alpha = 0.7, size = 1.8) +
  facet_wrap(~ model, scales = "free", ncol = 3) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9)) +
  labs(x = "Estimated proximity to phenoconversion, model on all ALS",
       y = "Estimated proximity to phenoconversion, subgroup model",
       title = "PGMC scores with a signature derived in a genetic subgroup")
print(p_pgmc_der)
save_fig(paste0(geno_dir, "derived_PGMC_scores_", fluid, ".pdf"), p_pgmc_der, width = 11, height = 6)


################################################################################
#### sexond: fixed plasma signatures refitted in each training set
sigs_multi <- sigs[lengths(sigs) > 1]

out <- list()
for (nm in names(sigs_multi)) {
  prots <- sigs_multi[[nm]]
  for (ms in names(model_sets)) {
    d <- tr %>% filter(geno == "CTR" | geno %in% model_sets[[ms]])
    m <- fit_ridge(d, prots)
    
    # external validation
    ok <- complete.cases(ext_wide[, prots, drop = FALSE])
    r <- roc(ext_wide$status[ok], m$score(ext_wide[ok, ]), levels = c(0, 1), direction = "<", quiet = TRUE)
    ci <- as.numeric(ci.auc(r))
    
    # ALS genotypes left out of the training (out of sample): % with score > 0
    held <- tr %>% filter(status == 1, !geno %in% model_sets[[ms]])
    sens <- if (nrow(held) > 0) mean(m$score(held) > 0) else NA
    
    # PGMC, highest score per participant
    pg <- pgmc %>% mutate(score = m$score(pgmc)) %>%
      group_by(ParticipantCode) %>% summarise(score = max(score), .groups = "drop")
    
    out[[paste(nm, ms)]] <- list(
      summary = data.frame(signature = nm, model = ms, n_als = sum(d$status == 1), n_ctr = sum(d$status == 0),
                           auc_maxomod = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3],
                           n_heldout_als = nrow(held), heldout_als_score_pos = sens,
                           pgmc_selected = sum(pg$score > 0), n_pgmc = nrow(pg)),
      weights = data.frame(signature = nm, model = ms, protein = names(m$w), weight = unname(m$w)),
      pgmc = data.frame(signature = nm, model = ms, pg))
  }
}
summ <- bind_rows(lapply(out, `[[`, "summary"))
wts <- bind_rows(lapply(out, `[[`, "weights"))
pg_all <- bind_rows(lapply(out, `[[`, "pgmc"))
rownames(summ) <- rownames(wts) <- rownames(pg_all) <- NULL

# agreement of the PGMC scores with the model trained on all ALS
ref <- pg_all %>% filter(model == "all ALS") %>% select(signature, ParticipantCode, ref = score)
agree <- pg_all %>%
  left_join(ref, by = c("signature", "ParticipantCode")) %>%
  group_by(signature, model) %>%
  summarise(spearman_pgmc_vs_all = cor(score, ref, method = "spearman", use = "complete.obs"), .groups = "drop")
summ <- left_join(summ, agree, by = c("signature", "model"))
print(summ, digits = 3)

write.csv(summ, paste0(geno_dir, "genotype_sensitivity_summary_", fluid, ".csv"), row.names = FALSE)
write.csv(wts, paste0(geno_dir, "genotype_sensitivity_weights_", fluid, ".csv"), row.names = FALSE)
write.csv(pg_all, paste0(geno_dir, "genotype_sensitivity_PGMC_scores_", fluid, ".csv"), row.names = FALSE)

# AUC on MAXOMOD with each training set
summ$model <- factor(summ$model, levels = rev(names(model_sets)))
summ$signature <- factor(summ$signature, levels = names(sigs_multi))
p_auc <- ggplot(summ, aes(x = auc_maxomod, y = model)) +
  geom_vline(xintercept = summ$auc_maxomod[summ$model == "all ALS"], color = "grey85") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), color = "#6F8EB2") +
  facet_wrap(~ signature, ncol = 3) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9)) +
  labs(x = "AUC on MAXOMOD (95% CI)", y = NULL,
       title = "Leave-one-genotype-out, proteins only",
       subtitle = "Model trained on the ALS genotypes listed against all controls")
print(p_auc)
save_fig(paste0(geno_dir, "AUC_MAXOMOD_by_training_genotype_", fluid, ".pdf"), p_auc, width = 12, height = 7)

# PGMC scores: sporadic-only and carriers-only model against the all-ALS model
cmp <- pg_all %>%
  filter(model %in% c("sporadic only", "carriers only")) %>%
  left_join(ref, by = c("signature", "ParticipantCode")) %>%
  mutate(signature = factor(signature, levels = names(sigs_multi)))
p_pgmc <- ggplot(cmp, aes(x = ref, y = score)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(color = "#ad5291", alpha = 0.7, size = 1.8) +
  facet_grid(model ~ signature, scales = "free") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8)) +
  labs(x = "Estimated proximity to phenoconversion, model on all ALS",
       y = "Estimated proximity to phenoconversion, subgroup model",
       title = "PGMC scores with models trained on a genetic subgroup")
print(p_pgmc)
save_fig(paste0(geno_dir, "PGMC_scores_subgroup_models_", fluid, ".pdf"), p_pgmc, width = 16, height = 6)