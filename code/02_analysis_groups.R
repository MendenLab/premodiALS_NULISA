source("00_initialization.R")
source("01_data_mining.R")

###############################################
### Helper Functions
###############################################

## 1. Clean datasets (all samples OR PGMC subset)
prepare_dataset <- function(protein_data, sample_map) {
  protein_data %>%
    filter(SampleType == "Sample") %>%
    select(SampleName, SampleMatrixType, Target, UniProtID, ProteinName, NPQ) %>%
    left_join(sample_map %>% rename(SampleName = `Sample ID`), by = "SampleName") %>%
    filter(!is.na(type)) %>%
    mutate(
      type   = factor(type),
      sex    = factor(sex),
      center = factor(center),
      age    = as.numeric(age)
    )
}

## 2. Remove effect of age, sex and center in data (for PCA)
remove_effect_covariates_old <- function(
    df,
    response = "NPQ",
    feature = "Target",
    sample = "SampleID",
    keep = "SampleMatrixType",
    remove = c("age", "sex", "center")
) {
  
  df %>%
    group_by(.data[[feature]]) %>%
    mutate(
      NPQ_adj = local({
        
        sub_df <- cur_data()
        vars <- c(response, keep, remove)
        ok <- complete.cases(sub_df[, vars])
        
        out <- rep(NA_real_, nrow(sub_df))
        
        if (sum(ok) >= length(vars) + 1) {
          
          f <- as.formula(
            paste(
              response, "~",
              keep, "+",
              paste(remove, collapse = " + ")
            )
          )
          
          fit <- lm(f, data = sub_df[ok, , drop = FALSE])
          
          X <- model.matrix(fit)
          beta <- coef(fit)
          
          # identify nuisance columns
          drop_cols <- colnames(X) %in%
            unlist(lapply(remove, function(v)
              grep(paste0("^", v), colnames(X), value = TRUE)))
          
          out[ok] <- sub_df[[response]][ok] -
            as.numeric(X[, drop_cols, drop = FALSE] %*% beta[drop_cols])
        }
        
        out
      })
    ) %>%
    ungroup()
}

remove_effect_covariates <- function(
    df, 
    response = "NPQ", 
    feature = "Target", 
    sample = "SampleName", 
    keep = "SampleMatrixType", 
    remove = c("age", "sex", "center")
) {
  
  # 1. Clean Metadata: One row per unique Sample ID
  # We ensure we only take the columns we need to avoid dimension errors
  meta <- df %>%
    select(all_of(c(sample, keep, remove))) %>%
    distinct(!!sym(sample), .keep_all = TRUE) %>%
    # Remove rows with missing batch info, as limma can't handle NAs
    filter(if_all(all_of(remove), ~ !is.na(.)))
  
  # 2. Create Matrix: Ensure only samples present in our 'meta' are included
  mat_wide <- df %>%
    filter(!!sym(sample) %in% meta[[sample]]) %>%
    select(all_of(c(sample, feature, response))) %>%
    # If you still get a warning here, you have duplicate Target/SampleName pairs
    pivot_wider(names_from = !!sym(sample), values_from = !!sym(response)) %>%
    column_to_rownames(feature) %>%
    as.matrix()
  
  # 3. Synchronize: Ensure meta and matrix columns are in the exact order
  meta <- meta[match(colnames(mat_wide), meta[[sample]]), ]
  
  # 4. Design Matrix: Protect the Matrix Type (Serum vs Plasma vs CSF)
  design <- model.matrix(as.formula(paste("~", keep)), data = meta)
  
  # 5. Correct: Map your specific columns to limma arguments
  adj_mat <- limma::removeBatchEffect(
    mat_wide,
    batch = meta$sex,
    batch2 = meta$center,
    covariates = as.numeric(meta$age),
    design = design
  )
  
  # 6. Reconstruct Long Format
  df_adj <- adj_mat %>%
    as.data.frame() %>%
    rownames_to_column(feature) %>%
    pivot_longer(
      cols = -all_of(feature),
      names_to = sample,
      values_to = paste0(response, "_adj")
    )
  
  # 7. Final Join
  df %>%
    select(-all_of(response)) %>%
    inner_join(df_adj, by = c(feature, sample))
}

## 3. Run ANOVA + pairwise tests for one fluid using limma (CSF/SERUM/PLASMA)
format_p <- function(p, digits = 3) {
  ifelse(
    p < 10^(-digits),
    paste0("<", formatC(10^(-digits), format = "f", digits = digits)),
    formatC(p, format = "f", digits = digits)
  )
}

run_stats_for_fluid_old <- function(df, fluid, value_col = "NPQ", 
                                    adjust = FALSE,
                                    covariates = c("age", "sex","center")) {
  
  df_f <- df %>%
    filter(SampleMatrixType == fluid) %>%
    filter(!is.na(.data[[value_col]]))
  
  # formula for raw data or adjusted data 
  fmla <- if(adjust) {
    as.formula(paste(value_col, "~ type +", paste(covariates, collapse = " + ")))
  } else {
    as.formula(paste(value_col, "~ type"))
  }
  
  # ANOVA
  anova_res <- df_f %>%
    group_by(Target) %>%
    rstatix::anova_test(fmla, effect.size = "partial_eta_squared") %>%
    ungroup() %>%
    as_tibble() %>%
    mutate(Fluid = fluid, Adjustment = ifelse(adjust, "ADJ", "UNADJ")) %>% 
    filter(Effect == "type")
  
  
  if(nrow(anova_res) == 0) {
    warning("No ANOVA results for fluid: ", fluid)
    anova_res <- NULL
  }
  
  # Welch t-tests
  if(adjust){
    # Covariate-adjusted t-tests using linear model residuals
    pairwise_res <- df_f %>%
      group_by(Target) %>%
      do({
        sub_df <- .
        # Fit linear model with type + covariates
        fit <- lm(as.formula(paste(value_col, "~ type +", paste(covariates, collapse = " + "))), data = sub_df)
        # Compute residuals + group effects
        emmeans_fit <- try(emmeans::emmeans(fit, specs = "type"), silent = TRUE)
        if(inherits(emmeans_fit, "try-error")) return(tibble())
        pw <- emmeans::contrast(emmeans_fit, method = "pairwise") %>% as_tibble() %>%
          tidyr::separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
          rename(p = p.value) %>%
          mutate(Target = unique(sub_df$Target))
        pw
      }) %>%
      ungroup() %>%
      group_by(group1, group2) %>%
      adjust_pvalue(method = "BH") %>%
      ungroup() %>%
      add_significance() %>%
      mutate(Fluid = fluid, Adjustment = "ADJ")
  } else {
    # Regular Welch t-tests without adjustment
    pairwise_res <- df_f %>%
      group_by(Target) %>%
      rstatix::t_test(as.formula(paste(value_col, "~ type")), var.equal = FALSE) %>%
      ungroup() %>%
      group_by(group1, group2) %>%
      adjust_pvalue(method = "BH") %>%
      ungroup() %>%
      add_significance() %>%
      mutate(Fluid = fluid, Adjustment = "UNADJ")
  }
  
  if(nrow(pairwise_res) == 0) {
    warning("No pairwise results for fluid: ", fluid)
    pairwise_res <- NULL
  }
  
  if(adjust){
    df_f <- df_f %>%
      group_by(Target) %>%
      mutate(NPQ_adj = local({
        sub_df <- cur_data()
        ok <- complete.cases(sub_df[, c(value_col, covariates)])
        res <- rep(NA_real_, nrow(sub_df))
        if(sum(ok) >= length(covariates) + 1){
          f <- as.formula(paste(value_col, "~", paste(covariates, collapse = " + ")))
          fit <- lm(f, data = sub_df[ok, , drop = FALSE])
          X <- model.matrix(fit)
          beta <- coef(fit)
          drop_cols <- colnames(X) %in% unlist(lapply(covariates, function(v) grep(paste0("^", v), colnames(X), value = TRUE)))
          res[ok] <- sub_df[[value_col]][ok] - as.numeric(X[, drop_cols, drop = FALSE] %*% beta[drop_cols])
        }
        res
      })) %>%
      ungroup()
  }
  
  pairwise_res <- pairwise_res %>%
    mutate(
      p_label = format_p(p, digits = 3)
    )
  
  list(
    anova = anova_res,
    pairwise = pairwise_res,
    data = df_f
  )
}

run_stats_for_fluid = function(df, fluid, value_col = "NPQ", 
                               adjust = FALSE, 
                               covariates = c("age", "sex", "center")) {
  
  # 1. Prepare data for limma (Wide format)
  df_f <- df %>%
    filter(SampleMatrixType == fluid) %>%
    filter(!is.na(.data[[value_col]]))
  
  if(nrow(df_f) == 0) return(NULL)
  
  # Create expression matrix
  data_wide <- df_f %>%
    select(SampleName, Target, !!sym(value_col)) %>%
    pivot_wider(names_from = SampleName, values_from = !!sym(value_col)) %>%
    as.data.frame()
  
  rownames(data_wide) <- data_wide$Target
  exp_matrix <- as.matrix(data_wide[,-1])
  
  # 2. Prepare Metadata (ensure order matches matrix columns)
  meta <- df_f %>%
    select(SampleName, type, all_of(covariates)) %>%
    distinct(SampleName, .keep_all = TRUE) %>%
    slice(match(colnames(exp_matrix), SampleName))
  
  # 3. Create Design Matrix
  if(adjust) {
    formula_str <- paste("~ 0 + type +", paste(covariates, collapse = " + "))
  } else {
    formula_str <- "~ 0 + type"
  }
  
  design <- model.matrix(as.formula(formula_str), data = meta)
  colnames(design) <- gsub("type", "", colnames(design))
  
  # 4. Fit Linear Model
  fit <- lmFit(exp_matrix, design)
  
  # 5. Define Contrasts (Pairwise comparisons)
  levels <- levels(factor(meta$type))
  contrast_pairs <- combn(levels, 2, simplify = FALSE)
  contrast_strings <- sapply(contrast_pairs, function(x) paste0(x[1], "-", x[2]))
  
  contrast_matrix <- makeContrasts(contrasts = contrast_strings, levels = design)
  
  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- eBayes(fit2)
  
  # 6. Extract Results (ANOVA-like and Pairwise)
  
  # F-test (Across all groups - similar to ANOVA)
  anova_res <- topTable(fit2, number = Inf, sort.by = "F") %>%
    as_tibble(rownames = "Target") %>%
    rename(p = P.Value, f_stat = F) %>%
    mutate(Fluid = fluid, Adjustment = ifelse(adjust, "ADJ", "UNADJ"), Effect = "type")
  
  # Pairwise Results
  pairwise_res <- lapply(contrast_strings, function(cm) {
    topTable(fit2, coef = cm, number = Inf, sort.by = "none") %>%
      as_tibble(rownames = "Target") %>%
      mutate(contrast = cm)}) %>% 
    bind_rows() %>%
    separate(contrast, into = c("group1", "group2"), sep = "-") %>%
    rename(p = P.Value, logFC = logFC) %>%
    group_by(group1, group2) %>%
    mutate(p.adj = p.adjust(p, method = "BH")) %>%
    ungroup() %>%
    rstatix::add_significance("p.adj") %>%
    mutate(Fluid = fluid, Adjustment = ifelse(adjust, "ADJ", "UNADJ"))
  
  # 7. Residual Adjustment (For plotting/PCA if requested)
  if(adjust) {
    # We subtract the effects of covariates 
    cov_data <- meta[, covariates, drop = FALSE]
    
    # Note: removeBatchEffect needs factors/design matrices for categorical covs
    sex_f <- factor(meta$sex); center_f <- factor(meta$center)
    adjusted_exp <- removeBatchEffect(exp_matrix,
                                      batch = sex_f, batch2 = center_f,
                                      covariates = meta$age,
                                      design = model.matrix(~0 + type, data = meta))
    
    # Map adjusted values back to long format for your plotting functions
    adj_long <- as.data.frame(adjusted_exp) %>%
      mutate(Target = rownames(.)) %>%
      pivot_longer(-Target, names_to = "SampleName", values_to = "NPQ_adj")
    
    df_f <- df_f %>% left_join(adj_long, by = c("Target", "SampleName"))
  }
  
  pairwise_res <- pairwise_res %>%
    mutate(p_label = format_p(p, digits = 3))
  
  list(
    anova = anova_res,
    pairwise = pairwise_res,
    data = df_f
  )
}

## 4. Extract p-values for all targets
extract_pvalues <- function(stats_list) {
  
  pw <- stats_list$pairwise %>%
    mutate(
      comparison = paste(group1, group2, sep = "_")
    ) 
  
  pval_wide = pw %>%
    select(Fluid, Target, comparison, p) %>%
    pivot_wider(
      names_from = comparison,
      values_from = p,
      names_glue = "pvalue_{comparison}"
    )
  
  padj_wide = pw %>%
    select(Fluid, Target, comparison, p.adj) %>%
    pivot_wider(
      names_from = comparison,
      values_from = p.adj,
      names_glue = "padj_{comparison}"
    )
  
  signif_wide = pw %>%
    select(Fluid, Target, comparison, p.adj.signif) %>%
    pivot_wider(
      names_from = comparison,
      values_from = p.adj.signif,
      names_glue = "padj_signif_{comparison}"
    )
  
  combined <- pval_wide %>%
    left_join(padj_wide, by = c("Fluid","Target")) %>%
    left_join(signif_wide, by = c("Fluid","Target")) 
  
  comparisons <- unique(pw$comparison)
  
  ordered_cols <- c(
    "Fluid", "Target",
    unlist(lapply(comparisons, function(cmp) {
      c(
        paste0("pvalue_", cmp),
        paste0("padj_", cmp),
        paste0("padj_signif_", cmp)
      )
    }))
  )
  
  final_table <- combined %>% select(any_of(ordered_cols))
  
  pw_final = stats_list$anova %>% select(Target,pvalue_anova = p) %>%
    left_join(final_table)  %>%
    arrange(pvalue_anova)
  
  pw_final = pw_final[,c(1,3,2,4:ncol(pw_final))]
  
  return(pw_final)
}

## 5. Get LOD for a given protein and fluid 
get_lod <- function(protein, fluid, td) {
  lod_val <- td %>%
    filter(Target == protein, SampleMatrixType == fluid) %>%
    pull(TargetLOD_NPQ)
  if(length(lod_val) == 0) return(NA) else return(lod_val)
}

get_project_lod <- function(protein, fluid, td) {
  lod_val <- td %>%
    filter(Target == protein, SampleMatrixType == fluid) %>%
    pull(ProjectLOD)
  if(length(lod_val) == 0) return(NA) else return(lod_val)
}

## 6. Get pairwise p-values filtered by cutoff for plotting
get_pairwise_sig <- function(stats_list, fluid, proteins, df_top, p_cutoff = 0.1,adjusted = FALSE) {
  
  pairwise_df <- stats_list$pairwise %>%
    filter(Target %in% proteins, p <= p_cutoff)
  
  if(nrow(pairwise_df) == 0) return(pairwise_df)
  
  # Max NPQ per protein 
  max_vals <- df_top %>%
    group_by(Target) %>%
    summarise(
      max_y = ifelse(adjusted,
                     max(NPQ_adj, na.rm = TRUE),
                     max(NPQ, na.rm = TRUE)),
      y_step = ifelse(adjusted,
                      diff(range(NPQ_adj, na.rm = TRUE)) * 0.08,
                      diff(range(NPQ, na.rm = TRUE)) * 0.08),
      .groups = "drop"
    )
  
  # Assign incremental y positions
  pairwise_df <- pairwise_df %>%
    left_join(max_vals, by = "Target") %>%
    group_by(Target) %>%
    mutate(
      comparison_index = row_number(),
      y.position = max_y + comparison_index * y_step
    ) %>%
    ungroup()
  
  return(pairwise_df)
}

merge_named_vec <- function(base, override) {
  if (is.null(override)) return(base)
  base[names(override)] <- override
  base
}

## 7. Top N significantly changing proteins 
plot_top_proteins_violin <- function(df, stats_list, td, fluid, top_n = 15,adjusted = FALSE,LOD = FALSE,
                                     label_ids = NULL, type_levels = NULL,
                                     fill_colors = NULL, color_colors = NULL,
                                     keep_comparisons = NULL) {
  
  # Check ANOVA results
  anova_res <- stats_list$anova
  
  if(is.null(anova_res) || nrow(anova_res) == 0) {
    warning("No ANOVA results for ", fluid, "; skipping plot.")
    return(NULL)
  }
  
  # Select top proteins
  top_proteins_df <- anova_res %>%
    arrange(p) %>%
    slice(1:min(top_n, nrow(.)))
  
  top_proteins <- top_proteins_df$Target
  
  allowed_types <- if (!is.null(type_levels)) type_levels else
    c("ALS","CTR","PGMC","mimic","C9orf72","SOD1","TARDBP","others")
  
  df_top <- df %>% filter(SampleMatrixType == fluid, 
                          Target %in% top_proteins,
                          type %in% allowed_types)
  
  if(nrow(df_top) == 0) {
    warning("No data for top proteins in ", fluid, "; skipping plot.")
    return(NULL)
  }
  
  # Pairwise p-values
  pairwise_res <- get_pairwise_sig(stats_list, fluid, top_proteins, df_top,adjusted = adjusted)
  
  # Optionally restrict which group comparisons get a bracket drawn, e.g.
  # keep_comparisons = c("ALS PGMC_converted", "PGMC_nonconverted PGMC_converted", "CTR PGMC_converted")
  if (!is.null(keep_comparisons) && !is.null(pairwise_res) && nrow(pairwise_res) > 0) {
    pairwise_res <- pairwise_res %>%
      filter(
        paste(group1, group2) %in% keep_comparisons |
          paste(group2, group1) %in% keep_comparisons
      )
  }
  
  # # LOD per protein (original LOD-plate)
  # lod_df <- df_top %>%
  #   group_by(Target) %>%
  #   summarise(
  #     LOD_val = get_lod(Target[1], fluid, td),
  #     max_val = max(NPQ, na.rm = TRUE)
  #   ) %>%
  #   mutate(y_position_text = LOD_val * 1.02) %>%
  #   ungroup()
  # 
  
  # LOD per protein (Project-LOD)
  lod_df <- df_top %>%
    left_join(td) %>%
    group_by(Target) %>%
    summarise(
      LOD_val = ProjectLOD %>% unique(),
      max_val = max(NPQ, na.rm = TRUE)
    ) %>%
    mutate(y_position_text = LOD_val * 1.02) %>%
    ungroup()
  
  pgmc_mutation_proteins <- c("CTR","C9orf72", "SOD1", "TARDBP","others")
  
  # Default group order: mutation-subtype levels if that's what's present,
  # otherwise the top-level CTR/PGMC/ALS ordering. A caller can override
  # via type_levels (e.g. to insert PGMC_nonconverted / PGMC_converted).
  if (is.null(type_levels)) {
    type_levels <- if (all(unique(as.character(df_top$type)) %in% pgmc_mutation_proteins)) {
      c("CTR", "C9orf72", "SOD1", "TARDBP", "others")
    } else {
      c("CTR", "PGMC", "ALS")
    }
  }
  df_top <- df_top %>%
    mutate(type = factor(type, levels = type_levels))
  
  # Default palettes, extendable/overridable via fill_colors / color_colors
  default_fill <- c('CTR' = '#6F8EB2',
                    'ALS' = '#B2936F',
                    'PGMC' = '#ad5291',
                    'mimic' = '#62cda9',
                    'C9orf72' = '#55aa82',
                    'SOD1' = '#4661b9',
                    'TARDBP' = '#B99E46',
                    'others' = '#888888')
  default_color <- c('CTR' = '#6F8EB2',
                     'ALS' = '#B2936F',
                     'PGMC' = '#ad5291',
                     'mimic' = '#62cda9',
                     'C9orf72' = '#55aa82',
                     'SOD1' = '#4661b9',
                     'TARDBP' = '#B99E46',
                     'FUS' = '#b96546',
                     'ANXA1' = '#b94661',
                     'HSPB1' = '#ff007f',
                     'FIG4' = '#5ba37f',
                     'UBQLN2' = '#6546B9')
  fill_vals  <- if (!is.null(fill_colors))  merge_named_vec(default_fill, fill_colors)  else default_fill
  color_vals <- if (!is.null(color_colors)) merge_named_vec(default_color, color_colors) else default_color
  
  # Build plot
  if(adjusted) {
    p <- ggplot(df_top, aes(x = type, y = NPQ_adj, fill = type)) +
      geom_violin(trim = FALSE, alpha = 0.4) +
      geom_boxplot(width = 0.2, outlier.shape = NA) +
      geom_jitter(data = subset(df_top, type != "others"),
                  aes(color = subtype), width = 0.15, alpha = 0.5, size = 2) +
      geom_jitter(data = subset(df_top, type == "others"),
                  aes(color = subtype), position = position_dodge(width = 0.8), alpha = 0.5, size = 2) +
      facet_wrap(~Target, scales = "free_y") +
      scale_fill_manual(values  = fill_vals) +
      scale_color_manual(values  = color_vals) +
      labs(
        x = "Group",
        y = "adjusted NPQ",
        title = paste("Top", top_n, "Protein Expression -", fluid)
      ) +
      theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.8),
        axis.title.x = element_blank(),
        text = element_text(size = 15),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 14),          # Axis tick labels
        strip.text = element_text(size = 16, face = "bold"),  # Facet labels
        plot.title = element_text(size = 18, hjust = 0.5),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "none"
      ) 
    
  } else{
    p <- ggplot(df_top, aes(x = type, y = NPQ, fill = type)) +
      geom_violin(trim = FALSE, alpha = 0.4) +
      geom_boxplot(width = 0.2, outlier.shape = NA) +
      geom_jitter(data = subset(df_top, type != "others"),
                  aes(color = subtype), width = 0.15, alpha = 0.5, size = 2) +
      geom_jitter(data = subset(df_top, type == "others"),
                  aes(color = subtype), position = position_dodge(width = 0.8), alpha = 0.5, size = 2) +
      facet_wrap(~Target, scales = "free_y") +
      scale_fill_manual(values  = fill_vals) +
      scale_color_manual(values  = color_vals) +
      labs(
        x = "Group",
        y = "NPQ",
        title = paste("Top", top_n, "Protein Expression -", fluid)
      ) +
      theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.8),
        axis.title.x = element_blank(),
        text = element_text(size = 15),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 14),          # Axis tick labels
        strip.text = element_text(size = 16, face = "bold"),  # Facet labels
        plot.title = element_text(size = 18, hjust = 0.5),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "none"
      ) }
  
  # Label the converted-PGMC individuals with their ParticipantCode
  if (!is.null(label_ids)) {
    df_lab <- df_top %>% filter(ParticipantCode %in% label_ids)
    if (nrow(df_lab) > 0) {
      p <- p + ggrepel::geom_text_repel(
        data = df_lab,
        aes(label = ParticipantCode),
        size = 3, fontface = "bold", color = "black",
        max.overlaps = Inf, seed = 42, show.legend = FALSE
      )
    }
  }
  
  
  # Add LOD lines and labels
  if(LOD){
    p <- p +
      geom_hline(
        data = lod_df %>% tidyr::unnest(LOD_val),
        aes(yintercept = LOD_val),
        linetype = "dashed",
        color = "gray55"
      ) +
      geom_text(
        data = lod_df  %>% tidyr::unnest(LOD_val) %>% mutate(label = paste("LOD =", signif(LOD_val, 3))),
        aes(x = 2, y = y_position_text, label = label),
        color = "gray55",
        size = 4,
        hjust = 0,
        inherit.aes = FALSE
      )
  }
  
  # Add pairwise p-values only if available
  if (!is.null(pairwise_res) && nrow(pairwise_res) > 0) {
    p <- p + stat_pvalue_manual(
      pairwise_res,
      label = "p_label",
      size = 5,
      bracket.nudge.y = 0.02 * ifelse(adjusted,
                                      diff(range(df_top$NPQ_adj, na.rm = TRUE)),
                                      max(df_top$NPQ, na.rm = TRUE)),
      # xmin = "group1",
      # xmax = "group2",
      y.position = "y.position"
      # tip.length = 0.03
    )
  }
  
  return(p)
}

## 8. Single proteins
plot_single_protein_violin <- function(df, stats_list, td, fluid, protein,adjusted = FALSE, LOD = FALSE,
                                       label_ids = NULL, type_levels = NULL,
                                       fill_colors = NULL, color_colors = NULL,
                                       keep_comparisons = NULL) {
  
  allowed_types <- if (!is.null(type_levels)) type_levels else
    c("ALS","CTR","PGMC","mimic","C9orf72","SOD1","TARDBP","others")
  
  df_prot <- df %>% filter(SampleMatrixType == fluid, 
                           Target == protein,
                           type %in% allowed_types)
  
  anova_p <- stats_list$anova %>% filter(Target == protein) %>% pull(p)
  pairwise_res <- get_pairwise_sig(stats_list, fluid, protein, df_top = df_prot,adjusted = adjusted)
  
  # Optionally restrict which group comparisons get a bracket drawn, e.g.
  # keep_comparisons = c("ALS PGMC_converted", "PGMC_nonconverted PGMC_converted", "CTR PGMC_converted")
  if (!is.null(keep_comparisons) && nrow(pairwise_res) > 0) {
    pairwise_res <- pairwise_res %>%
      filter(
        paste(group1, group2) %in% keep_comparisons |
          paste(group2, group1) %in% keep_comparisons
      )
  }
  
  # Determine type order
  pgmc_mutation_proteins <- c("CTR","C9orf72", "SOD1", "TARDBP","others")
  
  if (is.null(type_levels)) {
    type_levels <- if (all(unique(as.character(df_prot$type)) %in% pgmc_mutation_proteins)) {
      c("CTR", "C9orf72", "SOD1", "TARDBP", "others")
    } else {
      c("CTR", "PGMC", "ALS", "mimic")
    }
  }
  df_prot = df_prot %>%
    mutate(type = factor(type, levels = type_levels))
  
  # Default palettes, extendable/overridable via fill_colors / color_colors
  default_fill <- c('CTR' = '#6F8EB2',
                    'ALS' = '#B2936F',
                    'PGMC' = '#ad5291',
                    'mimic' = '#62cda9',
                    'C9orf72' = '#55aa82',
                    'SOD1' = '#4661b9',
                    'TARDBP' = '#B99E46',
                    'others' = '#888888')
  default_color <- c('CTR' = '#6F8EB2',
                     'ALS' = '#B2936F',
                     'PGMC' = '#ad5291',
                     'mimic' = '#62cda9',
                     'C9orf72' = '#55aa82',
                     'SOD1' = '#4661b9',
                     'TARDBP' = '#B99E46',
                     'FUS' = '#b96546',
                     'ANXA1' = '#b94661',
                     'HSPB1' = '#ff007f',
                     'FIG4' = '#5ba37f',
                     'UBQLN2' = '#6546B9')
  fill_vals  <- if (!is.null(fill_colors))  merge_named_vec(default_fill, fill_colors)  else default_fill
  color_vals <- if (!is.null(color_colors)) merge_named_vec(default_color, color_colors) else default_color
  
  # # LOD for this protein (original LOD-plate)
  # LOD_val <- get_lod(protein, fluid, td) %>% unique()
  
  # LOD for this protein (Project-LOD)
  LOD_val = get_project_lod(protein, fluid, td) %>% unique()
  
  lod_df <- df_prot %>%
    summarise(
      LOD_val = get_project_lod(protein, fluid, td) %>% unique(),
      max_val = ifelse(adjusted, max(NPQ_adj, na.rm = TRUE),max(NPQ, na.rm = TRUE))
    ) %>%
    mutate(y_position_text = LOD_val * 1.02) %>%
    ungroup()
  
  if(adjusted){
    max_val <- max(df_prot$NPQ_adj, na.rm = TRUE)
    y_text <- max_val * 1.02
    
    p <- ggplot(df_prot, aes(x = type, y = NPQ_adj, fill = type)) +
      geom_violin(trim = FALSE, alpha = 0.4) +
      geom_boxplot(width = 0.2, outlier.shape = NA) +
      geom_jitter(data = subset(df_prot, type != "others"),
                  aes(color = subtype), width = 0.15, alpha = 0.5, size = 2) +
      geom_jitter(data = subset(df_prot, type == "others"),
                  aes(color = subtype), position = position_dodge(width = 0.8), alpha = 0.5, size = 2) +
      scale_fill_manual(values  = fill_vals) +
      scale_color_manual(values  = color_vals) +
      labs(
        x = "Group",
        y = "adjusted NPQ",
        title = paste(protein),
        subtitle = paste("ANOVA p =", signif(anova_p, 3),
                         "; LOD =", signif(LOD_val,3))) +
      #                    ,
      #                    "; LOD1 =", signif(LOD_val[1],3), 
      #                    "; LOD2 =", signif(LOD_val[2],3))
      # ) +
      theme_test() + 
      theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        axis.title.x = element_blank(),
        text = element_text(size = 15),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 14),          # Axis tick labels
        strip.text = element_text(size = 16, face = "bold"),  # Facet labels
        plot.title = element_text(size = 18, hjust = 0.5,face = "bold"),
        plot.subtitle = element_text(size = 16, hjust = 0.5),
        legend.title = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 14),
        legend.position = "none"
      )
  } else{
    
    max_val <- max(df_prot$NPQ, na.rm = TRUE)
    y_text <- max_val * 1.02
    
    p <- ggplot(df_prot, aes(x = type, y = NPQ, fill = type)) +
      geom_violin(trim = FALSE, alpha = 0.4) +
      geom_boxplot(width = 0.2, outlier.shape = NA) +
      geom_jitter(data = subset(df_prot, type != "others"),
                  aes(color = subtype), width = 0.15, alpha = 0.5, size = 2) +
      geom_jitter(data = subset(df_prot, type == "others"),
                  aes(color = subtype), position = position_dodge(width = 0.8), alpha = 0.5, size = 2) +
      scale_fill_manual(values  = fill_vals) +
      scale_color_manual(values  = color_vals) +
      labs(
        x = "Group",
        y = "NPQ",
        title = paste(protein),
        subtitle = paste("ANOVA p =", signif(anova_p, 3),
                         "; LOD =", signif(LOD_val,3))) +
      #                    ,
      #                    "; LOD1 =", signif(LOD_val[1],3), 
      #                    "; LOD2 =", signif(LOD_val[2],3))
      # ) +
      theme_test() + 
      theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        axis.title.x = element_blank(),
        text = element_text(size = 15),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 14),          # Axis tick labels
        strip.text = element_text(size = 16, face = "bold"),  # Facet labels
        plot.title = element_text(size = 18, hjust = 0.5,face = "bold"),
        plot.subtitle = element_text(size = 16, hjust = 0.5),
        legend.title = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 14),
        legend.position = "none"
      ) }  + 
    geom_hline(yintercept = LOD_val, linetype = "dashed", color = "gray55") + 
    annotate("text",
             x = 2,
             y = LOD_val * 1.02,
             label = paste0("LOD = ", signif(LOD_val, 3)),
             color = "gray55",
             hjust = 0,
             size = 5)
  
  # Label the converted-PGMC individuals with their ParticipantCode
  if (!is.null(label_ids)) {
    df_lab <- df_prot %>% filter(ParticipantCode %in% label_ids)
    if (nrow(df_lab) > 0) {
      p <- p + ggrepel::geom_text_repel(
        data = df_lab,
        aes(label = ParticipantCode),
        size = 3.5, fontface = "bold", color = "black",
        max.overlaps = Inf, seed = 42, show.legend = FALSE
      )
    }
  }
  
  # p <- p +
  #   annotation_custom(
  #     grob = grid::rectGrob(
  #       gp = grid::gpar(fill = "white", col = "black", lwd = 1)
  #     ),
  #     ymin = Inf, ymax = Inf, xmin = -Inf, xmax = Inf
  #   ) +
  #   annotation_custom(
  #     grob = grid::textGrob(
  #       label = protein,
  #       gp = grid::gpar(fontsize = 16, fontface = "bold")
  #     ),
  #     ymin = Inf, ymax = Inf, xmin = -Inf, xmax = Inf
  #   ) +
  #   theme(
  #     plot.margin = margin(t = 30),  # extra room for strip
  #     strip.background = element_blank(),
  #     strip.text = element_blank()
  #   )
  
  if (nrow(pairwise_res) > 0) {
    p <- p + stat_pvalue_manual(
      pairwise_res,
      label = "p_label",
      bracket.nudge.y = 0.05 * max_val,
      size = 6,
      # xmin = "group1",
      # xmax = "group2",
      y.position = "y.position"
      # tip.length = 0.03
    )
  }
  
  # Add LOD lines and labels
  if(LOD){
    p <- p +
      geom_hline(
        data = lod_df %>% tidyr::unnest(LOD_val),
        aes(yintercept = LOD_val),
        linetype = "dashed",
        color = "gray55"
      ) +
      geom_text(
        data = lod_df %>% mutate(label = paste("LOD =", paste(signif(unique(LOD_val), 3)))),
        aes(x = 2, y = y_position_text, label = label),
        color = "gray55",
        size = 4,
        hjust = 0,
        inherit.aes = FALSE
      )
  }
  
  
  p = p + scale_y_continuous(expand = expansion(mult = c(0.01, 0.05)))
  
  return(p)
}

## 8.1 Single proteins as rain cloud plots
plot_single_protein_raincloud <- function(df, stats_list, td, fluid, protein,
                                          adjusted = FALSE,
                                          label_ids = NULL, type_levels = NULL,
                                          fill_colors = NULL, color_colors = NULL,
                                          keep_comparisons = NULL,
                                          show_pvalues = TRUE,
                                          violin_width = 0.42,
                                          dot_offset = 0.09,
                                          box_width = 0.06,
                                          dot_spread = 0.22) {
  
  allowed_types <- if (!is.null(type_levels)) type_levels else
    c("ALS", "CTR", "PGMC", "mimic", "C9orf72", "SOD1", "TARDBP", "others")
  
  df_prot <- df %>% filter(SampleMatrixType == fluid,
                           Target == protein,
                           type %in% allowed_types)
  
  pairwise_res <- get_pairwise_sig(stats_list, fluid, protein,
                                   df_top = df_prot, adjusted = adjusted)
  
  if (!is.null(keep_comparisons) && nrow(pairwise_res) > 0) {
    pairwise_res <- pairwise_res %>%
      filter(
        paste(group1, group2) %in% keep_comparisons |
          paste(group2, group1) %in% keep_comparisons
      )
  }
  
  # Group order 
  pgmc_mutation_proteins <- c("CTR", "C9orf72", "SOD1", "TARDBP", "others")
  if (is.null(type_levels)) {
    type_levels <- if (all(unique(as.character(df_prot$type)) %in% pgmc_mutation_proteins)) {
      c("CTR", "C9orf72", "SOD1", "TARDBP", "others")
    } else {
      c("CTR", "PGMC", "ALS", "mimic")
    }
  }
  # drop groups that have no data in this panel 
  type_levels <- type_levels[type_levels %in% unique(as.character(df_prot$type))]
  df_prot <- df_prot %>% mutate(type = factor(type, levels = type_levels))
  
  # Palettes
  default_fill <- c('CTR' = '#6F8EB2', 'ALS' = '#B2936F', 'PGMC' = '#ad5291',
                    'mimic' = '#62cda9', 'C9orf72' = '#55aa82', 'SOD1' = '#4661b9',
                    'TARDBP' = '#B99E46', 'others' = '#888888')
  default_color <- c('CTR' = '#6F8EB2', 'ALS' = '#B2936F', 'PGMC' = '#ad5291',
                     'mimic' = '#62cda9', 'C9orf72' = '#55aa82', 'SOD1' = '#4661b9',
                     'TARDBP' = '#B99E46', 'FUS' = '#b96546', 
                     'ANXA1' = '#b94661',
                     'HSPB1' = '#ff007f',
                     'FIG4' = '#5ba37f', 'UBQLN2' = '#6546B9')
  fill_vals  <- if (!is.null(fill_colors))  merge_named_vec(default_fill, fill_colors)  else default_fill
  color_vals <- if (!is.null(color_colors)) merge_named_vec(default_color, color_colors) else default_color
  
  yvar    <- if (adjusted) "NPQ_adj" else "NPQ"
  ylab    <- if (adjusted) "adjusted NPQ" else "NPQ"
  
  df_prot <- df_prot %>%
    filter(!is.na(.data[[yvar]])) %>%
    mutate(y = .data[[yvar]], xnum = as.numeric(type))
  max_val <- max(df_prot$y, na.rm = TRUE)
  lev     <- levels(df_prot$type)
  
  # half violin
  violin_df <- do.call(rbind, lapply(split(df_prot, df_prot$type), function(d) {
    if (nrow(d) < 2 || length(unique(d$y)) < 2) return(NULL)
    dens <- stats::density(d$y, n = 256)          
    w    <- dens$y / max(dens$y) * violin_width   
    x0   <- d$xnum[1] - 0.02
    data.frame(
      type = as.character(d$type[1]),
      x    = c(rep(x0, length(dens$x)), rev(x0 - w)),
      y    = c(dens$x, rev(dens$x))
    )
  }))
  
  # dots
  set.seed(42)
  df_prot <- df_prot %>%
    mutate(xdot = xnum + dot_offset + runif(n(), 0, dot_spread))
  
  p <- ggplot()
  if (!is.null(violin_df) && nrow(violin_df) > 0) {
    p <- p + geom_polygon(
      data = violin_df,
      aes(x = x, y = y, fill = type, group = type),
      alpha = 0.5, color = NA
    )
  }
  p <- p +
    geom_boxplot(
      data = df_prot,
      aes(x = xnum, y = y, group = type),
      width = box_width, outlier.shape = NA,
      fill = "white", color = "grey20", alpha = 0.9, linewidth = 0.5
    ) +
    geom_point(
      data = df_prot,
      aes(x = xdot, y = y, color = subtype),
      alpha = 0.6, size = 2
    ) +
    scale_fill_manual(values = fill_vals) +
    scale_color_manual(values = color_vals) +
    scale_x_continuous(breaks = seq_along(lev), labels = lev,
                       limits = c(0.4, length(lev) + 0.6)) +
    labs(x = "Group", y = ylab, title = protein) +
    theme_classic() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.border     = element_blank(),
      axis.title.x     = element_blank(),
      text         = element_text(size = 15),
      axis.title   = element_text(size = 18),
      axis.text    = element_text(size = 14),
      plot.title   = element_text(size = 18, hjust = 0.5, face = "bold"),
      legend.position = "none"
    )
  
  if (!is.null(label_ids)) {
    df_lab <- df_prot %>% filter(ParticipantCode %in% label_ids)
    if (nrow(df_lab) > 0) {
      p <- p + ggrepel::geom_text_repel(
        data = df_lab, aes(x = xdot, y = y, label = ParticipantCode),
        size = 3.5, fontface = "bold", color = "black",
        max.overlaps = Inf, seed = 42, show.legend = FALSE
      )
    }
  }
  
  # Pairwise p-value brackets 
  if (show_pvalues && nrow(pairwise_res) > 0) {
    pairwise_res <- pairwise_res %>%
      mutate(xmin = match(group1, lev), xmax = match(group2, lev)) %>%
      filter(!is.na(xmin), !is.na(xmax))
    if (nrow(pairwise_res) > 0) {
      p <- p + stat_pvalue_manual(
        pairwise_res,
        label = "p_label",
        xmin = "xmin", xmax = "xmax",
        bracket.nudge.y = 0.05 * max_val,
        size = 6,
        y.position = "y.position"
      )
    }
  }
  
  p + scale_y_continuous(expand = expansion(mult = c(0.01, 0.05)))
}


## 9. Full pipeline for one dataset (all samples OR PGMC subset)
run_full_pipeline <- function(protein_data, sample_map, td, prefix = "ALL",
                              covariates = c("age","sex","center"),
                              high_detectability = FALSE,
                              label_ids = NULL, type_levels = NULL,
                              fill_colors = NULL, color_colors = NULL,
                              keep_comparisons = NULL) {
  
  message("Preparing dataset...")
  df <- prepare_dataset(protein_data, sample_map)
  
  # When labelling specific individuals, write to separate files so the
  # standard (unlabelled) plots are never overwritten.
  label_suffix <- if (!is.null(label_ids)) "_labelled" else ""
  
  fluids <- c("CSF", "SERUM", "PLASMA")
  results <- list()
  
  for (fluid in fluids) {
    message("Running stats for ", fluid, " ...")
    
    stats <- run_stats_for_fluid(df, fluid,value_col = "NPQ", adjust = FALSE)
    pvals <- extract_pvalues(stats)
    
    # Save p-values
    if(high_detectability) {
      write_xlsx(pvals,
                 paste0("results/", prefix, "_pvalues_", fluid, "_high_detectability.xlsx"))
    } else{
      write_xlsx(pvals,
                 paste0("results/", prefix, "_pvalues_", fluid, ".xlsx"))
    }
    
    # Adjusted results
    df_fluid <- df %>% filter(SampleMatrixType == fluid)
    stats_adj <- run_stats_for_fluid(df_fluid,fluid,"NPQ",adjust = TRUE, covariates = covariates)
    pvals_adj <- extract_pvalues(stats_adj)
    df_fluid_adj = stats_adj$data
    
    # Save p-values
    if(high_detectability) {
      write_xlsx(pvals_adj,
                 paste0("results/", prefix, "_adjusted_pvalues_", fluid, "_high_detectability.xlsx"))
    } else{
      write_xlsx(pvals_adj,
                 paste0("results/", prefix, "_adjusted_pvalues_", fluid, ".xlsx"))
    }
    
    results[[fluid]] <- list(
      pvals = pvals,
      data = df,
      stats = stats,
      pvals_adjusted = pvals_adj,
      data_adjusted = df_fluid_adj,
      stats_adj = stats_adj
    )
    
    # Top 15 plot (violin)
    p_top15 <- plot_top_proteins_violin(df, stats, td, fluid,LOD = TRUE,
                                        label_ids = label_ids, type_levels = type_levels,
                                        fill_colors = fill_colors, color_colors = color_colors,
                                        keep_comparisons = keep_comparisons)
    
    if(!high_detectability) {
      ggsave(paste0("plots/boxplots_", fluid, "/", prefix, "_Top15_LOD_", fluid, label_suffix, ".pdf"),
             p_top15, width = 15, height = 18, device = cairo_pdf, family = "DejaVu Sans")
    }
    
    p_top15_adj <- plot_top_proteins_violin(df_fluid_adj, stats_adj, td, fluid,adjusted = TRUE,
                                            label_ids = label_ids, type_levels = type_levels,
                                            fill_colors = fill_colors, color_colors = color_colors,
                                            keep_comparisons = keep_comparisons)
    
    if(!high_detectability) {
      ggsave(paste0("plots/boxplots_", fluid, "/", prefix, "_Top15_", fluid, "_adj", label_suffix, ".pdf"),
             p_top15_adj, width = 15, height = 18, device = cairo_pdf, family = "DejaVu Sans")
    }
    
    # All proteins (multi-page PDF)
    targets <- unique(df$Target)
    
    if(!high_detectability) {
      cairo_pdf(paste0("plots/boxplots_", fluid,"/", prefix, "_ALLproteins_LOD_", fluid, "_others", label_suffix, ".pdf"),
                width = 6, height = 5.7, family = "DejaVu Sans")
      for (t in targets) {
        p <- plot_single_protein_violin(df, stats, td, fluid, t,LOD = TRUE,
                                        label_ids = label_ids, type_levels = type_levels,
                                        fill_colors = fill_colors, color_colors = color_colors,
                                        keep_comparisons = keep_comparisons)
        print(p)
      }
      dev.off()
    }
    
    targets <- unique(df_fluid_adj$Target)
    
    if(!high_detectability) {
      cairo_pdf(paste0("plots/boxplots_", fluid,"/", prefix, "_ALLproteins_", fluid, "_others_adj", label_suffix, ".pdf"),
                width = 6, height = 5.7, family = "DejaVu Sans")
      for (t in targets) {
        p <- plot_single_protein_violin(df_fluid_adj, stats_adj, td, fluid, t,adjusted = TRUE,
                                        label_ids = label_ids, type_levels = type_levels,
                                        fill_colors = fill_colors, color_colors = color_colors,
                                        keep_comparisons = keep_comparisons)
        print(p)
      }
      dev.off()
    }
    
  }
  
  return(results)
}

## 10. PCA per fluid labelled based on status
run_pca <- function(df, matrix_type) {
  df_matrix <- df %>%
    filter(SampleMatrixType == matrix_type) %>%
    select(SampleName, ParticipantCode, Target, NPQ, type, subtype, age, sex, center)
  
  # Reshape wide
  df_wide <- df_matrix %>%
    pivot_wider(
      names_from = Target,
      values_from = NPQ,
      values_fill = 0
    )
  
  meta <- df_wide %>% select(SampleName, ParticipantCode,type, subtype,age, sex, center)
  X <- df_wide %>% select(-SampleName, -ParticipantCode,-type, -subtype,-center,-age,-sex)
  
  X <- X %>% select(where(~ {
    s <- sd(.x, na.rm = TRUE)
    !is.na(s) && s > 0
  }))
  
  # PCA
  pca <- prcomp(X, scale. = TRUE)
  
  scores <- as_tibble(pca$x[, 1:2]) %>%
    bind_cols(meta)
  
  list(scores = scores, pca = pca)
}

run_pca_adjusted <- function(df, matrix_type) {
  df_matrix <- df %>%
    filter(SampleMatrixType == matrix_type) %>%
    select(SampleName,ParticipantCode, Target, NPQ_adj, type, subtype,age,sex,center)
  
  # Reshape wide
  df_wide <- df_matrix %>%
    pivot_wider(
      names_from = Target,
      values_from = NPQ_adj,
      values_fill = 0
    )
  
  meta <- df_wide %>% select(SampleName,ParticipantCode, type, subtype,center,age, sex, center)
  X <- df_wide %>% select(-SampleName, -ParticipantCode,-type, -subtype,-center,-age, -sex)
  
  X <- X %>% select(where(~ {
    s <- sd(.x, na.rm = TRUE)
    !is.na(s) && s > 0
  }))
  
  # PCA
  pca <- prcomp(X, scale. = TRUE)
  
  scores <- as_tibble(pca$x[, 1:2]) %>%
    bind_cols(meta)
  
  list(scores = scores, pca = pca)
}

# 11: Plot function for PCA
plot_pca <- function(pca_res, title, type_center = "type",label=FALSE) {
  pca <- pca_res$pca
  scores <- pca_res$scores %>%
    mutate(
      subtype = factor(
        subtype,
        levels = c("No subtype", "C9orf72", "SOD1", "TARDBP","others")
      )
    )
  
  if(type_center == "type"){
    p <- ggplot(scores, aes(x = PC1, y = PC2, color = type, shape = subtype)) +
      geom_point(size = 5, alpha = 0.8) +
      scale_color_manual(values = c(
        'CTR'    = '#6F8EB2',
        'ALS'    = '#B2936F',
        'PGMC'   = '#ad5291',
        'mimic'  = '#62cda9',
        'C9orf72' = '#55aa82',
        'SOD1' = '#4661b9',
        'TARDBP' = '#B99E46',
        'others' = '#888888'
      )) +
      theme_minimal(base_size = 16) +
      labs(
        title = paste("PCA -", title),
        x = paste0("PC1 (", round(100 * summary(pca)$importance[2,1], 1), "%)"),
        y = paste0("PC2 (", round(100 * summary(pca)$importance[2,2], 1), "%)")
      ) +
      theme(
        text = element_text(size = 16),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 16),          # Axis tick labels
        plot.title = element_text(size = 18, hjust = 0.5,face = "bold"),
        legend.title = element_text(size = 17),
        legend.text = element_text(size = 16)
      )
    if (label) {
      p <- p + geom_text_repel(aes(label = ParticipantCode), size = 4)
    }
    p
  } else{
    p <- ggplot(scores, aes(x = PC1, y = PC2, color = center)) +
      geom_point(size = 5, alpha = 0.8) +
      theme_minimal(base_size = 16) +
      labs(
        title = paste0("PCA -", title," by center"),
        x = paste0("PC1 (", round(100 * summary(pca)$importance[2,1], 1), "%)"),
        y = paste0("PC2 (", round(100 * summary(pca)$importance[2,2], 1), "%)")
      ) +
      theme(
        text = element_text(size = 16),               # Base font size for everything
        axis.title = element_text(size = 18),         # Axis titles
        axis.text = element_text(size = 16),          # Axis tick labels
        plot.title = element_text(size = 18, hjust = 0.5,face = "bold"),
        legend.title = element_text(size = 17),
        legend.text = element_text(size = 16)
      )
    if (label) {
      p <- p + geom_text_repel(aes(label = ParticipantCode), size = 4)
    }
    p
  }
}

# 12: PCA all together
run_pca_all <- function(df) {
  
  # Ensure NPQ is numeric
  df <- df %>%
    mutate(NPQ = suppressWarnings(as.numeric(NPQ)))
  
  # Reshape wide
  df_wide <- df %>%
    tidyr::pivot_wider(
      names_from = Target,
      values_from = NPQ,
      values_fill = 0
    )
  
  # Metadata
  meta <- df_wide %>%
    dplyr::select(SampleName, SampleMatrixType,ParticipantCode)
  
  # Numeric matrix for PCA
  X <- df_wide %>%
    dplyr::select(-SampleName, -SampleMatrixType,-ParticipantCode)
  
  # Force numeric (some columns may still be character/factor)
  X <- X %>% mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
  
  X <- X %>% select(where(~ {
    s <- sd(.x, na.rm = TRUE)
    !is.na(s) && s > 0
  }))
  
  
  # Drop columns with all NA or zero variance
  X <- X %>%
    dplyr::select(where(~ {
      all_na <- all(is.na(.x))
      s <- sd(.x, na.rm = TRUE)
      !all_na && !is.na(s) && s > 0
    }))
  
  
  # Replace remaining NA with 0 
  X[is.na(X)] <- 0
  X <- X[,!names(X) %in% c("APOE4","CRP")]
  
  # PCA
  pca <- prcomp(X, scale. = TRUE)
  
  scores <- as_tibble(pca$x[, 1:2]) %>%
    bind_cols(meta)
  
  list(scores = scores, pca = pca)
}

run_pca_all_adjusted <- function(df) {
  
  # Ensure NPQ is numeric
  df <- df %>%
    mutate(NPQ_adj = suppressWarnings(as.numeric(NPQ_adj)))
  
  # Reshape wide
  df_wide <- df %>%
    tidyr::pivot_wider(
      names_from = Target,
      values_from = NPQ_adj,
      values_fill = 0
    )
  
  # Metadata
  meta <- df_wide %>%
    dplyr::select(SampleName, SampleMatrixType,ParticipantCode)
  
  # Numeric matrix for PCA
  X <- df_wide %>%
    dplyr::select(-SampleName, -SampleMatrixType,-ParticipantCode)
  
  # Force numeric (some columns may still be character/factor)
  X <- X %>% mutate(across(everything(), ~ suppressWarnings(as.numeric(.x))))
  
  # X <- X %>% select(where(~ {
  #   s <- sd(.x, na.rm = TRUE)
  #   !is.na(s) && s > 0
  # }))
  # 
  
  # Drop columns with all NA or zero variance
  X <- X %>%
    dplyr::select(where(~ {
      all_na <- all(is.na(.x))
      s <- sd(.x, na.rm = TRUE)
      !all_na && !is.na(s) && s > 0
    }))
  
  # Replace remaining NA with 0 
  X[is.na(X)] <- 0
  X <- X[,!names(X) %in% c("APOE4","CRP")]
  
  # PCA
  pca <- prcomp(X, scale. = TRUE)
  
  scores <- as_tibble(pca$x[, 1:2]) %>%
    bind_cols(meta)
  
  list(scores = scores, pca = pca)
}

my_colors_all <- c(
  'CSF'    = '#1B9E77',
  'PLASMA' = '#D95F02',
  'SERUM'  = '#7570B3'
)

plot_pca_all = function(pca_res,label = FALSE) {
  pca <- pca_res$pca
  scores <- pca_res$scores
  p <- ggplot(scores, aes(x = PC1, y = PC2, color = SampleMatrixType)) +
    geom_point(size = 5, alpha = 0.8) +
    scale_color_manual(values = my_colors_all) +
    theme_minimal(base_size = 16) +
    labs(
      title = "PCA with all fluids",
      x = paste0("PC1 (", round(100 * summary(pca)$importance[2,1],1), "%)"),
      y = paste0("PC2 (", round(100 * summary(pca)$importance[2,2],1), "%)"),
      color = "Fluid"
    ) +
    theme(
      text = element_text(size = 16),
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 16),
      plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
      legend.title = element_text(size = 17),
      legend.text = element_text(size = 16)
    )
  if (label) {
    p <- p + geom_text_repel(aes(label = ParticipantCode), size = 4)
  }
  p
}

# 13: boxplots with PGMC that converted
plot_boxplots_with_labels <- function(results, td, prefix, label_ids,
                                      type_levels = NULL,
                                      fill_colors = NULL, color_colors = NULL,
                                      keep_comparisons = NULL) {
  
  fluids <- c("CSF", "SERUM", "PLASMA")
  
  for (fluid in fluids) {
    
    res <- results[[fluid]]
    if (is.null(res)) next
    
    df        <- res$data
    stats     <- res$stats
    df_adj    <- res$data_adjusted
    stats_adj <- res$stats_adj
    
    # Top 15 (raw)
    p_top15 <- plot_top_proteins_violin(df, stats, td, fluid, LOD = TRUE,
                                        label_ids = label_ids, type_levels = type_levels,
                                        fill_colors = fill_colors, color_colors = color_colors,
                                        keep_comparisons = keep_comparisons)
    if (!is.null(p_top15)) {
      ggsave(paste0("plots/boxplots_", fluid, "/", prefix, "_Top15_LOD_", fluid, "_labelled.pdf"),
             p_top15, width = 15, height = 18, device = cairo_pdf, family = "DejaVu Sans")
    }
    
    # Top 15 (adjusted)
    p_top15_adj <- plot_top_proteins_violin(df_adj, stats_adj, td, fluid, adjusted = TRUE,
                                            label_ids = label_ids, type_levels = type_levels,
                                            fill_colors = fill_colors, color_colors = color_colors,
                                            keep_comparisons = keep_comparisons)
    if (!is.null(p_top15_adj)) {
      ggsave(paste0("plots/boxplots_", fluid, "/", prefix, "_Top15_", fluid, "_adj_labelled.pdf"),
             p_top15_adj, width = 15, height = 18, device = cairo_pdf, family = "DejaVu Sans")
    }
    
    # All proteins, raw (multi-page PDF)
    targets <- unique(df$Target)
    cairo_pdf(paste0("plots/boxplots_", fluid, "/", prefix, "_ALLproteins_LOD_", fluid, "_others_labelled.pdf"),
              width = 6, height = 5.7, family = "DejaVu Sans")
    for (t in targets) {
      p <- plot_single_protein_violin(df, stats, td, fluid, t, LOD = TRUE,
                                      label_ids = label_ids, type_levels = type_levels,
                                      fill_colors = fill_colors, color_colors = color_colors,
                                      keep_comparisons = keep_comparisons)
      print(p)
    }
    dev.off()
    
    # All proteins, adjusted (multi-page PDF)
    targets_adj <- unique(df_adj$Target)
    cairo_pdf(paste0("plots/boxplots_", fluid, "/", prefix, "_ALLproteins_", fluid, "_others_adj_labelled.pdf"),
              width = 6, height = 5.7, family = "DejaVu Sans")
    for (t in targets_adj) {
      p <- plot_single_protein_violin(df_adj, stats_adj, td, fluid, t, adjusted = TRUE,
                                      label_ids = label_ids, type_levels = type_levels,
                                      fill_colors = fill_colors, color_colors = color_colors,
                                      keep_comparisons = keep_comparisons)
      print(p)
    }
    dev.off()
  }
  
  invisible(NULL)
}

###############################################################################
# Run pipeline
###############################################################################

## 1. All samples
results_ALL <- run_full_pipeline(
  protein_data    = protein_data,
  sample_map      = samples_ID_type %>% 
    mutate(subtype = type,
           center = dplyr::case_when(
           grepl("TR", ParticipantCode) ~ "Turkey",
           grepl("CH", ParticipantCode) ~ "Switzerland",
           grepl("DE", ParticipantCode) ~ "Germany",
           grepl("SK", ParticipantCode) ~ "Slovakia",
           grepl("FR", ParticipantCode) ~ "France",
           grepl("IL", ParticipantCode) ~ "Israel",
           TRUE                 ~ NA_character_
         )) %>%
    left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)),
  td              = td %>% left_join(target_detectability_extra %>% select(Target,ProjectLOD)) %>%
    select(SampleMatrixType,Target,TargetLOD_NPQ,ProjectLOD) %>% distinct(),
  prefix          = "ALLsamples"
)

## 1.1 All samples (high detectable - deprecated)
# protein_data_high_detectability = protein_data %>%
#   left_join(detectability_summary %>% 
#               select(SampleMatrixType,Target,detectability)) %>%
#   filter(detectability == "high")
#   
# results_ALL_high_detectability <- run_full_pipeline(
#   protein_data    = protein_data_high_detectability,
#   sample_map      = samples_ID_type %>% 
#     mutate(subtype = type,
#            center = dplyr::case_when(
#              grepl("TR", ParticipantCode) ~ "Turkey",
#              grepl("CH", ParticipantCode) ~ "Switzerland",
#              grepl("DE", ParticipantCode) ~ "Germany",
#              grepl("SK", ParticipantCode) ~ "Slovakia",
#              grepl("FR", ParticipantCode) ~ "France",
#              grepl("IL", ParticipantCode) ~ "Israel",
#              TRUE                 ~ NA_character_
#            )) %>%
#     left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)),
#   td              = td %>% left_join(target_detectability_extra %>% select(Target,ProjectLOD)) %>%
#     select(SampleMatrixType,Target,TargetLOD_NPQ,ProjectLOD) %>% distinct(),
#   prefix          = "ALLsamples",
#   high_detectability = TRUE
# )

## 2. PGMC mutation analysis 
results_PGMC <- run_full_pipeline(
  protein_data = protein_data,
  sample_map   = samples_PGMC_CTR_ID_type %>% 
    mutate(subtype = type,
           center = dplyr::case_when(
             grepl("TR", ParticipantCode) ~ "Turkey",
             grepl("CH", ParticipantCode) ~ "Switzerland",
             grepl("DE", ParticipantCode) ~ "Germany",
             grepl("SK", ParticipantCode) ~ "Slovakia",
             grepl("FR", ParticipantCode) ~ "France",
             grepl("IL", ParticipantCode) ~ "Israel",
             TRUE                 ~ NA_character_
           )) %>%
    #filter(!type %in% c("FUS","UBQLN2","FIG4","other")),
    mutate(type = ifelse(type %in% c("FUS","UBQLN2","FIG4","Other"),"others",type)) %>%
    left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)),
  td           = td %>% left_join(target_detectability_extra %>% select(Target,ProjectLOD)) %>%
    select(SampleMatrixType,Target,TargetLOD_NPQ,ProjectLOD) %>% distinct(),
  prefix       = "PGMCvsCTR"
)

## 2.1 All samples (high detectable - deprecated)
# results_PGMC_high_detectability <- run_full_pipeline(
#   protein_data = protein_data_high_detectability,
#   sample_map   = samples_PGMC_CTR_ID_type %>% 
#     mutate(subtype = type,
#            center = dplyr::case_when(
#              grepl("TR", ParticipantCode) ~ "Turkey",
#              grepl("CH", ParticipantCode) ~ "Switzerland",
#              grepl("DE", ParticipantCode) ~ "Germany",
#              grepl("SK", ParticipantCode) ~ "Slovakia",
#              grepl("FR", ParticipantCode) ~ "France",
#              grepl("IL", ParticipantCode) ~ "Israel",
#              TRUE                 ~ NA_character_
#            )) %>%
#     #filter(!type %in% c("FUS","UBQLN2","FIG4","other")),
#     mutate(type = ifelse(type %in% c("FUS","UBQLN2","FIG4","other"),"others",type)) %>%
#     left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)),
#   td           = td %>% left_join(target_detectability_extra %>% select(Target,ProjectLOD)) %>%
#     select(SampleMatrixType,Target,TargetLOD_NPQ,ProjectLOD) %>% distinct(),
#   prefix       = "PGMCvsCTR",
#   high_detectability = TRUE
# )

###############################################################################
## 2.2 Converted PGMCs (DE102, TR119, TR122, TR112)
converted_pgmc_ids <- c("DE102", "TR119", "TR122", "TR112")
td_pgmc_converted <- td %>%
  left_join(target_detectability_extra %>% select(Target, ProjectLOD)) %>%
  select(SampleMatrixType, Target, TargetLOD_NPQ, ProjectLOD) %>%
  distinct()

# boxplots with PGMC notd 
plot_boxplots_with_labels(
  results   = results_ALL,
  td        = td_pgmc_converted,
  prefix    = "ALLsamples",
  label_ids = converted_pgmc_ids
)

plot_boxplots_with_labels(
  results   = results_PGMC,
  td        = td_pgmc_converted,
  prefix    = "PGMCvsCTR",
  label_ids = converted_pgmc_ids
)

# comparisons of PGMC converted vs other (ALS, CTR, PGMC not converted)
message("Unique `type` values in samples_ID_type: ",
        paste(sort(unique(as.character(samples_ID_type$type))), collapse = ", "))
message("Converted IDs matched in samples_ID_type$ParticipantCode: ",
        paste(intersect(converted_pgmc_ids, trimws(as.character(samples_ID_type$ParticipantCode))),
              collapse = ", "),
        " (expected all 4: ", paste(converted_pgmc_ids, collapse = ", "), ")")

samples_ID_type_converted <- samples_ID_type %>%
  mutate(
    ParticipantCode_clean = trimws(as.character(ParticipantCode)),
    type_clean = toupper(trimws(as.character(type))),
    type = dplyr::case_when(
      ParticipantCode_clean %in% converted_pgmc_ids ~ "PGMC_converted",
      type_clean == "PGMC" ~ "PGMC_nonconverted",
      TRUE ~ type
    )
  ) %>%
  select(-ParticipantCode_clean, -type_clean) %>%
  filter(type %in% c("CTR", "ALS", "PGMC_nonconverted", "PGMC_converted"))

print(table(samples_ID_type_converted$type))

results_PGMC_converted <- run_full_pipeline(
  protein_data = protein_data,
  sample_map   = samples_ID_type_converted %>%
    mutate(subtype = type,
           center = dplyr::case_when(
             grepl("TR", ParticipantCode) ~ "Turkey",
             grepl("CH", ParticipantCode) ~ "Switzerland",
             grepl("DE", ParticipantCode) ~ "Germany",
             grepl("SK", ParticipantCode) ~ "Slovakia",
             grepl("FR", ParticipantCode) ~ "France",
             grepl("IL", ParticipantCode) ~ "Israel",
             TRUE                 ~ NA_character_
           )) %>%
    left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)),
  td           = td_pgmc_converted,
  prefix       = "PGMCconverted",
  type_levels  = c("CTR", "PGMC_nonconverted", "PGMC_converted", "ALS"),
  fill_colors  = c('PGMC_nonconverted' = '#ad5291', 'PGMC_converted' = '#d62839'),
  color_colors = c('PGMC_nonconverted' = '#ad5291', 'PGMC_converted' = '#d62839'),
  keep_comparisons = c("ALS PGMC_converted",
                       "PGMC_nonconverted PGMC_converted",
                       "CTR PGMC_converted")
)

## 3. Final boxplot compilation with raw and adjusted values for each protein 
all_proteins <- unique(results_ALL$PLASMA$data$Target)

fluids <- c("PLASMA", "SERUM", "CSF")
rows <- c("all_samples", "PGMC_subgroups")

plot_config <- expand.grid(
  fluid = fluids,
  row = rows,
  stringsAsFactors = FALSE)

td_joined <- td %>%
  left_join(
    target_detectability_extra %>% select(Target, ProjectLOD),
    by = "Target")

# 3.1: raw values
cairo_pdf("plots/combined_boxplots_all_fluids_groups_raw.pdf",
          width = 14, height = 12, family = "DejaVu Sans")

for(protein_name in all_proteins) {
  
  plot_list <- lapply(seq_len(nrow(plot_config)), function(i) {
    row_type <- plot_config$row[i]
    fluid <- plot_config$fluid[i]
    
    if (row_type == "all_samples") {
      df_plot <- results_ALL[[fluid]]$data
      stats_plot <- results_ALL[[fluid]]$stats
    } else {
      df_plot <- results_PGMC[[fluid]]$data %>%
        mutate(subtype = ifelse(ParticipantCode %in% c("TR115","TR116","TR117"),
                                "ANXA11",
                                ifelse(ParticipantCode %in% c("TR130","TR129"),
                                       "HSPB1",subtype)))
      stats_plot <- results_PGMC[[fluid]]$stats
    }
    
    plot_single_protein_violin(
      df_plot,
      stats_plot,
      td = td_joined,
      fluid,
      protein_name
    ) + ggtitle(fluid)
    
  })
  
  
  grid.arrange(
    grobs = plot_list,
    nrow = 2,
    ncol = 3,
    top = textGrob(
      protein_name,
      gp = gpar(fontface = "bold", fontsize = 20)
    )
  )
}
dev.off()

# 3.2: adjusted values
cairo_pdf("plots/combined_boxplots_all_fluids_groups_adjusted.pdf",
          width = 14, height = 12, family = "DejaVu Sans")

for(protein_name in all_proteins) {
  
  plot_list <- lapply(seq_len(nrow(plot_config)), function(i) {
    row_type <- plot_config$row[i]
    fluid <- plot_config$fluid[i]
    
    if (row_type == "all_samples") {
      df_plot <- results_ALL[[fluid]]$data_adjusted
      stats_plot <- results_ALL[[fluid]]$stats_adj
    } else {
      df_plot <- results_PGMC[[fluid]]$data_adjusted  %>%
        mutate(subtype = ifelse(ParticipantCode %in% c("TR115","TR116","TR117"),
                                "ANXA11",
                                ifelse(ParticipantCode %in% c("TR130","TR129"),
                                       "HSPB1",subtype)))
      stats_plot <- results_PGMC[[fluid]]$stats_adj
    }
    
    plot_single_protein_violin(
      df_plot,
      stats_plot,
      td = td_joined,
      fluid,
      protein_name,adjusted = TRUE) + 
      ggtitle(fluid)
    
  })
  
  
  grid.arrange(
    grobs = plot_list,
    nrow = 2,
    ncol = 3,
    top = textGrob(
      protein_name,
      gp = gpar(fontface = "bold", fontsize = 20)
    )
  )
}
dev.off()

# 3.3: raw values - raincloud plots
cairo_pdf("plots/combined_raincloud_all_fluids_groups_raw.pdf",
          width = 14, height = 12, family = "DejaVu Sans")

for (protein_name in all_proteins) {
  
  plot_list <- lapply(seq_len(nrow(plot_config)), function(i) {
    row_type <- plot_config$row[i]
    fluid    <- plot_config$fluid[i]
    
    if (row_type == "all_samples") {
      df_plot    <- results_ALL[[fluid]]$data
      stats_plot <- results_ALL[[fluid]]$stats
    } else {
      df_plot    <- results_PGMC[[fluid]]$data  %>%
        mutate(subtype = ifelse(ParticipantCode %in% c("TR115","TR116","TR117"),
                                "ANXA11",
                                ifelse(ParticipantCode %in% c("TR130","TR129"),
                                       "HSPB1",subtype)))
      stats_plot <- results_PGMC[[fluid]]$stats
    }
    
    plot_single_protein_raincloud(
      df_plot, stats_plot,
      td = td_joined, fluid, protein_name
    ) + ggtitle(fluid)
  })
  
  grid.arrange(
    grobs = plot_list, nrow = 2, ncol = 3,
    top = textGrob(protein_name, gp = gpar(fontface = "bold", fontsize = 20))
  )
}
dev.off()

# 3.4: adjusted values - raincloud plots
cairo_pdf("plots/combined_raincloud_all_fluids_groups_adjusted.pdf",
          width = 14, height = 12, family = "DejaVu Sans")

for (protein_name in all_proteins) {
  
  plot_list <- lapply(seq_len(nrow(plot_config)), function(i) {
    row_type <- plot_config$row[i]
    fluid    <- plot_config$fluid[i]
    
    if (row_type == "all_samples") {
      df_plot    <- results_ALL[[fluid]]$data_adjusted
      stats_plot <- results_ALL[[fluid]]$stats_adj
    } else {
      df_plot    <- results_PGMC[[fluid]]$data_adjusted  %>%
        mutate(subtype = ifelse(ParticipantCode %in% c("TR115","TR116","TR117"),
                                "ANXA11",
                                ifelse(ParticipantCode %in% c("TR130","TR129"),
                                       "HSPB1",subtype)))
      stats_plot <- results_PGMC[[fluid]]$stats_adj
    }
    
    plot_single_protein_raincloud(
      df_plot, stats_plot,
      td = td_joined, fluid, protein_name, adjusted = TRUE
    ) + ggtitle(fluid)
  })
  
  grid.arrange(
    grobs = plot_list, nrow = 2, ncol = 3,
    top = textGrob(protein_name, gp = gpar(fontface = "bold", fontsize = 20))
  )
}
dev.off()

## 4. PCA by fluid and subtypes 
protein_data_PCA <- protein_data_IDs %>%
  left_join(samples_PGMC_CTR_ID_type %>% rename(subtype = type,
                                                SampleName = `Sample ID`)) %>%
  left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)) %>%
  mutate(
    subtype = ifelse(subtype == "CTR" | is.na(subtype), "No subtype",
                     ifelse(subtype %in% c("FUS","UBQLN2","FIG4","Other"),"others",subtype)),
    center = dplyr::case_when(
      grepl("TR", ParticipantCode) ~ "Turkey",
      grepl("CH", ParticipantCode) ~ "Switzerland",
      grepl("DE", ParticipantCode) ~ "Germany",
      grepl("SK", ParticipantCode) ~ "Slovakia",
      grepl("FR", ParticipantCode) ~ "France",
      grepl("IL", ParticipantCode) ~ "Israel",
      TRUE                 ~ NA_character_
    )
  )

fluids <- c("SERUM", "PLASMA", "CSF")

subtypes_counts <- bind_rows(
  lapply(fluids, function(f) count_subtypes_per_fluid(protein_data_PCA, f))
)

sample_counts = rbind(sample_counts,subtypes_counts %>% rename(type = subtype)) %>%
  arrange(biofluid) %>%
  filter(type != "No subtype")

writexl::write_xlsx(sample_counts, "results/samples_biofluid_overview.xlsx")

protein_data_clean <- protein_data_PCA %>% filter(!is.na(type))

# data not adjusted
matrices <- unique(protein_data_clean$SampleMatrixType)
pca_results_subtype <- lapply(matrices, function(m) run_pca(protein_data_clean, m))
names(pca_results_subtype) <- matrices

plots_subtype <- lapply(names(pca_results_subtype), 
                        function(m) plot_pca(pca_results_subtype[[m]], m))

pdf("plots/PCA_plots/PCA_SERUM_subtype.pdf", width = 8, height = 6.5) 
plots_subtype[[which(names(pca_results_subtype)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_subtype.pdf", width = 8, height = 6.5)
plots_subtype[[which(names(pca_results_subtype)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_subtype.pdf", width = 8, height = 6.5)
plots_subtype[[which(names(pca_results_subtype)=="CSF")]]
dev.off()

plots_subtype_label <- lapply(names(pca_results_subtype), 
                        function(m) plot_pca(pca_results_subtype[[m]], m,label = TRUE))

pdf("plots/PCA_plots/PCA_SERUM_subtype_label.pdf", width = 8, height = 6.5) 
plots_subtype_label[[which(names(pca_results_subtype)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_subtype_label.pdf", width = 8, height = 6.5)
plots_subtype_label[[which(names(pca_results_subtype)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_subtype_label.pdf", width = 8, height = 6.5)
plots_subtype_label[[which(names(pca_results_subtype)=="CSF")]]
dev.off()

plots_center <- lapply(names(pca_results_subtype), 
                        function(m) plot_pca(pca_results_subtype[[m]], m,type_center = "center"))

pdf("plots/PCA_plots/PCA_SERUM_center.pdf", width = 8, height = 6.5) 
plots_center[[which(names(pca_results_subtype)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_center.pdf", width = 8, height = 6.5)
plots_center[[which(names(pca_results_subtype)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_center.pdf", width = 8, height = 6.5)
plots_center[[which(names(pca_results_subtype)=="CSF")]]
dev.off()

plots_center_label <- lapply(names(pca_results_subtype), 
                       function(m) plot_pca(pca_results_subtype[[m]], m,
                                            type_center = "center",label = TRUE))

pdf("plots/PCA_plots/PCA_SERUM_center_label.pdf", width = 8, height = 6.5) 
plots_center_label[[which(names(pca_results_subtype)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_center_label.pdf", width = 8, height = 6.5)
plots_center_label[[which(names(pca_results_subtype)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_center_label.pdf", width = 8, height = 6.5)
plots_center_label[[which(names(pca_results_subtype)=="CSF")]]
dev.off()

pca_results_subtype_adj <- lapply(matrices, function(m) 
  run_pca_adjusted(remove_effect_covariates(protein_data_clean,keep = "type"), m))
names(pca_results_subtype_adj) <- matrices

plots_subtype_adj <- lapply(names(pca_results_subtype_adj), 
                        function(m) plot_pca(pca_results_subtype_adj[[m]], m))

pdf("plots/PCA_plots/PCA_SERUM_subtype_adjusted.pdf", width = 8, height = 6.5) 
plots_subtype_adj[[which(names(pca_results_subtype_adj)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_subtype_adjusted.pdf", width = 8, height = 6.5)
plots_subtype_adj[[which(names(pca_results_subtype_adj)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_subtype_adjusted.pdf", width = 8, height = 6.5)
plots_subtype_adj[[which(names(pca_results_subtype_adj)=="CSF")]]
dev.off()

plots_subtype_adj_label <- lapply(names(pca_results_subtype_adj), 
                            function(m) plot_pca(pca_results_subtype_adj[[m]], m,
                                                 label = TRUE))

pdf("plots/PCA_plots/PCA_SERUM_subtype_adjusted_label.pdf", width = 8, height = 6.5) 
plots_subtype_adj_label[[which(names(pca_results_subtype_adj)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_subtype_adjusted_label.pdf", width = 8, height = 6.5)
plots_subtype_adj_label[[which(names(pca_results_subtype_adj)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_subtype_adjusted_label.pdf", width = 8, height = 6.5)
plots_subtype_adj_label[[which(names(pca_results_subtype_adj)=="CSF")]]
dev.off()

plots_center_adj <- lapply(names(pca_results_subtype_adj), 
                       function(m) plot_pca(pca_results_subtype_adj[[m]], m,type_center = "center"))

pdf("plots/PCA_plots/PCA_SERUM_center_adjusted.pdf", width = 8, height = 6.5) 
plots_center_adj[[which(names(pca_results_subtype_adj)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_center_adjusted.pdf", width = 8, height = 6.5)
plots_center_adj[[which(names(pca_results_subtype_adj)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_center_adjusted.pdf", width = 8, height = 6.5)
plots_center_adj[[which(names(pca_results_subtype_adj)=="CSF")]]
dev.off()

plots_center_adj_label <- lapply(names(pca_results_subtype_adj), 
                           function(m) plot_pca(pca_results_subtype_adj[[m]], m,
                                                type_center = "center",label = TRUE))

pdf("plots/PCA_plots/PCA_SERUM_center_adjusted_label.pdf", width = 8, height = 6.5) 
plots_center_adj_label[[which(names(pca_results_subtype_adj)=="SERUM")]] 
dev.off()
pdf("plots/PCA_plots/PCA_PLASMA_center_adjusted_label.pdf", width = 8, height = 6.5)
plots_center_adj_label[[which(names(pca_results_subtype_adj)=="PLASMA")]]
dev.off()
pdf("plots/PCA_plots/PCA_CSF_center_adjusted_label.pdf", width = 8, height = 6.5)
plots_center_adj_label[[which(names(pca_results_subtype_adj)=="CSF")]]
dev.off()


## 5. PCA all biofluids together
protein_data_PCA_all <- protein_data_IDs %>%
  left_join(Sex_age_all_participants %>% dplyr::rename(PatientID = Pseudonyme)) %>%
  mutate(
    center = dplyr::case_when(
      grepl("TR", ParticipantCode) ~ "Turkey",
      grepl("CH", ParticipantCode) ~ "Switzerland",
      grepl("DE", ParticipantCode) ~ "Germany",
      grepl("SK", ParticipantCode) ~ "Slovakia",
      grepl("FR", ParticipantCode) ~ "France",
      grepl("IL", ParticipantCode) ~ "Israel",
      TRUE                 ~ NA_character_
    )) %>%
  filter(SampleMatrixType %in% c("CSF","SERUM","PLASMA")) %>%
  select(SampleName, ParticipantCode,Target, NPQ, SampleMatrixType,sex,age,center)

protein_data_PCA_all = protein_data_PCA_all[protein_data_PCA_all$ParticipantCode %in% protein_data_clean$ParticipantCode,]

# -> without adjustment
pca_results_all <- run_pca_all(protein_data_PCA_all %>% 
                                 select(SampleName, ParticipantCode,Target, NPQ, SampleMatrixType) %>%
                                 distinct())
pdf("plots/PCA_plots/PCA_all_fluids.pdf", width = 8, height = 6.5)
plot_pca_all(pca_results_all)
dev.off()

pdf("plots/PCA_plots/PCA_all_fluids_label.pdf", width = 8, height = 6.5)
plot_pca_all(pca_results_all,label = TRUE)
dev.off()

# -> with adjustment 
pca_results_all_adj <- run_pca_all_adjusted(remove_effect_covariates(protein_data_PCA_all %>%
                                                                       distinct(),keep = "SampleMatrixType") %>% 
                                              select(SampleName, ParticipantCode,Target, NPQ_adj, SampleMatrixType) %>%
                                              distinct())
pdf("plots/PCA_plots/PCA_all_fluids_adjusted.pdf", width = 8, height = 6.5)
plot_pca_all(pca_results_all_adj)
dev.off()

pdf("plots/PCA_plots/PCA_all_fluids_adjusted_label.pdf", width = 8, height = 6.5)
plot_pca_all(pca_results_all_adj,label = TRUE)
dev.off()
