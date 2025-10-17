#------------------------------Essential Library-----------------------------

all_packages <- c("shiny","ggplot2", "readxl", "dplyr", "DT", "shinyWidgets", "ggbeeswarm", 
                  "cowplot", "purrr",  "pheatmap", "reshape2", "ggpubr", "matrixStats", 
                  "RColorBrewer", "caret", "ggraph",  "igraph", "corrr", "tidyr", "stringr", 
                  "tidyverse", "ggsci", "patchwork", "scales",  "rstatix", "writexl", 
                  "viridis", "vip", "extrafont", "circlize", "gridExtra",  "Hmisc", "DMwR2", 
                  "shinycssloaders", "remotes", "ropls", "GeneNet", "ComplexHeatmap","shinythemes", "bslib")
invisible(lapply(all_packages, library, character.only = TRUE))

#-------------------------------Essential Functions--------------------------

dataprocessing = function(data, grouplist, colstart, sdthresh, subsd,valuebelowzero, applypbs){
  # perform averaging of the technical dupilcates
  
  data_mean <- data %>%
    group_by(!!!syms(grouplist)) %>%
    summarise_all(mean, na.rm = TRUE)
  
  # Step 2: Also calculate SD for filtering
  data_sd <- data %>%
    group_by(!!!syms(grouplist)) %>%
    summarise_all(sd, na.rm = TRUE)
  
  data_sd[is.na(data_sd)] = 0
  
  data_combined <- left_join(data_mean, data_sd, 
                             by = c(paste0(grouplist)), 
                             suffix = c("_mean", "_sd"))
  
  # Step 3: Reshape back to wide format with feature names like IgG1_WT_Spike_mean, IgG1_WT_Spike_sd
  
  filtered_data <- data_combined
  
  mean_cols <- grep("_mean$", names(filtered_data), value = TRUE)
  
  for (mean_col in mean_cols) {
    sd_col <- sub("_mean$", "_sd", mean_col)
    
    if (sd_col %in% names(filtered_data)) {
      # Set values to NA where SD > 30% of mean
      filter_idx <- which(filtered_data[[sd_col]] > sdthresh * filtered_data[[mean_col]])
      filtered_data[filter_idx, mean_col] <- NA
    }
  }
  
  filtered_data = filtered_data[, -which(grepl("_sd", colnames(filtered_data)))]
  colnames(filtered_data) = gsub("_mean", "", colnames(filtered_data))
  
  
  #Step4: generate baseline dataset
  if ("PBS" %in% data_combined$Sample_ID) {
    pbs_data <- data_combined %>% filter(Sample_ID == "PBS")
  } else {
    pbs_data <- data_combined %>%
      ungroup() %>%
      slice(0) %>%  
      add_row() %>%
      mutate(
        across(where(is.numeric), ~ 0) %>%
          mutate(Sample_ID = "PBS"))
  }
  
  mean_cols <- grep("_mean$", names(pbs_data), value = TRUE)
  sd_cols <- sub("_mean$", "_sd", mean_cols)
  
  # Initialize named vector to store baseline per feature
  baseline <- data.frame(feature = sub("_mean$", "", mean_cols),
                         baseline_value = numeric(length(mean_cols)),
                         stringsAsFactors = FALSE)
  
  for (i in seq_along(mean_cols)) {
    feature_mean_col <- mean_cols[i]
    feature_sd_col <- sd_cols[i]
    
    means <- pbs_data[[feature_mean_col]]
    sds <- pbs_data[[feature_sd_col]]
    
    baseline$baseline_value[i] <- applypbs*(means + subsd * sds)
  }
  
  
  baseline_wide = pivot_wider(baseline,
                              names_from = feature,
                              values_from = baseline_value)
  
  pbs_info <- pbs_data %>% 
    filter(Sample_ID == "PBS") %>% 
    select(!!!syms(grouplist)) %>% 
    distinct()
  
  baseline_wide_full <- cbind(pbs_info, baseline_wide)
  baseline_wide_full$Sample_ID = gsub("PBS", "Baseline" , baseline_wide_full$Sample_ID)
  
  
  #Substraction based on the baseline
  # Step 5: Separate the baseline row
  baseline_row <- baseline_wide_full
  data_to_adjust <- filtered_data
  
  # Step 6: Identify feature columns (all features)
  feature_cols <- colnames(data_to_adjust[, colstart:ncol(data_to_adjust)])
  
  # Step 7: Subtract baseline feature-by-feature
  for (feature in feature_cols) {
    baseline_value <- baseline_row[[feature]]
    data_to_adjust[[feature]] <- data_to_adjust[[feature]] - baseline_value
  }
  
  # Step 8: Optionally, add the baseline row back (if needed for reference)
  data_subtracted <- data_to_adjust 
  
  data_subtracted[data_subtracted <0] <- valuebelowzero
  data_subtracted = filter(data_subtracted, Sample_ID != "PBS")
  data_subtracted[, colstart:ncol(data_subtracted)] <- 
    lapply(data_subtracted[, colstart:ncol(data_subtracted)], as.numeric)
  return(data_subtracted)
}

create_plot <- function(data, plot_type, x_var, y_var, color_var = NULL, 
                        alpha = 0.7, selected_levels = NULL, color_levels = NULL, 
                        theme = "classic", show_points = TRUE, beeswarm = FALSE,
                        point_size = 2, beeswarm_width = 0.5, dodge_width = 0.3,
                        watermark_text = "CONFIDENTIAL") {
  
  # Filter data based on selections
  if (!is.null(selected_levels)) {
    data <- data %>% filter(.data[[x_var]] %in% selected_levels)
  }
  if (!is.null(color_var) && color_var != "None" && !is.null(color_levels)) {
    data <- data %>% filter(.data[[color_var]] %in% color_levels)
  }
  
  # Base plot
  p <- ggplot(data, aes_string(x = x_var))
  if (plot_type != "Histogram") {
    p <- p + aes_string(y = y_var)
  }
  
  switch(plot_type,
         "Boxplot" = {
           p <- p + geom_boxplot(aes_string(fill = color_var), alpha = alpha, outlier.shape = NA)
           if (show_points) {
             p <- p + geom_beeswarm(
               aes_string(color = color_var),
               size = point_size,
               alpha = alpha,
               cex = beeswarm_width,
               dodge.width = dodge_width
             )
           }
         },
         "Violin" = {
           p <- p + geom_violin(aes_string(fill = color_var), alpha = alpha, trim = FALSE)
           if (show_points) {
             p <- p + geom_beeswarm(
               aes_string(color = color_var),
               size = point_size,
               alpha = alpha,
               cex = beeswarm_width,
               dodge.width = dodge_width
             )
           } 
         },
         "Smooth" = {
           p <- p + geom_smooth(
             aes_string(color = color_var, fill = color_var),
             method = "loess",
             alpha = alpha * 0.3
           )
           if (show_points) {
             p <- p + geom_beeswarm(
               aes_string(color = color_var),
               size = point_size,
               alpha = alpha,
               dodge.width = dodge_width
             )
           }
         }
  )
  
  # Apply theme
  p <- p + 
    switch(theme,
           "minimal" = theme_minimal(),
           "classic" = theme_classic(),
           "bw" = theme_bw(),
           "dark" = theme_dark(),
           "light" = theme_light(),
           "void" = theme_void()) +
    labs(title = if(plot_type != "Histogram") paste(y_var, "vs", x_var) else paste("Distribution of", x_var)) +
    theme(legend.position = "right")
  
  # Apply color scale
  if (!is.null(color_var) && color_var != "None") {
    p <- p + 
      scale_color_brewer(palette = "Set1") +
      scale_fill_brewer(palette = "Set1")
  }
  
  # Add centered watermark with ggdraw
  final_plot <- ggdraw() +
    draw_plot(p, 0, 0, 1, 1) +
    draw_label(
      watermark_text,
      x = 0.5, y = 0.5,
      angle = 45,
      size = 50,
      color = "gray80",
      alpha = 0.3,
      fontface = "bold"
    )
  
  return(final_plot)
}

calculate_fold_change <- function(Post_data, Baseline_data, colstart) 
{
  numeric_cols <- sapply(Baseline_data, is.numeric) & 
    !(names(Baseline_data) %in% c(1:colstart-1))
  
  # Match baseline data to the subjects in the given day
  matched_baseline <- Baseline_data[Baseline_data$Subject_ID %in% Post_data$Subject_ID, ]
  
  # Initialize fold change table
  fold_change_table <- data.frame(Subject_ID = Post_data$Subject_ID)
  
  # Store non-numeric columns
  non_numeric_cols <- setdiff(names(matched_baseline), names(matched_baseline)[numeric_cols])
  fold_change_table[non_numeric_cols] <- Post_data[non_numeric_cols]
  
  # Calculate fold changes for each numeric column
  for (col in names(Baseline_data)[numeric_cols]) {
    fold_change_table[[paste0("Fold_Change_", col)]] <- 
      Post_data[[col]] / matched_baseline[[col]]
  }
  
  return(fold_change_table)
}

Fold_change_processing <- function(data, colstart, calvar, baselinevar) 
{
  separating_list <- unique(data[[calvar]])
  print(separating_list)
  all_results <- data.frame()  # Initialize empty data frame for rbind
  
  Baseline_data <- dplyr::filter(data, .data[[calvar]] == baselinevar)
  
  for (var in separating_list) {
    
    Post_data <- dplyr::filter(data, .data[[calvar]] == var)
    fc_result <- calculate_fold_change(Post_data, Baseline_data, colstart)
    
    # Add separating_var value to identify the group (e.g., "Day1", "Day2")
    fc_result[[calvar]] <- var  
    
    # Append to results
    all_results <- rbind(all_results, fc_result)
    
  }
  
  return(all_results)
}
calculate_fold_changes_cust <- function(data, ConditionGroup,reference_group,reference_method,colstart) 
{
  # Argument validation
  if (!ConditionGroup %in% colnames(data)) stop(paste(ConditionGroup, "not found in data"))
  
  
  # Default to all unique groups if not specified
  GrouplistForFc <- unique(data[[ConditionGroup]])
  
  
  # Default to all numeric columns if not specified
  value_cols <- colnames(data)[colstart:ncol(data)]
  
  
  # Prepare reference values
  ref_data <- data %>% filter(.data[[ConditionGroup]] %in% reference_group) %>%
    group_by(!!!syms(ConditionGroup)) %>%
    summarise_all(reference_method, na.rm = TRUE)    
  
  fc_results <- list()
  
  for (group in GrouplistForFc) 
  {
    group_data <- data %>% filter(.data[[ConditionGroup]] == group)
    
    
    # Initialize fold change table
    fctable <- group_data
    
    # Calculate fold changes column by column
    for (col in value_cols) {
      
      fctable[[col]] <- group_data[[col]] / ref_data[[col]] 
    }
    
    
    
    
    fc_results[[group]] <- fctable
    
  }
  
  # Combine all results
  final_result <- bind_rows(fc_results)
  
  return(final_result)
}

calculate_pvalue_batch <- function(data, colstart, compare_cols,condition= NULL, paired=FALSE,test_type ) 
{
  
  
  
  results_list <- list()
  
  if(colstart == ncol(data)){
    variables = colnames(data[,colstart])
    
  }else{
    variables_col = colnames(data[,c(colstart:ncol(data))])
    variables = variables_col
  }
  
  
  # Generate all combinations of comparison conditions
  
  
  compare_conditions <- data %>%
    ungroup() %>%
    select(all_of(compare_cols)) %>%
    distinct()
  
  
  #condition selection------
  # Perform comparisons for each condition combination
  # Perform tests for each variable
  for (variable in variables) {
    
    temp_data_list <- vector("list", nrow(compare_conditions))
    
    for (i in 1:nrow(compare_conditions)) {
      
      current_conds <- compare_conditions[i, , drop = FALSE]
      
      # Create comparison label
      cond_label <- current_conds %>%
        unite("label", all_of(compare_cols), sep = "_") %>%
        pull(label)
      
      # Filter comparison data for current conditions
      compare_data <- data
      for (col in compare_cols) {
        compare_data <- compare_data %>%
          filter(.data[[col]] == current_conds[[col]])
      }
      
      # Add comparison group label and store in list
      temp_data_list[[i]] <- compare_data %>%
        mutate(comparison_group = cond_label) %>%
        select(comparison_group, everything())
    }
    # Combine with baseline
    # temp_data <- bind_rows(baseline_data, compare_data)
    temp_data = bind_rows(temp_data_list)
    complete_cases <- complete.cases(temp_data[[variable]])
    temp_data_complete <- temp_data[complete_cases, ]
    
    if (length(condition) == 0 || all(is.na(condition))) {
      filtered_data <- temp_data_complete
    } else if (length(condition) > 1) {
      condition_pattern <- paste(unique(na.omit(condition)), collapse = "|")
      filtered_data <- temp_data_complete[which(grepl(condition_pattern, temp_data_complete$comparison_group)),]
    }
    filtered_data[[variable]] <- as.numeric(filtered_data[[variable]])
    
    df_clean <- filtered_data %>%
      ungroup() %>%
      drop_na(comparison_group, {{ variable }})
    
    
    
    if (test_type == "wilcox") {
      test_result <- tryCatch({
        wilcox_test(
          data = df_clean,
          formula = as.formula(paste(variable, "~ comparison_group")),
          paired = F)
      }, error = function(e) {
        message("Wilcox test failed for ", variable, ": ", e$message)
        return(NULL)
      })
      
      if(length(unique(filtered_data$comparison_group))>2){
        test_result = test_result[,-which(grepl("adj", colnames(test_result)))]
      }
      
      test_result = test_result %>% mutate(p.signif = case_when(p< 0.001 ~ "***",
                                                                p< 0.01 ~ "**",
                                                                p< 0.05 ~ "*",
                                                                TRUE ~ "ns"
      ))
      
      
      if (!is.null(test_result)) {
        results_list[[variable]] <- test_result
      }
      
      
      
    } else if (test_type == "anova") {
      test_result <- tryCatch({
        aov_test = aov(as.formula(paste(variable, "~ comparison_group")), 
                       data = temp_data_complete) %>% tukey_hsd() 
        
        
      }, error = function(e) {
        message("ANOVA failed for ", variable, ": ", e$message)
        return(NULL)
      })
      
      test_result$variable = variable
      test_result$method = "ANOVA"
      test_result = test_result %>% select(variable, everything())
      
      test_result = test_result[,-which(grepl("term", colnames(test_result)))]
      if (!is.null(test_result)) {
        results_list[[variable]] <- test_result
      }
    }
    
    
  }
  
  
  
  
  # Process results
  if (length(results_list) == 0) {
    warning("No tests were successfully performed")
    return(NULL)
  }
  
  result_df <- bind_rows(results_list) 
  colnames(result_df)=gsub(".y.", "Variables", colnames(result_df))
  
  
  return(result_df)
}


condition_p_cal = function(data, filtercondition1, filtercondition2,var_sel,method)
{
  result_df = data
  if (length(filtercondition1) == 0 || all(is.na(filtercondition1))) {
    filtered_result_con1 <- result_df
  } else if (length(filtercondition1) == 1){
    filtered_result_con1 <- result_df[which(grepl(filtercondition1, result_df$group1)),]
  }
  else if (length(filtercondition1) > 1) {
    filtercondition1_pattern <- paste(unique(na.omit(filtercondition1)), collapse = "|")
    filtered_result_con1 <- result_df[which(grepl(filtercondition1_pattern, result_df$group1)),]
  }
  
  
  if (length(filtercondition2) == 0 || all(is.na(filtercondition2))) {
    message("Applying all filtercondition1 groups for p-value adjustment (no filtercondition2 filtering)")
    filtered_result_con2 <- filtered_result_con1
  } else if (length(filtercondition2) == 1){
    filtered_result_con2 <- filtered_result_con1[which(grepl(filtercondition2, filtered_result_con1$group2)),]
  }else if (length(filtercondition2) >1) {
    filtercondition2_pattern <- paste(unique(na.omit(filtercondition2)), collapse = "|")
    filtered_result_con2 <- filtered_result_con1[which(grepl(filtercondition2_pattern, filtered_result_con1$group2)),]
  }  
  
  if (length(var_sel) == 0 || all(is.na(var_sel))) {
    message("Applying all variables  for p-value adjustment (no variable filtering)")
    filtered_result_con3 <- filtered_result_con2
  } else if (length(var_sel) == 1){
    filtered_result_con3 <- filtered_result_con2[which(grepl(var_sel, filtered_result_con2$Variables)),]
  }
  else if (length(var_sel) > 1) {
    var_pattern <- paste(unique(na.omit(var_sel)), collapse = "|")
    filtered_result_con3 <- filtered_result_con2[which(grepl(var_pattern, filtered_result_con2$Variables)),]
  }  
  
  
  filteredResult = filtered_result_con3 %>%
    mutate(
      p.adj = p.adjust(p, method = method),
      p.adj.signif = case_when(
        p.adj < 0.001 ~ "***",
        p.adj < 0.01 ~ "**",
        p.adj < 0.05 ~ "*",
        TRUE ~ "ns"
      ),
      method = method
    )
  
  return(filteredResult)
}

zscoring = function(data, 
                    Grouplist,
                    colstart, log)
{
  combined_conditions <- apply(data[Grouplist], 1, paste, collapse = "_")
  row_names <- paste(data$Sample_ID, 
                     combined_conditions,
                     sep = "_")
  
  rownames(data) <- row_names
  Data_mean <- data[, -c(1:colstart-1)]
  if (log == T){
    Data_mean <- log10(Data_mean[,c(1:ncol(Data_mean))])
  }
  rownames(Data_mean) <- row_names
  
  #Center and scale the numeric columns
  Data_mean_scale <- scale(Data_mean, center = TRUE, scale = TRUE)
  Data_mean_scale <- as.matrix(Data_mean_scale)
  Data_mean_scale_output = as.data.frame(Data_mean_scale)
  Data_mean_scale_output$Unique_ID = rownames(Data_mean_scale_output) 
  Data_mean_scale_output = Data_mean_scale_output %>% select(Unique_ID, everything())
  return(Data_mean_scale_output)
}

heatmapping_complex <- function(scaling,
                                log,
                                data, 
                                Grouplist, 
                                colstart,
                                numericorder = NULL, 
                                defineorder = NULL,
                                min, max,
                                showisotype,
                                splitcondition = NULL,
                                sepcolcondition) {
  
  # Create unique row names
  combined_conditions <- apply(data[Grouplist], 1, paste, collapse = "_")
  row_names <- paste(data$Sample_ID, combined_conditions, sep = "_")
  
  # Handle data scaling
  if (scaling) {
   
    Data_mean_scale = zscoring(data,Grouplist,colstart,log)
    Data_mean_scale <- Data_mean_scale[, -1, drop = FALSE]
  } else {
    rownames(data) <- row_names
    Data_mean_scale <- data[, -c(1:(colstart-1)), drop = FALSE]
    if (log == T){
      Data_mean_scale <- log10(Data_mean_scale[,c(1:ncol(Data_mean_scale))])
    }
  }
  
  rownames(Data_mean_scale) = row_names
  
  # Determine sample order
  if (!is.null(numericorder) && 
      numericorder %in% colnames(Data_mean_scale) && 
      !all(is.na(Data_mean_scale[[numericorder]]))) {
    
    ordered_ids <- rownames(Data_mean_scale)[order(Data_mean_scale[[numericorder]])]
    message("Ordering samples by: ", numericorder)
    
  } else if (!is.null(defineorder) && length(defineorder) > 0) {
    
    ordered_ids <- defineorder
  } else {
    ordered_ids <- rownames(Data_mean_scale)
    message("Using default sample order")
  }
  
  # Transpose and reorder data matrix
  heatmap_matrix <- t(as.matrix(Data_mean_scale))
  heatmap_matrix <- heatmap_matrix[, ordered_ids]
  
  # Extract isotype information
  isotypes <- sub("_.*", "", rownames(heatmap_matrix))
  isotype_counts <- table(isotypes)
  
  # Prepare row annotations
  row_ha <- NULL
  if (showisotype) {
    row_labels <- ifelse(!duplicated(isotypes), as.character(isotypes), "")
    row_ha <- rowAnnotation(
      Isotype = anno_text(row_labels, 
                          location = 0.5, 
                          just = "center",
                          gp = gpar(fontsize = 15))
    )
  }
  
  # Prepare column annotations
  conditiongroup <- data[, 1:(colstart-1), drop = FALSE]
  rownames(conditiongroup) <- row_names
  col_anno_df <- conditiongroup[colnames(heatmap_matrix), Grouplist, drop = FALSE]
  rownames(col_anno_df) = colnames(heatmap_matrix)
  
  
  # Create color palettes for annotations
  annotation_colors <- list()
  for (var in Grouplist) {
    levels <- unique(conditiongroup[[var]])
    n <- length(levels)
    
    if (n <= 2) {
      pal <- brewer.pal(3, "Set1")[1:n]  # Use first n colors
    } else if (n <= 9) {
      pal <- brewer.pal(n, "Set1")
    } else {
      pal <- colorRampPalette(brewer.pal(9, "Set1"))(n)
    }
    annotation_colors[[var]] <- setNames(pal, levels)
  }
  
  # Create column annotation object
  col_ha <- HeatmapAnnotation(
    df = col_anno_df,
    col = annotation_colors,
    show_legend = TRUE,
    show_annotation_name = TRUE,
    gap = unit(1, "mm")
  )
  
  
  if (splitcondition == T) {
    # Calculate column splits
    conditiondata = col_anno_df
    conditiondata$colsep <- apply(conditiondata[, Grouplist, drop = FALSE], 1, paste, collapse = "_")
    colsepindex <- as.character(conditiondata[[sepcolcondition]])
    col_splits <- apply(col_anno_df, 1, paste, collapse = "_")
    col_splits <- factor(colsepindex, levels = unique(colsepindex))
  } else if (splitcondition == F && is.null(numericorder) ) {
    col_splits <- apply(col_anno_df, 1, paste, collapse = "_")
    col_splits <- factor(col_splits, levels = unique(col_splits))
  } else if (!is.null(numericorder)){
    col_splits = NULL
  }
  
  # Create color mapping for heatmap
  color_fn <- colorRamp2(
    seq(min, max, length.out = 100),
    colorRampPalette(c("blue2", "snow", "brown3"))(100)
  )
  
  # Create heatmap
  rawmap <- Heatmap(
    heatmap_matrix,
    name = "z-score",
    col = color_fn,
    na_col = "snow2",
    column_split = col_splits,
    # Column configuration
    column_gap = unit(2, "mm"),
    show_column_names = F,
    cluster_columns = FALSE,
    top_annotation = col_ha,
    
    # Row configuration
    row_split = factor(isotypes, levels = unique(isotypes)),
    row_gap = unit(2, "mm"),
    cluster_rows = FALSE,
    show_row_names = showisotype,
    row_names_side = "left",
    right_annotation = row_ha,
    row_names_gp = gpar(fontsize = 5),
    
    
    # Border and styling
    border = TRUE,
    rect_gp = gpar(col = "gray80", lwd = 0.1),
    row_title = NULL,
    column_title = NULL,
    show_heatmap_legend = T,
    
    heatmap_legend_param = list(
      title_gp = gpar(fontsize = 10),
      labels_gp = gpar(fontsize = 10),
      legend_height = unit(5, "cm")
    )
  )
  
  htwithlegend = ComplexHeatmap::draw(
    rawmap,
    heatmap_legend_side = "right",
    annotation_legend_side = "top",
    padding = unit(c(2, 2, 2, 2), "cm")
  )
  
 return(list(ht = rawmap,
             final = htwithlegend))
}

# --------------------- PCA Functions --------------------- #
pca_ropls <- function(data,colstart) {
  # suppress annoying "error"s from ropls
  X <- as.matrix(as.data.frame(lapply(data[, colstart:ncol(data)], as.numeric)))
  X <- scale(X, center = TRUE, scale = TRUE)
  X = t(X)
  completerow = complete.cases(X)
  
  X = X[completerow,]
  X= t(X)
  
  X[is.nan(X)] <- 0
  sink(file = tempfile())
  try_out <- try(
    model <- ropls::opls(X, predI = NA,
                         permI = 0, # no permutation and other output to save computation time
                         info.txtC = "none",
                         fig.pdfC = "none"
    )
  )
  if (is(try_out, "try-error") | ropls::getSummaryDF(model)$pre < 2) {
    # to ensure that the model has at least two prinicipal components
    model <- ropls::opls(X, predI = 2,
                         permI = 0,
                         info.txtC = "none",
                         fig.pdfC = "none"
    )
  }
  sink()
  return(model)
}
visualize_ropls_biplot <- function(model, y, feature_names, options = list()) {
  # ----------------- OPTIONS ----------------- #
  if (!("alpha" %in% names(options))) {
    options$alpha <- 0.8
  }
  if (!("size" %in% names(options))) {
    options$size <- 2.5
  }
  if (!("stroke" %in% names(options))) {
    options$stroke <- 0.5
  }
  if (!("level" %in% names(options))) {
    options$level <- 0.95
  }
  
  if (!("arrow_color" %in% names(options))) {
    options$arrow_color <- "darkred"
  }
  if (!("font_color" %in% names(options))) {
    options$font_color <- "black"
  }
  if (!("arrow_size" %in% names(options))) {
    options$arrow_size <- 5      
  } 
  
  if (!("n_top_features" %in% names(options))) {
    options$n_top_features <- 20
  }
  
  # Handle grouping variable
  if ("y" %in% names(options)) {
    y <- options$y
  }
  if (!("y_name" %in% names(options))) {
    y_name <- "y"
  } else {
    y_name <- options$y_name
  }
  
  # Color settings
  if (!("colors" %in% names(options))) {
    if (is.factor(y)) {
      options$colors <- list()
      options$colors[[y_name]] <- RColorBrewer::brewer.pal(n = max(3, nlevels(y)), name = 'Dark2')[1:nlevels(y)]
      names(options$colors[[y_name]]) <- levels(y)
    } else {
      options$colors$y <- list(low = "#C7E4F9", high = "#004D7F")
    }
  }
  
  # Latent variables to plot
  if (!("LV_ind" %in% names(options))) {
    options$LV_ind <- c(1,2)
  }
  # ----------------- END OPTIONS ----------------- #
  
  # ----------------- GET SCORES AND LOADINGS ----------------- #
  # Get scores
  if (ropls::getSummaryDF(model)$ort > 0) {
    if (options$LV_ind[1] == 1) {
      scores <- data.frame(
        LV1 = ropls::getScoreMN(model),
        LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
        y = y
      )
    } else {
      scores <- data.frame(
        LV1 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[1] - 1],
        LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
        y = y
      )
    }
  } else {
    scores <- data.frame(
      LV1 = ropls::getScoreMN(model)[, options$LV_ind[1]],
      LV2 = ropls::getScoreMN(model)[, options$LV_ind[2]],
      y = y
    )
  }
  
  # Get loadings (variable contributions)
  loadings <- data.frame(
    LV1 = ropls::getLoadingMN(model)[, options$LV_ind[1]],
    LV2 = ropls::getLoadingMN(model)[, options$LV_ind[2]],
    variable = feature_names
  )
  
  # Calculate importance (the abs number sum of both lvs)
  loadings$importance <- abs(loadings$LV1) + abs(loadings$LV2)
  top_loadings <- loadings[order(-loadings$importance), ][1:options$n_top_features, ]
  # ----------------- SCORE PLOT (LEFT) ----------------- #
  plt_scores <- ggplot2::ggplot(scores, ggplot2::aes(LV1, LV2, fill = y)) +
    ggplot2::geom_point(shape = 21, size = options$size, color = "black", 
                        alpha = options$alpha, stroke = options$stroke) +
    ggplot2::labs(x = paste0("PC1 (", round(100*model@modelDF$R2X[1],1), "%)"),
                  y = paste0("PC2 (", round(100*model@modelDF$R2X[2],1), "%)"),
                  color = y_name, fill = y_name)+
    ggplot2::scale_fill_manual(values = options$colors[[options$y_name]]) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "right",
                   aspect.ratio = 1,
                   axis.text = ggplot2::element_text(color = "black", size = 15),
                   axis.title = element_text(color = "black", size = 15))
  
  # Add ellipses if categorical
  if (is.factor(y)) {
    plt_scores <- plt_scores + 
      ggplot2::stat_ellipse(ggplot2::aes(color = y), level = options$level) +
      ggplot2::scale_color_manual(values = options$colors[[options$y_name]])
  }
  
  # ----------------- LOADING PLOT (RIGHT) ----------------- #
  plt_loadings <- ggplot2::ggplot(top_loadings, ggplot2::aes(LV1, LV2)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, y = 0, xend = LV1, yend = LV2),
      arrow = ggplot2::arrow(length = unit(0.2, "cm")),
      color = options$arrow_color
    ) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = variable),
      color = options$font_color,
      size = options$arrow_size,
      max.overlaps = Inf
    ) +
    ggplot2::labs(x = "Loading on PC1",
                  y = "Loading on PC2") +
    ggplot2::theme_classic() +
    ggplot2::theme(aspect.ratio = 1)
  
  # ----------------- COMBINE PLOTS ----------------- #
  combined_plot <- plt_scores + plt_loadings + 
    patchwork::plot_layout(widths = c(1, 1))  # Equal width panels
  return(combined_plot)
}
pca_bi_plotting <- function(data, colstart, feature_to_remove, 
                            condition_group, comparing_group,options)  {
  # Log transform the data
  data[,colstart:ncol(data)] <- log10(data[,colstart:ncol(data)])
  data[data == -Inf] <- 0
  
  # Remove specified features
  if(!is.null(feature_to_remove) && length(feature_to_remove) > 0) {
    data <- data[, -which(grepl(paste(feature_to_remove, collapse = "|"), colnames(data)))]
  }
  
  # Create combined condition column
  combined_conditions <- apply(data[condition_group], 1, paste, collapse = "_")
  data$condition <- combined_conditions
  
  # Filter data based on comparing groups
  filtered_data <- data[which(grepl(paste(comparing_group, collapse= "|"), data$condition)),]
  filtered_data_rev <- filtered_data %>% select("condition", everything())
  colstart_pca <- colstart + 1
  
  # Run PCA
  model_pca <- pca_ropls(filtered_data_rev, colstart_pca)
  y <- factor(filtered_data_rev$condition, ordered = TRUE)
  feature_names <- colnames(filtered_data_rev)[colstart_pca:ncol(filtered_data_rev)]
  
  # Generate biplot
  plt_biplot <- visualize_ropls_biplot(model_pca,
                                       y, 
                                       feature_names = feature_names,
                                       options = options)
  return(plt_biplot)
}

# --------------------- PLS-DA/R Functions --------------------- #
select_lasso_rev = function(X, y, options = list()){
  # decide on type of GLM depending on type of y
  # 2-level factor -> binomial, n-level factor -> multinomial
  # vector -> gaussian, anything else gives an error
  if (is.factor(y)) {
    if (nlevels(y) == 1) {
      stop("y is a factor with only one level")
    } else if (nlevels(y) == 2) {
      fam <- "binomial"
    } else {
      fam <- "multinomial"
    }
  } else if (is.numeric(y)) {
    fam <- "gaussian"
  } else {
    stop("y must be of type factor or numeric vector")
  }
  
  # default alpha to 1 if it is not set
  if (!("alpha" %in% names(options))) {
    options$alpha <- 1
  }
  
  # cv.glmnet needs at least 3 folds, so we need at least three features
  n_samples <- nrow(X)
  if (n_samples < 3) {
    stop("select_lasso() requires more than three samples for internal cross-validation")
  }
  
  # default subfolds if it is not set
  # if there are 5 or more samples, default to 5
  # otherwise default to 3
  # while were at it, ensure that subfolds is in [3, n_samples]
  # and print a warning if it wasn't
  if (!("subfolds" %in% names(options))) {
    if (n_samples >= 5) {
      options$subfolds <- 5
    } else {
      options$subfolds <- 3
    }
  } else {
    if (options$subfolds > n_samples) {
      message("Warning in select_lasso():")
      message("    options$subfolds greater than number of samples")
      message("    setting options$subfolds = number of samples")
      options$subfolds <- n_samples
    }
    if (options$subfolds < 3) {
      message("Warning in select_lasso():")
      message("    options$subfolds was less than 3")
      message("    setting options$subfolds = 3")
      options$subfolds <- 3
    }
  }
  
  # fit an appropriate lasso model with a number of trials corresponding to
  # different values of lambda
  lasso <- glmnet::cv.glmnet(X, y, type.measure = "mse", alpha = options$alpha,
                             family = fam, type.multinomial = "grouped",
                             nfolds = options$subfolds)
  
  # lasso$lambda[k] is the value of lambda in the k-th trial
  # lasso$nzero[k] is the number of non-zero coefficients in the fitted model
  # (= number of features not including the intercept) in the k-th trial
  # things are arranged such that the first entry of nzero is 0
  # and the final entry of nzero equals the number of total features
  # lasso$cvm is the cross-validated score of the k-th trial
  
  # find the model with the smallest error that has at least one non-zero
  # coefficient other than the intercept
  indices <- which(lasso$nzero > 0)
  lambdas <- lasso$lambda[indices]
  scores <- lasso$cvm[indices]
  # if there is more than one index attaining the minimum which.min picks
  # the smallest one - this corresponds to choosing best score with the
  # minimal number of features selected
  best <- which.min(scores)
  lasso_coeffs <- coef(lasso, s = lambdas[best])
  
  if (fam == "multinomial") {
    # if the data has multiple responses, the coefficients are a matrix
    # that is returned as a list of columns. type.multinomial = "grouped"
    # forced features to be selected for all responses or for none, so we
    # can get the selected features also by only considering the first
    # column. we just replace lasso_coeffs by this column and proceed as usual
    lasso_coeffs <- lasso_coeffs[[1]]
  }
  
  # remove the intercept and the entries that are zero
  lasso_coeffs <- lasso_coeffs[-1,]
  lasso_coeffs <- lasso_coeffs[which(lasso_coeffs != 0)]
  
  # return the names of the selected features. previous code turned
  # coefficients into a vector, so use names() rather than rownames()
  return(names(lasso_coeffs))
}
select_repeat_rev = function(X, y, selector, options = list()){
  
  # ----------------- BEGIN OPTIONS ----------------- #
  # How often it should be repeated
  if (!("n_trials" %in% names(options))) {
    options$n_trials <- 100
  }
  if (!("threshold" %in% names(options))) {
    options$threshold <- 0.95
  }
  # returns the whole data frame of how often a feature was selected
  if (!("return_count" %in% names(options))) {
    options$return_count <- FALSE
  }
  if (!("force_select" %in% names(options))) {
    options$force_select <- TRUE
  }
  # ----------------- END OPTIONS ----------------- #
  
  # vector counting how often each feature is selected
  feature_count <- rep(0, ncol(X))
  names(feature_count) <- colnames(X)
  
  # run the feature selector trials times and increment the counters
  # for the features that are selected
  for (trial in 1:options$n_trials) {
    features <- selector(X, y, options)
    # print(features)
    feature_count[features] <- 1 + feature_count[features]
  }
  
  # keep those features that were selected in more than threshold
  # percent of the trials
  selected <- feature_count[-which(feature_count <= options$threshold * options$n_trials)]
  
  # if a selection is forced, return the features which are selected the most
  if (length(selected) == 0 & options$force_select) {
    selected <- feature_count[which(feature_count == max(feature_count))]
  }
  
  if (options$return_count) {
    return(list(feature_count = feature_count, sel_features = names(selected)))
  } else {
    return(names(selected))
  }
}
train_ropls_rev = function (X, y, options = list()){
  sink(file = tempfile())
  if ("n_LV" %in% names(options)) {
    predI <- options$n_LV
  }
  else {
    predI <- NA
  }
  try_out <- try(model <- ropls::opls(X, y, 
                                      permI = 0, predI = predI, info.txtC = "none", fig.pdfC = "none"))
  if (is(try_out, "try-error")) {
    model <- ropls::opls(X, y, predI = 1,  
                         permI = 0, info.txtC = "none", fig.pdfC = "none")
  }
  sink()
  return(model)
}
visualize_ropls_scores <- function(model, y, options = list()){
  
  # ----------------- OPTIONS ----------------- #
  if (!("alpha" %in% names(options))) {
    options$alpha <- 1
  }
  if (!("size" %in% names(options))) {
    options$size <- 2.5
  }
  if (!("stroke" %in% names(options))) {
    options$stroke <- 0.5
  }
  # level at which to draw the ellipse for the data ellipse
  if (!("level" %in% names(options))) {
    options$level <- 0.95
  }
  if ("y" %in% names(options)) {
    y <- options$y
    if (is.factor(y)) {
      n_groups <- nlevels(y)
    } else {
      n_groups <- NA
    }
  } else {
    n_groups <- NA
  }
  if (!("y_name" %in% names(options))) {
    y_name <- "y"
  } else {
    y_name <- options$y_name
  }
  # color for the scores and name of the grouping
  if (!("colors" %in% names(options)) | length(grep(y_name, names(options$colors))) == 0) {
    if (is.factor(y)) {
      tmp <- rep(NA, length = nlevels(y))
      names(tmp) <- levels(y)
      for (ind in 1:nlevels(y)) {
        tmp[ind] <- RColorBrewer::brewer.pal(n = max(3, nlevels(y)), name = 'Dark2')[ind]
      }
      options$colors <- list()
      options$colors[[y_name]] <- tmp
    } else {
      # For regression, a color palette needs to be provided
      options$colors$y <- list(low = "#C7E4F9", high = "#004D7F")
    }
  }
  
  
  # which latent variables to check, defaults to the first two
  # if they are provided, ensure that the model has the required number of LVs
  if (!("LV_ind" %in% names(options))) {
    options$LV_ind <- c(1,2)
  } else if (ropls::getSummaryDF(model)$pre +
             ropls::getSummaryDF(model)$ort < max(options$LV_ind)) {
    stop("required LV exceed existing LVs")
  } else if (!(length(options$LV_ind) == 2)) {
    stop("two LVs required")
  }
  # ----------------- END OPTIONS ----------------- #
  
  # ----------------- GET SCORES ----------------- #
  # check first whether its a orthogonal PLS or a regular PLS
  if (ropls::getSummaryDF(model)$ort > 0) {
    if (options$LV_ind[1] == 1) {
      df_scores <- data.frame(LV1 = ropls::getScoreMN(model),
                              LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
                              y = y)
    } else {
      df_scores <- data.frame(LV1 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[1] - 1],
                              LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
                              y = y)
    }
  } else {
    df_scores <- data.frame(LV1 = ropls::getScoreMN(model)[,options$LV_ind[1]],
                            LV2 = ropls::getScoreMN(model)[,options$LV_ind[2]],
                            y = y)
  }
  # --------------------- END GET SCORES ------------------- #
  
  
  # ---------------------- BEGIN PLOT ---------------------- #
  plt_scores <- ggplot2::ggplot(df_scores, ggplot2::aes(LV1, LV2, fill = y)) +
    ggplot2::geom_vline(xintercept = 0, size = 0.3) +
    ggplot2::geom_hline(yintercept = 0, size = 0.3) +
    ggplot2::geom_point(color = "black",
                        size = options$size,
                        alpha = options$alpha,
                        stroke = options$stroke,
                        shape = 21,
                        show.legend = TRUE) +
    ggplot2::labs(x = paste("scores on LV", options$LV_ind[1], " (",
                            toString(round(model@modelDF$R2X[options$LV_ind[1]] * 100)), "%)", sep = ""),
                  y = paste("scores on LV", options$LV_ind[2], " (",
                            toString(round(model@modelDF$R2X[options$LV_ind[2]] * 100)), "%)", sep = ""),
                  fill = y_name, color = y_name) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "right",
                   aspect.ratio = 1,
                   axis.text = ggplot2::element_text(color = "black"))
  
  # in the case of a classification, add ellipses
  if (is.factor(y)) {
    plt_scores <- plt_scores +
      ggplot2::stat_ellipse(ggplot2::aes(color = y), level = options$level) +
      ggplot2::scale_fill_manual(values = options$colors[[y_name]]) +
      ggplot2::scale_color_manual(values = options$colors[[y_name]])
  } else {
    plt_scores <- plt_scores +
      ggplot2::scale_fill_gradient(low = options$colors$y[["low"]], high = options$colors$y[["high"]])
  }
  # ---------------------- END PLOT ---------------------- #
  
  return(plt_scores)
}
visualize_ropls_loadings_bar_rev = function(model, options = list()){
  
  # ----------------- BEGIN OPTIONS ----------------- #
  if (!("LV_ind" %in% names(options))) {
    options$LV_ind <- c(1)
  }
  if ("y" %in% names(options)) {
    y <- options$y
    if (is.factor(y)) {
      n_groups <- nlevels(y)
    } else {
      n_groups <- NA
    }
  } else {
    n_groups <- NA
  }
  if (!("mark_enrichment" %in% names(options)) | is.na(n_groups)) {
    options$mark_enrichment <- FALSE
  }
  if (options$mark_enrichment & (is.na(n_groups) | !("X" %in% names(options))))  {
    stop("Enrichment only works for classification and when X and y are provided")
  }
  
  # color for the scores and name of the grouping
  if (!("y_name" %in% names(options))) {
    y_name <- "y"
  } else {
    y_name <- options$y_name
  }
  # color for the scores and name of the grouping
  if (!("colors" %in% names(options)) | length(grep(y_name, names(options$colors))) == 0) {
    if (is.factor(y)) {
      tmp <- rep(NA, length = nlevels(y))
      names(tmp) <- levels(y)
      for (ind in 1:nlevels(y)) {
        tmp[ind] <- RColorBrewer::brewer.pal(n = max(3, nlevels(y)), name = 'Dark2')[ind]
      }
      options$colors <- list()
      options$colors[[y_name]] <- tmp
    } else {
      # For regression, a color palette needs to be provided
      options$colors$y <- list(low = "#C7E4F9", high = "#004D7F")
    }
  }
  
  if (ropls::getSummaryDF(model)$pre +
      ropls::getSummaryDF(model)$ort < options$LV_ind) {
    stop("required LV exceed existing LVs")
  }
  
  if (!("df_features" %in% names(options))) {
    options$df_features <- data.frame(name = rownames(model@loadingMN),
                                      label = rownames(model@loadingMN))
  }
  
  # ----------------- END OPTIONS ----------------- #
  
  # check first whether its a orthogonal PLS or a regular PLS
  if (ropls::getSummaryDF(model)$ort > 0) {
    stop("orthogonal PLS-DA not supported yet")
    # if (options$LV_ind[1] == 1) {
    #   df_loadings <- data.frame(LV1 = ropls::getLoadingMN(model),
    #                             LV2 = ropls::getLoadingMN(model, orthoL = TRUE)[,options$LV_ind[2] - 1])
    # } else {
    #   df_loadings <- data.frame(LV1 = ropls::getLoadingMN(model, orthoL = TRUE)[, options$LV_ind[1] - 1],
    #                             LV2 = ropls::getLoadingMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1])
    # }
  } else {
    df_loadings <- data.frame(LV = ropls::getLoadingMN(model)[,options$LV_ind[1]],
                              vip_scores = ropls::getVipVn(model))
    df_loadings$features <- rownames(df_loadings)
    df_loadings$labels <- options$df_features$label[match(rownames(df_loadings), options$df_features$name)]
  }
  
  
  
  # TODO: catch if its an orthogonal
  
  if (options$mark_enrichment & !is.na(n_groups)) {
    df_loadings$mark <- NA
    X <- options$X
    
    for (ind_feat in 1:nrow(df_loadings)) {
      tmp_mean <- rep(NA, length = nlevels(y))
      for (ind_class in 1:nlevels(y)) {
        tmp_mean[ind_class] <- mean(X[which(y == levels(y)[ind_class]),
                                      which(colnames(X) == df_loadings$features[ind_feat])])
      }
      # change color for loadings
      #1. using median
      df_loadings$mark[ind_feat] <- levels(y)[which.max(tmp_mean)]
      #2. using loading direction
      # if (df_loadings$LV[ind_feat]<0){
      #   df_loadings$mark[ind_feat] <-"p"
      # }else{
      #   df_loadings$mark[ind_feat] <-"b"
      # }
      
    }
    df_loadings$mark  <- factor(df_loadings$mark, levels = levels(y))
  }
  
  
  
  df_loadings <- df_loadings[order(df_loadings$vip_scores), ]
  # df_loadings <- df_loadings[which(df_loadings$vip_scores>1), ]
  df_loadings$features <- factor(df_loadings$features, levels = unique(df_loadings$features))
  
  # df_loadings <- df_loadings[which(df_loadings$vip_scores>1), ]
  
  
  
  # plot loadings sorted according to the VIP score and color coding it
  # according to enrichent in classes
  if (options$mark_enrichment) {
    plt_bar <- ggplot2::ggplot(data = df_loadings, ggplot2::aes(x = features, y = LV, fill = mark)) +
      ggplot2::scale_fill_manual(values = options$colors[[y_name]])
  } else {
    plt_bar <- ggplot2::ggplot(data = df_loadings, ggplot2::aes(x = features, y = LV))
  }
  plt_bar <- plt_bar +
    ggplot2::geom_bar(stat = "identity", color = "black") +
    ggplot2::coord_flip() +
    ggplot2::xlab("") +
    ggplot2::ylab(paste("LV", options$LV_ind, " loadings", sep = "")) +
    ggplot2::labs(fill = "enriched in") +
    ggplot2::scale_x_discrete(labels = df_loadings$labels) +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size=16,color = "black"), 
                   axis.text.y = ggplot2::element_text(size=16,color = "black"),
                   axis.title.x = ggplot2::element_text(size=16,color = "black"),
                   axis.title.y = ggplot2::element_text(size=16,color = "black"),
                   legend.key.size = unit(1, 'cm'),
                   legend.title = ggplot2::element_text(size=16,color = "black"),
                   legend.text = ggplot2::element_text(size=16,color = "black")
    )#,
  #axis.text.y = element_text(colour = as.character(feature_annot$useColor[match(dfBar$features[order(dfBar$vipScores)],
  # rownames(feature_annot))])))
  
}
visualize_validate_largefont_rev <- function(vals, options = list()){
  
  # ----------------- OPTIONS ----------------- #
  if (!("y_label" %in% names(options))) {
    options$y_label <- "score"
  }
  # ----------------- END OPTIONS ----------------- #
  
  
  tmp_vals <-  unlist(vals)
  tmp_vals <- tmp_vals[which(grepl("score", names(tmp_vals)))]
  df_val <- data.frame(score = tmp_vals, model = gsub("_.*", "", names(tmp_vals)))
  df_val$model <- factor(df_val$model, levels = unique(df_val$model))
  
  # assign x-labels
  x_labels <- levels(df_val$model)
  x_labels[which(x_labels == "cv")] <- "model"
  x_labels[which(x_labels == "rf")] <- "random \nfeatures"
  x_labels[which(x_labels == "pt")] <- "permuted \nlabels"
  
  
  # Calculate p-values and generate label
  if (is.null(names(vals))) {
    n_repl <- length(vals)
  } else {
    n_repl <- 1
  }
  
  if (n_repl > 1) {
    # random features
    if ("rf" %in% levels(df_val$model)) {
      pval_rf <- rep(NA, length = length(vals))
      
      for (ind in 1:length(vals)) {
        pval_rf[ind] <- length(which(vals[[ind]]$rf_scores > vals[[ind]]$cv_score))/length(vals[[ind]]$rf_scores)
      }
      
      if (median(pval_rf) < 1/length(vals[[ind]]$rf_scores)) {
        label_rf <- paste0("p<", 1/length(vals[[ind]]$rf_scores))
      } else {
        label_rf <- paste0("p=", median(pval_rf))
      }
    }
    
    # permuted labels
    if ("pt" %in% levels(df_val$model)) {
      pval_pt <- rep(NA, length = length(vals))
      
      for (ind in 1:length(vals)) {
        pval_pt[ind] <- length(which(vals[[ind]]$pt_scores > vals[[ind]]$cv_score))/length(vals[[ind]]$pt_scores)
      }
      
      if (median(pval_pt) < 1/length(vals[[ind]]$pt_scores)) {
        label_pt <- paste0("p<", 1/length(vals[[ind]]$pt_scores))
      } else {
        label_pt <-  paste0("p=", median(pval_pt))
      }
    }
  } else {
    # random features
    if ("rf" %in% levels(df_val$model)) {
      pval_rf <- length(which(vals$rf_scores > vals$cv_score))/length(vals$rf_scores)
      if (pval_rf == 0) {
        label_rf <- paste0("p<", 1/length(vals$rf_scores))
      } else {
        label_rf <- paste0("p=", pval_rf)
      }
    }
    
    # permuted labels
    if ("pt" %in% levels(df_val$model)) {
      pval_pt <- length(which(vals$pt_scores > vals$cv_score))/length(vals$pt_scores)
      if (pval_pt == 0) {
        label_pt <- paste0("p<", 1/length(vals$pt_scores))
      } else {
        label_pt <-  paste0("p=", pval_pt)
      }
    }
  }
  
  complete_cases <- complete.cases(df_val$score)
  df_val_complete <- df_val[complete_cases, ]
  
  
  y_pos <- max(df_val_complete$score) + 0.05
  
  data_summary <- function(x) {
    m <- mean(x)
    ymin <- m - sd(x)
    ymax <- m + sd(x)
    return(c(y = m, ymin = ymin, ymax = ymax))
  }
  
  
  plt <- ggplot2::ggplot(df_val_complete, ggplot2::aes(x = model, y = score), fill = "gray") +
    ggplot2::geom_violin(fill = "lightblue", color = "black") +
    ggplot2::stat_summary(fun.data = data_summary, geom = "pointrange", size = 2, fatten = 1, color = '#8970b1') +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "none",
                   axis.text = ggplot2::element_text(color = "black", size = 26),
                   axis.title = ggplot2::element_text(color = "black", size = 26),
                   axis.text.x =  ggplot2::element_text(size = 26, angle = 0, hjust = 0.5)) +
    ggplot2::ylab(options$y_label) +
    ggplot2::scale_x_discrete("", labels = x_labels)
  
  if ("rf" %in% levels(df_val_complete$model)) {
    plt <- plt +  ggpubr::geom_bracket(xmin = 1, xmax = which(levels(df_val_complete$model) == "rf"),
                                       inherit.aes = FALSE, label.size = 7,
                                       y.position = y_pos, label = label_rf)
  }
  
  if ("pt" %in% levels(df_val_complete$model)) {
    plt <- plt +  ggpubr::geom_bracket(xmin = 1, xmax = which(levels(df_val_complete$model) == "pt"),
                                       inherit.aes = FALSE, label.size = 7,
                                       y.position = y_pos + 0.12, label = label_pt)
  }
  
  if (grepl("ccuracy", options$y_label)) {
    plt <- plt + ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1),
                                             labels = c("0", "0.5", "1"),
                                             limits = c(0, max(1, max(df_val$score) + 0.22)))
  }
  print(plt)
  return(plt)
  
}
predict_ropls_rev<-function(model, X) {
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  
  sink(file = tempfile())
  y_pred <- tryCatch({
    ropls::predict(model, newdata = X)
  }, error = function(e) {
    message("Prediction failed: ", e$message)
    rep(NA, nrow(X))  # fallback
  })
  sink()
  return(y_pred)
}
validate <- function(X, y, method, options) {
  # ----------------- INITIAL PROCESSING ----------------- #
  
  # see if a feature selector is passed, otherwise default
  # to selecting all features. in the latter case, also make
  # sure rf_trials = 0 since random features don't make sense
  if ("select" %in% names(method) ) {
    select <- method$select
  } else {
    select <- function(X,y) {return(colnames(X))}
    if (!("rf_trials" %in% names(options))) {
      options$rf_trials <- 0
    } else if (options$rf_trials != 0) {
      message("Warning in validate():")
      message("    no feature selector given but rf_trials != 0")
      message("    forcing rf_trials = 0")
      options$rf_trials <- 0
    }
  }
  
  # default to five-fold cross-validation
  if (!("n_folds" %in% names(options))) {
    options$n_folds <- 5
  }
  
  # for permuted labels, to which the predicted outcome should be compared to with the score function
  if (!("compare_pred" %in% names(options))) {
    options$compare_pred <- "y"
  } else {
    if (!(options$compare_pred %in% c("y", "y_perm"))) {
      stop("options$compare_pred needs to be \"y\" or \"y_perm\"")
    }
  }
  
  # for paired data, take structure into account
  if (!("paired" %in% names(options))) {
    options$paired <- FALSE
  }
  if (options$paired) {
    if (!("X_label" %in% names(options))) {
      stop("X_label needs to be provided to take into account the paired structure in cross-validation and permutation testing.")
    }
  }
  
  # also give these guys some shorter names
  train <- method$train
  predict <- method$predict
  score <- method$score
  
  # add return values to this list as we go along
  return_values <- list()
  
  # stores the number of features selected for each fold
  # during cross-validation. we need this later for the
  # random features test
  feats_per_fold <- list()
  
  # if score is a single function instead of a list of
  # functions, wrap it in a list
  if (class(score) != "list") {
    score <- list(score)
  }
  # ----------------- END INITIAL PROCESSING ----------------- #
  
  
  
  # ----------------- BEGIN CROSS-VALIDATION ----------------- #
  # split data into folds
  if (options$paired) {
    folds <- caret::createFolds(seq(1, nrow(X)/2), options$n_folds)
    fold_names <- names(folds)
    
    for (fname in fold_names) {
      folds[[fname]] <- which(options$X_label %in% options$X_label[folds[[fname]]])
    }
    
  } else {
    folds <- caret::createFolds(y, options$n_folds)
    fold_names <- names(folds)
  }
  
  # vector of cross-validation predictions
  y_pred <- y
  
  for (fname in fold_names) {
    indices <- folds[[fname]]
    X_train <- X[-indices, , drop = FALSE]
    y_train <- y[-indices]
    X_pred <- X[indices, , drop = FALSE]
    
    features <- select(X_train, y_train)
    
    # actually, check more for valid indices...
    if (length(features) == 0) {
      stop("method$select() did not return any features")
    }
    
    # store number of features selected in fold for later
    feats_per_fold[[fname]] <- length(features)
    
    model <- train(as.matrix(X_train[, features, drop = FALSE]), y_train)
    
    y_pred[indices] <- predict(model, as.matrix(X_pred[, features, drop = FALSE]))
  }
  
  return_values$cv_y <- y_pred
  
  # apply the list of functions in score to y_pred, y
  f_star <- function(f) {f(y, y_pred)}
  return_values$cv_score <- lapply(score, f_star)
  # ----------------- END CROSS-VALIDATION ----------------- #
  
  
  
  # ----------------- BEGIN RANDOM FEATURES ----------------- #
  n_trials <- options$rf_trials
  if (n_trials > 0) {
    n_scores <- length(score)
    rf_scores <- list(vector(mode = "numeric", length = n_trials))
    rf_scores <- rep(rf_scores, n_scores)
    
    for (trial in 1:n_trials) {
      
      for (fname in fold_names) {
        indices <- folds[[fname]]
        X_train <- X[-indices, , drop = FALSE]
        y_train <- y[-indices]
        X_pred <- X[indices, , drop = FALSE]
        
        # careful with sample() pathology here...
        # select random features
        total_features <- ncol(X_train)
        features <- sample(1:total_features, feats_per_fold[[fname]])
        
        model <- train(as.matrix(X_train[, features, drop = FALSE]), y_train)
        
        y_pred[indices] <- predict(model, as.matrix(X_pred[, features, drop = FALSE]))
      }
      
      # compute list of scores
      score_list <- lapply(score, f_star)
      
      # assign them to vectors in the list
      rf_scores <- lv_assign(rf_scores, score_list, trial)
    }
    
    return_values$rf_scores <- rf_scores
  }
  # ----------------- END RANDOM FEATURES ----------------- #
  
  
  
  # ----------------- BEGIN PERMUTATION TESTING ----------------- #
  n_trials <- options$pt_trials
  
  if (n_trials > 0) {
    n_scores <- length(score)
    pt_scores <- list(vector(mode = "numeric", length = n_trials))
    pt_scores <- rep(pt_scores, n_scores)
    
    y_perm <- y
    
    for (trial in 1:n_trials) {
      if (options$paired) { # create permuted y, flip pairs with a 50% probability
        for (fname in fold_names) {
          indices <- folds[[fname]]
          tmp_rn <- runif(length(indices)/2)
          flip_pairs <- which(tmp_rn > 0.5)
          flip_pairs_labels <- unique(options$X_label[indices])[flip_pairs]
          
          y_perm[indices] <- y[indices]
          
          for (ind_pair in flip_pairs_labels) {
            y_perm[which(options$X_label == ind_pair)[2]] <- y[which(options$X_label == ind_pair)[1]]
            y_perm[which(options$X_label == ind_pair)[1]] <- y[which(options$X_label == ind_pair)[2]]
          }
        }
      } else {# create permuted y, but only permute inside each fold
        for (fname in fold_names) {
          indices <- folds[[fname]]
          perm <- sample(1:length(indices))
          y_perm[indices] <- y[indices[perm]]
        }
      }
      
      for (fname in fold_names) {
        indices <- folds[[fname]]
        X_train <- X[-indices, , drop = FALSE]
        y_train <- y_perm[-indices]
        X_pred <- X[indices, , drop = FALSE]
        
        features <- select(X_train, y_train)
        model <- train(as.matrix(X_train[, features, drop = FALSE]), y_train)
        
        y_pred[indices] <- predict(model, as.matrix(X_pred[, features, drop = FALSE]))
      }
      
      if (options$compare_pred == "y") {
        # compute list of scores
        score_list <- lapply(score, f_star)
      } else if (options$compare_pred == "y_perm") {
        f_star_perm <- function(f) {f(y_perm, y_pred)}
        score_list <- lapply(score, f_star_perm)
      }
      
      pt_scores <- lv_assign(pt_scores, score_list, trial)
    }
    
    return_values$pt_scores <- pt_scores
  }
  # ----------------- END PERMUTATION TESTING ----------------- #
  
  
  
  # ----------------- BEGIN FINAL PROCESSING ----------------- #
  # unpack the list if its length is 1 (score was just a function)
  if (length(score) == 1) {
    return_values$cv_score <- return_values$cv_score[[1]]
    
    if ("rf_scores" %in% names(return_values)) {
      return_values$rf_scores <- return_values$rf_scores[[1]]
    }
    
    if ("pt_scores" %in% names(return_values)) {
      return_values$pt_scores <- return_values$pt_scores[[1]]
    }
  }
  # ----------------- END FINAL PROCESSING ----------------- #
  
  return(return_values)
}
lv_assign <- function(vec_list, val_list, v_index) {
  list_indices <- c(1:length(vec_list))
  for (ind in list_indices) {
    vec <- vec_list[[ind]]
    vec[v_index] <- val_list[[ind]]
    vec_list[[ind]] <- vec
  }
  return(vec_list)
}
validate_repeat <- function(X, y, method, options, n_trials = 100) {
  # we run validate() n_trials times, returning the vector of real scores
  # and the matrices of random feature scores/permutation test scores
  
  # ----------------- OPTIONS ----------------- #
  if (!("save" %in% names(options))) {
    options$save <- FALSE
  }
  if (options$save & !("save_file" %in% names(options))) {
    options$save_file <- paste0("model_validation_", Sys.time())
  }
  # ----------------- END OPTIONS ----------------- #
  
  
  return_vals <- list()
  
  for (trial in 1:n_trials) {
    message(paste("validate_repeat: trial", trial, "/", n_trials))
    val_scores <- validate(X, y, method, options)
    # remove the actual prediction from the validation
    val_scores["cv_y"] <- NULL
    return_vals[[trial]] <- val_scores
    if (options$save) {
      saveRDS(return_vals, file = paste0(options$save_file, ".RDS"))
    }
  }
  return(return_vals)
}
score_accuracy <- function(y, y_pred) {
  num <- as.numeric(y)
  num_pred <- as.numeric(y_pred)
  correct <- which(num == num_pred)
  accuracy <- length(correct) / length(y)
  return(accuracy)
}
plsda_analysis<-function(df, colstart,feature_to_remove,
                         condition_group,comparing_group,lassothresh, lassoalphal, 
                         nfold, cvtry,rondomfeature= NULL, permutelabel = NULL){
  
  
  df[,colstart:ncol(df)] <- log10(df[,colstart:ncol(df)])
  df[df == -Inf] <- 0
  
  # Remove specified features
  if(!is.null(feature_to_remove) && length(feature_to_remove) > 0) {
    df <- df[, -which(grepl(paste(feature_to_remove, collapse = "|"), colnames(df)))]
  }
  
  # Create combined condition column
  combined_conditions <- apply(df[condition_group], 1, paste, collapse = "_")
  df$condition <- combined_conditions
  
  # Filter data based on comparing groups
  filterdf <- df[which(grepl(paste(comparing_group, collapse= "|"), df$condition)),]
  data <- filterdf %>% dplyr::select("condition", everything())
  colstart_plsda <- colstart + 1
  
  # response
  y <- factor(data$condition, levels = unique(data$condition))
  
  
  # predictor
  X <- as.matrix(as.data.frame(lapply(data[, colstart_plsda:(ncol(data))], as.numeric)))
  X <- scale(X, center = TRUE, scale = TRUE)
  X = t(X)
  completerow = complete.cases(X)
  
  X = X[completerow,]
  X= t(X)
  
  X[is.nan(X)] <- 0
  #colnames(X) <- gsub("_", " ", colnames(X))
  
  # 
  # X_all <- as.matrix(as.data.frame(lapply(data_all[, colstart:(ncol(data_all))], as.numeric)))
  # X_all <- scale(X_all, center = TRUE, scale = TRUE)
  
  # X<-knnImputation(X)
  
  # select lasso features
  opts_sel <- list(n_trials = 100, threshold = lassothresh, alpha=lassoalphal, subfolds=nfold, return_count = FALSE)
  sel_features <- select_repeat_rev(X, y, selector = select_lasso_rev, options = opts_sel)
  print(sel_features)
  
  # if features are selected
  if(length(sel_features)>1){      
    
    
    X_sel <- X[,sel_features]
    # find plsda model
    model <- train_ropls_rev(X_sel, y, options  = list(n_LV = 2))
    
    # input for opts_plot
    
    
    
    # opts_plot for score
    df_features <- data.frame(name = colnames(X))
    df_features$label <- df_features$name
    opts_plot <- list(df_features = df_features,
                      loading_alpha = 1,# transparency for the loadings
                      score_alpha = 1,# transparency for the scores
                      LV_ind = c(1,2), # which LVs to plot
                      size =4,
                      y_name = "group") 
    
    plt_scores <- visualize_ropls_scores(model, y, options = opts_plot)
    print(plt_scores)
    
    # opts plot for model
    opts_plot$X <- X
    opts_plot$y <- y
    opts_plot$LV_ind <- 1
    opts_plot$mark_enrichment <- T
    plt_loadingsLV1_bar <- visualize_ropls_loadings_bar_rev(model, options = opts_plot)
    opts_plot$X <- X
    opts_plot$y <- y
    opts_plot$LV_ind <- 2
    opts_plot$mark_enrichment <- T
    plt_loadingsLV2_bar <- visualize_ropls_loadings_bar_rev(model, options = opts_plot)
    plt_loading=plt_loadingsLV1_bar/plt_loadingsLV2_bar
    print(plt_loadingsLV1_bar)
    print(plt_loadingsLV2_bar)
    print(plt_loading)
    
    #VIP Plot
    vipdataframe<-data.frame(feature = names(model@vipVn), score = model@vipVn)
    vipdataframe$mark <- NA
    
    for (ind_feat in 1:nrow(vipdataframe)) {
      tmp_mean <- rep(NA, length = nlevels(y))
      for (ind_class in 1:nlevels(y)) {
        tmp_mean[ind_class] <- mean(X[which(y == levels(y)[ind_class]),
                                      which(colnames(X) == vipdataframe$feature[ind_feat])])
      }
      vipdataframe$mark[ind_feat] <- levels(y)[which.max(tmp_mean)]
    }
    vipdataframe$mark  <- factor(vipdataframe$mark, levels = levels(y))
    
    vipdataframe<-vipdataframe[order(vipdataframe$score),]
    
    vipdataframeforgraph<-vipdataframe[which(vipdataframe$score>0.7),]
    
    
    plt_vip_bar<-ggplot(vipdataframeforgraph, aes(x=score, y= reorder(feature, score), fill=mark)) +
      xlab("")+
      ylab("")+
      ggtitle("VIP scores")+
      geom_bar(stat = "identity", color = "black")+
      theme_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(size=16,color = "black"), 
                     axis.text.y = ggplot2::element_text(size=16,color = "black"),
                     axis.title.x = ggplot2::element_text(size=16,color = "black"),
                     axis.title.y = ggplot2::element_text(size=16,color = "black"),
                     legend.key.size = unit(1, 'cm'),
                     legend.title = ggplot2::element_text(size=16,color = "black"),
                     legend.text = ggplot2::element_text(size=16,color = "black"),
                     legend.position = "right")
    
    print(plt_vip_bar)
    
    opts_sel <- list(n_trials = 100, threshold =lassothresh, alpha=lassoalphal, subfolds=nfold,  return_count = FALSE)
    select <- function(X, y) {return(select_repeat_rev(X, y, selector = select_lasso_rev, options = opts_sel)) }
    method = list(select=select,
                  train = train_ropls_rev,
                  predict = predict_ropls_rev,
                  score = score_accuracy)
    # change this line for validation rf_trials and pt_trials = 10 or 100
    if(is.null(rondomfeature)){
      rondomfeature = 0
    }
    
    if(is.null(permutelabel)){
      permutelabel = 0
    }
    opts = list(n_folds = 5, rf_trials = rondomfeature, pt_trials = permutelabel)
    return_cv <- validate_repeat(X, y, method, options = opts, n_trials=cvtry)
    
    
    
    cv_all=unlist(return_cv)
    print(mean(cv_all))
    
    # plt_scores+ggtitle(paste("5-fold CV accuracy: ", toString(round(mean(cv_all), digits = 0))))
    
    plt_val<-visualize_validate_largefont_rev(return_cv)
    print(plt_val)
    p = plt_scores+plt_vip_bar+plt_val
    print(p)
    return(list(
      scores = plt_scores,
      loadings = plt_loading,
      vip = plt_vip_bar,
      validation = plt_val,
      combined = p,
      vip_data = vipdataframe
    ))
  }  else {
    cat("Only one Selected feature:", paste(sel_features, collapse = ", "))
    
  }  
  
}

#-----PLSR vis and final code-----#
visualize_ropls_scores_plsr <- function(model, y,colresponse,options = list()){
  # ----------------- OPTIONS ----------------- #
  if (!("alpha" %in% names(options))) {
    options$alpha <- 1
  }
  if (!("size" %in% names(options))) {
    options$size <- 2.5
  }
  if (!("stroke" %in% names(options))) {
    options$stroke <- 0.5
  }
  # level at which to draw the ellipse for the data ellipse
  if (!("level" %in% names(options))) {
    options$level <- 0.95
  }
  if ("y" %in% names(options)) {
    y <- options$y
    if (is.factor(y)) {
      n_groups <- nlevels(y)
    } else {
      n_groups <- NA
    }
  } else {
    n_groups <- NA
  }
  # For regression, a color palette needs to be provided
  options$colors$y <- list(low = "lightblue1", high = "blue4")
  
  
  # which latent variables to check, defaults to the first two
  # if they are provided, ensure that the model has the required number of LVs
  if (!("LV_ind" %in% names(options))) {
    options$LV_ind <- c(1,2)
  } else if (ropls::getSummaryDF(model)$pre +
             ropls::getSummaryDF(model)$ort < max(options$LV_ind)) {
    stop("required LV exceed existing LVs")
  } else if (!(length(options$LV_ind) == 2)) {
    stop("two LVs required")
  }
  # ----------------- END OPTIONS ----------------- #
  
  # ----------------- GET SCORES ----------------- #
  # check first whether its a orthogonal PLS or a regular PLS
  if (ropls::getSummaryDF(model)$ort > 0) {
    if (options$LV_ind[1] == 1) {
      df_scores <- data.frame(LV1 = ropls::getScoreMN(model),
                              LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
                              y = y)
    } else {
      df_scores <- data.frame(LV1 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[1] - 1],
                              LV2 = ropls::getScoreMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1],
                              y = y)
    }
  } else {
    df_scores <- data.frame(LV1 = ropls::getScoreMN(model)[,options$LV_ind[1]],
                            LV2 = ropls::getScoreMN(model)[,options$LV_ind[2]],
                            y = y)
  }
  # --------------------- END GET SCORES ------------------- #
  
  
  # ---------------------- BEGIN PLOT ---------------------- #
  plt_scores <- ggplot2::ggplot(df_scores, ggplot2::aes(LV1, LV2, fill = y)) +
    ggplot2::geom_vline(xintercept = 0, size = 0.3) +
    ggplot2::geom_hline(yintercept = 0, size = 0.3) +
    ggplot2::geom_point(color = "black",
                        size = options$size,
                        alpha = options$alpha,
                        stroke = options$stroke,
                        shape = 21,
                        show.legend = TRUE) +
    ggplot2::labs(x = paste("scores on LV", options$LV_ind[1], " (",
                            toString(round(model@modelDF$R2X[options$LV_ind[1]] * 100)), "%)", sep = ""),
                  y = paste("scores on LV", options$LV_ind[2], " (",
                            toString(round(model@modelDF$R2X[options$LV_ind[2]] * 100)), "%)", sep = ""),
                  fill = colresponse, color = colresponse) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "right",
                   aspect.ratio = 1,
                   axis.text = ggplot2::element_text(color = "black"))
  
  
  plt_scores <- plt_scores +
    ggplot2::scale_fill_gradient(low = options$colors$y[["low"]], high = options$colors$y[["high"]])
  
  # ---------------------- END PLOT ---------------------- #
  
  return(plt_scores)
}
visualize_ropls_loadings_bar_plsr = function(model, colresponse,options = list()){
  
  # ----------------- BEGIN OPTIONS ----------------- #
  if (!("LV_ind" %in% names(options))) {
    options$LV_ind <- c(1)
  }
  if ("y" %in% names(options)) {
    y <- options$y
    if (is.factor(y)) {
      n_groups <- nlevels(y)
    } else {
      n_groups <- NA
    }
  } else {
    n_groups <- NA
  }
  if (!("mark_enrichment" %in% names(options)) | is.na(n_groups)) {
    options$mark_enrichment <- FALSE
  }
  if (options$mark_enrichment & (is.na(n_groups) | !("X" %in% names(options))))  {
    stop("Enrichment only works for classification and when X and y are provided")
  }
  
  if (ropls::getSummaryDF(model)$pre +
      ropls::getSummaryDF(model)$ort < options$LV_ind) {
    stop("required LV exceed existing LVs")
  }
  
  if (!("df_features" %in% names(options))) {
    options$df_features <- data.frame(name = rownames(model@loadingMN),
                                      label = rownames(model@loadingMN))
  }
  
  # ----------------- END OPTIONS ----------------- #
  
  # check first whether its a orthogonal PLS or a regular PLS
  if (ropls::getSummaryDF(model)$ort > 0) {
    stop("orthogonal PLS-DA not supported yet")
    # if (options$LV_ind[1] == 1) {
    #   df_loadings <- data.frame(LV1 = ropls::getLoadingMN(model),
    #                             LV2 = ropls::getLoadingMN(model, orthoL = TRUE)[,options$LV_ind[2] - 1])
    # } else {
    #   df_loadings <- data.frame(LV1 = ropls::getLoadingMN(model, orthoL = TRUE)[, options$LV_ind[1] - 1],
    #                             LV2 = ropls::getLoadingMN(model, orthoL = TRUE)[, options$LV_ind[2] - 1])
    # }
  } else {
    df_loadings <- data.frame(LV = ropls::getLoadingMN(model)[,options$LV_ind[1]],
                              vip_scores = ropls::getVipVn(model))
    df_loadings$features <- rownames(df_loadings)
    df_loadings$labels <- options$df_features$label[match(rownames(df_loadings), options$df_features$name)]
  }
  
  
  
  # TODO: catch if its an orthogonal
  
  if (options$mark_enrichment & !is.na(n_groups)) {
    df_loadings$mark <- NA
    X <- options$X
    
    for (ind_feat in 1:nrow(df_loadings)) {
      tmp_mean <- rep(NA, length = nlevels(y))
      for (ind_class in 1:nlevels(y)) {
        tmp_mean[ind_class] <- mean(X[which(y == levels(y)[ind_class]),
                                      which(colnames(X) == df_loadings$features[ind_feat])])
      }
      # change color for loadings
      #1. using median
      df_loadings$mark[ind_feat] <- levels(y)[which.max(tmp_mean)]
      #2. using loading direction
      # if (df_loadings$LV[ind_feat]<0){
      #   df_loadings$mark[ind_feat] <-"p"
      # }else{
      #   df_loadings$mark[ind_feat] <-"b"
      # }
      
    }
    df_loadings$mark  <- factor(df_loadings$mark, levels = levels(y))
  }
  
  
  
  df_loadings <- df_loadings[order(df_loadings$vip_scores), ]
  # df_loadings <- df_loadings[which(df_loadings$vip_scores>1), ]
  df_loadings$features <- factor(df_loadings$features, levels = unique(df_loadings$features))
  
  df_loadings$mark <- NA
  df_loadings$mark  <- colresponse
  # df_loadings <- df_loadings[which(df_loadings$vip_scores>1), ]
  
  
  
  # plot loadings sorted according to the VIP score and color coding it
  # according to enrichent in classes
  
  plt_bar <- ggplot2::ggplot(data = df_loadings, ggplot2::aes(x = features, y = LV)) +
    ggplot2::geom_bar(stat = "identity", color = "black", aes(fill = mark)) +
    ggplot2::scale_fill_manual(values = "purple") +
    ggplot2::coord_flip() +
    ggplot2::xlab("") +
    ggplot2::ylab(paste("LV", options$LV_ind, " loadings", sep = "")) +
    ggplot2::scale_x_discrete(labels = df_loadings$labels) +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size=16,color = "black"), 
                   axis.text.y = ggplot2::element_text(size=16,color = "black"),
                   axis.title.x = ggplot2::element_text(size=16,color = "black"),
                   axis.title.y = ggplot2::element_text(size=16,color = "black"),
                   legend.position = "none"
    )
  print(plt_bar)
  return(plt_bar)
}
score_r2 <- function(y, y_pred) {
  num <- as.numeric(y)
  num_pred <- as.numeric(y_pred)
  y_bar <- mean(num)
  total_var <- sum((num - y_bar) ^ 2)
  residual_var <- sum((num - num_pred) ^ 2)
  r2 <- 1 - residual_var / total_var
  return(r2)
}
plsr_analysis = function(df,logcolstart,colstart,feature_to_remove,colresponse, 
                         plsrthresh, plsralphal,plsrnfold,plsrcvtry, 
                         plsrrf,plsrpt,reverse_vip_score = F){
  
  
  
  df[,logcolstart:ncol(df)] <- log10(df[,logcolstart:ncol(df)])
  df[df == -Inf] <- 0
  
  # Remove specified features
  if(!is.null(feature_to_remove) && length(feature_to_remove) > 0) {
    df <- df[, -which(grepl(paste(feature_to_remove, collapse = "|"), colnames(df)))]
  }
  data <- df
  
  X <- as.matrix(as.data.frame(lapply(data[, colstart:(ncol(data))], as.numeric)))
  
  X <- scale(X, center = TRUE, scale = TRUE)
  X = t(X)
  completerow = complete.cases(X)
  
  X = X[completerow,]
  X= t(X)
  
  X[is.nan(X)] <- 0
  #colnames(X) <- gsub("_", " ", colnames(X))
  
  
  
  y <- data[[colresponse]]
  
  if (length(which(is.na(y))>0)){
    
    X<-X[-which(is.na(y)),]
    y<-y[-which(is.na(y))]
  }
  
  # select features by lasso
  opts_sel <- list(n_trials = 100, threshold =plsrthresh, 
                   alpha=plsralphal, 
                   subfolds=plsrnfold, 
                   return_count = FALSE)
  sel_features <- select_repeat_rev(X, y, selector = select_lasso_rev, options = opts_sel)
  print(sel_features)
  
  if(length(sel_features)>1){     
    X_sel <- X[,sel_features]
    
    # build plsr model
    model <- train_ropls_rev(X_sel, y, options  = list(n_LV = 2))
    # opts_plot for score
    df_features <- data.frame(name = colnames(X))
    df_features$label <- df_features$name
    opts_plot <- list(df_features = df_features,
                      alpha = 0.75 ,# transparency for the loadings
                      LV_ind = c(1,2), # which LVs to plot
                      size =5
    ) 
    
    # plot score plot
    plt_scores <- visualize_ropls_scores_plsr(model, y, colresponse, options = opts_plot)
    print(plt_scores)
    print("scoring done!")
    
    # opts plot for model
    opts_plot$X <- X
    opts_plot$y <- y
    opts_plot$LV_ind <- 1
    plt_loadingsLV1_bar <- visualize_ropls_loadings_bar_plsr(model, colresponse,options = opts_plot)
    print(plt_loadingsLV1_bar)
    print("loadingsLV1 done!")
    
    
    opts_plot$X <- X
    opts_plot$y <- y
    opts_plot$LV_ind <- 2
    plt_loadingsLV2_bar <- visualize_ropls_loadings_bar_plsr(model, colresponse, options = opts_plot)
    print(plt_loadingsLV2_bar)
    print("loadingsLV2 done!")
    
    
    plt_loading=plt_loadingsLV1_bar/plt_loadingsLV2_bar
    print(plt_loading)
    
    #VIP Plot
    vipdataframe<-data.frame(feature = names(model@vipVn), score = model@vipVn)
    vipdataframe$mark <- NA
    vipdataframe$mark  <- colresponse
    vipdataframe<-vipdataframe[order(vipdataframe$score),]
    
    vipdataframegraph<-vipdataframe[which(vipdataframe$score>0.5),]
    if (reverse_vip_score == T) {
      vipdataframegraph$score <- ifelse(vipdataframegraph$score > 0, -vipdataframegraph$score, vipdataframegraph$score)
    } 
    
    vipdataframegraph <- vipdataframegraph[order(vipdataframegraph$score), ]
    
    
    
    
    plt_vip_bar<-ggplot(vipdataframegraph, aes(x=score, y= reorder(feature, abs(score)), fill=mark)) +
      xlab("")+
      ylab("")+
      ggtitle("VIP scores")+
      geom_bar(stat = "identity", color = "black")+
      scale_fill_manual(values = "purple")+
      theme_classic() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(size=16,color = "black"), 
                     axis.text.y = ggplot2::element_text(size=16,color = "black"),
                     axis.title.x = ggplot2::element_text(size=16,color = "black"),
                     axis.title.y = ggplot2::element_text(size=16,color = "black"),
                     legend.key.size = unit(1, 'cm'),
                     legend.title = ggplot2::element_text(size=16,color = "black"),
                     legend.text = ggplot2::element_text(size=16,color = "black"),
                     legend.position = "none")
    
    print(plt_vip_bar)
    print("vipbar done!")
    
    
    
    opts_sel <- list(n_trials = 100, threshold = plsrthresh, alpha=plsralphal, subfolds=plsrnfold,  return_count = FALSE)
    select <- function(X, y) { return(select_repeat_rev(X, y, selector = select_lasso_rev, options = opts_sel)) }
    method = list(select=select, 
                  train = train_ropls_rev, 
                  predict = predict_ropls_rev,
                  score = score_r2)
    # change rf_trials = 10 or 100 and pt_trials = 10 or 100 for validation
    opts = list(n_folds = 5, rf_trials = plsrrf, pt_trials = plsrpt)
    # change cvtry = 100 or 10 for validation
    return_cv <- validate_repeat(X, y, method, opts, n_trials=plsrcvtry)
    cv_all=unlist(return_cv)
    print(mean(cv_all))
    
    # plot accuarcy
    plt_val<-visualize_validate_largefont_rev(return_cv)
    print(plt_val)
    print("validation done!")
    
    
    p = plt_scores+plt_vip_bar+plt_val
    print(p)
    return(list(
      scores = plt_scores,
      loadings = plt_loading,
      vip = plt_vip_bar,
      validation = plt_val,
      combined = p,
      vip_data = vipdataframe
    ))
    print("plsr finished")
    
  }else{
    
    print("only one feature selected by regularization")
  }
  
  
}

#-----constellation networking------#
correlation_network_qw = function(X, sel_features, title, options = list()) {
  if (!("threshold" %in% names(options))) {
    options$threshold <- 0.8
  }
  if (!("df_features" %in% names(options))) {
    options$df_features <- data.frame(name = colnames(X),
                                      label = colnames(X))
  }
  if (!("node_size" %in% names(options))) {
    options$node_size <- 8
  }
  if (!("FDR" %in% names(options))) {
    options$FDR <- 0.05 # no filter based on signifance
  }
  if (!("text_size" %in% names(options))) {
    options$text_size <- 5
  }
  if (!("algorithm" %in% names(options))) {
    options$algorithm <- 'star'
  }
  if (!("method" %in% names(options))) {
    options$method <- "BH"
  }
  # options$FDR <- 0.05
  # print(options$FDR)
  
  tidy_cors <- X %>%
    correlate(method = "spearman") %>%
    stretch()
  NArows = complete.cases(tidy_cors$r)
  tidy_cors <- tidy_cors[NArows, ]
  
  tidy_cors$p <- NA
  for (ind in 1:nrow(tidy_cors)) {
    if (!(tidy_cors$x[ind] == tidy_cors$y[ind])) {
      tmp <- cor.test(X[,tidy_cors$x[ind]], X[,tidy_cors$y[ind]], method = "spearman")
      tidy_cors$p[ind] <- tmp$p.value
    }
  }
  
  
  DTop_cors = tidy_cors
  tidy_cors$p <- p.adjust(tidy_cors$p, method = options$method, n = length(tidy_cors$p) -
                            length(which(is.na(tidy_cors$r))))
  DTop_cors$p.adj <- p.adjust(DTop_cors$p, method = options$method, n = length(DTop_cors$p) -
                                length(which(is.na(DTop_cors$r))))
  DTop_cors$method <- options$method
  
  DTop_cors = DTop_cors %>%
    filter((is.element(x, sel_features) | is.element(y, sel_features)))
  colnames(DTop_cors) = gsub("y", "Selected Features", colnames(DTop_cors))
  colnames(DTop_cors) = gsub("x", "Correlated Features", colnames(DTop_cors))
  
  print(tidy_cors$p)
  
  graph_cors <- tidy_cors %>%
    filter(abs(r) > options$threshold  &
             p <= options$FDR &
             (is.element(x, sel_features) | is.element(y, sel_features))) %>%
    igraph::graph_from_data_frame(directed = FALSE)
  
  layout <- ggraph::create_layout(graph_cors, layout = 'igraph', algorithm = options$algorithm)
  
  layout$name <- options$df_features$label[match(layout$name, options$df_features$name)]
  layout$name <- gsub("_", " ", layout$name)
  
  node_colors <- vector(mode = "list", length = length(igraph::V(graph_cors)$name))
  node_colors[is.element(igraph::V(graph_cors)$name, sel_features)] <- 'purple3' # selected features
  node_colors[!is.element(igraph::V(graph_cors)$name, sel_features)] <- 'lightblue1' # other features
  
  plt_graph <- ggraph::ggraph(layout) +
    ggraph::geom_edge_link(aes(color = r), edge_width = 1) +
    ggplot2::guides(edge_alpha = 0.2, edge_width = "none") +
    ggplot2::ggtitle(title) +
    ggraph::scale_edge_colour_gradientn(limits = c(-1, 1),
                                        colors = rev(colorRampPalette(RColorBrewer::brewer.pal(n = 10, name = "PuOr"))(100))) +
    # colors = rev(colorRampPalette(brewer.pal(6, name = "Purples"))(100))) +
    # colors = rev(colorRampPalette(colors=c("#00425A", "white"))(100))) +
    ggraph::geom_node_point(shape = 21, color = "black",
                            fill = node_colors, size = options$node_size, stroke = 0.1) +
    ggraph::geom_node_text(aes(label = name), size = options$text_size,
                           point.padding = NA, box.padding = 0, nudge_x = 0, nudge_y = 0, repel = T) +
    ggplot2::theme(aspect.ratio = 1, legend.text = ggplot2::element_text(size = 7)) +
    ggraph::theme_graph(background = "white", base_family = 'Helvetica')+
    ggplot2::theme(legend.position = "right")
  plt <- plot(plt_graph)
  return(list(
    plt = plt,
    consdata = DTop_cors
  ))
}
constellation_plotting <- function(df, log10colstart, feature_to_remove,
                                   condition_group = NULL,
                                   comparing_group = NULL,
                                   colresponse = NULL,
                                   lassoselection, lassomodel,
                                   colstart = NULL,
                                   lassothresh, lassoalphal, nfold,
                                   selected_features_list, 
                                   conspvalue,
                                   consRvalue,
                                   conspadjustmethod, 
                                   nodesize, cons_text_size) {
  
  df[, log10colstart:ncol(df)] <- log10(df[, log10colstart:ncol(df)])
  df[df == -Inf] <- 0
  
  if (!is.null(feature_to_remove) && length(feature_to_remove) > 0) {
    df <- df[, !colnames(df) %in% feature_to_remove]
  }
  
  if (lassoselection) {
    if (lassomodel == "PLS-DA") {
      df$combinedcondition <- apply(df[condition_group], 1, paste, collapse = "_")
      pattern <- paste(comparing_group, collapse = "|")
      filterdf <- df[grepl(pattern, df$combinedcondition), ]
      data <- filterdf %>% select(combinedcondition, everything())
      y <- factor(data$combinedcondition, levels = comparing_group)
      colstartX <- colstart + 1
    } else if (lassomodel == "PLS-R") {
      data <- df
      colstartX <- colstart
      y <- data[[colresponse]]
    }
    
    X <- scale(as.matrix(data[, colstartX:ncol(data)]))
    colnames(X) = gsub( "-", "_", colnames(X))
    opts_sel <- list(n_trials = 100, threshold = lassothresh, alpha = lassoalphal, subfolds = nfold, return_count = FALSE)
    sel_features <- select_repeat_rev(X, y, selector = select_lasso_rev, options = opts_sel)
    X_sel <- X[, sel_features]
    model <- train_ropls_rev(X_sel, y, options = list(n_LV = 2))
    
    vip_df <- data.frame(feature = names(model@vipVn), score = model@vipVn)
    vip_df$mark <- sapply(vip_df$feature, function(f) {
      means <- sapply(levels(y), function(cl) mean(X[y == cl, f]))
      levels(y)[which.max(means)]
    })
    if (lassomodel == "PLS-DA") {
      vip_df$mark <- factor(vip_df$mark, levels = levels(y))
    } else if (lassomodel == "PLS-R") {
      vip_df$mark <- colresponse
    }
    
    if (lassomodel == "PLS-DA") {
      feature1 <- vip_df$feature[vip_df$mark == comparing_group[1]]
      feature2 <- vip_df$feature[vip_df$mark == comparing_group[2]]
    } else {
      feature1 <- sel_features
      feature2 <- NULL
      comparing_group <- colresponse
    }
    
    consopts <- list(FDR = conspvalue, threshold = consRvalue, node_size = nodesize, text_size = cons_text_size, method = conspadjustmethod)
    
    if (length(feature1) > 0 && length(feature2) > 0) {
      
      row1 <- which(y == comparing_group[1])
      X1 <- X[row1, ]
      row2 <- which(y == comparing_group[2])
      X2 <- X[row2, ]
      cons1 <- correlation_network_qw(X1, feature1, comparing_group[1], consopts)
      cons2 <- correlation_network_qw(X2, feature2, comparing_group[2], consopts)
      
      consplt <- cons1[[1]] / cons2[[1]]
      cons1[[2]]$Group <- comparing_group[1]
      cons2[[2]]$Group <- comparing_group[2]
      constable <- rbind(cons1[[2]], cons2[[2]])
      
      return(list(plt = consplt, consdata = constable))
      
    } else if (length(feature1) > 0 && length(feature2) == 0) {
      if (lassomodel == "PLS-DA") {
        row1 <- which(y == comparing_group[1])
        X1 <- X[row1, ]
      }else if (lassomodel == "PLS-R"){
        X1 = X
      }
      return(correlation_network_qw(X1, feature1, comparing_group[1], consopts))
    } else if (length(feature2) > 0&& length(feature1) == 0) {
      
      row2 <- which(y == comparing_group[2])
      X2 <- X[row2, ]
      return(correlation_network_qw(X2, feature2, comparing_group[2], consopts))
    }
    
  } else {
    
    df$combinedcondition <- apply(df[condition_group], 1, paste, collapse = "_")
    data <- df[grepl(comparing_group, df$combinedcondition), ]
    data <- data %>% select(combinedcondition, everything())
    X <- scale(as.matrix(data[, (colstart + 1):ncol(data)]))
    consopts <- list(FDR = conspvalue, threshold = consRvalue, node_size = nodesize, text_size = cons_text_size, method = conspadjustmethod)
    return(correlation_network_qw(X, selected_features_list, comparing_group, consopts))
  }
}

# -----------------------------------------------------------------------------#
bootswatch_themes <- c(
  "cerulean", "cosmo", "cyborg", "darkly", "flatly",
  "journal", "litera", "lumen", "lux", "materia",
  "minty", "morph", "pulse", "quartz", "sandstone",
  "simplex", "sketchy", "slate", "solar", "spacelab",
  "superhero", "united", "vapor", "yeti", "zephyr"
)
themes <- lapply(bootswatch_themes, function(t) bs_theme(version = 5, bootswatch = t))
names(themes) <- bootswatch_themes


# UI -------------------------------------------------------------------------
ui <- fluidPage(
  HTML("<!-- Developed by Qixin Wang @ 07/09/2025 -->"),
  titlePanel(
  HTML("<b>SPiDR</b><br>
        <small>(System Processor of integrated Data from Research)<br>
        (version:07-09-2025)</small>"), 
  windowTitle = "SPiDR"),
  theme = bs_theme(bootswatch = "journal"),
  absolutePanel(top = 10, right = 10, width = 200,
   selectInput("theme_select", NULL, choices = names(themes), 
                selected = "journal")),
  tags$style(HTML("
    /* Left nav tab text */
    .nav-pills > li > a {
      font-size: 12px; /* sidebar tab font */
      font-weight: bold;
    }

    /* Right content area */
    .tab-content {
      font-size: 14px; /* main panel font, like font size 5 */
      font-family: 'Arial';
      color: #333333;
    }
  ")),
  #theme = shinytheme("simplex"),
  
  
  navlistPanel(
    id = "main_nav",
    widths = c(2, 10),
    
    
    #Data Upload & Processing Section-----
    tabPanel(
      
      #Data uploading and processing-------------------
      widths = c(2, 10),
      "Data Upload & Processing",
      icon = icon("upload"),
      tags$div(
        "REMINDER: Data must contain", 
        tags$b("exactly 'Sample_ID'"), 
        "as the sample identifier column name."
      ),
      sidebarLayout(
        
        sidebarPanel(
          widths = c(2, 10),
          fileInput("file", "Upload Data", accept = c(".csv", ".xlsx")),
          conditionalPanel(
            condition = "output.fileUploaded",
            tags$hr(),
            h4("Data Processing"),
            awesomeCheckbox("enable_processing", "Enable Processing", FALSE),
            
            conditionalPanel(
              condition = "input.enable_processing",
              uiOutput("group_var_select"),
              numericInput("colstart", "First Analyte Index:", 1),
              awesomeCheckbox("sd_threshold", "Standard Deviation QC", FALSE),
              conditionalPanel(
                condition = "input.sd_threshold",
                sliderInput("sd_thresh", "SD threshold (SD > thresh * Mean):", 0, 2, 0.3, 0.05)
              ),
              awesomeCheckbox("PBScutoff", "PBS Substracting", FALSE),
              conditionalPanel(
                condition = "input.PBScutoff",
                sliderInput("subsd", "N (PBS cutoff: Mean(PBS) + n*SD(PBS)):", 0, 10, 3, 0.5)
              ),
              numericInput("valuebelowzero", "Floor Value for Negatives:", 0.1),
              actionButton("process_button", "Process Data", 
                           class = "btn-primary"),
              tags$hr(),
              downloadButton("export_data", "Export Processed Data", class = "btn-success")
              
            )
          )
        ),
        
        mainPanel(
          width = 8,
          tabsetPanel(tabPanel("Original Data", DTOutput("raw_data_table")),
                      tabPanel("Processed Data",DTOutput("processed_data_table"))
          )
        )
      )
      
      #-------------------
    ),
    
    # Analysis Section--------
    navbarMenu(
      "Fold change calculation",
      icon = icon("balance-scale"),
      
      # Fold Change Analysis (matched-subject)----------
      tabPanel(
        "Matched-subject Fold Change",
        icon = icon("exchange-alt"),
        tags$div("REMINDER: Data must contain", 
                 tags$b("exactly 'Subject_ID'"), 
                 "as the Subject identifier column name."
        ),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_fc", "Data Source:",
                         choices = c("Raw Data", "Processed Data"),
                         selected = "Processed Data"),
            selectInput("fold_calc_var", "Calculation Variable:", 
                        choices = NULL),
            uiOutput("baseline_ui"),
            numericInput("fold_colstart", "First Analyte Index:", 
                         value = 8),
            actionButton("calc_fold_btn", "Calculate Fold Changes", 
                         class = "btn-primary"),
            tags$hr(),
            downloadButton("export_fold", "Export Fold Change Data", 
                           class = "btn-success")
          ),
          mainPanel(
            tabsetPanel(
              tabPanel("Input Data", DTOutput("fc_Match_data_input")),
              tabPanel("Fold Change Data", DTOutput("fold_change_table_MATCH")))
          )
        )
      ),
      
      # Fold Change Analysis (custom)----------
      tabPanel(
        "Condition Group vs Control",
        icon = icon("project-diagram"),
        tags$div("REMINDER: Please consider either", 
                 tags$b("exactly 'mean'"), 
                 "or",
                 tags$b("exactly 'median'"), 
                 "to calculate the baseline reference."),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            
            radioButtons("data_source_cust", "Data Source:",
                         choices = c("Raw Data", "Processed Data"),
                         selected = "Processed Data"),
            selectInput("ConditionGroup", "Calculation Variable:", 
                        choices = NULL),
            uiOutput("reference_group_ui"),
            numericInput("fold_colstart_cust", "First Analyte Column:", 
                         value = NULL),
            selectInput("reference_method", "Reference Calculation Method:",
                        choices = c("mean", "median"),
                        selected = "median"),
            actionButton("calc_fold_btn_cust", "Calculate Fold Changes", 
                         class = "btn-primary"),
            tags$hr(),
            downloadButton("export_fold_cust", "Export Fold Change Data", 
                           class = "btn-success")
            
          ),
          mainPanel(
            width = 8,
            tabsetPanel(
              tabPanel("Input Data", DTOutput("fc_NonMatch_data_input")),
              tabPanel("Fold Change Results", DTOutput("fold_change_table_Non_MATCH") 
              )
            )
          )
        )
      )
      #---------------
    ),
    
    
    
    # Stat analysis---------------
    tabPanel(
      #P value analysis-------------------
      
      "P value calculation",
      icon = icon("calculator"),
      tags$div("REMINDER: If pvalue adjustment is not required, export", 
               tags$b("Raw Stat"), 
               "as final results."),
      sidebarLayout(
        sidebarPanel(
          radioButtons("data_source_stat", "Data Source:",
                       choices = c("Raw Data", 
                                   "Processed Data", 
                                   "Fold Change Data Match", 
                                   "Fold Change Data Non-Match"),
                       selected = "Processed Data"),
          radioButtons("test_type", "Test Type:",
                       choices = c("Wilcoxon" = "wilcox", "ANOVA" = "anova"),
                       selected = "wilcox"),
          numericInput("statcolstart", "Starting Column Index", 1),
          uiOutput("compare_cols_ui"),  
          uiOutput("pvalue_condition_ui"),  # Dynamic input based on group1 values
          checkboxInput("paired", "Paired Test", FALSE),
          actionButton("calc_btn", "Calculate P-values", class = "btn-primary"),
          tags$hr(),
          downloadButton("export_raw_stat", "Export raw Stat", 
                         class = "btn-success"),
          
          
          # Conditional filtering parameters (hidden until calculation done)
          conditionalPanel(
            awesomeCheckbox("pvalueadj","Enable p-value adjustment",F),
            conditionalPanel(condition = "input.pvalueadj",
                             h4("Conditional Filtering Parameters"),
                             uiOutput("filtercondition1_ui"),  # Dynamic input based on group1 values
                             uiOutput("filtercondition2_ui"),  # Dynamic input based on group2 values
                             uiOutput("var_sel_ui"),     # Dynamic input based on Variables
                             radioButtons("method", "P-value Adjustment Method",
                                          choices = c("holm", "hochberg", "hommel", "bonferroni", 
                                                      "BH", "BY", "fdr", "none")),
                             actionButton("filter_btn", "Apply Filtering", class = "btn-primary"),
                             tags$hr(),
                             downloadButton("export_filter_stat", "Export Adjusted Stat", 
                                            class = "btn-success")
            )
          )
        ),
        mainPanel(
          width = 8,
          tabsetPanel(
            tabPanel("Input Data", DTOutput("stat_data_table")),
            tabPanel("P-value Results", DTOutput("pvalue_table")),
            tabPanel("Adjusted Results", DTOutput("filtered_table"))
          )
        )
      )
      #------------
      
    ),
    
    
    
    # Visualization Section------------------
    navbarMenu(
      "Visualization",
      icon = icon("chart-bar"),
      # Heatmap Visualization-----
      tabPanel(
        "Heatmap Visualization",
        icon = icon("th"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_heatmap", "Data Source:",
                         choices = c("Processed Data", "Raw Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Processed Data"),
            fileInput("defineorderfile", "Optional: Upload Define Order (.xlsx or .csv with 1 column)",
                      accept = c(".csv", ".xlsx")),
            checkboxInput("scaling", "Z-score Scaling", value = FALSE),
            checkboxInput("log", "Log10 Transform", value = TRUE),
            checkboxInput("showisotype", "Show Isotype Labels", value = TRUE),
            checkboxInput("splitcondition", "Split Columns by Condition", value = TRUE),

            selectizeInput("sepcolcondition", "Split Column (if splitting):", choices = NULL),
            numericInput("colstart_heatmap", "Data Column Start Index:", value = 1),
            
            uiOutput("group_vars"),
            downloadButton("download_define_order_template", "Download Sample Order Template" , class = "btn-success"),
            
            selectInput("numericorder", "Order Samples By Numeric Column:", choices = NULL, selected = ""),
            
            numericInput("min", "Color Scale Min", value = 0),
            numericInput("max", "Color Scale Max", value = 7),
            actionButton("generate", "Generate Heatmap", icon = icon("play"), class = "btn-primary"),
            numericInput("pdf_width", "PDF Width (inches)", value = 10, min = 1, max = 50),
            numericInput("pdf_height", "PDF Height (inches)", value = 12, min = 1, max = 50),
            selectInput("legend_side", "Legend Position", 
                        choices = c("right", "left", "bottom", "top"), 
                        selected = "right"),
            selectInput("anno_legend_side", "Annotation Legend Position",
                        choices = c("top", "bottom", "left", "right"),
                        selected = "top")
          ),
          mainPanel(
            width = 8,
            tabsetPanel(
              tabPanel("Input Data", DTOutput("heatmap_data_table")),
              tabPanel("Heatmap PLot",plotOutput("heatmap_plot", height = "800px"),
                       downloadButton("download_heatmap_pdf", "Download Heatmap as PDF", class = "btn-success")
              )
            )
          )
          
        )
      ),
      
      
      # Univariate Visualization-------------------
      tabPanel(
        "Univariate Plots",
        icon = icon("chart-bar"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_vis", "Data Source:",
                         choices = c("Raw Data", 
                                     "Processed Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Processed Data"),
            selectInput("plot_type", "Plot Type:",
                        choices = c("Boxplot", "Scatter", "Line", "Histogram", "Smooth")),
            uiOutput("x_var_ui"),
            uiOutput("y_var_ui"),
            uiOutput("color_var_ui"),
            conditionalPanel(
              condition = "input.plot_type != 'Histogram'",
              sliderInput("alpha", "Point Transparency:", 0.1, 1, 0.7)
            ),
            checkboxInput("show_points", "Show Points", value = TRUE),
            conditionalPanel(
              condition = "input.show_points && (input.plot_type == 'Boxplot' || input.plot_type == 'Smooth')",
              sliderInput("point_size", "Point Size:", 0.5, 5, 1.5, 0.1),
              sliderInput("beeswarm_width", "Beeswarm Width:", 0.1, 1, 0.4, 0.05)
            ),
            sliderInput("dodge_width", "Dodge Width:", 0.1, 1, 0.6, 0.05),
            selectInput("plot_theme", "Theme:",
                        choices = c("classic", "minimal", "dark", "bw", "light","void")),
            uiOutput("filter_controls"),
            downloadButton("export_plot", "Export Plot" , class = "btn-success")
          ),
          mainPanel(
            plotOutput("main_plot", height = "600px")
          )
        )
      ),
      
      
      
    ),
    
    
    
    # Multivariate Visualization ---------------
    navbarMenu( 
      "Multivariate Analysis",
      icon = icon("brain"),
      #PCA-----------------------------
      tabPanel(
        "PCA",
        icon = icon("clone"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_PCA", "Data Source:",
                         choices = c("Raw Data", 
                                     "Processed Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Raw Data"),           
            numericInput("pca_colstart", "Start Column for Features", value = 4, min = 2),
            h4("Sample Grouping"),
            uiOutput("pca_condition_ui"),
            uiOutput("pca_comparing_group_ui"),
            h4("Feature Exclusion"),
            uiOutput("pca_feature_remove_ui"),
            h4("Plot Customization"),
            numericInput("pca_point_size", "Point Size", value = 3, min = 1, max = 10, step = 0.5),
            sliderInput("pca_point_alpha", "Point Transparency", min = 0.1, max = 1, value = 0.575),
            numericInput("pca_point_stroke", "Point Border Stroke", value = 0.5, min = 0.1, max = 2, step = 0.1),
            numericInput("pca_font_size", "Feature Label Size", value = 3, min = 1, max = 10),
            numericInput("pca_n_top_features", "Number of Top Features", value = 10, min = 1, max = 50),
            sliderInput("pca_ellipse_level", "Ellipse Confidence Level", min = 0.5, max = 0.99, value = 0.95),
            actionButton("run_pca_analysis", "Run PCA Analysis", class = "btn-primary"),
            tags$hr(),
            h4("Download Options"),
            numericInput("pca_pdf_width", "PDF Width (inches)", value = 10, min = 1),
            numericInput("pca_pdf_height", "PDF Height (inches)", value = 8, min = 1)
          ),
          mainPanel(
            width = 8,
            tabsetPanel(
              tabPanel("Input Data", 
                       DTOutput("pca_data_preview")),
              tabPanel("PCA Plot", 
                       div(id = "plot-container",
                           withSpinner(plotOutput("pca_plot", height = "800px"))
                       ),
                       downloadButton("download_pca_pdf", "Download PCA Plot as PDF" , class = "btn-success"))
            )
          )
        )
      ),
      
      
      
      #PLSDA---------------
      tabPanel(
        "PLS-DA (LASSO selection)",
        icon = icon("code-compare"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_plsda", "Data Source:",
                         choices = c("Raw Data", 
                                     "Processed Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Raw Data"),     
            numericInput("colstart_plsda", "Start Column for Features", value = 4, min = 2),
            uiOutput("plsda_condition_ui"),
            uiOutput("comparing_group_plsda_ui"),
            uiOutput("feature_remove_plsda_ui"),
            tags$hr(),
            h4("Lasso and Validation Settings"),
            sliderInput("lasso_threshold_plsda", "Lasso Threshold (0~1)", min = 0, max = 1, value = 0.9),
            sliderInput("lasso_alpha_plsda", "Lasso Alpha (0=ridge, 1=lasso)", min = 0, max = 1, value = 1),
            numericInput("nfold_plsda", "Lasso Cross-Validation Folds", value = 5),
            numericInput("cvtry_plsda", "Repeat CV Rounds", value = 1, min = 1),
            numericInput("rondomfeature_plsda", "Random Feature Validation",value = 0),
            numericInput("permutelabel_plsda", "Permuted Label Validation", value = 0),
            actionButton("generate_PLSDA", "Run PLS-DA", class = "btn-primary"),
            h4("Download Settings"),
            numericInput("plsda_pdf_width", "PDF Width (inches)", value = 10),
            numericInput("plsda_pdf_height", "PDF Height (inches)", value = 10)
          ),
          mainPanel(
            width = 8,
            tabsetPanel(
              tabPanel("Input Data", DTOutput("plsda_data_table")),
              #------------plsda results------------------
              tabPanel("PLS-DA Results",
                       tabsetPanel(
                         tabPanel("PLS-DA results", plotOutput("plsda_plot", height = "500px"),
                                  div(style = "margin-top: 10px;",downloadButton("download_plsda_plot", "Downoad Combined Plot as PDF" , class = "btn-success"))
                         ),
                         tabPanel("Scores Plot", plotOutput("plsda_plot_scores", height = "500px"),
                                  div(style = "margin-top: 10px;", downloadButton("download_plsda_scores_plot", "Download Scores Plot" , class = "btn-success"))
                         ),
                         tabPanel("Loadings Plot",
                                  plotOutput("plsda_plot_loadings", height = "500px"),
                                  div(style = "margin-top: 10px;", downloadButton("download_plsda_loading_plot", "Download Loading Plot", class = "btn-success"))
                         ),
                         tabPanel("VIP Plot",
                                  plotOutput("plsda_plot_vip", height = "500px"),
                                  div(style = "margin-top: 10px;", downloadButton("download_plsda_vip_plot", "Download VIP Plot", class = "btn-success"))
                         ),
                         tabPanel("Validation Plot",
                                  plotOutput("plsda_plot_validation", height = "500px"),
                                  div(style = "margin-top: 10px;", downloadButton("download_plsda_val_plot", "Download Validation Plot",class = "btn-success"))
                         )
                       )
              ),
              #------vip results------------------
              tabPanel("VIP Table",
                       DTOutput("plsda_vip_table"),
                       div(style = "margin-top: 10px;",
                           downloadButton("download_plsda_vip_table", "Download VIP Table (CSV)", class = "btn-success"))
              )
              ####################
            )
          )
          
        )
      ),
      
      #PLSR---------------------
      tabPanel(
        "PLS-R (LASSO selection)",
        icon = icon("arrow-up-right-dots"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_plsr", "Data Source:",
                         choices = c("Raw Data", 
                                     "Processed Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Raw Data"),                
            numericInput("logcolstart_plsr", "Log Transform From Column", value = 4, min = 2),
            numericInput("colstart_plsr", "Start Column for Features", value = 14, min = 2),
            uiOutput("response_plsr_ui"),
            uiOutput("feature_remove_plsr_ui"),
            tags$hr(),
            h4("Lasso & Validation"),
            sliderInput("plsrthresh", "Lasso Threshold", 0, 1, 0.5),
            sliderInput("plsralphal", "Lasso Alpha (0=ridge, 1=lasso)", 0, 1, 1),
            numericInput("plsrnfold", "Cross-Validation Folds", value = 5),
            numericInput("plsrcvtry", "Repeat CV Rounds", value = 10),
            numericInput("plsrrf", "Random Feature Trials", value = 100),
            numericInput("plsrpt", "Permuted Label Trials", value = 10),
            checkboxInput("reverse_vip_plsr", "Reverse VIP Scores", FALSE),
            actionButton("run_plsr", "Run PLSR", class = "btn-primary"),
            tags$hr(),
            h4("Download Options"),
            numericInput("pdf_plsr_width", "PDF Width", 10),
            numericInput("pdf_plsr_height", "PDF Height", 10)
          ),
          
          mainPanel(
            tabsetPanel(
              tabPanel("Input Data", DTOutput("plsr_data_table")),
              tabPanel("PLSR Results",
                       tabsetPanel(
                         tabPanel("Combined", plotOutput("combined_plsr_plot"),
                                  downloadButton("download_plsr_combined", "Download Combined Plot", class = "btn-success")),
                         tabPanel("Scores", plotOutput("scores_plsr_plot"),
                                  downloadButton("download_plsr_scores", "Download Scores Plot",class = "btn-success")),
                         tabPanel("Loadings", plotOutput("loadings_plsr_plot"),
                                  downloadButton("download_plsr_loadings", "Download Loadings Plot", class = "btn-success")),
                         tabPanel("VIP", plotOutput("vip_plsr_plot"),
                                  downloadButton("download_plsr_vip", "Download VIP Plot", class = "btn-success")),
                         tabPanel("Validation", plotOutput("val_plsr_plot"),
                                  downloadButton("download_plsr_val", "Download Validation Plot", class = "btn-success"))
                       )
              ),
              #------vip results------------------
              tabPanel("VIP Table",
                       DTOutput("vip_plsr_table"),
                       div(style = "margin-top: 10px;",
                           downloadButton("download_plsr_vip_table", "Download VIP Table (CSV)", class = "btn-success"))
              )
            )
          )
        )
      ),
      #Constellation---------------------
      tabPanel(
        "Constellation",
        icon = icon("circle-nodes"),
        sidebarLayout(
          sidebarPanel(
            radioButtons("data_source_constellation", "Data Source:",
                         choices = c("Raw Data", 
                                     "Processed Data", 
                                     "Fold Change Data Match", 
                                     "Fold Change Data Non-Match"),
                         selected = "Raw Data"),                 numericInput("log10colstart_cons", "Log10 Transform Start Column", value = 3),
            
            pickerInput(
              inputId = "feature_to_remove_cons",
              label = "Features to Remove",
              choices = NULL,
              multiple = TRUE,
              options = list(`actions-box` = TRUE,
                             `live-search` = TRUE)
            ),
            
            checkboxInput("lassoselection_cons", "Use Lasso Feature Selection", value = TRUE),
            conditionalPanel(
              condition = "input.lassoselection_cons == true",
              selectInput("lassomodel_cons", "Model Type", choices = c("PLS-DA", "PLS-R")),
              sliderInput("lassothresh_cons", "Lasso Threshold", min = 0, max = 1, value = 0.3, step = 0.01),
              sliderInput("lassoalpha_cons", "Lasso Alpha", min = 0, max = 1, value = 1, step = 0.01)
            ),
            
            # Show condition group picker always when lasso is FALSE or lasso TRUE + PLS-DA
            conditionalPanel(
              condition = "input.lassoselection_cons == false || (input.lassoselection_cons == true && input.lassomodel_cons == 'PLS-DA')",
              pickerInput(
                inputId = "condition_group_cons",
                label = "Condition Group Columns",
                choices = NULL,
                multiple = T,
                options = list(`actions-box` = TRUE,
                               `live-search` = TRUE)
              ),
              uiOutput("comparing_group_ui"),
              
            ),
            
            conditionalPanel(
              condition = "input.lassoselection_cons == true && input.lassomodel_cons == 'PLS-R'",
              pickerInput(inputId ="colresponse_cons", 
                          label ="Response Column (PLS-R only)", 
                          choices = NULL,
                          multiple = F,
                          options = list(`actions-box` = TRUE,
                                         `live-search` = TRUE)
              )
            ),
            
            conditionalPanel(
              condition = "input.lassoselection_cons == false",
              pickerInput(
                inputId = "selected_features_list_cons",
                label = "Selected Features (when Lasso not used)",
                choices = NULL,
                multiple = TRUE,
                options = list(`actions-box` = TRUE,
                               `live-search` = TRUE)
              )
            ),
            
            numericInput("colstart_cons", "Start Column for Features", value = 3),
            numericInput("nfold_cons", "Number of Folds (for Lasso)", value = 5, min = 2, max = 10, step = 1),
            
            sliderInput("FDR_cons", "FDR Cutoff", min = 0, max = 0.1, value = 0.05, step = 0.005),
            sliderInput("Rvalue_cons", "R Threshold", min = 0, max = 1, value = 0.8, step = 0.01),
            
            selectInput("padjustmethod_cons", "P-Adjust Method", choices = c("BH", "bonferroni", "fdr", "none")),
            numericInput("nodesize_cons", "Node Size", value = 8),
            numericInput("textsize_cons", "Text Size", value = 5),
            
            actionButton("run", "Generate Constellation Plot")
          ),
          
          mainPanel(
            tabsetPanel(
              tabPanel("Input Data", DTOutput("cons_data_table")),
              tabPanel("Constellation Results",
                       tabsetPanel(
                         tabPanel("Plot",
                                  plotOutput("constellationPlot", height = "800px"),
                                  downloadButton("downloadConsPlotPDF", "Download Constellation Plot (PDF)")
                         ),
                         tabPanel("Correlation Value Table",
                                  DTOutput("constellationtable"),
                                  downloadButton("downloadConsData", "Download Constellation Table (CSV)")
                         )
                       )
              )
            )
          )
        )
      )
      
      #------------
    )
    
    
  )
)

# Server ---------------------------------------------------------------------

server <- function(input, output, session) {
 
  observe({session$setCurrentTheme(themes[[input$theme_select]])})
  
   # Reactive data storage
  rv <- reactiveValues(
    raw_data = NULL,
    processed_data = NULL,
    fold_change_data_MATCH = NULL,
    fold_change_data_Non_MATCH = NULL,
    pvalue_results = NULL,
    filtered_results = NULL
  )
  
  ###################loaddata and processing ----------------------
  # Load raw data
  observeEvent(input$file, {
    req(input$file)
    tryCatch({
      ext <- tools::file_ext(input$file$name)
      rv$raw_data <- if (ext == "csv") {
        read.csv(input$file$datapath)
      } else {
        readxl::read_excel(input$file$datapath)
      }
      
      print(str(rv$raw_data))
      print(sapply(rv$raw_data, class))
      
      rv$processed_data <- NULL
      
      if(!"Sample_ID" %in% names(rv$raw_data)) {
        showNotification("Warning: No 'Sample_ID' column found!", 
                         type = "warning", duration = 10)
      }
    }, error = function(e) {
      showNotification(paste("Error loading file:", e$message), type = "error")
    })
  })
  
  # File upload status
  output$fileUploaded <- reactive(!is.null(rv$raw_data))
  outputOptions(output, "fileUploaded", suspendWhenHidden = FALSE)
  
  # Display Data tables
  output$raw_data_table <- renderDT({
    
    req(rv$raw_data)
    ncols <- ncol(rv$raw_data)
    
    # Show notification
    showNotification(
      paste("Total columns in the dataset:", ncols),
      closeButton = T,
      type = "message"
    )
    
    datatable(rv$raw_data, options = list(scrollX = TRUE))
  })
  
  # Group variable selection
  output$group_var_select <- renderUI({
    req(rv$raw_data)
    pickerInput(
      "group_vars", "Grouping Variables:",
      choices = colnames(select(rv$raw_data, everything())),
      multiple = TRUE,
      options = list(`actions-box` = TRUE,
                     `live-search` = T)
    )
  })
  
  # Process data
  observeEvent(input$process_button, {
    message("button clicked 1")
    req(rv$raw_data,input$group_vars, cancelOutput = TRUE)
    message("button clicked 2")
    
    # Safely handle PBS parameters with defaults
    sd_thresh <- if(isTRUE(input$sd_threshold)) input$sd_thresh else 1e10
    applypbs <- if (isTRUE(input$PBScutoff)) 1 else 0
    subsd_value <- if (isTRUE(input$PBScutoff)) input$subsd else 0
    
    withProgress(message = 'Processing data', value = 0, {
      tryCatch({
        incProgress(0.25, detail = "Starting processing...")
        
        rv$processed_data <- dataprocessing(
          data = rv$raw_data,
          grouplist = input$group_vars,
          colstart = input$colstart,
          sdthresh = sd_thresh,
          subsd = subsd_value,
          valuebelowzero = input$valuebelowzero,
          applypbs = applypbs 
        )
        
        incProgress(0.75, detail = "Done!")
        showNotification("Data processing completed!", type = "message")
      }, error = function(e) {
        showNotification(paste("Processing error:", e$message), type = "error")
      })
    })
  })
  
  output$processed_data_table <- renderDT({
    req(rv$processed_data)
    ncols <- ncol(rv$processed_data)
    
    # Show notification
    showNotification(
      paste("Total columns in the dataset:", ncols),
      closeButton = T,
      type = "message"
    )
    datatable(rv$processed_data, options = list(scrollX = TRUE,
                                                autoWidth = TRUE))
  })
  
  output$export_data <- downloadHandler(
    filename = function() paste("processed_data_", Sys.Date(), ".csv", sep = ""),
    content = function(file) write.csv(rv$processed_data, file, row.names = FALSE)
  )
  ###################
  
  ################### Fc cal-match------------------------- 
  #Fold change calculation--
  fc_data_match <- reactive({
    if (input$data_source_fc == "Processed Data" && !is.null(rv$processed_data)) {
      rv$processed_data
    } else {
      req(rv$raw_data)
      rv$raw_data
    }
  })
  
  output$fc_Match_data_input <- renderDT({
    req(fc_data_match())
    datatable(fc_data_match(), 
              options = list(scrollX = TRUE, pageLength = 5))
  })
  
  observe({
    req(fc_data_match())
    
    updateSelectInput(session, "fold_colstart", 
                      choices = names(fc_data_match()))
    # Update baseline variable choices
    updateSelectInput(session, "fold_calc_var",
                      choices = names(select(fc_data_match(), where(~ is.factor(.) || is.character(.)))))
  })
  
  output$baseline_ui <- renderUI({
    req(input$fold_calc_var, fc_data_match())
    choices <- unique(fc_data_match()[[input$fold_calc_var]])
    
    selectInput("fold_baseline_var", "Baseline Value",
                choices = choices,
                selected = choices[1]) # Default to first level
  })
  
  
  # Calculate fold changes
  observeEvent(input$calc_fold_btn, {
    req(fc_data_match(), input$fold_colstart, input$fold_calc_var, input$fold_baseline_var)
    withProgress(message = 'Processing Fold change calculation...', value = 0, {
      tryCatch({
        incProgress(0.25, detail = "Fold change calculating...")
        
        rv$fold_change_data_MATCH <- Fold_change_processing(
          data = fc_data_match(),
          colstart = input$fold_colstart,
          calvar = input$fold_calc_var,
          baselinevar = input$fold_baseline_var
        )
        
        incProgress(0.75, detail = "Done!")
        showNotification("Fold change calculation completed!", type = "message")
      }, error = function(e) {
        showNotification(paste("Processing error:", e$message), type = "error")
      })
    }
    )   
  })
  
  # Display fold change results
  output$fold_change_table_MATCH <- renderDT({
    req(rv$fold_change_data_MATCH)
    datatable(rv$fold_change_data_MATCH, options = list(scrollX = TRUE))
  })
  
  # Export fold change data
  output$export_fold <- downloadHandler(
    filename = function() paste("fold_change_", Sys.Date(), ".csv", sep = ""),
    content = function(file) write.csv(rv$fold_change_data_MATCH, file, row.names = FALSE)
  )
  ###################
  
  ################### Fc cal-Non-match------------------------- 
  #Fold change by customization
  fc_data_non_match <- reactive({
    if (input$data_source_fc == "Processed Data" && !is.null(rv$processed_data)) {
      rv$processed_data
    } else {
      req(rv$raw_data)
      rv$raw_data
    }
  })
  
  output$fc_NonMatch_data_input <- renderDT({
    req(fc_data_non_match())
    datatable(fc_data_non_match(), 
              options = list(scrollX = TRUE, pageLength = 5))
  })
  
  observe({
    req(fc_data_non_match())
    
    updateSelectInput(session, "ConditionGroup", choices = names(fc_data_non_match()))
  })
  
  output$reference_group_ui <- renderUI({
    req(input$ConditionGroup, fc_data_non_match())
    choices <- unique(fc_data_non_match()[[input$ConditionGroup]])
    selectInput("reference_group", "Control Group(s):", choices = choices)
  })
  
  observeEvent(input$calc_fold_btn_cust, {
    req(fc_data_non_match(),input$ConditionGroup, input$reference_group, input$reference_method, input$fold_colstart_cust)
    withProgress(message = 'Processing Fold change calculation...', value = 0, {
      tryCatch({
        rv$fold_change_data_Non_MATCH <-calculate_fold_changes_cust(
          data = fc_data_non_match(),
          ConditionGroup = input$ConditionGroup,
          reference_group = input$reference_group,
          reference_method = input$reference_method,
          colstart = input$fold_colstart_cust
        )
        incProgress(0.75, detail = "Done!")
        showNotification("Fold change calculation completed!", type = "message")
      }, error = function(e) {
        showNotification(paste("Processing error:", e$message), type = "error")
      })
    }
    ) 
    
  })
  
  # Output renderers
  output$fold_change_table_Non_MATCH <- renderDT({
    req(rv$fold_change_data_Non_MATCH)
    datatable(rv$fold_change_data_Non_MATCH, options = list(scrollX = TRUE))
  })
  
  # Export fold change data
  output$export_fold_cust <- downloadHandler(
    filename = function() paste("fold_change_", Sys.Date(), ".csv", sep = ""),
    content = function(file) write.csv(rv$fold_change_data_Non_MATCH, file, row.names = FALSE)
  )
  ###################
  
  ################### P-value analysis --------------
  #dataframe selection for p analysis
  
  stat_data <- reactive({
    if (input$data_source_stat == "Raw Data" ) {
      rv$raw_data
    } else if (input$data_source_stat == "Processed Data" ) {
      rv$processed_data
    }else if (input$data_source_stat == "Fold Change Data Match" ) {
      rv$fold_change_data_MATCH
    }else if (input$data_source_stat == "Fold Change Data Non-Match" ) {
      rv$fold_change_data_Non_MATCH}
  })
  
  # Render the data table for viewing
  output$stat_data_table <- renderDT({
    req(stat_data())
    ncols <- ncol(stat_data())
    
    # Show notification
    showNotification(
      paste("Total columns in the dataset:", ncols),
      closeButton = T,
      type = "message"
    )
    
    datatable(stat_data(), 
              options = list(scrollX = TRUE,
                             pageLength = 10))
  })
  
  observe({
    req(stat_data())
    updateSelectInput(session, "compare_cols", 
                      choices = names(stat_data()))
  })
  
  
  # Dynamic UI for compare_cols selection
  output$compare_cols_ui <- renderUI({
    req(stat_data())
    pickerInput("compare_cols", "Comparison Columns", 
                choices = names(select(stat_data(),everything()
                )),
                multiple = TRUE,
                options = list(`actions-box` = TRUE,
                               `live-search` = TRUE))
  })
  
  comparison_groups <- reactive({
    req(stat_data(), input$compare_cols)
    data <- stat_data()
    
    compare_conditions <- data %>%
      ungroup() %>%
      select(all_of(input$compare_cols)) %>%
      distinct()
    
    
    groups <- apply(compare_conditions, 1, function(row) {
      paste(row, collapse = "_")
    })
    
    groups
  })
  
  
  
  # Dynamic UI for condition1 (based on comparison groups)
  output$pvalue_condition_ui <- renderUI({
    req(comparison_groups())
    pickerInput("condition", "Groups to Compare", 
                choices = comparison_groups(),
                multiple = TRUE,
                options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  
  
  # Calculate p-values
  observeEvent(input$calc_btn, {
    req(stat_data(), input$compare_cols, input$statcolstart,input$condition)
    
    withProgress(message = 'P_value calculating', value = 0, {
      tryCatch({
        incProgress(0.25, detail = "Starting calculating")
        rv$pvalue_results <- calculate_pvalue_batch(
          data = as.data.frame(stat_data()),
          colstart = input$statcolstart,
          compare_cols = input$compare_cols,
          condition =  input$condition,
          paired = input$paired,
          test_type = input$test_type 
        )
        
        incProgress(0.75, detail = "Done!")
        showNotification("P value calculation completed!", type = "message")
      }, error = function(e) {
        showNotification(paste("Processing error:", e$message), type = "error")
      })
    })
  })
  
  
  # Display original pvalue tables
  output$pvalue_table <- renderDT({
    req(rv$pvalue_results)
    datatable(rv$pvalue_results, 
              options = list(scrollX = TRUE, pageLength = 10))
  })
  #download original Pvalue
  output$export_raw_stat <- downloadHandler(
    filename = function() paste("Non_adjusted_P_value", Sys.Date(), ".csv", sep = ""),
    content = function(file) write.csv(rv$pvalue_results, file, row.names = FALSE)
  )
  
  observe({
    req(rv$pvalue_results)
    updateSelectInput(session, "filtercondition1", 
                      choices = unique(rv$pvalue_results$group1))
    updateSelectInput(session, "filtercondition2", 
                      choices = unique(rv$pvalue_results$group2))
    updateSelectInput(session, "var_sel", 
                      choices = unique(rv$pvalue_results$Variables))
    
  })
  
  # Dynamic UI for condition1 (based on group1 values)
  output$filtercondition1_ui <- renderUI({
    req(rv$pvalue_results)
    pickerInput("filtercondition1", "P-adjustment Condition 1 Groups", 
                choices = unique(rv$pvalue_results$group1),
                multiple = TRUE,
                options = list(placeholder = 'Select or type to search',
                               `actions-box` = TRUE,
                               `live-search` = T))
  })
  
  # Dynamic UI for condition2 (based on group2 values)
  output$filtercondition2_ui <- renderUI({
    req(rv$pvalue_results)
    pickerInput("filtercondition2", "P-adjustment Condition 2 Groups", 
                choices = unique(rv$pvalue_results$group2),
                multiple = TRUE,
                options = list(placeholder = 'Select or type to search',
                               `actions-box` = TRUE,
                               `live-search` = T))
  })
  
  # Dynamic UI for variable selection
  output$var_sel_ui <- renderUI({
    req(rv$pvalue_results)
    pickerInput("var_sel", "Variables to Include", 
                choices = unique(rv$pvalue_results$Variables),
                multiple = TRUE,
                options = list(placeholder = 'Select or type to search',
                               `actions-box` = TRUE,
                               `live-search` = T))
  })
  
  # Apply filtering
  
  observeEvent(input$filter_btn, {
    req(rv$pvalue_results, input$method, input$filtercondition1, input$filtercondition2, input$var_sel)
    
    withProgress(message = 'P value Correcting...', value = 0, {
      
      tryCatch({
        incProgress(0.25, detail = "Starting Correcting...")
        
        rv$filtered_results <- condition_p_cal(
          data = rv$pvalue_results,
          filtercondition1 = input$filtercondition1,
          filtercondition2 = input$filtercondition2,
          var_sel = input$var_sel,
          method = input$method
        )
        
        incProgress(0.75, detail = "Done!")
        showNotification("P value Correcttion completed!", type = "message")
      }, error = function(e) {
        showNotification(paste("Processing error:", e$message), type = "error")
      })
    })
    
    
  })
  
  # Display filtered results
  output$filtered_table <- renderDT({
    req(rv$filtered_results)
    datatable(rv$filtered_results, 
              options = list(scrollX = TRUE, pageLength = 5))
  })
  
  
  
  
  #download adjusted Pvalue
  output$export_filter_stat <- downloadHandler(
    filename = function() paste("Adjusted_P_value", Sys.Date(), ".csv", sep = ""),
    content = function(file) write.csv(rv$filtered_results, file, row.names = FALSE)
  )
  
  
  
  
  
  ################## heatmap control-------------------
  
  # Heatmap data source
  heatmap_data_source <- reactive({
    switch(input$data_source_heatmap,
           "Raw Data" = rv$raw_data,
           "Processed Data" = rv$processed_data,
           "Fold Change Data Match"= rv$fold_change_data_MATCH,
           "Fold Change Data Non-Match"  = rv$fold_change_data_Non_MATCH)
  })
  
  output$heatmap_data_table <- renderDT({
    req(heatmap_data_source())
    ncols <- ncol(heatmap_data_source())
    
    # Show notification
    showNotification(
      paste("Total columns in the dataset:", ncols),
      closeButton = T,
      type = "message"
    )
    
    datatable(heatmap_data_source(), 
              options = list(scrollX = TRUE,
                             pageLength = 10))
  })
  
  # Update input choices based on data
  observeEvent(heatmap_data_source(), {
    colnames_now <- colnames(heatmap_data_source())
    updateSelectizeInput(session, "sepcolcondition", choices = colnames_now)
    
    numeric_cols <- names(heatmap_data_source())[sapply(heatmap_data_source(), is.numeric)]
    updateSelectInput(session, "numericorder", choices = c("", numeric_cols), selected = "")
  })
  
  # Generate group selector using pickerInput
  output$group_vars <- renderUI({
    req(input$colstart, heatmap_data_source())
    pickerInput(
      "Grouplist",
      "Group Columns",
      choices = colnames(heatmap_data_source()),
      selected = NULL,
      multiple = TRUE,
      options = list(
        `actions-box` = TRUE,
        `live-search` = TRUE
      )
    )
  })
  
  output$download_define_order_template <- downloadHandler(
    filename = function() {
      paste0("sample_order_template_", Sys.Date(), ".csv")
    },
    content = function(file) {
      req(heatmap_data_source(), input$Grouplist)
      
      data <- heatmap_data_source()
      group_cols <- input$Grouplist
      
      # Generate combined condition labels
      combined_conditions <- apply(data[, group_cols, drop = FALSE], 1, paste, collapse = "_")
      row_names <- paste(data$Sample_ID, combined_conditions, sep = "_")
      
      writeLines(row_names, con = file)
    }
  )
  
  
  # Handle optional define order upload
  define_order_input <- reactive({
    req(input$defineorderfile)
    ext <- tools::file_ext(input$defineorderfile$datapath)
    
    if (ext == "csv") {
      df <- read.csv(input$defineorderfile$datapath, header = FALSE)
      df[[1]]
    } else if (ext == "xlsx") {
      readLines(input$defineorderfile$datapath)
    } else {
      stop("Unsupported define order file type.")
    }
  })
  
  
  heatmap_result <- eventReactive(input$generate, {
    req(heatmap_data_source(), input$Grouplist, input$colstart)
    
    data <- heatmap_data_source()
    defineorder <- if (!is.null(input$defineorderfile)) define_order_input() else NULL
    numericorder <- if (input$numericorder != "") input$numericorder else NULL
    
    withProgress(message = 'Processing', value = 0, {
      tryCatch({
        incProgress(0.25, detail = "Starting generating")
fstlayer <-heatmapping_complex(
          scaling = input$scaling,
          log = input$log,
          data = data,
          Grouplist = input$Grouplist,
          colstart = as.numeric(input$colstart_heatmap),
          numericorder = numericorder,
          defineorder = defineorder,
          min = as.numeric(input$min),
          max = as.numeric(input$max),
          showisotype = input$showisotype,
          splitcondition = input$splitcondition,
          sepcolcondition = input$sepcolcondition
        )
        incProgress(0.75, detail = "Done!")
        showNotification("Heatmap generated!", type = "message")
        return(fstlayer)
      }, error = function(e) {
        showNotification(paste("Error:", e$message), type = "error")
        NULL
      })
    })  
  })
  
  # Render the stored result
  
  output$heatmap_plot <- renderPlot({
    req(heatmap_result())
    heatmapresults = heatmap_result()
    heatmapresults$final
  })
  
  #download
  output$download_heatmap_pdf <- downloadHandler(
    filename = function() {
      paste0("heatmap_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    
    
    content = function(file) {
      tryCatch({
        # Validate inputs
        req(heatmap_result())
        ht = heatmap_result()$ht
        # Set default dimensions if not provided
        pdf_width <- input$pdf_width
        
        pdf_height <- input$pdf_height
        
        # Create PDF with error handling
        pdf(file, 
            width = pdf_width, 
            height = pdf_height)
        # Draw the heatmap with customizable options
        if(is.null(input$legend_side)) {
          legend_side =  "right"  # Default legend position
        } else {
          legend_side = input$legend_side
        }
        if(is.null(input$anno_legend_side)) {
          anno_legend_side =  "top"  
        }else {
          anno_legend_side = input$anno_legend_side
        }
        
        ComplexHeatmap::draw(
          ht,
          heatmap_legend_side = legend_side,
          annotation_legend_side = anno_legend_side,
          padding = unit(c(2, 2, 2, 2), "cm")
        )        
        
        dev.off()
        
      })
    }
  )
  
  
  
  
  
  
  
  ##################### Visualization controls---------------
  visulizing_data <- reactive({
    tryCatch({
      if (input$data_source_vis == "Processed Data") {
        if (!is.null(rv$processed_data)) {
          rv$processed_data
        } else {
          showNotification("Processed data not available", type = "warning")
          NA
        }
      } else if (input$data_source_vis == "Fold Change Data Match") {
        if (!is.null(rv$fold_change_data_MATCH)) {
          rv$fold_change_data_MATCH
        } else {
          showNotification("Matched fold change data not available", type = "warning")
          NA
        }
      } else if (input$data_source_vis == "Fold Change Data Non-Match") {
        if (!is.null(rv$fold_change_data_Non_MATCH)) {
          rv$fold_change_data_Non_MATCH
        } else {
          showNotification("Custome defined fold change data not available", type = "warning")
          NA
        }
      } else {
        if (!is.null(rv$raw_data)) {
          rv$raw_data
        } else {
          showNotification("Raw data not available", type = "error")
          NA
        }
      }
    }, error = function(e) {
      showNotification(paste("Error:", e$message), type = "error")
      NA
    })
  })
  
  output$plot_controls <- renderUI(
    {
      df <- visulizing_data()
      req(df)
      tagList(
        selectInput("plot_type", "Plot Type:",
                    choices = c("Boxplot", "Scatter", "Line", "Histogram", "Smooth")),
        selectInput("x_var", "X Variable:", choices = names(df)),
        conditionalPanel(
          condition = "input.plot_type != 'Histogram'",
          selectInput("y_var", "Y Variable:", 
                      choices = names(select(df, where(is.numeric))))
        ),
        conditionalPanel(
          condition = "input.plot_type != 'Histogram'",
          selectInput("color_var", "Color By:", 
                      choices = c("None", names(select(df, where(~ !is.numeric(.))))))
        )  )
    }
  )
  # Dynamic variable selection
  output$x_var_ui <- renderUI({
    req(visulizing_data())
    selectInput("x_var", "X Variable:", choices = names(visulizing_data()))
  })
  
  output$y_var_ui <- renderUI({
    req(visulizing_data(), input$plot_type)
    if (input$plot_type != "Histogram") {
      selectInput("y_var", "Y Variable:", 
                  choices = names(select(visulizing_data(), where(is.numeric))))
    }
  })
  
  output$color_var_ui <- renderUI({
    req(visulizing_data())
    selectInput("color_var", "Color By:", 
                choices = c("None", names(select(visulizing_data(), where(~ !is.numeric(.))))))
  })
  
  # Filter controls
  output$filter_controls <- renderUI({
    req(visulizing_data(), input$x_var)
    
    tagList(
      h4("Filter Options"),
      pickerInput(
        "xvar_levels", "X-Axis Levels:",
        choices = unique(visulizing_data()[[input$x_var]]),
        selected = unique(visulizing_data()[[input$x_var]]),
        multiple = TRUE,
        options = list(`actions-box` = TRUE, `live-search` = TRUE)
      ),
      
      if(!is.null(input$color_var) && input$color_var != "None") {
        pickerInput(
          "color_levels", "Color Groups:",
          choices = unique(visulizing_data()[[input$color_var]]),
          selected = unique(visulizing_data()[[input$color_var]]),
          multiple = TRUE,
          options = list(`actions-box` = TRUE, `live-search` = TRUE)
        )
      }
    )
  })
  
  # Filtered data
  filtered_data <- reactive({
    req(visulizing_data(), input$x_var, input$xvar_levels)
    
    df <- visulizing_data() %>%
      filter(.data[[input$x_var]] %in% input$xvar_levels)
    
    if(!is.null(input$color_var) && input$color_var != "None" && !is.null(input$color_levels)) {
      df <- df %>% filter(.data[[input$color_var]] %in% input$color_levels)
    }
    
    return(df)
  })
  
  # Main plot
  output$main_plot <- renderPlot({
    req(filtered_data(), input$x_var, input$plot_type)
    
    create_plot(
      data = filtered_data(),
      plot_type = input$plot_type,
      x_var = input$x_var,
      y_var = if(input$plot_type != "Histogram") input$y_var else NULL,
      color_var = if(input$color_var != "None") input$color_var else NULL,
      alpha = input$alpha,
      selected_levels = input$xvar_levels,
      color_levels = if(input$color_var != "None") input$color_levels else NULL,
      theme = tolower(input$plot_theme),
      show_points = input$show_points,
      point_size = input$point_size,
      beeswarm_width = input$beeswarm_width,
      dodge_width = input$dodge_width
    )
  })
  
  # Export handlers
  
  output$export_plot <- downloadHandler(
    filename = function() paste("plot_", Sys.Date(), ".png", sep = ""),
    content = function(file) {
      ggsave(file, plot = last_plot(), device = "png", 
             width = 10, height = 8, dpi = 300)
    }
  )
  
  
  
  #####PCA control--------------------
  
  PCA_data_source <- reactive({
    if (input$data_source_PCA == "Raw Data" ) {
      rv$raw_data
    } else if (input$data_source_PCA == "Processed Data" ) {
      rv$processed_data
    }else if (input$data_source_PCA == "Fold Change Data Match" ) {
      rv$fold_change_data_MATCH
    }else if (input$data_source_PCA == "Fold Change Data Non-Match" ) {
      rv$fold_change_data_Non_MATCH}
  })
  
  
  output$pca_data_preview <- renderDT({
    req(PCA_data_source())
    ncols <- ncol(PCA_data_source())
    
    # Show notification
    showNotification(
      paste("Total columns in the dataset:", ncols),
      closeButton = T,
      type = "message"
    )
    
    datatable(PCA_data_source(), 
              options = list(scrollX = TRUE,
                             pageLength = 10))
  })
  
  # Dynamic UI for condition selection
  output$pca_condition_ui <- renderUI({
    req(PCA_data_source(), input$pca_colstart)
    choices <- colnames(PCA_data_source())[1:(input$pca_colstart - 1)]
    pickerInput("pca_condition_group", "Grouping Columns", 
                choices = choices,
                multiple = TRUE,
                options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  # Dynamic UI for comparing groups
  output$pca_comparing_group_ui <- renderUI({
    req(PCA_data_source(), input$pca_condition_group)
    pca_combined <- apply(PCA_data_source()[, input$pca_condition_group, drop = FALSE], 1, paste, collapse = "_")
    pca_unique_groups <- unique(pca_combined)
    pickerInput("pca_comparing_group", "Groups to Compare", 
                choices = pca_unique_groups,
                selected = pca_unique_groups[1:min(2, length(pca_unique_groups))],
                multiple = TRUE,
                options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  # Dynamic UI for feature removal
  output$pca_feature_remove_ui <- renderUI({
    req(PCA_data_source(), input$pca_colstart)
    choices <- colnames(PCA_data_source())[input$pca_colstart:ncol(PCA_data_source())]
    pickerInput("pca_feature_remove", "Features to Remove", 
                choices = choices,
                multiple = TRUE,
                options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  # PCA analysis
  pca_results <- eventReactive(input$run_pca_analysis, {
    req(PCA_data_source(), input$pca_condition_group, input$pca_comparing_group)
    pcadata = as.data.frame(PCA_data_source())
    
    # Prepare options list
    pca_optlist <- list(
      y_name = "condition",
      size = input$pca_point_size,
      alpha = input$pca_point_alpha,
      stroke = input$pca_point_stroke,
      arrow_size = input$pca_font_size,
      n_top_features = input$pca_n_top_features,
      level = input$pca_ellipse_level
    )
    
    # Run PCA
    withProgress(message = 'Running PCA Analysis...', value = 0.25, {
      pca_plot <- pca_bi_plotting(
        data = pcadata,
        colstart = input$pca_colstart,
        feature_to_remove = input$pca_feature_remove,
        condition_group = input$pca_condition_group,
        comparing_group = input$pca_comparing_group,
        options = pca_optlist
      )
      incProgress(1)
      return(pca_plot)
    })
  })
  
  # Render PCA plot
  output$pca_plot <- renderPlot({
    req(pca_results())
    pca_results()
  })
  
  
  # Download handler
  output$download_pca_pdf <- downloadHandler(
    filename = function() {
      paste("pca_biplot_", Sys.Date(), ".pdf", sep = "")
    },
    content = function(file) {
      ggsave(file, plot = pca_results(), device = "pdf",
             width = input$pca_pdf_width, 
             height = input$pca_pdf_height)
    }
  )
  
  
  
  #----plsda control------------------------------
  plsda_data_source <- reactive({
    if (input$data_source_plsda == "Raw Data" ) {
      rv$raw_data
    } else if (input$data_source_plsda == "Processed Data" ) {
      rv$processed_data
    }else if (input$data_source_plsda == "Fold Change Data Match" ) {
      rv$fold_change_data_MATCH
    }else if (input$data_source_plsda == "Fold Change Data Non-Match" ) {
      rv$fold_change_data_Non_MATCH}
  })
  
  
  output$plsda_data_table <- renderDT({
    req(plsda_data_source())
    datatable(plsda_data_source(), options = list(scrollX = TRUE))
  })
  
  plsdaplots <- reactiveValues(all=NULL,
                               scores = NULL,
                               loadings = NULL, 
                               vip = NULL, 
                               validation = NULL,
                               vip_data = NULL)
  
  output$plsda_condition_ui <- renderUI({
    req(plsda_data_source(), input$colstart_plsda)
    choices <- colnames(plsda_data_source())[1:(input$colstart_plsda - 1)]
    pickerInput("condition_group_plsda", "Condition Group Columns", choices,
                multiple = TRUE, selected = NULL,
                options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  combined_conditions_reactive <- reactive({
    req(plsda_data_source(), input$condition_group_plsda)
    apply(plsda_data_source()[, input$condition_group_plsda, drop = FALSE], 1, paste, collapse = "_") %>% unique()
  })
  
  output$comparing_group_plsda_ui <- renderUI({
    req(combined_conditions_reactive())
    pickerInput("comparing_group_plsda", "Comparing Groups", choices = combined_conditions_reactive(),
                multiple = TRUE, selected = NULL,
                options = list(`actions-box` = TRUE, `live-search` = TRUE, `max-options` = 2))
  })
  
  output$feature_remove_plsda_ui <- renderUI({
    req(plsda_data_source(), input$colstart_plsda)
    choices <- colnames(plsda_data_source())[input$colstart_plsda:ncol(plsda_data_source())]
    pickerInput("feature_remove_plsda", "Feature(s) to Remove", choices,
                multiple = TRUE, options = list(`actions-box` = TRUE, `live-search` = TRUE))
  })
  
  plsda_results <- eventReactive(input$generate_PLSDA, {
    req(plsda_data_source(), input$condition_group_plsda, input$comparing_group_plsda)
    
    df <- as.data.frame(plsda_data_source())
    colstart_plsda <- input$colstart_plsda
    feature_to_remove_plsda <- input$feature_remove_plsda
    condition_group_plsda <- input$condition_group_plsda
    comparing_group_plsda <- input$comparing_group_plsda
    
    withProgress(message = 'Running PLS-DA Analysis...', value = 0.25, {
      tryCatch({
        plsda_plot_results <- plsda_analysis(
          df = df,
          colstart = colstart_plsda,
          feature_to_remove = feature_to_remove_plsda,
          condition_group = condition_group_plsda,
          comparing_group = comparing_group_plsda,
          lassothresh = input$lasso_threshold_plsda,
          lassoalphal = input$lasso_alpha_plsda,
          nfold = input$nfold_plsda,
          cvtry = input$cvtry_plsda,
          rondomfeature = input$rondomfeature_plsda,
          permutelabel = input$permutelabel_plsda
        )
        incProgress(1)
        plsda_plot_results
      }, error = function(e) {
        showNotification(paste("Error:", e$message), type = "error")
        NULL
      })
    })
  })
  
  output$plsda_plot <- renderPlot({req(plsda_results()); plsda_results()$combined})
  output$plsda_plot_scores <- renderPlot({req(plsda_results()); plsda_results()$scores})
  output$plsda_plot_loadings <- renderPlot({req(plsda_results()); plsda_results()$loadings})
  output$plsda_plot_vip <- renderPlot({req(plsda_results());plsda_results()$vip})
  output$plsda_plot_validation <- renderPlot({req(plsda_results()); plsda_results()$validation})
  output$plsda_vip_table <- renderDT({ req(plsda_results()); datatable(plsda_results()$vip_data, 
                                                                       options = list(scrollX = TRUE, pageLength = 20))})
  
  #------------------PLSDA download---------------------------------
  create_download_handler <- function(plot_name, filename_prefix) {
    downloadHandler(
      filename = function() paste0(filename_prefix, "_", Sys.Date(), ".pdf"),
      content = function(file) {
        req(plsda_results())
        pdf(file, width = input$plsda_pdf_width, height = input$plsda_pdf_height)
        print(plsda_results()[[plot_name]])
        dev.off()
      }
    )
  }
  
  output$download_plsda_plot       <- create_download_handler("combined", "PLSDA_All_Plot")
  output$download_plsda_scores_plot <- create_download_handler("scores", "PLSDA_ScoresPlot")
  output$download_plsda_loading_plot <- create_download_handler("loadings", "PLSDA_LoadingsPlot")
  output$download_plsda_vip_plot     <- create_download_handler("vip", "PLSDA_VIPPlot")
  output$download_plsda_val_plot     <- create_download_handler("validation", "PLSDA_ValidationPlot")
  
  output$download_plsda_vip_table <- downloadHandler(
    filename = function() paste0("PLSDA_VIP_Table_", Sys.Date(), ".csv"),
    content = function(file) {
      req(plsda_results())
      write.csv(plsda_results()$vip_data, file, row.names = FALSE)
    }
  )
  #download  section end-------------
  
  ###############################PLSDA section end----------------------- 
  
  #----plsr control------------------------------  
  plsr_data_source <- reactive({
    if (input$data_source_plsr == "Raw Data" ) {
      rv$raw_data
    } else if (input$data_source_plsr == "Processed Data" ) {
      rv$processed_data
    }else if (input$data_source_plsr == "Fold Change Data Match" ) {
      rv$fold_change_data_MATCH
    }else if (input$data_source_plsr == "Fold Change Data Non-Match" ) {
      rv$fold_change_data_Non_MATCH}
  })
  
  output$plsr_data_table <- renderDT({
    req(plsr_data_source())
    datatable(plsr_data_source(), options = list(scrollX = TRUE))
  })
  
  output$response_plsr_ui <- renderUI({
    req(plsr_data_source())
    selectInput("colresponse_plsr", "Select Responsive Variable for Regression",
                choices = names(plsr_data_source()), selected = NULL)
  })
  
  output$feature_remove_plsr_ui <- renderUI({
    req(plsr_data_source(), input$colstart_plsr)
    choices <- names(plsr_data_source())[input$colstart_plsr:ncol(plsr_data_source())]
    pickerInput("feature_remove_plsr", "Feature(s) to Remove", choices,
                multiple = TRUE, options = list(`actions-box` = TRUE,
                                                `live-search` = TRUE))
  })
  
  plsr_results <- eventReactive(input$run_plsr, {
    message("button clicked 1")
    req(plsr_data_source(), input$colresponse_plsr,
        input$logcolstart_plsr, input$colstart_plsr)
    
    message("button clicked 2")
    
    plsrdf = as.data.frame(plsr_data_source())
    plsrlogcolstart = input$logcolstart_plsr
    plsrcolstart <- input$colstart_plsr
    feature_to_remove_plsr <- input$feature_remove_plsr
    
    
    withProgress(message = 'Running PLS Regression...', value = 0.25, {
      tryCatch({
        
        plsr_plot_results <-
          plsr_analysis(df = plsrdf,
                        logcolstart = plsrlogcolstart,
                        colstart = plsrcolstart,
                        feature_to_remove = feature_to_remove_plsr,
                        colresponse = input$colresponse_plsr,
                        plsrthresh = input$plsrthresh,
                        plsralphal = input$plsralphal,
                        plsrnfold = input$plsrnfold,
                        plsrcvtry = input$plsrcvtry,
                        plsrrf = input$plsrrf,
                        plsrpt = input$plsrpt,
                        reverse_vip_score = input$reverse_vip_plsr
          )
        
        incProgress(1)
        plsr_plot_results
        
      }, error = function(e) {
        showNotification(paste("Error:", e$message), type = "error")
        NULL
      }
      )  
    })
  })
  
  output$combined_plsr_plot <- renderPlot({ req(plsr_results()); plsr_results()$combined })
  output$scores_plsr_plot   <- renderPlot({ req(plsr_results()); plsr_results()$scores })
  output$loadings_plsr_plot <- renderPlot({ req(plsr_results()); plsr_results()$loadings })
  output$vip_plsr_plot      <- renderPlot({ req(plsr_results()); plsr_results()$vip })
  output$val_plsr_plot      <- renderPlot({ req(plsr_results()); plsr_results()$validation })
  
  output$vip_plsr_table <- renderDT({
    req(plsr_results())
    datatable(plsr_results()$vip_data, options = list(scrollX = TRUE, pageLength = 20))
  })
  
  # Download handlers
  plsr_plot_download_handler <- function(plot_name) {
    downloadHandler(
      filename = function() paste0("PLSR_", plot_name, "_", Sys.Date(), ".pdf"),
      content = function(file) {
        req(plsr_results())
        pdf(file, width = input$pdf_plsr_width, height = input$pdf_plsr_height)
        print(plsr_results()[[plot_name]])
        dev.off()
      }
    )
  }
  
  output$download_plsr_combined <- plsr_plot_download_handler("combined")
  output$download_plsr_scores   <- plsr_plot_download_handler("scores")
  output$download_plsr_loadings <- plsr_plot_download_handler("loadings")
  output$download_plsr_vip      <- plsr_plot_download_handler("vip")
  output$download_plsr_val      <- plsr_plot_download_handler("validation")
  
  output$download_plsr_vip_table <- downloadHandler(
    filename = function() paste0("PLSR_VIP_Table_", Sys.Date(), ".csv"),
    content = function(file) {
      req(plsr_results())
      write.csv(plsr_results()$vip_data, file, row.names = FALSE)
    }
  )
  
#------------constellation network ------------------------------  
  cons_data_source <- reactive({
    if (input$data_source_constellation == "Raw Data" ) {
      rv$raw_data
    } else if (input$data_source_constellation == "Processed Data" ) {
      rv$processed_data
    }else if (input$data_source_constellation == "Fold Change Data Match" ) {
      rv$fold_change_data_MATCH
    }else if (input$data_source_constellation == "Fold Change Data Non-Match" ) {
      rv$fold_change_data_Non_MATCH}
  })
  
  output$cons_data_table <- renderDT({
    req(cons_data_source())
    datatable(cons_data_source(), options = list(scrollX = TRUE))
  })
  
  # Update pickers after data upload
  observeEvent(cons_data_source(), {
    df <- cons_data_source()
    cols <- colnames(df)
    
    updatePickerInput(session, "feature_to_remove_cons", choices = cols)
    updatePickerInput(session, "condition_group_cons", choices = cols)
    updatePickerInput(session, "colresponse_cons", choices = cols)
    updatePickerInput(session, "selected_features_list_cons", choices = cols)
  })
  
  # Dynamic comparing_group picker UI
  output$comparing_group_ui <- renderUI({
    req(cons_data_source())
    
    df_condition <- as.data.frame(cons_data_source())
    
    # Determine possible groups based on condition_group_cons selection
    if (!is.null(input$condition_group_cons) && length(input$condition_group_cons) > 0) {
      cond_vals <- df_condition %>%
        select(all_of(input$condition_group_cons)) %>%
        tidyr::unite("combined_cond", sep = "_", remove = FALSE) %>%
        pull(combined_cond) %>%
        unique()
      
    } else {
      cond_vals <- character(0)
    }
    
    if (isTRUE(input$lassoselection_cons) && input$lassomodel_cons == "PLS-DA") {
      pickerInput(
        inputId = "comparing_group_cons",
        label = "Comparing Groups",
        choices = cond_vals,
        multiple = TRUE,
        selected = head(cond_vals, 2),
        options = list(`actions-box` = TRUE,
                       `live-seaerch` = T,
                       `max-options` = 2)
      )
    } else {
      pickerInput(
        inputId = "comparing_group_cons",
        label = "Comparing Group",
        choices = cond_vals,
        multiple = FALSE,
        selected = cond_vals[1],
        options = list(`actions-box` = TRUE,
                       `live-seaerch` = T)
      )
    }
  })
  
  cons_result <- eventReactive(input$run, {
    df <- cons_data_source()
    
    feature_to_remove <- input$feature_to_remove_cons
    
    condition_group <- NULL
    comparing_group <- NULL
    colresponse <- NULL
    selected_features <- NULL
    
    if (input$lassoselection_cons) {
      if (input$lassomodel_cons == "PLS-DA") {
        condition_group <- input$condition_group_cons
        comparing_group <- input$comparing_group_cons
      } else if (input$lassomodel_cons == "PLS-R") {
        colresponse <- input$colresponse_cons
      }
    } else if (!input$lassoselection_cons) {
      condition_group <- input$condition_group_cons
      comparing_group <- input$comparing_group_cons
      selected_features <- input$selected_features_list_cons
    }
    
    # Make sure selected_features_list is NULL if lasso is TRUE (since function expects it)
    if (input$lassoselection_cons) selected_features <- NULL
   
    withProgress(message = "Generating constellation plot...", value = 0.1, {

  results <- constellation_plotting(df = df,
                                    log10colstart = input$log10colstart_cons,
                                    feature_to_remove = feature_to_remove,
                                    condition_group = condition_group,
                                    comparing_group = comparing_group,
                                    colresponse = colresponse,
                                    lassoselection = input$lassoselection_cons,
                                    lassomodel = input$lassomodel_cons,
                                    colstart = input$colstart_cons,     
                                    lassothresh = input$lassothresh_cons,
                                    lassoalphal = input$lassoalpha_cons,  
                                    nfold = input$nfold_cons,
                                    selected_features_list = selected_features,
                                    conspvalue = input$FDR_cons,     
                                    consRvalue = input$Rvalue_cons,
                                    conspadjustmethod = input$padjustmethod_cons,
                                    nodesize = input$nodesize_cons,    
                                    cons_text_size = input$textsize_cons
                                    )
  incProgress(0.8)
  Sys.sleep(0.1)
  incProgress(0.1, detail = "Finalizing...")
  message("Finished")
  results
    })
  
  })
  
  output$constellationPlot <- renderPlot({
    req(cons_result())
    cons_result()$plt
  })
  
  output$constellationtable <- renderDT({
    req(cons_result())
    datatable(cons_result()$consdata, options = list(scrollX = TRUE))
  })
  
  output$downloadConsData <- downloadHandler(
    filename = function() {
      paste("constellation_data", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      req(cons_result())
      write.csv(cons_result()$consdata, file, row.names = FALSE)
    }
  )
  
  output$downloadConsPlotPDF <- downloadHandler(
    filename = function() {
      paste0("constellation_plot_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      req(cons_result())
      cairo_pdf(file, width = 20, height = 15)
      print(cons_result()$plt)
      dev.off()
    }
  )
  
}

shinyApp(ui, server)

