# Explicit dependencies: this file's functions call sparse_log_contrast()/trac()
# (package trac), map_int()/map() (package purrr), and cv.glmnet()-family
# functions (package glmnet). The original legacy notebooks loaded these once
# at the top of the .Rmd and sourced this file afterward, so it silently
# depended on the caller's environment; declaring them here instead so any
# script that sources this file gets a working environment on its own.
library(trac)
library(purrr)
library(glmnet)
library(pROC)

# The published AUCs were fitted in one Python environment: conda-forge Python 3.12.16
# with the pip layer in env/prediction_requirements.txt (numpy 2.4.2, scipy 1.17.1 and
# c-lasso at commit 6a72dfb, version string 1.0.11+65.g6a72dfb), which `make setup` builds
# in .conda-prediction/. c-lasso solves sparse log-contrast and trac, and its results
# depend on the numerical libraries underneath: in another environment a few of the 50
# splits can keep or drop a near-zero coefficient differently and AUCs move in the third
# decimal. Every fitting function therefore checks the interpreter first and stops unless
# it is that environment. Set VIRNEST_ALLOW_OTHER_PYTHON=1 to run anyway; a warning is
# then given.
#
# min_frac = 5e-3 for both SLC and trac: the lambda path runs from lambda_max down to
# 5e-3 * lambda_max (Additional file 1: Table S1).
PREDICTION_PYTHON_EXPECTED <- c(python = "3.12.16", numpy = "2.4.2", classo = "1.0.11+65.g6a72dfb")

check_prediction_python <- function() {
  if (isTRUE(getOption("virnest.prediction_python_checked"))) return(invisible(TRUE))
  found <- tryCatch(c(
    python = reticulate::import("platform")$python_version(),
    numpy  = reticulate::import("numpy")$`__version__`,
    classo = reticulate::import("classo")$`__version__`
  ), error = function(e) stop(
    "The Python for the prediction step cannot be loaded (", conditionMessage(e), "). ",
    "Run `make setup`, then use `make prediction`, or set ",
    "RETICULATE_PYTHON=<repo>/.conda-prediction/bin/python.", call. = FALSE))
  interpreter <- reticulate::py_config()$python
  if (!identical(found, PREDICTION_PYTHON_EXPECTED)) {
    msg <- sprintf(paste0(
      "Prediction Python is %s (Python %s, numpy %s, c-lasso %s), not the documented ",
      "environment (Python %s, numpy %s, c-lasso %s). Results may differ from the ",
      "published AUCs in the third decimal. Run `make setup`, then `make prediction`, ",
      "or set RETICULATE_PYTHON=<repo>/.conda-prediction/bin/python."),
      interpreter, found[["python"]], found[["numpy"]], found[["classo"]],
      PREDICTION_PYTHON_EXPECTED[["python"]], PREDICTION_PYTHON_EXPECTED[["numpy"]],
      PREDICTION_PYTHON_EXPECTED[["classo"]])
    if (!identical(Sys.getenv("VIRNEST_ALLOW_OTHER_PYTHON"), "1"))
      stop(msg, " To run anyway, set VIRNEST_ALLOW_OTHER_PYTHON=1.", call. = FALSE)
    warning(msg, call. = FALSE)
  }
  options(virnest.prediction_python_checked = TRUE)
  invisible(TRUE)
}

log_pseudo <- function(x, pseudo_count = 1) log(x + pseudo_count)


store_data <- function(data_list) {
  # Find the maximum length of the vectors
  max_length <- max(map_int(data_list, length))
  
  # Pad the shorter vectors with NA values to make them of equal length
  data_list <- map(data_list, ~c(.x, rep(NA, max_length - length(.x))))
  
  # Convert the list into a data frame
  df <- as.data.frame(data_list)
  df1 = df[,sort(colnames(df))]
  return(df1)
}




create_label = function(DF){
  vir_presence = c()
  bac_presence = c()
  for(i in colnames(DF)){
    if("VirC" == strsplit(i, "_")[[1]][1]){
      vir_presence = c(vir_presence, 1)
      bac_presence = c(bac_presence, 0)
    }else{
      vir_presence = c(vir_presence, 0)
      bac_presence = c(bac_presence, 1)
    }
  }
  C_subcomp1 = rbind(vir_presence, bac_presence)
  return(C_subcomp1)
}

log_contrast_analysis_1 = function(DF, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  # Count the non zero VCs for column filtering
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  # Splitting length
  
  
  z1 <- log_pseudo(DF2)
  
  
  # Sparse matrix creation, use use matrix instead
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  #print(sum(DF3!=0))
  print(sum(is.na(DF3)))
  
  result1_non_zero_out = list()
  result1_non_zero_in = list()
  # Run the log contrast
  n_vc <- round(split * dim(DF3)[1])
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    
    
    fit_log_contrast <- suppressWarnings(sparse_log_contrast(Z = d1_train, y = y_train, min_frac = min_frac,
                                                             nlam = len_lambda_path, method = "classif"))
    
    yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast), new_Z = d1_test))
    
    yhat_te_log_contrast_in <- suppressWarnings(predict_trac(list(fit_log_contrast), new_Z = d1_train))
    
    result_roc_log_contrast = c()
    
    print(c(length(yte0), length(yhat_te_log_contrast[[1]][,1]), dim(d1_test)[1], dim(d1_train)[1], length(sub), length(y[-sub]), dim(DF3[-sub,])[1], dim(DF3)[1]))
    
    
    for (i in 1:dim(yhat_te_log_contrast[[1]])[2]) {
      roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast[[1]][,i], direction = "<"))
      result_roc_log_contrast = c(result_roc_log_contrast, roc_log_contrast$auc[1])
    }
    if(j ==1){
      res_fin = result_roc_log_contrast
    }else{
      res_fin = rbind(res_fin,result_roc_log_contrast)  
    }
    
    
    
    
    result_roc_log_contrast_in = c()
    
    
    for (i in 1:dim(yhat_te_log_contrast_in[[1]])[2]) {
      roc_log_contrast_in = suppressWarnings(roc(y_train, yhat_te_log_contrast_in[[1]][,i], direction = "<"))
      result_roc_log_contrast_in = c(result_roc_log_contrast_in, roc_log_contrast_in$auc[1])
    }
    if(j ==1){
      res_fin_in = result_roc_log_contrast_in
    }else{
      res_fin_in = rbind(res_fin_in,result_roc_log_contrast_in)  
    }
    
    
    
    
    
    
    res_beta = fit_log_contrast$beta
    res_beta[res_beta!=0] = 1 
    
    
    number_of_non_zeros = colSums(res_beta)
    
    for (i in 1:length(number_of_non_zeros)) {
      if(is.null(result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]])){
        
        result1_non_zero_out[as.character(number_of_non_zeros[i])] = result_roc_log_contrast[i]
      }else{
        value = list(result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]])
        
        value2 = c(value[[1]], result_roc_log_contrast[i])
        result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]] = value2
      }
    }
    
    
    
    
    
    
    res_beta_in = fit_log_contrast$beta
    res_beta_in[res_beta_in!=0] = 1 
    
    
    number_of_non_zeros_in = colSums(res_beta_in)
    
    for (i in 1:length(number_of_non_zeros_in)) {
      if(is.null(result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]])){
        
        result1_non_zero_in[as.character(number_of_non_zeros_in[i])] = result_roc_log_contrast_in[i]
      }else{
        value_in = list(result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]])

        value2_in = c(value_in[[1]], result_roc_log_contrast_in[i])
        result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]] = value2_in
      }
    }
    
    
    
    
    
  }
  
  
  res_non_zero_out = store_data(result1_non_zero_out)
  res_non_zero_in = store_data(result1_non_zero_in)
  
  #non_zeros_beta_out = c()
  #performance_non_zero_out = c()
  #sd_non_zero_out = c()
  
  #for (key in names(result1_non_zero_out)) {
  #  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
  #  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
  #  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
  #}
  
  
  #res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))
  
  
  
  #non_zeros_beta_in = c()
  #performance_non_zero_in = c()
  #sd_non_zero_in = c()
  
  #for (key in names(result1_non_zero_in)) {
  #  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
  #  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
  #  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
  #}
  
  #res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))
  
  
  
  
  # Save the number of non-zeros beta !=0
  res_fin_df = as.data.frame(res_fin)
  colnames(res_fin_df) = fit_log_contrast$fit_classo$model_selection$PATHparameters$lambdas
  
  
  res_fin_df_in = as.data.frame(res_fin_in)
  colnames(res_fin_df_in) = fit_log_contrast$fit_classo$model_selection$PATHparameters$lambdas
  
  res_finale = list("Out_lambda" = res_fin_df, "In_lambda" = res_fin_df_in, "Out_non_zeros" = res_non_zero_out, "In_non_zeros"= res_non_zero_in)
  
  return(res_finale) 

}














Trac_analysis_1 = function(DF, Tree, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  
  result1_non_zero_out = list()
  result1_non_zero_in = list()
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader

  DF2 = DF1[, keep_col]

  # Reorder DF2's columns to the tree's own tip order BEFORE building Z --
  # trac() matches Z and A purely by column position, with no name-based
  # alignment inside the package (verified against trac::trac() source,
  # 2026-07-28). A is built from tree_without_tips$tip.label order, so Z's
  # columns must match that order or every vOTU's tree-aggregation structure
  # silently applies to the wrong column.
  remove_tips = c()
  col_order = c()

  for (ti in Tree$tip.label) {
    if(ti %in% colnames(DF2)){
      col_order = c(col_order, ti)
    }else{
      remove_tips = c(remove_tips, ti)
    }

  }
  tree_without_tips <- drop.tip(Tree, remove_tips)
  DF2 = DF2[, col_order]

  n_vc <- round(split * dim(DF2)[1])


  z1 <- log_pseudo(DF2)

  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))

  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  print(dim(DF3))

  A <- phylo_to_A(tree_without_tips)
  print(dim(A))
  stopifnot(identical(colnames(DF3), tree_without_tips$tip.label))  # Z/A column-position alignment guard
  
  
  # Run the log contrast
  
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    fit_trac <- suppressWarnings(trac(Z = d1_train, y = y_train, A = A, min_frac = min_frac, nlam = len_lambda_path, method = "classif"))

    yhat_te_trac <- suppressWarnings(predict_trac(fit_trac, new_Z = d1_test))
    yhat_te_trac_in <- suppressWarnings(predict_trac(fit_trac, new_Z = d1_train))
    
    
    result_roc_trac = c()
    
    
    for (i in 1:dim(yhat_te_trac[[1]])[2]) {
      roc_trac = suppressWarnings(roc(yte0, yhat_te_trac[[1]][,i], direction = "<"))
      result_roc_trac = c(result_roc_trac, roc_trac$auc[1])
    }
    if(j ==1){
      res_fin = result_roc_trac
    }else{
      res_fin = rbind(res_fin,result_roc_trac)  
    }
    
    
    
    
    result_roc_trac_in = c()
    
    
    for (i in 1:dim(yhat_te_trac_in[[1]])[2]) {
      roc_trac_in = suppressWarnings(roc(y_train, yhat_te_trac_in[[1]][,i], direction = "<"))
      result_roc_trac_in = c(result_roc_trac_in, roc_trac_in$auc[1])
    }
    if(j ==1){
      res_fin_in = result_roc_trac_in
    }else{
      res_fin_in = rbind(res_fin_in,result_roc_trac_in)  
    }
    
    
    
    
    
    
    #res_beta = fit_trac[[1]]$alphas
    res_beta = fit_trac[[1]]$beta
    res_beta[res_beta!=0] = 1 
    number_of_non_zeros = colSums(res_beta)
    
    for (i in 1:length(number_of_non_zeros)) {
      if(is.null(result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]])){
        
        result1_non_zero_out[as.character(number_of_non_zeros[i])] = result_roc_trac[i]
      }else{
        value = list(result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]])
        
        value2 = c(value[[1]], result_roc_trac[i])
        result1_non_zero_out[as.character(number_of_non_zeros[i])][[1]] = value2
      }
    }
    
    
    
    
    
    
    res_beta_in = fit_trac[[1]]$beta
    res_beta_in[res_beta_in!=0] = 1 
    
    
    number_of_non_zeros_in = colSums(res_beta_in)
    
    for (i in 1:length(number_of_non_zeros_in)) {
      if(is.null(result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]])){
        
        result1_non_zero_in[as.character(number_of_non_zeros_in[i])] = result_roc_trac_in[i]
      }else{
        value_in = list(result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]])

        value2_in = c(value_in[[1]], result_roc_trac_in[i])
        result1_non_zero_in[as.character(number_of_non_zeros_in[i])][[1]] = value2_in
      }
    }
    
    
    
    
    
  }
  
  
  res_non_zero_out = store_data(result1_non_zero_out)
  res_non_zero_in = store_data(result1_non_zero_in)
  
  #non_zeros_beta_out = c()
  #performance_non_zero_out = c()
  #sd_non_zero_out = c()
  
  #for (key in names(result1_non_zero_out)) {
  #  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
  #  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
  #  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
  #}
  
  
  #res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))
  
  
  #non_zeros_beta_in = c()
  #performance_non_zero_in = c()
  #sd_non_zero_in = c()
  
  #for (key in names(result1_non_zero_in)) {
  #  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
  #  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
  #  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
  #}
  
  #res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))
  
  
  
  
  # Save the number of non-zeros beta !=0
  res_fin_df = as.data.frame(res_fin)
  colnames(res_fin_df) = fit_trac[[1]]$fit_classo$model_selection$PATHparameters$lambdas
  
  
  res_fin_df_in = as.data.frame(res_fin_in)
  colnames(res_fin_df_in) = fit_trac[[1]]$fit_classo$model_selection$PATHparameters$lambdas
  
  res_finale = list("Out_lambda" = res_fin_df, "In_lambda" = res_fin_df_in, "Out_non_zeros" = res_non_zero_out, "In_non_zeros"= res_non_zero_in)
  
  return(res_finale) 

}















log_contrast_analysis_1_cv = function(DF, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3, negative_marker = "Healthy"){
  check_prediction_python()
  # negative_marker names the disease-label value treated as the negative
  # class (y = -1); everything else is positive (y = +1). Default "Healthy"
  # preserves all existing (disease-vs-Healthy) callers. For the UC-vs-CD
  # classification (neither class is Healthy) pass e.g. "Ulcerative_colitis".

  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"

  y = ifelse(y1==negative_marker, -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  # Count the non zero VCs for column filtering
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  # Splitting length
  
  
  z1 <- log_pseudo(DF2)
  
  
  # Sparse matrix creation, use use matrix instead
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  #print(sum(DF3!=0))
  print(sum(is.na(DF3)))
  
  
  result1_non_zero_out = c()
  # Prepared but not yet run: per-fold selected-feature tracking, for the
  # "SLC selection probability" color strip in the paper's Figure
  # IBD/CRC_prediction_panel_2 (panels a-c) -- NOT captured by the existing
  # Out_lambda/Out_non_zeros outputs (AUC + non-zero COUNT only, not WHICH
  # features). selection_counts accumulates, per feature, how many of the
  # `repetition` folds selected it (non-zero beta at that fold's chosen
  # lambda); Selection_frequency = selection_counts / repetition is added
  # to the returned list below, alongside (not replacing) the existing
  # Out_lambda/Out_non_zeros fields -- fully backward compatible with every
  # existing caller (log_contrast_{virnest,virnestmg,vcontact2}[_by_level].R
  # all just do `result = log_contrast_analysis_1_cv(df); saveRDS(result, ...)`).
  selection_counts = setNames(numeric(ncol(DF3)), colnames(DF3))
  # Per-fold test predictions (true label + predicted score), for drawing
  # actual averaged ROC curves later -- the AUC scalar in Out_lambda isn't
  # enough to reconstruct a curve. One data.frame per fold, indexed by j.
  roc_points_list = vector("list", repetition)
  # Run the log contrast
  n_vc <- round(split * dim(DF3)[1])
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    
    
    fit_log_contrast <- suppressWarnings(sparse_log_contrast(Z = d1_train, y = y_train, min_frac = min_frac,
                                                             nlam = len_lambda_path, method = "classif"))
    
    
    
    best_lambda = cv_sparse_log_contrast(fit = fit_log_contrast, Z = d1_train, y = y_train)
    
    yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast), new_Z = d1_test)[[1]][,best_lambda$cv$ibest])
    
    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
    # Direction pinned. y is {-1,+1} with +1 = case, so a higher score means case.
    # "auto" picks the direction per fold from the TEST labels, using a median
    # comparison that is unreliable on small folds and biases near-chance models up.
    roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
    
    
    
    
    
    #print(c(length(yte0), length(yhat_te_log_contrast[[1]][,1]), dim(d1_test)[1], dim(d1_train)[1], length(sub), length(y[-sub]), dim(DF3[-sub,])[1], dim(DF3)[1]))
    
  
      result_roc_log_contrast = roc_log_contrast$auc[1]
      
      
      
    if(j ==1){
      res_fin = c(result_roc_log_contrast)
    }else{
      res_fin = c(result_roc_log_contrast, res_fin)  
    }
    
    
    res_beta = sum(fit_log_contrast$beta[,best_lambda$cv$ibest]!=0)
    result1_non_zero_out = c(res_beta, result1_non_zero_out)

    selected_names = colnames(DF3)[fit_log_contrast$beta[, best_lambda$cv$ibest] != 0]
    selection_counts[selected_names] = selection_counts[selected_names] + 1

    roc_points_list[[j]] = data.frame(y = as.numeric(yte0), yhat = as.numeric(yhat_te_log_contrast))

    
  }
  
  
  #non_zeros_beta_out = c()
  #performance_non_zero_out = c()
  #sd_non_zero_out = c()
  
  #for (key in names(result1_non_zero_out)) {
  #  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
  #  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
  #  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
  #}
  
  
  #res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))
  
  
  
  #non_zeros_beta_in = c()
  #performance_non_zero_in = c()
  #sd_non_zero_in = c()
  
  #for (key in names(result1_non_zero_in)) {
  #  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
  #  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
  #  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
  #}
  
  #res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))
  
  
  
  
  # Save the number of non-zeros beta !=0
  res_fin_df = as.data.frame(res_fin)
  colnames(res_fin_df) = "AUC_result"
  
  Nonzeros = as.data.frame(result1_non_zero_out)
  colnames(Nonzeros) = "Non_zeros"
  
  Selection_frequency = as.data.frame(selection_counts / repetition)
  colnames(Selection_frequency) = "selection_frequency"

  res_finale = list("Out_lambda" = res_fin_df, "Out_non_zeros" = Nonzeros, "Selection_frequency" = Selection_frequency, "ROC_points" = roc_points_list)
  
  return(res_finale) 

}







Trac_analysis_1_cv = function(DF, Tree, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3, negative_marker = "Healthy"){
  check_prediction_python()
  # negative_marker: see log_contrast_analysis_1_cv. Default "Healthy" keeps
  # all disease-vs-Healthy callers unchanged; UC-vs-CD passes "Ulcerative_colitis".

  result1_non_zero_out = c()


  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"

  y = ifelse(y1==negative_marker, -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader

  DF2 = DF1[, keep_col]

  # Reorder DF2's columns to the tree's own tip order BEFORE building Z --
  # trac() matches Z and A purely by column position, with no name-based
  # alignment inside the package (verified against trac::trac() source,
  # 2026-07-28). The previous code reordered DF2 only after z1 had already
  # been computed from the old column order, so DF3 (built from z1) still
  # carried the old order despite the reassignment below --
  # as.matrix.data.frame() silently ignores rownames.value/colnames.value
  # (not real parameters of that method), so they never relabeled anything.
  remove_tips = c()
  col_order = c()

  for (ti in Tree$tip.label) {
    if(ti %in% colnames(DF2)){
      col_order = c(col_order, ti)
    }else{
      remove_tips = c(remove_tips, ti)
    }

  }

  tree_without_tips <- drop.tip(Tree, remove_tips)
  DF2 = DF2[, col_order]

  n_vc <- round(split * dim(DF2)[1])


  z1 <- log_pseudo(DF2)

  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))

  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  print(dim(DF3))

  A <- phylo_to_A(tree_without_tips)
  print(dim(A))
  stopifnot(identical(colnames(DF3), tree_without_tips$tip.label))  # Z/A column-position alignment guard

  # Prepared but not yet run: per-tree-node aggregation tracking, for the
  # "trac VirNest-rank aggregation probability" circles in the paper's
  # Figure IBD/CRC_prediction_panel_2 (panels a-b). trac aggregates over
  # internal tree nodes (columns of A), so its analogue of the SLC
  # selection strip is a per-NODE frequency, not per-feature:
  # node_selection_counts[k] = how many folds gave node k a non-zero
  # aggregated coefficient (alpha). Added to the returned list as
  # Aggregation_frequency below, alongside the existing fields -- backward
  # compatible with trac_{virnest,virnestmg}.R (result = Trac_analysis_1_cv(...);
  # saveRDS(result, ...)).
  # NAMED by colnames(A) (= c(tip.label, rev(node.label)) minus the root,
  # per trac::phylo_to_A) so downstream plotting can map each frequency to
  # a specific tree node/tip by NAME -- an earlier version saved this
  # unnamed, leaving only integer positions that couldn't be tied back to
  # the (deterministic but externally-reconstructed) tree without fragile
  # duplication of the pruning logic.
  node_selection_counts = setNames(numeric(ncol(A)), colnames(A))
  # Per-fold test predictions, for averaged ROC curves (see log_contrast CV).
  roc_points_list = vector("list", repetition)

  
  # Run the log contrast
  
  for(j in 1:repetition){
    print(c("iteration number: ", j))
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    fit_trac <- suppressWarnings(trac(Z = d1_train, y = y_train, A = A, min_frac = min_frac, nlam = len_lambda_path, method = "classif"))
    

  best_lambda = cv_trac(fit_trac, Z = d1_train, y = y_train, A = A)
  yhat_te_trac <- suppressWarnings(predict_trac(fit_trac, new_Z = d1_test)[[1]][,best_lambda$cv[[1]]$ibest])
  print(yhat_te_trac)
  
  roc_trac = suppressWarnings(roc(yte0, yhat_te_trac, direction = "<"))   # pinned, see above
  
  
  
  
  
  
  #print(c(length(yte0), length(yhat_te_log_contrast[[1]][,1]), dim(d1_test)[1], dim(d1_train)[1], length(sub), length(y[-sub]), dim(DF3[-sub,])[1], dim(DF3)[1]))
  
  
  result_roc_trac = roc_trac$auc[1]
  
  
  
  if(j ==1){
    res_fin = c(result_roc_trac)
  }else{
    res_fin = c(result_roc_trac, res_fin)  
  }
  
  
  res_beta = sum(fit_trac[[1]]$alpha[,best_lambda$cv[[1]]$ibest]!=0)
  result1_non_zero_out = c(res_beta, result1_non_zero_out)

  selected_nodes = which(fit_trac[[1]]$alpha[, best_lambda$cv[[1]]$ibest] != 0)
  node_selection_counts[selected_nodes] = node_selection_counts[selected_nodes] + 1

  roc_points_list[[j]] = data.frame(y = as.numeric(yte0), yhat = as.numeric(yhat_te_trac))

}


# non_zeros_beta_out = c()
# performance_non_zero_out = c()
# sd_non_zero_out = c()

# for (key in names(result1_non_zero_out)) {
#  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
#  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
#  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
# }


# res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))



# non_zeros_beta_in = c()
# performance_non_zero_in = c()
# sd_non_zero_in = c()

# for (key in names(result1_non_zero_in)) {
#  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
#  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
#  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
# }

# res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))




# Save the number of non-zeros beta !=0
res_fin_df = as.data.frame(res_fin)
colnames(res_fin_df) = "AUC_result"

Nonzeros = as.data.frame(result1_non_zero_out)
colnames(Nonzeros) = "Non_zeros"

  Aggregation_frequency = as.data.frame(node_selection_counts / repetition)
  colnames(Aggregation_frequency) = "aggregation_frequency"

res_finale = list("Out_lambda" = res_fin_df, "Out_non_zeros" = Nonzeros, "Aggregation_frequency" = Aggregation_frequency, "ROC_points" = roc_points_list)

return(res_finale) 


}















log_contrast_analysis_2_composition_cv = function(DF, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  # Count the non zero VCs for column filtering
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  # Splitting length
  
  
  z1 <- log_pseudo(DF2)
  
  
  # Sparse matrix creation, use use matrix instead
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  
  label_dataset = create_label(DF3)
  
  #print(sum(DF3!=0))
  print(sum(is.na(DF3)))
  
  
  result1_non_zero_out = c()
  # Run the log contrast
  n_vc <- round(split * dim(DF3)[1])
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    fit_log_contrast <- suppressWarnings(sparse_log_contrast_two(Z = d1_train, y = y_train, min_frac = min_frac, C=label_dataset,
                                                             nlam = len_lambda_path, method = "classif"))
    
    
    
    best_lambda = cv_sparse_log_contrast(fit = fit_log_contrast, Z = d1_train, y = y_train)
    
    yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast), new_Z = d1_test)[[1]][,best_lambda$cv$ibest])
    
    roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
    
    
    
    
    
    
    #print(c(length(yte0), length(yhat_te_log_contrast[[1]][,1]), dim(d1_test)[1], dim(d1_train)[1], length(sub), length(y[-sub]), dim(DF3[-sub,])[1], dim(DF3)[1]))
    
    
    result_roc_log_contrast = roc_log_contrast$auc[1]
    
    
    
    if(j ==1){
      res_fin = c(result_roc_log_contrast)
    }else{
      res_fin = c(result_roc_log_contrast, res_fin)  
    }
    
    
    res_beta = sum(fit_log_contrast$beta[,best_lambda$cv$ibest]!=0)
    result1_non_zero_out = c(res_beta, result1_non_zero_out)
    
    
  }
  
  
  #non_zeros_beta_out = c()
  #performance_non_zero_out = c()
  #sd_non_zero_out = c()
  
  #for (key in names(result1_non_zero_out)) {
  #  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
  #  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
  #  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
  #}
  
  
  #res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))
  
  
  
  #non_zeros_beta_in = c()
  #performance_non_zero_in = c()
  #sd_non_zero_in = c()
  
  #for (key in names(result1_non_zero_in)) {
  #  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
  #  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
  #  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
  #}
  
  #res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))
  
  
  
  
  # Save the number of non-zeros beta !=0
  res_fin_df = as.data.frame(res_fin)
  colnames(res_fin_df) = "AUC_result"
  
  Nonzeros = as.data.frame(result1_non_zero_out)
  colnames(Nonzeros) = "Non_zeros"
  
  res_finale = list("Out_lambda" = res_fin_df, "Out_non_zeros" = Nonzeros)
  
  return(res_finale) 

}











log_contrast_analysis_1_cv_roc_curves = function(DF, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  predictions = list()
  labels1 = list()
  models = list()
  roc_curve = list()
  
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  # Count the non zero VCs for column filtering
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  # Splitting length
  
  
  z1 <- log_pseudo(DF2)
  
  
  # Sparse matrix creation, use use matrix instead
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  #print(sum(DF3!=0))
  print(sum(is.na(DF3)))
  
  
  result1_non_zero_out = c()
  # Run the log contrast
  n_vc <- round(split * dim(DF3)[1])
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    
    
    fit_log_contrast <- suppressWarnings(sparse_log_contrast(Z = d1_train, y = y_train, min_frac = min_frac,
                                                             nlam = len_lambda_path, method = "classif"))
    
    models[[as.character(j)]] = fit_log_contrast
    
    best_lambda = cv_sparse_log_contrast(fit = fit_log_contrast, Z = d1_train, y = y_train)
    
    yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast), new_Z = d1_test)[[1]][,best_lambda$cv$ibest])
    print(yhat_te_log_contrast)
    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast))
    
    
    predictions[[as.character(j)]] = yhat_te_log_contrast
    labels1[[as.character(j)]] = yte0
    
    #roc_curve[[as.character(j)]] = roc_log_contrast

    
    #print(c(length(yte0), length(yhat_te_log_contrast[[1]][,1]), dim(d1_test)[1], dim(d1_train)[1], length(sub), length(y[-sub]), dim(DF3[-sub,])[1], dim(DF3)[1]))
    
    
    #result_roc_log_contrast = roc_log_contrast$auc[1]
    
    
    
    #if(j ==1){
    #  res_fin = c(result_roc_log_contrast)
    #}else{
    #  res_fin = c(result_roc_log_contrast, res_fin)  
    #}
    
    
    #res_beta = sum(fit_log_contrast$beta[,best_lambda$cv$ibest]!=0)
    #result1_non_zero_out = c(res_beta, result1_non_zero_out)
    
    
  }
  
  
  #non_zeros_beta_out = c()
  #performance_non_zero_out = c()
  #sd_non_zero_out = c()
  
  #for (key in names(result1_non_zero_out)) {
  #  non_zeros_beta_out = c(non_zeros_beta_out,as.numeric(key)) 
  #  performance_non_zero_out = c(performance_non_zero_out, mean(result1_non_zero_out[key][[1]]))
  #  sd_non_zero_out = c(sd_non_zero_out, sd(result1_non_zero_out[key][[1]]))
  #}
  
  
  #res_non_zero_out = as.data.frame(cbind(non_zeros_beta_out, performance_non_zero_out, sd_non_zero_out))
  
  
  
  #non_zeros_beta_in = c()
  #performance_non_zero_in = c()
  #sd_non_zero_in = c()
  
  #for (key in names(result1_non_zero_in)) {
  #  non_zeros_beta_in = c(non_zeros_beta_in,as.numeric(key)) 
  #  performance_non_zero_in = c(performance_non_zero_in, mean(result1_non_zero_in[key][[1]]))
  #  sd_non_zero_in = c(sd_non_zero_in, sd(result1_non_zero_in[key][[1]]))
  #}
  
  #res_non_zero_in = as.data.frame(cbind(non_zeros_beta_in, performance_non_zero_in, sd_non_zero_in))
  
  final_result = list()
  final_result$models1 = models
  #final_result$ROCs = roc_curve
  
  final_result$predictions1 = predictions
  final_result$labels1 = labels1
  
  # Save the number of non-zeros beta !=0
  #res_fin_df = as.data.frame(res_fin)
  #colnames(res_fin_df) = "AUC_result"
  
  #Nonzeros = as.data.frame(result1_non_zero_out)
  #colnames(Nonzeros) = "Non_zeros"
  
  #res_finale = list("Out_lambda" = res_fin_df, "Out_non_zeros" = Nonzeros)
  
  return(final_result) 

}


Trac_analysis_1_cv_roc_curves = function(DF,Tree, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  predictions = list()
  labels1 = list()
  models = list()
  roc_curve = list()
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  
  n_vc <- round(split * dim(DF2)[1])
  
  
  z1 <- log_pseudo(DF2)
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  print(dim(DF3))
  
  remove_tips = c()
  col_order = c()
  
  for (ti in Tree$tip.label) {
    if(ti %in% colnames(DF2)){
      col_order = c(col_order, ti)
    }else{
      remove_tips = c(remove_tips, ti)
    }
    
  }
  
  tree_without_tips <- drop.tip(Tree, remove_tips)
  
  A <- phylo_to_A(tree_without_tips)
  print(dim(A))
  stopifnot(identical(colnames(DF3), tree_without_tips$tip.label))  # Z/A column-position alignment guard
  
  DF2 = DF1[, col_order] 
  # Run the log contrast
  
  for(j in 1:repetition){
    print(c("iteration number: ", j))
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    fit_trac <- suppressWarnings(trac(Z = d1_train, y = y_train, A = A, min_frac = min_frac, nlam = len_lambda_path, method = "classif"))
    
    
    best_lambda = cv_trac(fit_trac, Z = d1_train, y = y_train, A = A)
    yhat_te_trac <- suppressWarnings(predict_trac(fit_trac, new_Z = d1_test)[[1]][,best_lambda$cv[[1]]$ibest])
    #print(yhat_te_trac)                                                            nlam = len_lambda_path, method = "classif"))
    
    models[[as.character(j)]] = fit_trac
    

    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast))
    
    
    predictions[[as.character(j)]] = yhat_te_trac
    labels1[[as.character(j)]] = yte0

    
  }
  
  
  
  final_result = list()
  final_result$models1 = models
  #final_result$ROCs = roc_curve
  
  final_result$predictions1 = predictions
  final_result$labels1 = labels1
  
  
  return(final_result) 

}



log_contrast_analysis_2_composition_cv_roc_curves = function(DF, repetition = 50, len_lambda_path = 50, split = 2/3, min_frac = 5e-3){
  check_prediction_python()
  
  
  predictions = list()
  labels1 = list()
  models = list()
  roc_curve = list()
  
  
  DF0 = DF[DF[, "disease"] != "", ]
  DF0$disease[DF0$disease=="Household_control"] = "Healthy"
  y1 <- DF0$disease# == "Healthy"
  
  y = ifelse(y1=="Healthy", -1, 1)
  DF1 = DF0[,1:(length(colnames(DF0))-1)]
  
  # Count the non zero VCs for column filtering
  np_zero = DF1
  np_zero[np_zero!=0] = 1
  
  keep_col = colnames(np_zero)[colSums(np_zero)>0]   # prevalence is set by the 5% rule in the loader
  
  DF2 = DF1[, keep_col]
  
  # Splitting length
  
  
  z1 <- log_pseudo(DF2)
  
  
  # Sparse matrix creation, use use matrix instead
  
  #res_index = which(z1!=0, arr.ind = TRUE)
  #row_index = res_index[,1]
  #col_index = res_index[,2]
  #df_array = c(unlist(z1[z1>0]))
  
  #DF3 = sparseMatrix(row_index, col_index, x = df_array)
  DF3 = as.matrix(z1, rownames.value = row.names(DF2), colnames.value = colnames(DF2))
  
  label_dataset = create_label(DF3)
  
  #print(sum(DF3!=0))
  print(sum(is.na(DF3)))
  
  
  result1_non_zero_out = c()
  # Run the log contrast
  n_vc <- round(split * dim(DF3)[1])
  for(j in 1:repetition){
    
    set.seed(j)
    sub = sample(dim(DF3)[1], n_vc)
    
    d1_train = DF3[sub,]
    d1_test = DF3[-sub,]
    y_train = y[sub]
    y_test = y[-sub]
    
    yte0 = y_test
    #yte0[yte0==-1]=0
    
    
    fit_log_contrast_2 <- suppressWarnings(sparse_log_contrast_two(Z = d1_train, y = y_train, min_frac = min_frac, C=label_dataset,
                                                                 nlam = len_lambda_path, method = "classif"))
    
    
    
    best_lambda = cv_sparse_log_contrast(fit = fit_log_contrast_2, Z = d1_train, y = y_train)
    
    yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast_2), new_Z = d1_test)[[1]][,best_lambda$cv$ibest])
    
    #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast))
    
 
  
  
  
  models[[as.character(j)]] = fit_log_contrast_2
  
  #best_lambda = cv_sparse_log_contrast(fit = fit_log_contrast_2, Z = d1_train, y = y_train)
  
  #yhat_te_log_contrast <- suppressWarnings(predict_trac(list(fit_log_contrast_2), new_Z = d1_test)[[1]][,best_lambda$cv$ibest])
  print(yhat_te_log_contrast)
  #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast, direction = "<"))
  #roc_log_contrast = suppressWarnings(roc(yte0, yhat_te_log_contrast))
  
  
  predictions[[as.character(j)]] = yhat_te_log_contrast
  labels1[[as.character(j)]] = yte0
}



final_result = list()
final_result$models1 = models
#final_result$ROCs = roc_curve

final_result$predictions1 = predictions
final_result$labels1 = labels1


return(final_result) 

}








