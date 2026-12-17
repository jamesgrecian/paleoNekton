################################################
### Ensemble predictions for PMIP4 scenarios ###
################################################

# 2024-11-27 LGM
# 2026-01-27 mid Holocene
# 2026-12-17 combine predictLGM and predictmidHolo into one function

# this function generates output predictions for the LGM or mid Holocene

# warning - there have been changes to `xgboost` ensure running older version ie 1.7.7.1

# Calculate past surface for each fold and each model
# Don't present individual folds, average over all
# Also average over ensemble of GLM, GAM, RF and BRT models
# Then each e-sdm is only one field
# Generate that field for each GCM
# Save a raster stack with one layer for each GCM

# function operates the same as the general prediction function from nektonAES
# but no plotting
# input is:
# the model_df to scrape which covariates are needed for each species
# folds subset for focal species
# period, either "lgm" or "midHolo"
# the names of the GCMs to predict to
# file path and name to output the raster prediction stack

predictPast <- function(model_df, folds, period, model_list, out_path){
  
  # identify which covariates required using fitted model
  model_covs <- names(model_df$workflows[[1]]$pre$mold$predictors)
  
  # paths to covariate stacks from 01_processClimate.R
  # built from the GCM names so the layers can't end up in the wrong order
  covs_fn <- paste0("data/covariate_stack_", period, "_", model_list, ".rds")
  stopifnot(all(file.exists(covs_fn)))
  
  # Loop through each covariate stack
  # Save only the ensemble mean (across models and folds) for each GCM
  
  output_raster <- stack()
  
  for(i in 1:length(model_list)){
    
    cat(paste0("\nprocessing ", model_list[i], "..."))
    
    # load past covariates
    covs <- readRDS(covs_fn[i])
    covs <- subset(covs, model_covs) # subset to only covariates in model formula
    
    ####################################
    ### Generate spatial predictions ###
    ####################################
    
    # generate predictions
    # https://github.com/tidymodels/planning/issues/26
    
    ### now need to generate 10 spatial predictions
    ### could simply pass the covariate data to the predict function
    ### or should this be some other weird explainer thing?
    explainer_generator <- function(input_model, input_data) {
      pred <-
        input_data |> analysis() |> st_drop_geometry() |> dplyr::select(all_of(model_covs))
      resp <-
        input_data |> analysis() |> st_drop_geometry() |> pull(PresAbs)
      explainer <-
        explain_tidymodels(input_model, data = pred, y = resp, verbose = F)
      return(explainer)
    }
    
    # create explainers for each model type
    cat("\n...processing glm explainers")
    glm_explainers <- map2(model_df$workflows[1:10], folds$splits, explainer_generator)
    cat("\n...processing gam explainers")
    gam_explainers <- map2(model_df$workflows[11:20], folds$splits, explainer_generator)
    cat("\n...processing rf explainers")
    rf_explainers <- map2(model_df$workflows[21:30], folds$splits, explainer_generator)
    cat("\n...processing brt explainers")
    brt_explainers <- map2(model_df$workflows[31:40], folds$splits, explainer_generator)
    
    # generate predictions for covariate stack
    cat("\n...generating ensemble predictions")
    glm_preds_stack <- lapply(glm_explainers, function(x) terra::predict(covs, x)) |> raster::stack()
    gam_preds_stack <- lapply(gam_explainers, function(x) terra::predict(covs, x)) |> raster::stack()
    rf_preds_stack <- lapply(rf_explainers, function(x) terra::predict(covs, x)) |> raster::stack()
    brt_preds_stack <- lapply(brt_explainers, function(x) terra::predict(covs, x)) |> raster::stack()
    
    # need final workflows from each model saved so that weights can be calculated...
    glm_auc_weights <- model_df |> filter(model == "GLM") |> pull(AUC)
    gam_auc_weights <- model_df |> filter(model == "GAM") |> pull(AUC)
    rf_auc_weights <- model_df |> filter(model == "RF") |> pull(AUC)
    brt_auc_weights <- model_df |> filter(model == "BRT") |> pull(AUC)
    
    # Create AUC weighted average of each model for the ensemble
    glm_preds_raster <- weighted.mean(glm_preds_stack, w = glm_auc_weights)
    gam_preds_raster <- weighted.mean(gam_preds_stack, w = gam_auc_weights)
    rf_preds_raster <- weighted.mean(rf_preds_stack, w = rf_auc_weights)
    brt_preds_raster <- weighted.mean(brt_preds_stack, w = brt_auc_weights)
    
    # ensemble mean
    ensemble_stack <- stack(glm_preds_raster,
                            gam_preds_raster,
                            rf_preds_raster,
                            brt_preds_raster)
    
    auc_w <- c(mean(glm_auc_weights),
               mean(gam_auc_weights),
               mean(rf_auc_weights),
               mean(brt_auc_weights))
    
    ensemble_raster <- weighted.mean(ensemble_stack, w = auc_w)
    names(ensemble_raster) <- model_list[i]
    
    output_raster <- stack(output_raster, ensemble_raster)
  }
  
  saveRDS(output_raster, out_path)
  
}

# ends