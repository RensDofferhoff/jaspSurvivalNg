# Options schemas, QML unwrapping, D11 alias remapping, and dataset preparation
# for `ParametricSurvivalAnalysis` and `ParametricMixtureSurvivalAnalysis`.

.sap_default_model_terms <- function(prefix = "") {
  list(list(
    components = list(),
    name       = paste0(prefix, "model1"),
    title      = "Model 1"
  ))
}

.sap_default_restriction_rows <- function() {
  fams <- c(
    "exponential", "gamma", "generalizedF", "generalizedGamma", "gompertz",
    "logLogistic", "logNormal", "weibull", "generalizedGammaOriginal", "generalizedFOriginal"
  )
  out <- list()
  for (fam in fams) {
    for (k in 1:4) {
      out[[length(out) + 1L]] <- list(restriction = paste0(fam, ":", k))
    }
  }
  out
}

.sap_common_option_fields <- function() {
  list(
    # Variables & Censoring
    censoring_type    = jaspNg::opt_enum(c("right", "left", "counting", "interval"), default = "right"),
    censoring_summary = jaspNg::opt_bool(default = FALSE),
    time_to_event     = jaspNg::opt_var(default = NULL),
    event_status      = jaspNg::opt_var(default = NULL),
    event_indicator   = jaspNg::opt_any(default = ""),
    interval_start    = jaspNg::opt_var(default = NULL),
    interval_end      = jaspNg::opt_var(default = NULL),
    factors           = jaspNg::opt_vars(default = character(0)),
    covariates        = jaspNg::opt_vars(default = character(0)),
    weights           = jaspNg::opt_var(default = NULL),
    subgroup          = jaspNg::opt_vars(default = character(0)),

    # Distribution & Parameter Restrictions
    distribution = jaspNg::opt_enum(
      c(
        "exponential", "gamma", "generalizedF", "generalizedGamma", "gompertz",
        "logLogistic", "logNormal", "weibull", "generalizedGammaOriginal",
        "generalizedFOriginal", "all", "bestAic", "bestBic"
      ),
      default = "weibull"
    ),
    restrict_parameters        = jaspNg::opt_bool(default = FALSE),
    restrict_parameters_values = jaspNg::opt_any(default = .sap_default_restriction_rows()),

    selected_parametric_distributions_exponential = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_gamma       = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_generalized_f = jaspNg::opt_bool(
      default = TRUE, alias = "selectedParametricDistributionsGeneralizedF"
    ),
    selected_parametric_distributions_generalized_f_original = jaspNg::opt_bool(
      default = FALSE, alias = "selectedParametricDistributionsGeneralizedFOriginal"
    ),
    selected_parametric_distributions_generalized_gamma = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_generalized_gamma_original = jaspNg::opt_bool(default = FALSE),
    selected_parametric_distributions_gompertz     = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_log_logistic = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_log_normal   = jaspNg::opt_bool(default = TRUE),
    selected_parametric_distributions_weibull      = jaspNg::opt_bool(default = TRUE),

    # Model & Ancillary Equations
    model_terms                       = jaspNg::opt_any(default = .sap_default_model_terms()),
    model_advanced_specification      = jaspNg::opt_bool(default = FALSE),
    model_advanced_specification_terms = jaspNg::opt_any(default = list()),
    model_ancillary_parameter_regression = jaspNg::opt_bool(default = FALSE),
    model_ancillary_parameter1_model_terms = jaspNg::opt_any(
      default = .sap_default_model_terms("ancillary1"),
      alias   = "modelAncillaryParameter1ModelTerms"
    ),
    model_ancillary_parameter1_advanced_specification = jaspNg::opt_bool(
      default = FALSE, alias = "modelAncillaryParameter1AdvancedSpecification"
    ),
    model_ancillary_parameter1_advanced_specification_terms = jaspNg::opt_any(
      default = list(), alias = "modelAncillaryParameter1AdvancedSpecificationTerms"
    ),
    model_ancillary_parameter2_model_terms = jaspNg::opt_any(
      default = .sap_default_model_terms("ancillary2"),
      alias   = "modelAncillaryParameter2ModelTerms"
    ),
    model_ancillary_parameter2_advanced_specification = jaspNg::opt_bool(
      default = FALSE, alias = "modelAncillaryParameter2AdvancedSpecification"
    ),
    model_ancillary_parameter2_advanced_specification_terms = jaspNg::opt_any(
      default = list(), alias = "modelAncillaryParameter2AdvancedSpecificationTerms"
    ),
    model_ancillary_parameter3_model_terms = jaspNg::opt_any(
      default = .sap_default_model_terms("ancillary3"),
      alias   = "modelAncillaryParameter3ModelTerms"
    ),
    model_ancillary_parameter3_advanced_specification = jaspNg::opt_bool(
      default = FALSE, alias = "modelAncillaryParameter3AdvancedSpecification"
    ),
    model_ancillary_parameter3_advanced_specification_terms = jaspNg::opt_any(
      default = list(), alias = "modelAncillaryParameter3AdvancedSpecificationTerms"
    ),
    interpret_model = jaspNg::opt_string(default = "all"),

    # Statistics
    model_summary                         = jaspNg::opt_bool(default = TRUE),
    model_summary_aic_weights             = jaspNg::opt_bool(default = FALSE),
    model_summary_bic_weights             = jaspNg::opt_bool(default = FALSE),
    model_summary_rank_models             = jaspNg::opt_bool(default = FALSE),
    model_summary_rank_models_by          = jaspNg::opt_enum(c("aic", "bic", "logLik"), default = "aic"),
    sequential_model_comparison           = jaspNg::opt_bool(default = FALSE),
    coefficients                          = jaspNg::opt_bool(default = TRUE),
    coefficients_confidence_intervals     = jaspNg::opt_bool(default = TRUE),
    coefficients_confidence_intervals_level = jaspNg::opt_ci(default = 0.95),
    coefficients_covariance_matrix        = jaspNg::opt_bool(default = FALSE),
    fitted_model_equation                 = jaspNg::opt_bool(default = FALSE),
    fitted_model_equation_decimals        = jaspNg::opt_int(default = 3L, min = 0L, max = 15L),

    # Predictions: Outcomes & Input Source
    predictions_outcome_survival_time              = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_time_ratio                 = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_relative_survival_time     = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_survival_probability       = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_failure_probability        = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_hazard                     = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_cumulative_hazard          = jaspNg::opt_bool(default = FALSE),
    predictions_outcome_restricted_mean_survival_time = jaspNg::opt_bool(default = FALSE),
    predictions_predict_for                        = jaspNg::opt_enum(c("variables", "manual", "dataset", "csv"), default = "variables"),

    # Predictions: Lifetime & Time Grids
    predictions_lifetime_mean                  = jaspNg::opt_bool(default = FALSE),
    predictions_lifetime_median                = jaspNg::opt_bool(default = FALSE),
    predictions_lifetime_percentiles           = jaspNg::opt_bool(default = TRUE),
    predictions_lifetime_percentiles_grid      = jaspNg::opt_enum(c("quantiles", "sequence", "custom"), default = "quantiles"),
    predictions_lifetime_percentiles_intervals = jaspNg::opt_int(default = 10L, min = 1L),
    predictions_lifetime_percentiles_from      = jaspNg::opt_any(default = ""),
    predictions_lifetime_percentiles_step      = jaspNg::opt_any(default = ""),
    predictions_lifetime_percentiles_to        = jaspNg::opt_any(default = ""),
    predictions_lifetime_percentiles_values    = jaspNg::opt_any(default = "25, 50, 75"),
    predictions_time_grid                      = jaspNg::opt_enum(c("quantiles", "sequence", "customRelative", "customAbsolute"), default = "quantiles"),
    predictions_time_intervals                 = jaspNg::opt_int(default = 10L, min = 1L),
    predictions_time_from                      = jaspNg::opt_any(default = ""),
    predictions_time_step                      = jaspNg::opt_any(default = ""),
    predictions_time_to                        = jaspNg::opt_any(default = ""),
    predictions_time_percentages               = jaspNg::opt_any(default = "25, 50, 75"),
    predictions_time_values                    = jaspNg::opt_any(default = ""),

    # Predictions: Output, Roles, Conditioning, Custom Inputs
    predictions_output_plot          = jaspNg::opt_bool(default = TRUE),
    predictions_output_plot_type     = jaspNg::opt_enum(c("standard", "contour"), default = "standard"),
    predictions_output_table         = jaspNg::opt_bool(default = FALSE),
    predictions_output_table_format  = jaspNg::opt_enum(c("long", "wide"), default = "wide"),
    predictions_output_export_predictions_to_dataset = jaspNg::opt_bool(default = FALSE),
    predictions_output_export_predictions_to_dataset_column_prefix = jaspNg::opt_string(default = "Predicted"),

    predictions_lifetime_time_id     = jaspNg::opt_string(default = "Lifetime / Time"),
    predictions_roles_automatic      = jaspNg::opt_bool(default = TRUE),
    predictions_x_axis_variables     = jaspNg::opt_vars(default = character(0), alias = "predictionsXAxisVariables"),
    predictions_separate_lines       = jaspNg::opt_vars(default = character(0)),
    predictions_separate_plots       = jaspNg::opt_vars(default = character(0)),
    predictions_contour_x_axis       = jaspNg::opt_var(default = NULL, alias = "predictionsContourXAxis"),
    predictions_contour_y_axis       = jaspNg::opt_var(default = NULL, alias = "predictionsContourYAxis"),
    predictions_contour_separate_lines = jaspNg::opt_vars(default = character(0)),
    predictions_contour_separate_plots = jaspNg::opt_vars(default = character(0)),
    predictions_manual_input         = jaspNg::opt_any(default = list()),

    predictions_unassigned_reference_values = jaspNg::opt_enum(
      c("average", "population", "reference", "custom"), default = "average"
    ),
    predictions_unassigned_reference_values_custom_values = jaspNg::opt_any(default = list()),
    predictions_assigned_covariate_values = jaspNg::opt_enum(c("quantiles", "custom"), default = "quantiles"),
    predictions_assigned_covariate_values_quantiles = jaspNg::opt_int(default = 3L, min = 1L),
    predictions_assigned_covariate_values_group_unique_levels = jaspNg::opt_bool(default = TRUE),
    predictions_assigned_covariate_values_group_unique_levels_limit = jaspNg::opt_int(default = 5L, min = 1L),
    predictions_assigned_covariate_values_custom_values = jaspNg::opt_any(default = list()),

    # Predictions: Scales, Contours, Heatmaps, Display
    predictions_survival_time_y_axis_scale = jaspNg::opt_enum(
      c("none", "log"), default = "none", alias = "predictionsSurvivalTimeYAxisScale"
    ),
    predictions_probability_y_axis_scale = jaspNg::opt_enum(
      c("none", "log", "logmlogmp"), default = "none", alias = "predictionsProbabilityYAxisScale"
    ),
    predictions_x_axis_transformation = jaspNg::opt_enum(
      c("none", "log"), default = "none", alias = "predictionsXAxisTransformation"
    ),
    predictions_covariate_x_axis_settings = jaspNg::opt_any(
      default = list(), alias = "predictionsCovariateXAxisSettings"
    ),
    predictions_covariate_x_axis_settings_x_axis_transformation = jaspNg::opt_enum(
      c("none", "log", "modelTerm"), default = "none", alias = "predictionsCovariateXAxisSettingsXAxisTransformation"
    ),
    predictions_covariate_x_axis_settings_x_axis_from = jaspNg::opt_any(
      default = "", alias = "predictionsCovariateXAxisSettingsXAxisFrom"
    ),
    predictions_covariate_x_axis_settings_x_axis_to = jaspNg::opt_any(
      default = "", alias = "predictionsCovariateXAxisSettingsXAxisTo"
    ),
    predictions_covariate_x_axis_settings_y_axis_transformation = jaspNg::opt_enum(
      c("none", "log", "modelTerm"), default = "none", alias = "predictionsCovariateXAxisSettingsYAxisTransformation"
    ),
    predictions_covariate_x_axis_settings_y_axis_from = jaspNg::opt_any(
      default = "", alias = "predictionsCovariateXAxisSettingsYAxisFrom"
    ),
    predictions_covariate_x_axis_settings_y_axis_to = jaspNg::opt_any(
      default = "", alias = "predictionsCovariateXAxisSettingsYAxisTo"
    ),

    predictions_contours_levels                        = jaspNg::opt_enum(c("number", "custom"), default = "number"),
    predictions_contours_levels_number                 = jaspNg::opt_int(default = 5L, min = 1L),
    predictions_contours_common_across_figures         = jaspNg::opt_bool(default = FALSE),
    predictions_contours_levels_survival_time          = jaspNg::opt_any(default = ""),
    predictions_contours_levels_relative_survival_time = jaspNg::opt_any(default = ""),
    predictions_contours_levels_survival_probability   = jaspNg::opt_any(default = ""),
    predictions_contours_levels_failure_probability    = jaspNg::opt_any(default = ""),
    predictions_contours_levels_hazard                 = jaspNg::opt_any(default = ""),
    predictions_contours_levels_cumulative_hazard      = jaspNg::opt_any(default = ""),
    predictions_contours_levels_restricted_mean_survival_time = jaspNg::opt_any(default = ""),

    predictions_heatmap_scale_survival_time_transformation          = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_survival_time_from                    = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_survival_time_to                      = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_relative_survival_time_transformation = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_relative_survival_time_from           = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_relative_survival_time_to             = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_survival_probability_transformation   = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_survival_probability_from             = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_survival_probability_to               = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_failure_probability_transformation    = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_failure_probability_from              = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_failure_probability_to                = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_hazard_transformation                 = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_hazard_from                           = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_hazard_to                             = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_cumulative_hazard_transformation      = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_cumulative_hazard_from                = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_cumulative_hazard_to                  = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_restricted_mean_survival_time_transformation = jaspNg::opt_enum(c("none", "log"), default = "none"),
    predictions_heatmap_scale_restricted_mean_survival_time_from    = jaspNg::opt_any(default = ""),
    predictions_heatmap_scale_restricted_mean_survival_time_to      = jaspNg::opt_any(default = ""),

    predictions_predictor_values_in_table              = jaspNg::opt_int(default = 10L, min = 2L),
    predictions_display_confidence_intervals           = jaspNg::opt_bool(default = TRUE),
    predictions_display_confidence_intervals_level     = jaspNg::opt_ci(default = 0.95),
    predictions_display_prediction_interval            = jaspNg::opt_bool(default = FALSE),
    predictions_display_prediction_interval_level      = jaspNg::opt_ci(default = 0.95),
    predictions_display_combine_predictor_plots        = jaspNg::opt_bool(default = FALSE),
    predictions_display_connect_x_axis_levels          = jaspNg::opt_bool(default = TRUE, alias = "predictionsDisplayConnectXAxisLevels"),
    predictions_display_observed_data                  = jaspNg::opt_bool(default = FALSE),
    predictions_display_kaplan_meier                   = jaspNg::opt_bool(default = FALSE),
    predictions_display_censoring_events               = jaspNg::opt_bool(default = FALSE),
    predictions_merge_series_across_distributions      = jaspNg::opt_bool(default = FALSE),
    predictions_merge_series_across_subgroups          = jaspNg::opt_bool(default = FALSE),
    predictions_merge_series_across_components         = jaspNg::opt_bool(default = FALSE),
    predictions_merge_tables_across_measures           = jaspNg::opt_bool(default = FALSE),
    predictions_round_time_table_values                = jaspNg::opt_bool(default = TRUE),

    plot_legend   = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "right"),
    plot_theme    = jaspNg::opt_enum(c("jasp", "whiteBackground", "light", "minimal", "apa", "pubr", "detailed"), default = "jasp"),
    color_palette = jaspNg::opt_string(default = "colorblind"),
    plot_width    = jaspNg::opt_int(default = 480L, min = 100L),
    plot_height   = jaspNg::opt_int(default = 320L, min = 100L),

    # Diagnostics: Residual Plots
    residual_plot_residual_vs_time       = jaspNg::opt_bool(default = FALSE),
    residual_plot_residual_vs_predictors = jaspNg::opt_bool(default = FALSE),
    residual_plot_residual_vs_predicted  = jaspNg::opt_bool(default = FALSE),
    residual_plot_residual_histogram     = jaspNg::opt_bool(default = FALSE),
    residual_plot_residual_type          = jaspNg::opt_enum(c("response", "coxSnell"), default = "response"),

    # Diagnostics: Density Plot
    density_plot                                    = jaspNg::opt_bool(default = FALSE),
    density_plot_x_axis_transformation              = jaspNg::opt_enum(c("none", "log"), default = "log", alias = "densityPlotXAxisTransformation"),
    density_plot_observed_data                      = jaspNg::opt_bool(default = TRUE),
    density_plot_observed_data_bin_width_type       = jaspNg::opt_enum(c("sturges", "scott", "doane", "fd", "manual"), default = "fd"),
    density_plot_observed_data_number_of_bins       = jaspNg::opt_int(default = 30L, min = 1L),
    density_plot_confidence_intervals               = jaspNg::opt_bool(default = FALSE),
    density_plot_confidence_intervals_level         = jaspNg::opt_ci(default = 0.95),
    density_plot_merge_plots_across_distributions   = jaspNg::opt_bool(default = FALSE),
    density_plot_stratify_by                        = jaspNg::opt_bool(default = TRUE),
    density_plot_stratify_by_variables              = jaspNg::opt_any(default = list()),
    density_plot_stratify_by_quantiles              = jaspNg::opt_int(default = 3L, min = 1L),
    density_plot_stratify_by_group_unique_levels    = jaspNg::opt_bool(default = TRUE),
    density_plot_stratify_by_group_unique_levels_limit = jaspNg::opt_int(default = 5L, min = 1L),

    # Diagnostics: Probability Plot
    probability_plot                                    = jaspNg::opt_bool(default = FALSE),
    probability_plot_canvas                             = jaspNg::opt_enum(c("weibull", "exponential", "lognormal", "loglogistic"), default = "weibull"),
    probability_plot_empirical_points                   = jaspNg::opt_bool(default = TRUE),
    probability_plot_empirical_points_coordinates       = jaspNg::opt_bool(default = FALSE),
    probability_plot_fitted_curve                       = jaspNg::opt_bool(default = TRUE),
    probability_plot_censoring_events                   = jaspNg::opt_bool(default = FALSE),
    probability_plot_confidence_intervals               = jaspNg::opt_bool(default = TRUE),
    probability_plot_confidence_intervals_level         = jaspNg::opt_ci(default = 0.9),
    probability_plot_grid                               = jaspNg::opt_bool(default = TRUE),
    probability_plot_plotting_position                  = jaspNg::opt_enum(c("median", "benard", "hazen", "mean", "kaplanMeier", "blom"), default = "median"),
    probability_plot_rank_adjustment                    = jaspNg::opt_enum(c("johnson", "kaplanMeier"), default = "johnson"),
    probability_plot_ties                               = jaspNg::opt_enum(c("none", "highest", "lowest", "mean", "sequential"), default = "none"),
    probability_plot_legend                             = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "right"),
    probability_plot_color_palette                      = jaspNg::opt_string(default = "colorblind"),
    probability_plot_theme                              = jaspNg::opt_enum(c("jasp", "detailed", "whiteBackground", "light", "minimal", "apa", "pubr"), default = "jasp"),
    probability_plot_merge_plots_across_distributions   = jaspNg::opt_bool(default = FALSE),
    probability_plot_merge_plots_across_strata          = jaspNg::opt_bool(default = TRUE),
    probability_plot_merge_plots_across_subgroups       = jaspNg::opt_bool(default = FALSE),
    probability_plot_stratify_by                        = jaspNg::opt_bool(default = TRUE),
    probability_plot_stratify_by_variables              = jaspNg::opt_any(default = list()),
    probability_plot_stratify_by_quantiles              = jaspNg::opt_int(default = 3L, min = 1L),
    probability_plot_stratify_by_group_unique_levels    = jaspNg::opt_bool(default = TRUE),
    probability_plot_stratify_by_group_unique_levels_limit = jaspNg::opt_int(default = 5L, min = 1L),

    # Export
    export_column_prefix                               = jaspNg::opt_string(default = ""),
    export_residuals_response                          = jaspNg::opt_bool(default = FALSE),
    export_residuals_cox_snell                         = jaspNg::opt_bool(default = FALSE),
    export_residuals_martingale                        = jaspNg::opt_bool(default = FALSE),
    export_residuals_deviance                          = jaspNg::opt_bool(default = FALSE),
    export_fitted_values_mean_survival_time            = jaspNg::opt_bool(default = FALSE),
    export_fitted_values_median_survival_time          = jaspNg::opt_bool(default = FALSE),
    export_fitted_values_relative_risk                 = jaspNg::opt_bool(default = FALSE),
    export_fitted_values_linear_predictor              = jaspNg::opt_bool(default = FALSE),
    export_mixture_classification_component_probabilities = jaspNg::opt_bool(default = FALSE),
    export_mixture_classification_component_index      = jaspNg::opt_bool(default = FALSE),

    # Output Formatting & Simulation
    output_formatting_always_display_model_information = jaspNg::opt_bool(default = FALSE),
    output_formatting_compare_models_across_distributions = jaspNg::opt_bool(default = TRUE),
    output_formatting_include_full_dataset_in_subgroup_analysis = jaspNg::opt_bool(default = FALSE),
    confidence_interval_bounds                         = jaspNg::opt_enum(c("twoSided", "lower", "upper"), default = "twoSided"),
    confidence_interval_simulation_draws               = jaspNg::opt_int(default = 10000L, min = 10L),
    set_seed                                           = jaspNg::opt_bool(default = FALSE),
    seed                                               = jaspNg::opt_int(default = 1L)
  )
}

#' Options schema for `ParametricSurvivalAnalysis`.
#' @export
ParametricSurvivalAnalysisOptions <- do.call(jaspNg::jasp_options, .sap_common_option_fields())

#' Options schema for `ParametricMixtureSurvivalAnalysis`.
#' @export
ParametricMixtureSurvivalAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    .sap_common_option_fields(),
    list(
      mixture_components                             = jaspNg::opt_enum(c("1", "2", "3", "4", "all", "bestAic", "bestBic"), default = "2"),
      mixture_maximum_components                     = jaspNg::opt_int(default = 4L, min = 1L, max = 4L),
      mixture_mean_and_median                        = jaspNg::opt_bool(default = FALSE),
      mixture_classification                         = jaspNg::opt_bool(default = FALSE),
      mixture_estimation_diagnostics                 = jaspNg::opt_bool(default = FALSE),
      mixture_component_plot                         = jaspNg::opt_bool(default = FALSE),
      mixture_component_plot_type                    = jaspNg::opt_enum(
        c("survival", "failureProbability", "density", "hazard", "cumulativeHazard", "restrictedMeanSurvivalTime"),
        default = "density"
      ),
      mixture_component_plot_x_axis_transformation   = jaspNg::opt_enum(
        c("none", "log"), default = "log", alias = "mixtureComponentPlotXAxisTransformation"
      ),
      mixture_component_plot_y_axis_transformation   = jaspNg::opt_enum(
        c("none", "log"), default = "none", alias = "mixtureComponentPlotYAxisTransformation"
      ),
      mixture_component_plot_stratify_by             = jaspNg::opt_bool(default = TRUE),
      mixture_component_plot_stratify_by_variables   = jaspNg::opt_any(default = list()),
      mixture_component_plot_stratify_by_quantiles   = jaspNg::opt_int(default = 3L, min = 1L),
      mixture_component_plot_stratify_by_group_unique_levels = jaspNg::opt_bool(default = TRUE),
      mixture_component_plot_stratify_by_group_unique_levels_limit = jaspNg::opt_int(default = 5L, min = 1L),
      mixture_component_plot_merge_plots_across_distributions = jaspNg::opt_bool(default = FALSE),
      mixture_component_plot_legend                  = jaspNg::opt_enum(c("bottom", "right", "left", "top", "none"), default = "right"),
      probability_plot_merge_plots_across_components = jaspNg::opt_bool(default = FALSE),
      mixture_constrain_minimum_spread               = jaspNg::opt_bool(default = FALSE),
      mixture_constrain_minimum_spread_type          = jaspNg::opt_enum(c("relative", "absolute"), default = "relative"),
      mixture_minimum_log_time_sd_relative           = jaspNg::opt_number(default = 0.01, min = 0),
      mixture_minimum_log_time_sd                    = jaspNg::opt_number(default = 0.1, min = 0),
      mixture_starting_values_k_means                = jaspNg::opt_bool(default = TRUE, alias = "mixtureStartingValuesKMeans"),
      mixture_starting_values_quantiles              = jaspNg::opt_bool(default = TRUE),
      mixture_start_tails                            = jaspNg::opt_bool(default = TRUE),
      mixture_starting_values_split_of_the_previous_solution = jaspNg::opt_bool(default = TRUE),
      mixture_starting_values_random                 = jaspNg::opt_bool(default = TRUE),
      mixture_starting_values_random_count           = jaspNg::opt_int(default = 10L, min = 1L, max = 50L),
      mixture_start_membership_probabilities         = jaspNg::opt_any(default = "0.95, 0.99"),
      mixture_em_iterations                          = jaspNg::opt_int(default = 10L, min = 1L, max = 1000L),
      output_formatting_compare_models_across_components = jaspNg::opt_bool(default = TRUE)
    )
  )
)

# ---- Option Unwrapping & D11 Alias Remapping --------------------------------

.sap_unwrap_str <- function(x, default = "") {
  v <- jaspNg::jasp_unwrap_scalar(x)
  if (is.null(v) || length(v) == 0L || is.na(v[1L])) return(default)
  as.character(v[1L])
}

.sap_unwrap_vec <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.list(x) && ("value" %in% names(x)) && (length(x) <= 2L)) {
    x <- x$value
  }
  if (is.null(x) || length(x) == 0L) return(character(0))
  v <- as.character(unlist(x, use.names = FALSE))
  v[!is.na(v) & nzchar(v)]
}

.sap_map_var <- function(x, o2s) {
  if (is.null(x) || length(x) == 0L) return("")
  s <- as.character(x[1L])
  if (is.na(s) || !nzchar(s)) return("")
  if (s %in% names(o2s)) unname(o2s[[s]]) else s
}

.sap_map_vars <- function(xs, o2s) {
  v <- .sap_unwrap_vec(xs)
  if (length(v) == 0L) return(character(0))
  vapply(v, .sap_map_var, character(1L), o2s = o2s, USE.NAMES = FALSE)
}

.sap_normalize_model_list <- function(raw_models, o2s, prefix = "") {
  if (is.null(raw_models) || length(raw_models) == 0L) {
    return(.sap_default_model_terms(prefix))
  }
  out <- vector("list", length(raw_models))
  for (i in seq_along(raw_models)) {
    m <- raw_models[[i]]
    comps_raw <- m$components
    if (is.list(comps_raw) && ("value" %in% names(comps_raw))) {
      comps_raw <- comps_raw$value
    }
    comps <- list()
    if (!is.null(comps_raw) && length(comps_raw) > 0L) {
      if (is.character(comps_raw)) {
        comps <- lapply(comps_raw, function(el) .sap_map_vars(el, o2s))
      } else if (is.list(comps_raw)) {
        comps <- lapply(comps_raw, function(el) {
          if (is.list(el) && ("components" %in% names(el))) el <- el$components
          if (is.list(el) && ("value" %in% names(el))) el <- el$value
          .sap_map_vars(el, o2s)
        })
      }
      comps <- Filter(function(el) length(el) > 0L, comps)
    }
    nm <- .sap_unwrap_str(m$name, paste0(prefix, "model", i))
    ttl <- .sap_unwrap_str(m$title, paste("Model", i))
    out[[i]] <- list(components = comps, name = nm, title = ttl)
  }
  out
}

.sap_normalize_modifiers <- function(raw_mods, o2s) {
  if (is.null(raw_mods) || length(raw_mods) == 0L) return(list())
  lapply(raw_mods, function(mod) {
    mkey <- .sap_unwrap_str(mod$model, "")
    preds <- mod$predictors %||% list()
    preds_norm <- lapply(preds, function(row) {
      v <- .sap_unwrap_vec(row$variable)
      v <- if (length(v) > 0L) list(.sap_map_var(v[1L], o2s)) else list("")
      row_out <- row
      row_out$variable <- v
      row_out$predictorTransformation <- .sap_unwrap_str(row$predictorTransformation, "none")
      row_out$predictorTransformationFrom <- .sap_unwrap_str(row$predictorTransformationFrom, "kelvin")
      row_out$predictorTransformationBase <- .sap_unwrap_str(row$predictorTransformationBase, "10")
      row_out$predictorTransformationMultiplier <- .sap_unwrap_str(row$predictorTransformationMultiplier, "1")
      row_out$predictorTransformationExponent <- .sap_unwrap_str(row$predictorTransformationExponent, "2")
      row_out$predictorTransformationRootDegree <- .sap_unwrap_str(row$predictorTransformationRootDegree, "2")
      row_out$predictorTransformationDegree <- as.integer(jaspNg::jasp_unwrap_scalar(row$predictorTransformationDegree %||% 2L))
      row_out$predictorTransformationDegreesOfFreedom <- as.integer(jaspNg::jasp_unwrap_scalar(row$predictorTransformationDegreesOfFreedom %||% 3L))
      row_out$factorContrast <- .sap_unwrap_str(row$factorContrast, "treatment")
      row_out$factorReference <- .sap_unwrap_str(row$factorReference, "")
      row_out$parameterRestriction <- .sap_unwrap_str(row$parameterRestriction, "")
      if (!is.null(row$componentParameterRestrictions)) {
        row_out$componentParameterRestrictions <- lapply(row$componentParameterRestrictions, function(cr) {
          list(
            component            = list(.sap_unwrap_str(cr$component, "1")),
            parameterRestriction = .sap_unwrap_str(cr$parameterRestriction, "")
          )
        })
      }
      row_out
    })
    list(model = mkey, predictors = preds_norm)
  })
}

.sap_normalize_stratify_vars <- function(raw_spec, o2s) {
  if (is.null(raw_spec) || length(raw_spec) == 0L) return(list())
  if (is.character(raw_spec)) raw_spec <- as.list(raw_spec)
  lapply(raw_spec, function(row) {
    if (is.character(row)) {
      return(list(
        variable = if (length(row) > 0L) .sap_map_var(row[1L], o2s) else "",
        stratify = TRUE
      ))
    }
    v <- .sap_unwrap_vec(row$variable)
    list(
      variable = if (length(v) > 0L) .sap_map_var(v[1L], o2s) else "",
      stratify = isTRUE(jaspNg::jasp_unwrap_scalar(row$stratify))
    )
  })
}

.sap_normalize_axis_settings <- function(raw_rows, o2s) {
  if (is.null(raw_rows) || length(raw_rows) == 0L) return(list())
  lapply(raw_rows, function(row) {
    v <- .sap_unwrap_vec(row$variable)
    list(
      variable            = list(if (length(v) > 0L) .sap_map_var(v[1L], o2s) else ""),
      xAxisTransformation = .sap_unwrap_str(row$xAxisTransformation, "none"),
      from                = .sap_unwrap_str(row$from, ""),
      to                  = .sap_unwrap_str(row$to, "")
    )
  })
}

.sap_normalize_restrict_rows <- function(raw_rows) {
  if (is.null(raw_rows) || length(raw_rows) == 0L) return(.sap_default_restriction_rows())
  lapply(raw_rows, function(row) {
    r <- row
    r$restriction <- list(.sap_unwrap_str(row$restriction, ""))
    for (nm in setdiff(names(r), "restriction")) {
      r[[nm]] <- .sap_unwrap_str(r[[nm]], "")
    }
    r
  })
}

.sap_normalize_manual_table <- function(raw_cols) {
  if (is.null(raw_cols) || length(raw_cols) == 0L) return(list())
  # Filter out QML default dummy empty row placeholder if values are missing
  lapply(raw_cols, function(col) {
    vals <- col$values
    if (is.null(vals)) vals <- character(0)
    list(
      name   = .sap_unwrap_str(col$name, ""),
      values = as.list(as.character(unlist(vals, use.names = FALSE)))
    )
  })
}

#' Collect every original dataset column referenced anywhere in `opts`
#' so `primary_ds$select(cols)` performs a minimal Arrow projection.
.sap_collect_required_orig_cols <- function(opts) {
  extract_from_models <- function(ml) {
    if (is.null(ml) || length(ml) == 0L) return(character(0))
    out <- character(0)
    for (m in ml) {
      cs <- m$components
      if (is.list(cs) && ("value" %in% names(cs))) cs <- cs$value
      if (is.character(cs)) {
        out <- c(out, cs)
      } else if (is.list(cs)) {
        for (el in cs) {
          if (is.list(el) && ("components" %in% names(el))) el <- el$components
          if (is.list(el) && ("value" %in% names(el))) el <- el$value
          out <- c(out, as.character(unlist(el, use.names = FALSE)))
        }
      }
    }
    out
  }
  cols <- c(
    opts$time_to_event,
    opts$event_status,
    opts$interval_start,
    opts$interval_end,
    opts$weights,
    opts$factors,
    opts$covariates,
    opts$subgroup,
    opts$predictions_contour_x_axis,
    opts$predictions_contour_y_axis,
    opts$predictions_contour_separate_lines,
    opts$predictions_contour_separate_plots,
    setdiff(opts$predictions_x_axis_variables, opts$predictions_lifetime_time_id),
    setdiff(opts$predictions_separate_lines, opts$predictions_lifetime_time_id),
    setdiff(opts$predictions_separate_plots, opts$predictions_lifetime_time_id),
    extract_from_models(opts$model_terms),
    extract_from_models(opts$model_ancillary_parameter1_model_terms),
    extract_from_models(opts$model_ancillary_parameter2_model_terms),
    extract_from_models(opts$model_ancillary_parameter3_model_terms)
  )
  cols <- unique(as.character(unlist(cols, use.names = FALSE)))
  cols[!is.na(cols) & nzchar(cols)]
}

#' Build the internal normalized camelCase options list with all dataset column
#' references remapped to D11-safe ASCII aliases (`sv1`, `sv2`, ...).
.sap_build_internal_options <- function(opts, analysis_type, alias_map) {
  o2s <- alias_map$orig_to_safe
  time_id <- .sap_unwrap_str(opts$predictions_lifetime_time_id, "Lifetime / Time")
  map_role_vars <- function(xs) {
    v <- .sap_unwrap_vec(xs)
    if (length(v) == 0L) return(character(0))
    vapply(v, function(el) if (identical(el, time_id)) time_id else .sap_map_var(el, o2s), character(1L), USE.NAMES = FALSE)
  }

  factors_safe    <- .sap_map_vars(opts$factors, o2s)
  covariates_safe <- .sap_map_vars(opts$covariates, o2s)
  subgroup_safe   <- .sap_map_vars(opts$subgroup, o2s)

  model_terms <- .sap_normalize_model_list(opts$model_terms, o2s, prefix = "")
  # If user specified covariates/factors programmatically without explicit modelTerms components,
  # preserve Classic default behavior (model1 has empty components = intercept-only unless supplied).

  x_axis_vars <- map_role_vars(opts$predictions_x_axis_variables)
  sep_lines   <- map_role_vars(opts$predictions_separate_lines)
  sep_plots   <- map_role_vars(opts$predictions_separate_plots)

  # Mirror QML ParametricPredictionRoles automatic default when programmatic callers
  # enable variable predictions without specifying xAxisVariables explicitly.
  if (length(x_axis_vars) == 0L && isTRUE(opts$predictions_roles_automatic) &&
      identical(opts$predictions_output_plot_type, "standard")) {
    x_axis_vars <- time_id
    if (length(sep_lines) == 0L && length(sep_plots) == 0L && length(factors_safe) > 0L) {
      model_vars <- unique(unlist(lapply(model_terms, function(m) m$components), use.names = FALSE))
      fac_in_mod <- intersect(model_vars, factors_safe)
      if (length(fac_in_mod) > 0L) sep_lines <- fac_in_mod
    }
  }

  # PercentField safety: QML sends proportion (0.01), guard against > 1 percentage
  min_sd_rel <- if (identical(analysis_type, "mixture")) {
    v <- as.numeric(opts$mixture_minimum_log_time_sd_relative)
    if (is.finite(v) && v > 1) v / 100 else v
  } else 0.01

  out <- list(
    analysisType       = analysis_type,
    censoringType      = opts$censoring_type,
    censoringSummary   = isTRUE(opts$censoring_summary),
    timeToEvent        = .sap_map_var(opts$time_to_event, o2s),
    eventStatus        = .sap_map_var(opts$event_status, o2s),
    eventIndicator     = .sap_unwrap_str(opts$event_indicator, ""),
    intervalStart      = .sap_map_var(opts$interval_start, o2s),
    intervalEnd        = .sap_map_var(opts$interval_end, o2s),
    factors            = factors_safe,
    covariates         = covariates_safe,
    weights            = .sap_map_var(opts$weights, o2s),
    subgroup           = subgroup_safe,

    distribution             = opts$distribution,
    restrictParameters       = isTRUE(opts$restrict_parameters),
    restrictParametersValues = .sap_normalize_restrict_rows(opts$restrict_parameters_values),

    selectedParametricDistributionsExponential              = isTRUE(opts$selected_parametric_distributions_exponential),
    selectedParametricDistributionsGamma                    = isTRUE(opts$selected_parametric_distributions_gamma),
    selectedParametricDistributionsGeneralizedF             = isTRUE(opts$selected_parametric_distributions_generalized_f),
    selectedParametricDistributionsGeneralizedFOriginal     = isTRUE(opts$selected_parametric_distributions_generalized_f_original),
    selectedParametricDistributionsGeneralizedGamma         = isTRUE(opts$selected_parametric_distributions_generalized_gamma),
    selectedParametricDistributionsGeneralizedGammaOriginal = isTRUE(opts$selected_parametric_distributions_generalized_gamma_original),
    selectedParametricDistributionsGompertz                 = isTRUE(opts$selected_parametric_distributions_gompertz),
    selectedParametricDistributionsLogLogistic              = isTRUE(opts$selected_parametric_distributions_log_logistic),
    selectedParametricDistributionsLogNormal                = isTRUE(opts$selected_parametric_distributions_log_normal),
    selectedParametricDistributionsWeibull                  = isTRUE(opts$selected_parametric_distributions_weibull),

    modelTerms                        = model_terms,
    modelAdvancedSpecification        = isTRUE(opts$model_advanced_specification),
    modelAdvancedSpecificationTerms   = .sap_normalize_modifiers(opts$model_advanced_specification_terms, o2s),
    modelAncillaryParameterRegression = isTRUE(opts$model_ancillary_parameter_regression),
    modelAncillaryParameter1ModelTerms = .sap_normalize_model_list(opts$model_ancillary_parameter1_model_terms, o2s, "ancillary1"),
    modelAncillaryParameter1AdvancedSpecification = isTRUE(opts$model_ancillary_parameter1_advanced_specification),
    modelAncillaryParameter1AdvancedSpecificationTerms = .sap_normalize_modifiers(opts$model_ancillary_parameter1_advanced_specification_terms, o2s),
    modelAncillaryParameter2ModelTerms = .sap_normalize_model_list(opts$model_ancillary_parameter2_model_terms, o2s, "ancillary2"),
    modelAncillaryParameter2AdvancedSpecification = isTRUE(opts$model_ancillary_parameter2_advanced_specification),
    modelAncillaryParameter2AdvancedSpecificationTerms = .sap_normalize_modifiers(opts$model_ancillary_parameter2_advanced_specification_terms, o2s),
    modelAncillaryParameter3ModelTerms = .sap_normalize_model_list(opts$model_ancillary_parameter3_model_terms, o2s, "ancillary3"),
    modelAncillaryParameter3AdvancedSpecification = isTRUE(opts$model_ancillary_parameter3_advanced_specification),
    modelAncillaryParameter3AdvancedSpecificationTerms = .sap_normalize_modifiers(opts$model_ancillary_parameter3_advanced_specification_terms, o2s),
    interpretModel = opts$interpret_model,

    modelSummary                       = isTRUE(opts$model_summary),
    modelSummaryAicWeights             = isTRUE(opts$model_summary_aic_weights),
    modelSummaryBicWeights             = isTRUE(opts$model_summary_bic_weights),
    modelSummaryRankModels             = isTRUE(opts$model_summary_rank_models),
    modelSummaryRankModelsBy           = opts$model_summary_rank_models_by,
    sequentialModelComparison          = isTRUE(opts$sequential_model_comparison),
    coefficients                       = isTRUE(opts$coefficients),
    coefficientsConfidenceIntervals    = isTRUE(opts$coefficients_confidence_intervals),
    coefficientsConfidenceIntervalsLevel = as.numeric(opts$coefficients_confidence_intervals_level),
    coefficientsCovarianceMatrix       = isTRUE(opts$coefficients_covariance_matrix),
    fittedModelEquation                = isTRUE(opts$fitted_model_equation),
    fittedModelEquationDecimals        = as.integer(opts$fitted_model_equation_decimals),

    predictionsOutcomeSurvivalTime              = isTRUE(opts$predictions_outcome_survival_time),
    predictionsOutcomeTimeRatio                 = isTRUE(opts$predictions_outcome_time_ratio),
    predictionsOutcomeRelativeSurvivalTime      = isTRUE(opts$predictions_outcome_relative_survival_time),
    predictionsOutcomeSurvivalProbability       = isTRUE(opts$predictions_outcome_survival_probability),
    predictionsOutcomeFailureProbability        = isTRUE(opts$predictions_outcome_failure_probability),
    predictionsOutcomeHazard                    = isTRUE(opts$predictions_outcome_hazard),
    predictionsOutcomeCumulativeHazard          = isTRUE(opts$predictions_outcome_cumulative_hazard),
    predictionsOutcomeRestrictedMeanSurvivalTime = isTRUE(opts$predictions_outcome_restricted_mean_survival_time),
    predictionsPredictFor                       = opts$predictions_predict_for,

    predictionsLifetimeMean                  = isTRUE(opts$predictions_lifetime_mean),
    predictionsLifetimeMedian                = isTRUE(opts$predictions_lifetime_median),
    predictionsLifetimePercentiles           = isTRUE(opts$predictions_lifetime_percentiles),
    predictionsLifetimePercentilesGrid       = opts$predictions_lifetime_percentiles_grid,
    predictionsLifetimePercentilesIntervals  = as.integer(opts$predictions_lifetime_percentiles_intervals),
    predictionsLifetimePercentilesFrom       = .sap_unwrap_str(opts$predictions_lifetime_percentiles_from, ""),
    predictionsLifetimePercentilesStep       = .sap_unwrap_str(opts$predictions_lifetime_percentiles_step, ""),
    predictionsLifetimePercentilesTo         = .sap_unwrap_str(opts$predictions_lifetime_percentiles_to, ""),
    predictionsLifetimePercentilesValues     = .sap_unwrap_str(opts$predictions_lifetime_percentiles_values, "25, 50, 75"),
    predictionsTimeGrid                      = opts$predictions_time_grid,
    predictionsTimeIntervals                 = as.integer(opts$predictions_time_intervals),
    predictionsTimeFrom                      = .sap_unwrap_str(opts$predictions_time_from, ""),
    predictionsTimeStep                      = .sap_unwrap_str(opts$predictions_time_step, ""),
    predictionsTimeTo                        = .sap_unwrap_str(opts$predictions_time_to, ""),
    predictionsTimePercentages               = .sap_unwrap_str(opts$predictions_time_percentages, "25, 50, 75"),
    predictionsTimeValues                    = .sap_unwrap_str(opts$predictions_time_values, ""),

    predictionsOutputPlot          = isTRUE(opts$predictions_output_plot),
    predictionsOutputPlotType      = opts$predictions_output_plot_type,
    predictionsOutputTable         = isTRUE(opts$predictions_output_table),
    predictionsOutputTableFormat   = opts$predictions_output_table_format,
    predictionsOutputExportPredictionsToDataset = isTRUE(opts$predictions_output_export_predictions_to_dataset),
    predictionsOutputExportPredictionsToDatasetColumnPrefix = opts$predictions_output_export_predictions_to_dataset_column_prefix,

    predictionsLifetimeTimeId     = time_id,
    predictionsRolesAutomatic     = isTRUE(opts$predictions_roles_automatic),
    predictionsXAxisVariables     = x_axis_vars,
    predictionsSeparateLines      = sep_lines,
    predictionsSeparatePlots      = sep_plots,
    predictionsContourXAxis       = .sap_map_var(opts$predictions_contour_x_axis, o2s),
    predictionsContourYAxis       = .sap_map_var(opts$predictions_contour_y_axis, o2s),
    predictionsContourSeparateLines = .sap_map_vars(opts$predictions_contour_separate_lines, o2s),
    predictionsContourSeparatePlots = .sap_map_vars(opts$predictions_contour_separate_plots, o2s),
    predictionsManualInput        = .sap_normalize_manual_table(opts$predictions_manual_input),

    predictionsUnassignedReferenceValues = opts$predictions_unassigned_reference_values,
    predictionsUnassignedReferenceValuesCustomValues = .sap_normalize_manual_table(opts$predictions_unassigned_reference_values_custom_values),
    predictionsAssignedCovariateValues = opts$predictions_assigned_covariate_values,
    predictionsAssignedCovariateValuesQuantiles = as.integer(opts$predictions_assigned_covariate_values_quantiles),
    predictionsAssignedCovariateValuesGroupUniqueLevels = isTRUE(opts$predictions_assigned_covariate_values_group_unique_levels),
    predictionsAssignedCovariateValuesGroupUniqueLevelsLimit = as.integer(opts$predictions_assigned_covariate_values_group_unique_levels_limit),
    predictionsAssignedCovariateValuesCustomValues = .sap_normalize_manual_table(opts$predictions_assigned_covariate_values_custom_values),

    predictionsSurvivalTimeYAxisScale = opts$predictions_survival_time_y_axis_scale,
    predictionsProbabilityYAxisScale  = opts$predictions_probability_y_axis_scale,
    predictionsXAxisTransformation    = opts$predictions_x_axis_transformation,
    predictionsCovariateXAxisSettings = .sap_normalize_axis_settings(opts$predictions_covariate_x_axis_settings, o2s),
    predictionsCovariateXAxisSettingsXAxisTransformation = opts$predictions_covariate_x_axis_settings_x_axis_transformation,
    predictionsCovariateXAxisSettingsXAxisFrom           = .sap_unwrap_str(opts$predictions_covariate_x_axis_settings_x_axis_from, ""),
    predictionsCovariateXAxisSettingsXAxisTo             = .sap_unwrap_str(opts$predictions_covariate_x_axis_settings_x_axis_to, ""),
    predictionsCovariateXAxisSettingsYAxisTransformation = opts$predictions_covariate_x_axis_settings_y_axis_transformation,
    predictionsCovariateXAxisSettingsYAxisFrom           = .sap_unwrap_str(opts$predictions_covariate_x_axis_settings_y_axis_from, ""),
    predictionsCovariateXAxisSettingsYAxisTo             = .sap_unwrap_str(opts$predictions_covariate_x_axis_settings_y_axis_to, ""),

    predictionsContoursLevels                        = opts$predictions_contours_levels,
    predictionsContoursLevelsNumber                  = as.integer(opts$predictions_contours_levels_number),
    predictionsContoursCommonAcrossFigures           = isTRUE(opts$predictions_contours_common_across_figures),
    predictionsContoursLevelsSurvivalTime            = .sap_unwrap_str(opts$predictions_contours_levels_survival_time, ""),
    predictionsContoursLevelsRelativeSurvivalTime    = .sap_unwrap_str(opts$predictions_contours_levels_relative_survival_time, ""),
    predictionsContoursLevelsSurvivalProbability     = .sap_unwrap_str(opts$predictions_contours_levels_survival_probability, ""),
    predictionsContoursLevelsFailureProbability      = .sap_unwrap_str(opts$predictions_contours_levels_failure_probability, ""),
    predictionsContoursLevelsHazard                  = .sap_unwrap_str(opts$predictions_contours_levels_hazard, ""),
    predictionsContoursLevelsCumulativeHazard        = .sap_unwrap_str(opts$predictions_contours_levels_cumulative_hazard, ""),
    predictionsContoursLevelsRestrictedMeanSurvivalTime = .sap_unwrap_str(opts$predictions_contours_levels_restricted_mean_survival_time, ""),

    predictionsHeatmapScaleSurvivalTimeTransformation          = opts$predictions_heatmap_scale_survival_time_transformation,
    predictionsHeatmapScaleSurvivalTimeFrom                    = .sap_unwrap_str(opts$predictions_heatmap_scale_survival_time_from, ""),
    predictionsHeatmapScaleSurvivalTimeTo                      = .sap_unwrap_str(opts$predictions_heatmap_scale_survival_time_to, ""),
    predictionsHeatmapScaleRelativeSurvivalTimeTransformation  = opts$predictions_heatmap_scale_relative_survival_time_transformation,
    predictionsHeatmapScaleRelativeSurvivalTimeFrom            = .sap_unwrap_str(opts$predictions_heatmap_scale_relative_survival_time_from, ""),
    predictionsHeatmapScaleRelativeSurvivalTimeTo              = .sap_unwrap_str(opts$predictions_heatmap_scale_relative_survival_time_to, ""),
    predictionsHeatmapScaleSurvivalProbabilityTransformation   = opts$predictions_heatmap_scale_survival_probability_transformation,
    predictionsHeatmapScaleSurvivalProbabilityFrom             = .sap_unwrap_str(opts$predictions_heatmap_scale_survival_probability_from, ""),
    predictionsHeatmapScaleSurvivalProbabilityTo               = .sap_unwrap_str(opts$predictions_heatmap_scale_survival_probability_to, ""),
    predictionsHeatmapScaleFailureProbabilityTransformation    = opts$predictions_heatmap_scale_failure_probability_transformation,
    predictionsHeatmapScaleFailureProbabilityFrom              = .sap_unwrap_str(opts$predictions_heatmap_scale_failure_probability_from, ""),
    predictionsHeatmapScaleFailureProbabilityTo                = .sap_unwrap_str(opts$predictions_heatmap_scale_failure_probability_to, ""),
    predictionsHeatmapScaleHazardTransformation                = opts$predictions_heatmap_scale_hazard_transformation,
    predictionsHeatmapScaleHazardFrom                          = .sap_unwrap_str(opts$predictions_heatmap_scale_hazard_from, ""),
    predictionsHeatmapScaleHazardTo                            = .sap_unwrap_str(opts$predictions_heatmap_scale_hazard_to, ""),
    predictionsHeatmapScaleCumulativeHazardTransformation      = opts$predictions_heatmap_scale_cumulative_hazard_transformation,
    predictionsHeatmapScaleCumulativeHazardFrom                = .sap_unwrap_str(opts$predictions_heatmap_scale_cumulative_hazard_from, ""),
    predictionsHeatmapScaleCumulativeHazardTo                  = .sap_unwrap_str(opts$predictions_heatmap_scale_cumulative_hazard_to, ""),
    predictionsHeatmapScaleRestrictedMeanSurvivalTimeTransformation = opts$predictions_heatmap_scale_restricted_mean_survival_time_transformation,
    predictionsHeatmapScaleRestrictedMeanSurvivalTimeFrom      = .sap_unwrap_str(opts$predictions_heatmap_scale_restricted_mean_survival_time_from, ""),
    predictionsHeatmapScaleRestrictedMeanSurvivalTimeTo        = .sap_unwrap_str(opts$predictions_heatmap_scale_restricted_mean_survival_time_to, ""),

    predictionsPredictorValuesInTable              = as.integer(opts$predictions_predictor_values_in_table),
    predictionsDisplayConfidenceIntervals          = isTRUE(opts$predictions_display_confidence_intervals),
    predictionsDisplayConfidenceIntervalsLevel     = as.numeric(opts$predictions_display_confidence_intervals_level),
    predictionsDisplayPredictionInterval           = isTRUE(opts$predictions_display_prediction_interval),
    predictionsDisplayPredictionIntervalLevel      = as.numeric(opts$predictions_display_prediction_interval_level),
    predictionsDisplayCombinePredictorPlots        = isTRUE(opts$predictions_display_combine_predictor_plots),
    predictionsDisplayConnectXAxisLevels           = isTRUE(opts$predictions_display_connect_x_axis_levels),
    predictionsDisplayObservedData                 = isTRUE(opts$predictions_display_observed_data),
    predictionsDisplayKaplanMeier                  = isTRUE(opts$predictions_display_kaplan_meier),
    predictionsDisplayCensoringEvents              = isTRUE(opts$predictions_display_censoring_events),
    predictionsMergeSeriesAcrossDistributions      = isTRUE(opts$predictions_merge_series_across_distributions),
    predictionsMergeSeriesAcrossSubgroups          = isTRUE(opts$predictions_merge_series_across_subgroups),
    predictionsMergeSeriesAcrossComponents         = isTRUE(opts$predictions_merge_series_across_components),
    predictionsMergeTablesAcrossMeasures           = isTRUE(opts$predictions_merge_tables_across_measures),
    predictionsRoundTimeTableValues                = isTRUE(opts$predictions_round_time_table_values),

    plotLegend   = opts$plot_legend,
    plotTheme    = opts$plot_theme,
    colorPalette = opts$color_palette,
    plotWidth    = as.integer(opts$plot_width),
    plotHeight   = as.integer(opts$plot_height),

    residualPlotResidualVsTime       = isTRUE(opts$residual_plot_residual_vs_time),
    residualPlotResidualVsPredictors = isTRUE(opts$residual_plot_residual_vs_predictors),
    residualPlotResidualVsPredicted  = isTRUE(opts$residual_plot_residual_vs_predicted),
    residualPlotResidualHistogram    = isTRUE(opts$residual_plot_residual_histogram),
    residualPlotResidualType         = opts$residual_plot_residual_type,

    densityPlot                                  = isTRUE(opts$density_plot),
    densityPlotXAxisTransformation               = opts$density_plot_x_axis_transformation,
    densityPlotObservedData                      = isTRUE(opts$density_plot_observed_data),
    densityPlotObservedDataBinWidthType          = opts$density_plot_observed_data_bin_width_type,
    densityPlotObservedDataNumberOfBins          = as.integer(opts$density_plot_observed_data_number_of_bins),
    densityPlotConfidenceIntervals               = isTRUE(opts$density_plot_confidence_intervals),
    densityPlotConfidenceIntervalsLevel          = as.numeric(opts$density_plot_confidence_intervals_level),
    densityPlotMergePlotsAcrossDistributions     = isTRUE(opts$density_plot_merge_plots_across_distributions),
    densityPlotStratifyBy                        = isTRUE(opts$density_plot_stratify_by),
    densityPlotStratifyByVariables               = .sap_normalize_stratify_vars(opts$density_plot_stratify_by_variables, o2s),
    densityPlotStratifyByQuantiles               = as.integer(opts$density_plot_stratify_by_quantiles),
    densityPlotStratifyByGroupUniqueLevels       = isTRUE(opts$density_plot_stratify_by_group_unique_levels),
    densityPlotStratifyByGroupUniqueLevelsLimit  = as.integer(opts$density_plot_stratify_by_group_unique_levels_limit),

    probabilityPlot                                  = isTRUE(opts$probability_plot),
    probabilityPlotCanvas                            = opts$probability_plot_canvas,
    probabilityPlotEmpiricalPoints                   = isTRUE(opts$probability_plot_empirical_points),
    probabilityPlotEmpiricalPointsCoordinates        = isTRUE(opts$probability_plot_empirical_points_coordinates),
    probabilityPlotFittedCurve                       = isTRUE(opts$probability_plot_fitted_curve),
    probabilityPlotCensoringEvents                   = isTRUE(opts$probability_plot_censoring_events),
    probabilityPlotConfidenceIntervals               = isTRUE(opts$probability_plot_confidence_intervals),
    probabilityPlotConfidenceIntervalsLevel          = as.numeric(opts$probability_plot_confidence_intervals_level),
    probabilityPlotGrid                              = isTRUE(opts$probability_plot_grid),
    probabilityPlotPlottingPosition                  = opts$probability_plot_plotting_position,
    probabilityPlotRankAdjustment                    = opts$probability_plot_rank_adjustment,
    probabilityPlotTies                              = opts$probability_plot_ties,
    probabilityPlotLegend                            = opts$probability_plot_legend,
    probabilityPlotColorPalette                      = opts$probability_plot_color_palette,
    probabilityPlotTheme                             = opts$probability_plot_theme,
    probabilityPlotMergePlotsAcrossDistributions     = isTRUE(opts$probability_plot_merge_plots_across_distributions),
    probabilityPlotMergePlotsAcrossStrata            = isTRUE(opts$probability_plot_merge_plots_across_strata),
    probabilityPlotMergePlotsAcrossSubgroups         = isTRUE(opts$probability_plot_merge_plots_across_subgroups),
    probabilityPlotStratifyBy                        = isTRUE(opts$probability_plot_stratify_by),
    probabilityPlotStratifyByVariables               = .sap_normalize_stratify_vars(opts$probability_plot_stratify_by_variables, o2s),
    probabilityPlotStratifyByQuantiles               = as.integer(opts$probability_plot_stratify_by_quantiles),
    probabilityPlotStratifyByGroupUniqueLevels       = isTRUE(opts$probability_plot_stratify_by_group_unique_levels),
    probabilityPlotStratifyByGroupUniqueLevelsLimit  = as.integer(opts$probability_plot_stratify_by_group_unique_levels_limit),

    exportColumnPrefix                               = opts$export_column_prefix,
    exportResidualsResponse                          = isTRUE(opts$export_residuals_response),
    exportResidualsCoxSnell                          = isTRUE(opts$export_residuals_cox_snell),
    exportResidualsMartingale                        = isTRUE(opts$export_residuals_martingale),
    exportResidualsDeviance                          = isTRUE(opts$export_residuals_deviance),
    exportFittedValuesMeanSurvivalTime               = isTRUE(opts$export_fitted_values_mean_survival_time),
    exportFittedValuesMedianSurvivalTime             = isTRUE(opts$export_fitted_values_median_survival_time),
    exportFittedValuesRelativeRisk                   = isTRUE(opts$export_fitted_values_relative_risk),
    exportFittedValuesLinearPredictor                = isTRUE(opts$export_fitted_values_linear_predictor),
    exportMixtureClassificationComponentProbabilities = isTRUE(opts$export_mixture_classification_component_probabilities),
    exportMixtureClassificationComponentIndex        = isTRUE(opts$export_mixture_classification_component_index),

    outputFormattingAlwaysDisplayModelInformation       = isTRUE(opts$output_formatting_always_display_model_information),
    outputFormattingCompareModelsAcrossDistributions    = isTRUE(opts$output_formatting_compare_models_across_distributions),
    outputFormattingIncludeFullDatasetInSubgroupAnalysis = isTRUE(opts$output_formatting_include_full_dataset_in_subgroup_analysis),
    confidenceIntervalBounds                         = opts$confidence_interval_bounds,
    confidenceIntervalSimulationDraws                = as.integer(opts$confidence_interval_simulation_draws),
    setSeed                                          = isTRUE(opts$set_seed),
    seed                                             = as.integer(opts$seed),

    # Mixture-specific options (safe defaults when analysisType == "parametric")
    mixtureComponents       = if (identical(analysis_type, "mixture")) opts$mixture_components else "1",
    mixtureMaximumComponents = if (identical(analysis_type, "mixture")) as.integer(opts$mixture_maximum_components) else 1L,
    mixtureMeanAndMedian    = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_mean_and_median) else FALSE,
    mixtureClassification   = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_classification) else FALSE,
    mixtureEstimationDiagnostics = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_estimation_diagnostics) else FALSE,
    mixtureComponentPlot    = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_component_plot) else FALSE,
    mixtureComponentPlotType = if (identical(analysis_type, "mixture")) opts$mixture_component_plot_type else "density",
    mixtureComponentPlotXAxisTransformation = if (identical(analysis_type, "mixture")) opts$mixture_component_plot_x_axis_transformation else "log",
    mixtureComponentPlotYAxisTransformation = if (identical(analysis_type, "mixture")) opts$mixture_component_plot_y_axis_transformation else "none",
    mixtureComponentPlotStratifyBy = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_component_plot_stratify_by) else TRUE,
    mixtureComponentPlotStratifyByVariables = if (identical(analysis_type, "mixture")) .sap_normalize_stratify_vars(opts$mixture_component_plot_stratify_by_variables, o2s) else list(),
    mixtureComponentPlotStratifyByQuantiles = if (identical(analysis_type, "mixture")) as.integer(opts$mixture_component_plot_stratify_by_quantiles) else 3L,
    mixtureComponentPlotStratifyByGroupUniqueLevels = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_component_plot_stratify_by_group_unique_levels) else TRUE,
    mixtureComponentPlotStratifyByGroupUniqueLevelsLimit = if (identical(analysis_type, "mixture")) as.integer(opts$mixture_component_plot_stratify_by_group_unique_levels_limit) else 5L,
    mixtureComponentPlotMergePlotsAcrossDistributions = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_component_plot_merge_plots_across_distributions) else FALSE,
    mixtureComponentPlotLegend = if (identical(analysis_type, "mixture")) opts$mixture_component_plot_legend else "right",
    probabilityPlotMergePlotsAcrossComponents = if (identical(analysis_type, "mixture")) isTRUE(opts$probability_plot_merge_plots_across_components) else FALSE,
    mixtureConstrainMinimumSpread = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_constrain_minimum_spread) else FALSE,
    mixtureConstrainMinimumSpreadType = if (identical(analysis_type, "mixture")) opts$mixture_constrain_minimum_spread_type else "relative",
    mixtureMinimumLogTimeSdRelative = min_sd_rel,
    mixtureMinimumLogTimeSd = if (identical(analysis_type, "mixture")) as.numeric(opts$mixture_minimum_log_time_sd) else 0.1,
    mixtureStartingValuesKMeans = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_starting_values_k_means) else TRUE,
    mixtureStartingValuesQuantiles = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_starting_values_quantiles) else TRUE,
    mixtureStartTails = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_start_tails) else TRUE,
    mixtureStartingValuesSplitOfThePreviousSolution = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_starting_values_split_of_the_previous_solution) else TRUE,
    mixtureStartingValuesRandom = if (identical(analysis_type, "mixture")) isTRUE(opts$mixture_starting_values_random) else TRUE,
    mixtureStartingValuesRandomCount = if (identical(analysis_type, "mixture")) as.integer(opts$mixture_starting_values_random_count) else 10L,
    mixtureStartMembershipProbabilities = if (identical(analysis_type, "mixture")) .sap_unwrap_str(opts$mixture_start_membership_probabilities, "0.95, 0.99") else "0.95, 0.99",
    mixtureEmIterations = if (identical(analysis_type, "mixture")) as.integer(opts$mixture_em_iterations) else 10L,
    outputFormattingCompareModelsAcrossComponents = if (identical(analysis_type, "mixture")) isTRUE(opts$output_formatting_compare_models_across_components) else TRUE,

    # Metadata for D11-safe decoding across the entire pipeline
    safeToDisplay = alias_map$safe_to_display,
    origToSafe    = alias_map$orig_to_safe,
    safeToOrig    = alias_map$safe_to_orig
  )

  out
}

#' Decode a safe alias or vector of safe aliases to clean human-readable display labels.
.sap_decode_name <- function(x, safe_to_display = list()) {
  if (is.null(x) || length(x) == 0L) return(character(0))
  vapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    if (s %in% names(safe_to_display)) return(unname(safe_to_display[[s]]))
    .surv_replace_aliases_in_text(s, safe_to_display)
  }, character(1L), USE.NAMES = FALSE)
}

#' Check whether the core survival outcome inputs are assigned.
.sap_ready <- function(options) {
  switch(
    options[["censoringType"]],
    "counting" = nzchar(options[["eventStatus"]]) && nzchar(options[["intervalStart"]]) && nzchar(options[["intervalEnd"]]),
    "interval" = nzchar(options[["intervalStart"]]) && nzchar(options[["intervalEnd"]]),
    "right"    = nzchar(options[["eventStatus"]]) && nzchar(options[["timeToEvent"]]),
    "left"     = nzchar(options[["eventStatus"]]) && nzchar(options[["timeToEvent"]]),
    FALSE
  )
}

#' Project and prepare primary dataset into D11-safe fitting + original cohorts,
#' preserving exact `jaspNg::jasp_factor_levels()` order and `base_row_ids()`.
.sap_prepare_primary_data <- function(primary_ds, options, alias_map) {
  o2s <- alias_map$orig_to_safe
  s2d <- alias_map$safe_to_display

  orig_cols <- intersect(alias_map$cols, primary_ds$columns)
  sub <- primary_ds$select(orig_cols)
  raw_df <- sub$to_data_frame(include_row_id = TRUE)
  base_rids <- if ("__row_id" %in% names(raw_df)) {
    as.integer(raw_df[["__row_id"]])
  } else {
    seq_len(nrow(raw_df)) - 1L
  }

  # Build aliased full dataset (preserving original rows for missing-outcome prediction & exports)
  full_df <- data.frame(row.names = as.character(seq_len(nrow(raw_df))))
  censoring <- options[["censoringType"]]

  time_vars <- switch(
    censoring,
    "counting" = c(options[["intervalStart"]], options[["intervalEnd"]]),
    "interval" = c(options[["intervalStart"]], options[["intervalEnd"]]),
    c(options[["timeToEvent"]])
  )
  time_vars <- time_vars[nzchar(time_vars)]
  ev_var <- if (!identical(censoring, "interval") && nzchar(options[["eventStatus"]])) options[["eventStatus"]] else NULL
  wt_var <- if (nzchar(options[["weights"]])) options[["weights"]] else NULL
  fac_vars <- unique(c(options[["factors"]], options[["subgroup"]]))
  fac_vars <- fac_vars[nzchar(fac_vars)]
  cov_vars <- unique(options[["covariates"]])
  cov_vars <- cov_vars[nzchar(cov_vars)]

  for (oc in orig_cols) {
    sc <- unname(o2s[[oc]])
    lbl <- unname(s2d[[sc]])
    col_raw <- raw_df[[oc]]
    if (sc %in% time_vars) {
      full_df[[sc]] <- jaspNg::jasp_coerce_numeric(col_raw, label = lbl, allow_ordinal_labels = TRUE,
                                                   allow_na = TRUE, allow_inf = identical(censoring, "interval"))
    } else if (!is.null(wt_var) && identical(sc, wt_var)) {
      full_df[[sc]] <- jaspNg::jasp_coerce_numeric(col_raw, label = lbl, allow_ordinal_labels = TRUE,
                                                   allow_na = TRUE, allow_inf = FALSE)
    } else if (!is.null(ev_var) && identical(sc, ev_var)) {
      full_df[[sc]] <- col_raw
    } else if (sc %in% fac_vars) {
      full_df[[sc]] <- jaspNg::jasp_to_factor(col_raw)
    } else if (sc %in% cov_vars) {
      full_df[[sc]] <- jaspNg::jasp_coerce_numeric(col_raw, label = lbl, allow_ordinal_labels = TRUE,
                                                   allow_na = TRUE, allow_inf = TRUE)
    } else {
      full_df[[sc]] <- col_raw
    }
  }
  attr(full_df, "baseRowIds") <- base_rids

  # Filter fitting cohort
  predictors <- .sap_options_variables(options)
  cov_used <- intersect(predictors, cov_vars)
  sub_vars <- options[["subgroup"]]
  sub_vars <- sub_vars[nzchar(sub_vars)]
  val_vars <- unique(c(ev_var, time_vars, wt_var, sub_vars, predictors))
  val_vars <- val_vars[nzchar(val_vars) & (val_vars %in% names(full_df))]

  n_orig <- nrow(full_df)
  export_rnames <- rownames(full_df)

  if (identical(censoring, "interval")) {
    t1 <- full_df[[options[["intervalStart"]]]]
    t2 <- full_df[[options[["intervalEnd"]]]]
    if (any(t1 == Inf, na.rm = TRUE) || any(t2 == -Inf, na.rm = TRUE)) {
      jaspNg::jasp_validation_error(
        "An open interval may use negative infinity for its start or positive infinity for its end, but not the reverse."
      )
    }
    other_vars <- setdiff(val_vars, time_vars)
    keep_other <- if (length(other_vars) > 0L) stats::complete.cases(full_df[other_vars]) else rep(TRUE, n_orig)
    keep <- keep_other & (is.finite(t1) | is.finite(t2))
    fit_df <- full_df[keep, , drop = FALSE]
    fit_df <- droplevels(fit_df)
    fit_df[[options[["intervalStart"]]]][is.nan(fit_df[[options[["intervalStart"]]]]) | is.infinite(fit_df[[options[["intervalStart"]]]])] <- NA_real_
    fit_df[[options[["intervalEnd"]]]][is.nan(fit_df[[options[["intervalEnd"]]]]) | is.infinite(fit_df[[options[["intervalEnd"]]]])] <- NA_real_
  } else {
    keep <- if (length(val_vars) > 0L) stats::complete.cases(full_df[val_vars]) else rep(TRUE, n_orig)
    fit_df <- full_df[keep, , drop = FALSE]
    fit_df <- droplevels(fit_df)
    if (!is.null(ev_var) && nrow(fit_df) > 0L) {
      ev_raw <- fit_df[[ev_var]]
      ev_ind <- options[["eventIndicator"]]
      # Resolve default event indicator on full column levels when omitted
      if (!nzchar(trimws(ev_ind))) {
        lvls_full <- jaspNg::jasp_factor_levels(full_df[[ev_var]], observed_only = TRUE)
        if (length(lvls_full) >= 2L) ev_ind <- lvls_full[2L]
        else if (length(lvls_full) == 1L) ev_ind <- lvls_full[1L]
      }
      fit_df[[ev_var]] <- .surv_recode_event_status(ev_raw, indicator = ev_ind, allow_ordinal_labels = TRUE)
    }
  }

  if (nrow(fit_df) == 0L) {
    jaspNg::jasp_validation_error("No observations remain after excluding missing values.")
  }

  # Validate survival times and weights (weights MUST be double for flexsurv!)
  for (tv in time_vars) {
    vals <- fit_df[[tv]]
    lbl <- .sap_decode_name(tv, s2d)
    if (any(!is.na(vals) & !is.finite(vals))) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' must not contain infinite values.", lbl))
    }
    if (any(!is.na(vals) & vals < 0)) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' must not contain negative values.", lbl))
    }
  }
  if (!is.null(wt_var)) {
    w_int <- .surv_check_frequency_weights(fit_df[[wt_var]], label = .sap_decode_name(wt_var, s2d))
    # Store as numeric double (critical for flexsurv & weighted QR/moments!)
    fit_df[[wt_var]] <- as.double(w_int)
  }

  if (identical(censoring, "counting")) {
    if (any(fit_df[[options[["intervalStart"]]]] >= fit_df[[options[["intervalEnd"]]]])) {
      jaspNg::jasp_validation_error("The end time must be larger than the start time.")
    }
  } else if (identical(censoring, "interval")) {
    if (any(fit_df[[options[["intervalStart"]]]] > fit_df[[options[["intervalEnd"]]]], na.rm = TRUE)) {
      jaspNg::jasp_validation_error("The interval end must be greater than or equal to the interval start.")
    }
  }

  # Validate covariates used in models
  for (cv in cov_used) {
    vals <- fit_df[[cv]]
    lbl <- .sap_decode_name(cv, s2d)
    if (any(!is.finite(vals))) {
      jaspNg::jasp_validation_error(sprintf("Covariate '%s' must not contain infinite values.", lbl))
    }
    if (length(vals) < 2L) {
      jaspNg::jasp_validation_error(sprintf("Covariate '%s' requires at least 2 observations.", lbl))
    }
    if (stats::sd(vals) == 0) {
      jaspNg::jasp_validation_error(sprintf("Covariate '%s' has zero variance.", lbl))
    }
  }

  if (length(sub_vars) > 0L && nrow(fit_df) < 2L) {
    jaspNg::jasp_validation_error("At least 2 observations are required for subgroup analysis.")
  }

  # Preserve exact factor level ordering after droplevels()
  for (fv in intersect(fac_vars, names(fit_df))) {
    fit_df[[fv]] <- jaspNg::jasp_to_factor(fit_df[[fv]])
  }

  attr(fit_df, "missingObservations") <- as.integer(n_orig - nrow(fit_df))
  attr(fit_df, "exportRowNames")      <- export_rnames
  attr(fit_df, "baseRowIds")          <- base_rids[match(rownames(fit_df), export_rnames)]

  list(fitting = fit_df, original = full_df, base_row_ids = base_rids)
}

#' Project a secondary `predictionData` dataset slot (`predictionsPredictFor == "csv"`)
#' onto the exact safe alias names required by the fitted model(s), matching by
#' display name or exact token name with ZERO host disk I/O.
.sap_prepare_secondary_dataset <- function(pred_ds, required_safe, alias_map) {
  if (is.null(pred_ds)) {
    stop("Provide a secondary dataset in the 'predictionData' input slot for secondary-dataset predictions.", call. = FALSE)
  }
  s2d <- alias_map$safe_to_display
  s2o <- alias_map$safe_to_orig

  pred_cols <- pred_ds$columns
  pred_disp <- vapply(pred_cols, function(col) {
    dn <- tryCatch(pred_ds$display_name(col), error = function(e) NULL)
    if (is.character(dn) && length(dn) == 1L && nzchar(dn)) dn else jaspNg::jasp_decode(col)
  }, character(1L), USE.NAMES = FALSE)

  if (anyDuplicated(pred_disp)) {
    stop("The secondary prediction dataset contains duplicate column names.", call. = FALSE)
  }

  matched_pred_cols <- character(length(required_safe))
  missing_labels <- character(0)
  for (i in seq_along(required_safe)) {
    sc <- required_safe[i]
    lbl <- unname(s2d[[sc]])
    orig <- unname(s2o[[sc]])
    idx <- match(lbl, pred_disp)
    if (is.na(idx)) idx <- match(orig, pred_cols)
    if (is.na(idx)) {
      missing_labels <- c(missing_labels, lbl)
    } else {
      matched_pred_cols[i] <- pred_cols[idx]
    }
  }
  if (length(missing_labels) > 0L) {
    stop(sprintf(
      "The secondary prediction dataset is missing these columns: %s.",
      paste(missing_labels, collapse = ", ")
    ), call. = FALSE)
  }

  if (length(required_safe) == 0L) {
    # Still read row count
    any_col <- pred_cols[1L]
    n_rows <- if (!is.na(any_col)) nrow(pred_ds$select(any_col)$to_data_frame()) else 0L
    return(data.frame(row.names = seq_len(n_rows)))
  }

  sub <- pred_ds$select(unique(matched_pred_cols))
  df_raw <- sub$to_data_frame()
  out <- data.frame(row.names = seq_len(nrow(df_raw)))
  for (i in seq_along(required_safe)) {
    vals <- df_raw[[matched_pred_cols[i]]]
    out[[required_safe[i]]] <- as.character(vals)
  }
  out
}
