# Module descriptor for `jaspSurvivalNg` (auto-discovered by `RNgRunner/runner_ng.R`).
# Registers all 5 survival analyses: NonParametricSurvivalAnalysis,
# SemiParametricSurvivalAnalysis, ParametricSurvivalAnalysis,
# ParametricMixtureSurvivalAnalysis, and RecurrentEventAnalysis.

#' Module descriptor for `jaspSurvivalNg`.
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspSurvivalNg",
  version  = "0.1.0",
  analyses = list(
    NonParametricSurvivalAnalysis     = NonParametricSurvivalAnalysis,
    SemiParametricSurvivalAnalysis    = SemiParametricSurvivalAnalysis,
    ParametricSurvivalAnalysis        = ParametricSurvivalAnalysis,
    ParametricMixtureSurvivalAnalysis = ParametricMixtureSurvivalAnalysis,
    RecurrentEventAnalysis            = RecurrentEventAnalysis
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
