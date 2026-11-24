# jamovi analysis class; the estimation engine lives in common.R.
# Renderers are written out here (not referenced at load time) because R
# sources files alphabetically and common.R loads after this file.
penscClass <- R6::R6Class(
    "penscClass",
    inherit = penscBase,
    private = list(
        .init = function() fam_init(self, "penalized"),
        .run = function() fam_run(self, "penalized", function() private$.checkpoint(flush = FALSE)),
        .plotPaths = function(image, ...) { scm_tr_set(self); fam_draw_paths(image$state) },
        .plotGaps = function(image, ...) { scm_tr_set(self); fam_draw_gaps(image$state) }
    )
)
