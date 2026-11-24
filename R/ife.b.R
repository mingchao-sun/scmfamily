# jamovi analysis class; the estimation engine lives in common.R.
ifeClass <- R6::R6Class(
    "ifeClass",
    inherit = ifeBase,
    private = list(
        .init = function() fam_init(self, "ife"),
        .run = function() fam_run(self, "ife", function() private$.checkpoint(flush = FALSE)),
        .plotPaths = function(image, ...) { scm_tr_set(self); fam_draw_paths(image$state) },
        .plotGaps = function(image, ...) { scm_tr_set(self); fam_draw_gaps(image$state) }
    )
)
