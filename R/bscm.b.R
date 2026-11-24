# jamovi analysis class; the estimation engine lives in common.R.
bscmClass <- R6::R6Class(
    "bscmClass",
    inherit = bscmBase,
    private = list(
        .init = function() fam_init(self, "bscm"),
        .run = function() fam_run(self, "bscm", function() private$.checkpoint(flush = FALSE)),
        .plotPaths = function(image, ...) { scm_tr_set(self); fam_draw_paths(image$state) },
        .plotGaps = function(image, ...) { scm_tr_set(self); fam_draw_gaps(image$state) }
    )
)
