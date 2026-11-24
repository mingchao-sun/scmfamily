# jamovi analysis class; the estimation engine lives in common.R.
enetClass <- R6::R6Class(
    "enetClass",
    inherit = enetBase,
    private = list(
        .init = function() fam_init(self, "enet"),
        .run = function() fam_run(self, "enet", function() private$.checkpoint(flush = FALSE)),
        .plotPaths = function(image, ...) { scm_tr_set(self); fam_draw_paths(image$state) },
        .plotGaps = function(image, ...) { scm_tr_set(self); fam_draw_gaps(image$state) }
    )
)
