# The module's checks are plain scripts that stop() on failure. Each is run here from the package root
# so that CI runners and devtools::test() pick them up. They need the packages listed in DESCRIPTION;
# test_reference.R also needs the reference packages (synthdid, augsynth, gsynth, ...) and is skipped without them.
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
run_script <- function(f) {
    old <- setwd(root)
    on.exit(setwd(old))
    source(file.path("tests", f), local = new.env())
}

test_that("every analysis runs headless (smoke test)", {
    skip_on_cran()
    expect_error(run_script("smoke.R"), NA)
})

test_that("estimators and Compare Estimators agree with the engine calls", {
    skip_on_cran()
    expect_error(run_script("test_methods.R"), NA)
})

test_that("elastic-net and Bayesian engines pass their checks", {
    skip_on_cran()
    expect_error(run_script("test_enet_bscm.R"), NA)
})

test_that("results match the reference packages", {
    skip_on_cran()
    skip_if_not_installed("synthdid")
    skip_if_not_installed("augsynth")
    expect_error(run_script("test_reference.R"), NA)
})
