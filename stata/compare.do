* Merges Stata's numbers with the module's (module_results.csv).
version 16
import delimited "results/stata_results.csv", clear varnames(1) case(preserve)
* the synth version of demeaned SC is compared with the module's demeaned ATT
replace quantity = "att_synth" if analysis == "demeaned_synth"
replace analysis = "demeaned" if analysis == "demeaned_synth"
rename value stata
tempfile s
quietly save `s'
import delimited "module_results.csv", clear varnames(1)
rename value module
expand 2 if analysis == "demeaned" & quantity == "att", gen(copy)
replace quantity = "att_synth" if copy
drop copy
* two Stata solutions of the fixed-V classic problem, both set against the module's one
expand 2 if analysis == "scm_fixedv", gen(copy)
replace analysis = "scm_fixedv_mata" if copy
drop copy
quietly merge 1:1 analysis quantity using `s'
gen double absdiff = abs(module - stata)

* donor weights: synth drops nothing, so a unit missing on one side has weight zero there
gen byte isw = substr(quantity, 1, 2) == "w:"
replace absdiff = abs(cond(missing(module), 0, module) - cond(missing(stata), 0, stata)) if isw
sort analysis quantity
export delimited "results/comparison.csv", replace

display _n "Estimates"
list analysis quantity module stata absdiff if !isw, noobs sepby(analysis) abbreviate(20)
display _n "Donor weights: largest absolute difference by analysis"
preserve
keep if isw
collapse (max) max_absdiff = absdiff (count) donors = absdiff, by(analysis)
list, noobs abbreviate(20)
restore
