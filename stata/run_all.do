* Run from this folder:  cd ".../scmfamily/stata"  then  do run_all.do
* Writes results/stata_results.csv and results/comparison.csv, and logs everything to results/reproduction.log.
version 16
clear all
set more off
capture log close _all
capture mkdir results
log using results/reproduction.log, replace text name(all)

file open fh using results/stata_results.csv, write replace
file write fh "analysis,quantity,value" _n
file close fh

foreach f in 01_classic_scm 02_penalized_demeaned 03_ascm_ridge 04_elastic_net 05_ife 06_mc 07_sdid 08_staggered {
    display _n as text "==== `f'.do ===="
    do `f'.do
}
do compare.do
log close all
