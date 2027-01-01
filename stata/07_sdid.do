* Synthetic difference-in-differences, synthetic control and difference-in-differences
* (Arkhangelsky et al. 2021). Reference command: sdid.
version 16
include scm_mata.do

foreach m in sdid sc did {
    load_p99
    quietly sdid cigsale id year treated, vce(noinference) method(`m')
    mata: post("`m'", "att", st_numscalar("e(ATT)"))
}
