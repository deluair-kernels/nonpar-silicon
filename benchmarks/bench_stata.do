args file x y command key
set more off
quietly import delimited using "`file'", varnames(1) asdouble clear
timer clear
timer on 1
quietly `command' `x' `y'
timer off 1
scalar answer = r(`key')
quietly timer list 1
display "MEASURE " %24.17g answer " " %18.12g r(t1) " " _N
exit, clear
