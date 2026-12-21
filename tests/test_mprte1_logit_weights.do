* Regression test for the MPRTE1 weights with a logit first stage.
* Run from the repository root: do tests/test_mprte1_logit_weights.do
*
* For a shift of the index Z*gamma, the MPRTE1 weight at u is proportional
* to f_P(u) * f_V(F_V^-1(u)). With a logit first stage
* f_V(F_V^-1(u)) = u*(1-u), so the weights must equal the MPRTE2 weights
* (the density of P) times u*(1-u), up to a constant, and sum to one.

clear all
adopath ++ "`c(pwd)'"
set seed 12345
set obs 5000
gen x = rnormal()
gen z = rnormal()
gen v = rlogistic()
gen d = (0.3 + 0.5*x + z > v)
gen y = 1 + x + d*(1 + 0.5*v) + rnormal()

foreach link in logit probit {
	qui mtefe y x (d = z), link(`link') polynomial(2)
	mat W1 = e(weightsmprte1)
	mat W2 = e(weightsmprte2)
	mat S = e(support)
	if "`link'"=="logit" mata: fv = st_matrix("S"):*(1:-st_matrix("S"))
	else mata: fv = normalden(invnormal(st_matrix("S")))
	mata: W1 = st_matrix("W1"); W2 = st_matrix("W2"); keep = selectindex(W2:>0)
	mata: r = W1[keep] :/ (W2[keep] :* fv[keep])
	mata: st_numscalar("spread", max(r) - min(r))
	mata: st_numscalar("total", sum(W1))
	di as text "`link': sum of MPRTE1 weights = " as result %9.6f total ///
		as text ", spread of ratio = " as result %9.2e spread
	assert spread < 1e-10
	assert abs(total - 1) < 0.01
}
di as result "MPRTE1 weight tests passed"
