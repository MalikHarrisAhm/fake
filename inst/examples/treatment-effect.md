SimulateTreatmentEffect(): a first look
================

Three runs of the new treatment simulator, built on Fernando’s treatment
script and keeping its argument names.

## 1. A randomised trial: both potential outcomes for everyone

``` r
sim <- withr::with_seed(1, SimulateTreatmentEffect(n = 1000, pk = 10, treat_beta = 1.5, nu_cate = 0.3))
round(sim$truth, 3)                                          # true ATE, ATT, ATC
```

    #>   ate   att   atc  late 
    #> 1.523 1.516 1.531    NA

``` r
mean(sim$ydata[sim$t == 1]) - mean(sim$ydata[sim$t == 0])    # randomised, so close to the ATE
```

    #> [1] 1.54955

``` r
all.equal(sim$y1 - sim$y0, sim$tau)                          # each person's effect is known exactly
```

    #> [1] TRUE

## 2. Confounding, with overlap and the share treated as targets

``` r
set.seed(2)
s <- SimulateTreatmentEffect(n = 2000, pk = 10, nu_conf = 1, ev_t = 0.8, treat_p = 0.3, beta_sign = 1, gamma_sign = 1)
round(c(auc = ExpectedConcordance(s$propensity), mean_propensity = mean(s$propensity)), 3)
```

    #>             auc mean_propensity 
    #>             0.8             0.3

``` r
round(c(truth = unname(s$truth["ate"]),
        naive = mean(s$ydata[s$t == 1]) - mean(s$ydata[s$t == 0]),
        regression = unname(coef(lm(s$ydata ~ s$t + s$xdata))[2])), 3)
```

    #>      truth      naive regression 
    #>      1.000      2.465      0.967

## 3. An unmeasured confounder and an instrument

``` r
set.seed(1)
iv <- SimulateTreatmentEffect(n = 4000, pk = 10, u_strength = 1, z_strength = 2)
wald <- with(iv, (mean(ydata[zdata == 1]) - mean(ydata[zdata == 0])) / (mean(t[zdata == 1]) - mean(t[zdata == 0])))
round(c(late = unname(iv$truth["late"]), wald = wald,
        naive = mean(iv$ydata[iv$t == 1]) - mean(iv$ydata[iv$t == 0]),
        share_compliers = mean(iv$t1 > iv$t0)), 3)
```

    #>            late            wald           naive share_compliers 
    #>           1.000           1.048           1.751           0.394

``` r
all(iv$t1 >= iv$t0)                                          # no defiers
```

    #> [1] TRUE
