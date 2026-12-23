test_that("missingness distinguishes zero from explicit field sentinels", {
  a <- data.frame(bp=c(0,60,NA,999),x=factor(c(" ","",NA,"0")))
  b <- data.frame(bp=c(0,90),x=c("yes",NA))
  z <- assess_missingness(a,b,missing_values=list(bp=999))
  expect_equal(z$missing,c(2,3))
  expect_equal(z$reference_missing,c(0,1))
  expect_equal(z$difference_pp,c(50,25))
  expect_equal(assess_missingness(a,blank_missing=FALSE)$missing,c(1,1))
  expect_equal(a$bp[4],999)
  expect_error(assess_missingness(a,b,variables="bad"),"selected")
  expect_error(assess_missingness(a,missing_values=list(z=999)),"named")
})

test_that("categorical comparisons use both top lists and adjust across all codes", {
  a <- c(rep(c("a","b","c"),c(20,20,40)),NA)
  b <- rep(c("a","b","c"),c(40,10,30))
  x <- compare_categories(a,b,top=1)
  expect_setequal(x$common$code,c("a","c"))
  expect_equal(x$denominators$missing,c(1,0))
  expect_equal(x$all$difference_pp[1],25)
  expect_equal(x$all$ratio[1],2)
  expect_equal(x$all$p_holm,p.adjust(x$all$p,"holm"))
  expect_equal(x$global$p.value,chisq.test(x$table)$p.value)
  expect_equal(x$all$lower95_pp[1],10.01755,tolerance=1e-5)
  expect_equal(x$all$upper95_pp[1],38.47899,tolerance=1e-5)
  y <- compare_categories(b,a)
  expect_equal(x$all$lower95_pp,-y$all$upper95_pp)
  expect_null(compare_categories(1,1)$global)
  expect_error(compare_categories(NA,1),"recorded")
})

test_that("binary and sparse categorical tables use appropriate tests", {
  x <- compare_categories(c(1,1,1),c(1,1,2))
  expect_equal(x$global$p.value, fisher.test(x$table)$p.value)
  expect_equal(x$all$p_holm,x$all$p)
  expect_true(is.na(x$all$ratio[x$all$code=="2"]))
  set.seed(40)
  original <- .Random.seed
  y <- compare_categories(1:3,2:4,B=39)
  expect_match(y$global$method,"simulated")
  expect_identical(.Random.seed,original)
  expect_null(compare_categories(1:3,2:4,inference=FALSE)$global)
})

test_that("PDX contributions sum to the low-risk gap including missing codes", {
  z <- compare_categories(c(NA,2,1,4),c(1,1,3),inference=FALSE,
             ref_risk=c(.03,.05,.01,NA),cmp_risk=c(.04,.1,.3),cutoff=.05)$low_risk
  expect_equal(z$overall$difference_pp,sum(z$by_code$contribution_pp))
  expect_equal(z$overall$reference_n,3)
  expect_true("<missing code>" %in% z$by_code$code)
  expect_error(compare_categories(1,2,cutoff=.3),"aligned")
})

test_that("continuous CDF comparison handles ties, NA and equal distributions", {
  x <- compare_distributions(c(1,1,2,4,NA),c(2,2,3,4),B=99)
  expect_equal(x$D,.5)
  expect_equal(x$at,1)
  expect_equal(x$difference_pp,-50)
  expect_equal(x$cdf$reference,c(.5,.75,.75,1))
  expect_equal(unname(x$missing),c(1,0))
  expect_equal(x$quantiles$difference[4],1)
  expect_true(x$p_value>=.01 && x$p_value<=1)
  expect_equal(compare_distributions(c(3,3),rep(3,10),B=19)$p_value,1)
  expect_error(compare_distributions(Inf,1),"finite")
  expect_true(is.na(compare_distributions(1,2)$p_value))
})

test_that("type 1 deciles keep identical risks together and include both tails", {
  p <- (1:100)/1000
  eq <- compare_risk_bands(p,p,B=19,low_percentile=20)
  expect_equal(eq$global_p,1)
  expect_equal(eq$lower$p_two_sided,1)
  expect_equal(eq$lower$upper_inclusive,.02)
  expect_true(all(eq$bands$reference_n==10))
  expect_true(all(eq$bands$representation_ratio==1))
  q <- c(0,.01,.01,.02,.03,.04,.05,1)
  b <- suppressMessages(compare_risk_bands(c(rep(.01,35),p[36:100],NA),q,
                                           B=39,low_percentile=20))
  expect_equal(b$lower$reference_pct,35)
  expect_equal(b$lower$comparison_pct,37.5)
  expect_equal(sum(b$bands$reference_n),100)
  expect_equal(sum(b$bands$comparison_n),8)
  expect_equal(b$bands$comparison_n[1],3)
  expect_equal(tail(b$bands$comparison_n,1),1)
  expect_true(all(b$bands$p_max_gap >= 1/40))
  expect_equal(b$pearson,unname(suppressWarnings(chisq.test(
    rbind(b$bands$comparison_n,b$bands$reference_n),correct=FALSE)$statistic)))
  expect_error(compare_risk_bands(c(.1,1.1),p),"probabilities")
  expect_error(compare_risk_bands(p,p,low_percentile=0),"percentile")
})

test_that("permutation cutpoints change with the reference sample", {
  # Of six possible allocations, only assigning both zeros to the reference
  # leads to a nonzero statistic. If both ones are in the reference the two
  # samples are both entirely below or at the first threshold.
  z <- suppressMessages(compare_risk_bands(c(0,0),c(1,1),B=2999,low_percentile=20))
  expect_lt(abs(z$global_p-1/6),.04)
  expect_equal(z$global_p,z$lower$p_two_sided)
})
