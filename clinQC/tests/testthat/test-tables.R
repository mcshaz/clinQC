test_that("Fisher tests compare missing versus recorded, retaining planned family size", {
  a <- data.frame(d = c("X", "Y", rep("X", 8)),
                  x = c(NA, 1:9), y = rep(0, 10))
  b <- data.frame(d = c("", "UNK", "X", NA, NA, NA, "Y", "X"),
                  x = c(1, 2, rep(999, 6)), y = rep(1, 8))
  mv <- list(d = "UNK", x = 999)
  z <- assess_missingness(b, a, missing_values = mv)
  expect_equal(z$reference_missing_pct, c(0, 10, 0))
  expect_equal(z$missing_pct, c(62.5, 75, 0))
  expect_equal(z$difference_pp, c(62.5, 65, 0))
  p <- c(fisher.test(rbind(c(0, 10), c(5, 3)))$p.value,
         fisher.test(rbind(c(1, 9), c(6, 2)))$p.value, NA)
  expect_equal(z$p, p)
  expect_equal(z$p_adjusted, p.adjust(p, method = "holm", n = 3L))
  expect_true(is.na(z$p[3]))
  expect_match(z$test[3], "Constant")
  expect_false("p" %in% names(assess_missingness(a)))
  expect_false("p" %in% names(assess_missingness(b, a, inference = FALSE)))
  expect_equal(assess_missingness(b, a, missing_values = mv, adjust = "none")$p_adjusted, p)
  expect_equal(assess_missingness(b, a, missing_values = mv,
                                 adjust = "bonferroni")$p_adjusted, pmin(1, 3 * p))
  expect_equal(sum(b$x == 999), 6)
})

test_that("non-missing category totals and individual counts agree across functions", {
  a <- data.frame(dx = factor(c("A", "A", "B", " ", NA, " unknown ")),
                  bin = c(1, 1, 1, 0, NA, 0))
  b <- data.frame(dx = c("A", "C", "C", "C", NA), bin = c(1, 1, 0, NA, 1))
  z <- compare_variables(a, b, categorical = c("dx", "bin"),
                         missing_values = list(dx = "unknown"), B = 199)
  d <- subset(z$categorical, variable == "dx")
  expect_equal(d$code, c("A", "B", "C"))
  expect_equal(d$reference_n, c(2, 1, 0))
  expect_equal(d$comparison_n, c(1, 0, 3))
  expect_equal(d$reference_valid, rep(3, 3))
  expect_equal(d$comparison_valid, rep(4, 3))
  expect_equal(d$reference_pct, 100 * c(2, 1, 0) / 3)
  expect_equal(d$comparison_pct, c(25, 0, 75))
  expect_equal(sum(d$difference_pp), 0)
  expect_equal(z$missingness$reference_missing, c(3, 1))
  expect_equal(z$missingness$comparison_missing, c(1, 1))
  expect_equal(z$tests$test, c("Pearson (Monte Carlo)", "Fisher exact"))
  expect_equal(z$tests$p[1], compare_categories(c("A","A","B"), b$dx, B = 199)$global$p.value)
  expect_equal(z$tests$p[2], fisher.test(rbind(c(2, 3), c(1, 3)))$p.value)
  expect_equal(z$tests$p_adjusted, p.adjust(z$tests$p, "holm"))
  expect_equal(z$report$values$Reference[2], "2/3 (66.7%)")
  expect_equal(sum(z$report$values$p != ""), 2L)
  expect_equal(nrow(z$continuous), 0L)
  expect_true(is.factor(a$dx))
  p <- compare_categories(a$bin, b$bin)
  expect_equal(p$all$reference_valid, c(5, 5))
  expect_equal(p$all$comparison_valid, c(4, 4))
})

test_that("midranks, tie-variance and continuity correction agree with hand calculation", {
  a <- c(0, 0, 1, 1, 2, 3, NA)
  b <- c(1, 2, 2, 3, 3)
  z <- compare_distributions(a, b)
  m <- z$mann_whitney
  wins <- outer(b, a[1:6], "-")
  u <- sum(wins > 0) + sum(wins == 0) / 2
  # Multiplicities 2, 3, 3, 3. Reference size 6 and comparison size 5.
  ties <- c(2, 3, 3, 3)
  variance <- 30 / 12 * (12 - sum(ties^3 - ties) / (11 * 10))
  expect_equal(m$U, u)
  expect_equal(m$probability_index, u / 30)
  expect_equal(m$p, 2 * pnorm(-(abs(u - 15) - .5) / sqrt(variance)))
  expect_equal(m$p, wilcox.test(b, a, exact = FALSE, correct = TRUE)$p.value)
  expect_equal(compare_distributions(b, a)$mann_whitney$probability_index,
               1 - m$probability_index)
  expect_true(is.na(z$p_value))
  expect_true(is.na(compare_distributions(a, b, rank_test = "none")$mann_whitney$p))
  expect_error(compare_distributions(a, b, rank_test = "permutation"), "positive")
})

test_that("rank permutations with ties agree with exhaustive allocation probabilities", {
  a <- c(1, 1, 2, 2)
  b <- c(2, 3, 4)
  scores <- rank(c(b, a)) - 4
  obs <- abs(sum(scores[1:3]))
  exact <- mean(utils::combn(scores, 3, function(x) abs(sum(x))) >= obs)
  set.seed(37)
  before <- .Random.seed
  z <- compare_variables(data.frame(x = a), data.frame(x = b),
                         continuous = "x", B = 5999, rank_test = "permutation")
  expect_identical(.Random.seed, before)
  expect_lt(abs(z$continuous$p - exact), .025)
  expect_equal(z$continuous$p * 6000, round(z$continuous$p * 6000))
  expect_equal(z$continuous$p, compare_distributions(a, b, B = 5999,
               rank_test = "permutation")$mann_whitney$p)
  expect_equal(compare_distributions(a, a, B = 19,
               rank_test = "permutation")$mann_whitney$p, 1)
  expect_true(z$continuous$p >= 1 / 6000)
})

test_that("two planned Holm families stay separate, including an untestable field", {
  a <- data.frame(group = rep(1:3, 10), bp = 1:30, be = rep(0, 30))
  b <- data.frame(group = rep(1:3, c(14, 8, 8)), bp = c(31:50, rep(999, 10)),
                  be = c(rep(0, 27), NA, NA, NA))
  z <- compare_variables(a, b, "group", c("bp", "be"), missing_values = list(bp = 999))
  expect_equal(z$tests$test, c("Pearson", "Mann-Whitney (normal)", "Constant recorded value"))
  expect_equal(z$tests$p[1], chisq.test(rbind(c(10, 10, 10), c(14, 8, 8)))$p.value)
  expect_equal(z$tests$p[2], wilcox.test(31:50, 1:30, exact = FALSE)$p.value)
  expect_equal(z$tests$p_adjusted, p.adjust(z$tests$p, "holm", n = 3))
  expect_equal(z$missingness$p_adjusted, p.adjust(z$missingness$p, "holm", n = 3))
  expect_equal(z$continuous$comparison_valid, c(20, 27))
  expect_equal(z$continuous$comparison_median, c(40.5, 0))
  expect_equal(z$continuous$comparison_q1[1], unname(quantile(31:50, .25)))
  expect_equal(z$continuous$probability_index, c(1, .5))
  expect_equal(z$continuous$p_adjusted, z$tests$p_adjusted[2:3])
  expect_true(is.na(z$continuous$p[2]))
  expect_true(is.na(z$missingness$p[1]))
  previous <- getOption("width")
  txt <- capture.output(print(z))
  expect_identical(getOption("width"), previous)
  expect_true(any(grepl("Holm p", txt)))
  raw <- compare_variables(a, b, continuous = c("bp", "be"), adjust = "none")
  expect_equal(raw$tests$p, raw$tests$p_adjusted)
  expect_false("Holm p" %in% names(raw$report$values))
  off <- compare_variables(a, b, "group", "bp", inference = FALSE)
  expect_false("p" %in% names(off$report$missingness))
  expect_false("p" %in% names(off$report$values))
  expect_true(all(is.na(off$tests$p)))
})

test_that("absent data, structural zeros and invalid fields are explicit", {
  a <- data.frame(x = c(1, NA), group = c("a", "a"))
  b <- data.frame(x = c(NA, NA), group = c(NA, NA))
  z <- compare_variables(a, b, "group", "x")
  expect_true(all(is.na(z$tests$p)))
  expect_true(is.na(z$continuous$comparison_median))
  expect_true(is.na(z$categorical$comparison_pct))
  expect_equal(z$categorical$comparison_n, 0)
  expect_equal(z$missingness$comparison_missing_pct, c(100, 100))
  both <- compare_variables(b, b, "group", "x")
  expect_equal(nrow(both$categorical), 0)
  expect_true(all(is.na(both$missingness$p)))
  expect_equal(nrow(both$report$values), 2)
  expect_error(compare_variables(a, a, "group", "group"), "distinct")
  expect_error(compare_variables(a, a, continuous = "group"), "numeric")
  expect_error(compare_variables(a, a, "x", adjust = "bogus"), "adjust")
  expect_error(compare_variables(a, b), "variables")
  expect_error(compare_variables(a, a, "group", "x", B = 0), "B")
  expect_error(compare_variables(a, b, "group", "x", cores = 0), "cores")
})

test_that("multicore ranks use fixed batches and agree across worker counts", {
  skip_if_not(file.exists(system.file("Meta", "package.rds", package = "clinQC")),
              "Run the multicore test on an installed package")
  x <- data.frame(a = c(1, 1, 3, 8), b = 2:5)
  y <- data.frame(a = c(2, 2, 4), b = 4:6)
  run <- function(n) compare_variables(x, y, continuous = c("a", "b"),
                   rank_test = "permutation", B = 97L, cores = n)
  expect_identical(run(1)$continuous, run(2)$continuous)
})
