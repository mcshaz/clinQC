test_that("the versioned field notes cover current, central and retired entries", {
  fields <- read.csv(system.file("extdata","ANZPICR_fields_2026.csv",
                                 package = "clinQC", mustWork = TRUE))
  expect_equal(nrow(fields), 106)
  expect_equal(sum(fields$status == "Current"), 88)
  expect_equal(sum(fields$status == "Derived centrally"), 11)
  expect_equal(sum(fields$status == "Retired"), 7)
  expect_false(anyDuplicated(fields$field) > 0)
  expect_true(all(nzchar(fields$permitted_values_or_format)))
  expect_true(all(c("PIM_LR", "PIM3_HR", "PIM3_VHR", "SBPA", "PO2A",
                    "FIO2A", "BEA", "BE_SOURCE", "RS_HR124") %in% fields$field))
  expect_match(fields$interpretation[fields$field == "SBPA"], "0 arrest")
  codes <- read.csv(system.file("extdata","anzpicr_codes_2026.csv",
                               package = "clinQC", mustWork = TRUE))
  dx <- codes$code[codes$appendix == "B"]
  expect_equal(length(unique(dx)), 518)
  expect_equal(sum(codes$appendix == "A"), 61)
  expect_true(all(c(321, 431, 432, 809) %in% dx))
})

test_that("zero, unknown and source exclusions stay distinct in the example", {
  e <- new.env(parent = globalenv())
  sys.source(system.file("examples", "anzpicr_be.R", package = "clinQC",
                         mustWork = TRUE), envir = e)
  a <- data.frame(BEA = c(0, -4, 12, 999, NA), BE_SOURCE = factor(c(1, 2, 3, 0, 0)))
  r <- e$anzpicr_be_profile(a)
  expect_equal(r$n, 5)
  expect_equal(r$recorded_n, 3)
  expect_equal(r$usable_n, 2)
  expect_equal(r$signed, c(0, -4))
  expect_equal(r$absolute, c(0, 4))
  expect_equal(a$BEA[4], 999)
  expect_equal(sum(r$band_pct), 100)
  expect_equal(sum(r$source_pct), 100)
  none <- e$anzpicr_be_profile(a[3:5, ])
  expect_equal(none$usable_n, 0)
  expect_true(all(is.na(none$band_pct)))
  expect_error(e$plot_be_profiles(r, none), "usable")
  bad <- function(x, s) e$anzpicr_be_profile(data.frame(BEA = x, BE_SOURCE = s))
  expect_error(bad(0, 0), "row")
  expect_error(bad(NA_real_, 3), "row")
  expect_error(bad(1, NA), "row")
  expect_error(bad(1, 4), "row")
  expect_error(bad(49.9, 1), "endpoints")
  expect_error(bad(-49.9, 2), "endpoints")
  expect_equal(bad(c(-30.1, 30.1, 49.8), 1)$usable_n, 3)
  expect_equal(bad(c(0, -4.9, 5, 9.9, -10), 2)$band_n,
               setNames(c(1,1,2,1),names(r$band_n)))
  expect_equal(assess_missingness(data.frame(SBPA = c(0, 30, 999, NA)),
               missing_values = list(SBPA = 999))$missing, 2)
})
