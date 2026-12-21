context("Match ID")

test_that("match_id finds swapped samples and computes percent over markers called in both", {
  ref <- data.frame(
    ID   = c("S1", "S2", "S3", "S4"),
    SNP1 = c(0, 1, 2, 0),
    SNP2 = c(1, 1, 0, 2),
    SNP3 = c(2, 5, 1, 1),
    SNP4 = c(0, 2, 2, 1),
    SNP5 = c(1, 0, 2, 2)
  )
  tst <- data.frame(
    ID   = c("S1", "S2", "S3", "S5"),
    SNP1 = c(0, 2, 1, 0),
    SNP2 = c(1, 0, 1, 2),
    SNP3 = c(2, 1, NA, 1),
    SNP4 = c(0, 2, 2, 1),
    SNP5 = c(2, 2, 0, 2),
    SNP6 = c(0, 0, 0, 0)
  )

  result <- match_id(tst, ref, missing_code = 5, top_n = 2, min_markers = 1)

  expect_equal(nrow(result), nrow(tst))
  expect_equal(result$Tested_ID, tst$ID)
  expect_equal(colnames(result),
               c("Tested_ID", "Markers_median", "Own_percent", "Own_rank", "Own_markers",
                 "Match_1", "Percent_1", "Markers_1", "Match_2", "Percent_2", "Markers_2"))

  # S1: identical except SNP5, 5 markers called in both
  expect_equal(result$Own_percent[1], 80)
  expect_equal(result$Own_markers[1], 5)
  expect_equal(result$Own_rank[1], 1)
  expect_equal(result$Match_1[1], "S1")

  # S2 and S3 are swapped: each matches the other's reference best
  expect_equal(result$Match_1[2], "S3")
  expect_equal(result$Percent_1[2], 100)
  expect_true(result$Own_rank[2] > 1)
  expect_equal(result$Match_1[3], "S2")
  # S3 vs reference S2: SNP3 missing on both sides, so 4 markers compared
  expect_equal(result$Markers_1[3], 4)
  expect_equal(result$Percent_1[3], 100)

  # S5 has no same-ID reference but matches S4 exactly
  expect_true(is.na(result$Own_percent[4]))
  expect_true(is.na(result$Own_rank[4]))
  expect_equal(result$Match_1[4], "S4")
  expect_equal(result$Percent_1[4], 100)
})

test_that("match_id agrees with imputation_concordance for same-ID pairs", {
  ignore_file <- system.file("imputation_ignore.txt", package = "BIGr")
  ref_file <- system.file("imputation_reference.txt", package = "BIGr")
  test_file <- system.file("imputation_test.txt", package = "BIGr")
  snps <- read.table(ignore_file, header = TRUE)
  ref <- read.table(ref_file, header = TRUE)
  test <- read.table(test_file, header = TRUE)

  result <- match_id(test, ref, missing_code = 5, snps_2_exclude = snps, min_markers = 1)
  conc <- imputation_concordance(ref, test, snps_2_exclude = snps, missing_code = 5,
                                 print_result = FALSE)
  conc_value <- as.numeric(gsub("%", "", conc$Concordance))
  own <- result$Own_percent[match(conc$ID, result$Tested_ID)]

  expect_equal(own, conc_value, tolerance = 0.01)
  expect_equal(nrow(result), nrow(test))
  expect_equal(sum(!is.na(result$Own_percent)), length(intersect(test$ID, ref$ID)))
})

test_that("match_id handles min_markers, top_n beyond the reference and polyploid dosages", {
  ref <- data.frame(ID = c("A", "B"), M1 = c(0, 4), M2 = c(1, 3), M3 = c(2, NA), M4 = c(3, 1))
  tst <- data.frame(ID = c("A", "B"), M1 = c(0, 4), M2 = c(1, 3), M3 = c(2, 2), M4 = c(3, 0))

  result <- match_id(tst, ref, top_n = 4, min_markers = 1)
  expect_equal(result$Percent_1, c(100, 66.67))
  expect_true(all(is.na(result$Match_3)) && all(is.na(result$Match_4)))

  # B vs B has 3 markers called in both: below min_markers = 4 it is not scored
  result_min <- match_id(tst, ref, top_n = 2, min_markers = 4)
  expect_true(is.na(result_min$Own_percent[2]))
  expect_equal(result_min$Own_markers[2], 3)
})

test_that("match_id is exact across marker blocks", {
  # more than 20,000 markers, so the comparison runs in two blocks
  set.seed(42)
  n_markers <- 20050
  ref_matrix <- matrix(sample(c(0, 1, 2, NA), 3 * n_markers, replace = TRUE), 3)
  tst_matrix <- ref_matrix[c(2, 1, 3, 3), ]
  flip <- matrix(runif(4 * n_markers) < 0.1, 4)
  tst_matrix[flip] <- sample(c(0, 1, 2), sum(flip), replace = TRUE)
  ref <- data.frame(ID = c("R1", "R2", "R3"), ref_matrix)
  tst <- data.frame(ID = c("T1", "T2", "T3", "R3"), tst_matrix)

  result <- match_id(tst, ref, top_n = 3)

  # direct count for every tested x reference pair
  for (i in seq_len(nrow(tst_matrix))) {
    called <- !is.na(tst_matrix[i, ]) & t(!is.na(ref_matrix))
    same <- called & (tst_matrix[i, ] == t(ref_matrix))
    percent <- round(100 * colSums(same, na.rm = TRUE) / colSums(called), 2)
    best <- order(percent, decreasing = TRUE)
    expect_equal(result$Match_1[i], ref$ID[best[1]])
    expect_equal(result$Percent_1[i], unname(percent[best[1]]))
    expect_equal(result$Markers_1[i], unname(colSums(called)[best[1]]))
    expect_equal(result$Percent_3[i], unname(percent[best[3]]))
  }
  expect_equal(result$Match_1, c("R2", "R1", "R3", "R3"))
  expect_equal(result$Own_rank[4], 1)
})

test_that("match_id saves results and checks its input", {
  ref <- data.frame(ID = c("S1", "S2"), SNP1 = c(0, 1), SNP2 = c(1, 1))
  tst <- data.frame(ID = c("S1", "S2"), SNP1 = c(0, 2), SNP2 = c(1, 1))

  out <- tempfile(fileext = ".csv")
  result <- match_id(tst, ref, top_n = 1, min_markers = 1, output_file = out)
  expect_true(file.exists(out))
  saved <- read.csv(out, stringsAsFactors = FALSE)
  expect_equal(saved$Percent_1, result$Percent_1)
  expect_equal(saved$Match_1, result$Match_1)
  unlink(out)

  expect_message(match_id(tst, ref, min_markers = 1, verbose = TRUE), "Compared 2 tested samples")
  expect_error(match_id(tst[, -1], ref), "column named ID")
  expect_error(match_id(rbind(tst, tst), ref), "duplicated IDs")
  expect_error(match_id(tst, data.frame(ID = "S1", X = 0)), "no markers in common")
  expect_error(match_id(tst, ref, top_n = 0), "top_n")
  expect_error(match_id(data.frame(ID = "S1", SNP1 = "A", SNP2 = "1"), ref), "non-numeric")
})
