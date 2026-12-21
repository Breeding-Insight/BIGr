#' Find the best-matching sample for each genotyped sample
#'
#' Compares every sample in `tested_genos` with every sample in
#' `reference_genos` and reports, for each tested sample, how well it matches
#' the reference sample with its own ID (when there is one) and its `top_n`
#' best matches. Use it to confirm sample identities between two genotyping
#' runs or platforms (for example a SNP array and sequencing) and to find which
#' reference sample a mislabelled or swapped sample really belongs to.
#' Expects samples as rows and markers as columns, with allele dosages
#' (0, 1, 2 for diploids; any ploidy works).
#'
#' @param tested_genos A data frame of genotypes to identify (samples x markers)
#'   with a column named `ID`.
#' @param reference_genos A data frame of reference genotypes (samples x markers)
#'   with a column named `ID`.
#' @param missing_code Optional value indicating missing data. `NA` is always
#'   treated as missing. A marker missing in either sample of a pair is left
#'   out of that pair's comparison.
#' @param snps_2_exclude Optional character vector of marker names to exclude.
#' @param top_n Integer. Number of best matches reported for each tested
#'   sample. Default `5`.
#' @param min_markers Integer. Minimum number of markers called in both samples
#'   for a pair to be scored; pairs with fewer get `NA` and are not ranked.
#'   Default `10`.
#' @param output_file Optional path of a comma-separated file to write the
#'   results to. Default `NULL` (nothing is written).
#' @param verbose Logical. Print a summary of the comparison? Default `FALSE`.
#' @param print_result Logical. Print the results data frame to the console?
#'   Default `FALSE`, in which case the results are returned invisibly.
#'
#' @return A data frame with one row per tested sample and the columns:
#' \describe{
#'   \item{Tested_ID}{Sample identifier from `tested_genos`.}
#'   \item{Markers_median}{Median number of markers called in both samples,
#'     over all reference samples.}
#'   \item{Own_percent}{Percentage of identical genotypes with the reference
#'     sample of the same ID; `NA` if that ID is not in `reference_genos` or
#'     the pair has fewer than `min_markers` markers.}
#'   \item{Own_rank}{Rank of the same-ID reference sample among all reference
#'     samples (1 = best match; tied samples share a rank).}
#'   \item{Own_markers}{Number of markers called in both for the same-ID pair.}
#'   \item{Match_k, Percent_k, Markers_k}{For k = 1 to `top_n`: the k-th best
#'     reference sample, its percentage of identical genotypes and the number
#'     of markers compared. `NA` when there are fewer scored reference samples
#'     than `top_n`.}
#' }
#'
#' @details
#' For each pair of samples, the percentage of identical genotypes is
#' 100 x (markers with the same genotype) / (markers called in both samples),
#' over the markers present in both data frames (matched by column name) and
#' not listed in `snps_2_exclude`. Because markers are matched by name, both
#' data frames must count the same allele at each marker.
#'
#' Genotypes are compared as values, so any dosage coding (diploid or
#' polyploid) can be used. All pairs are computed at once with matrix products,
#' 20,000 markers at a time to limit memory use.
#'
#' A sample whose own ID does not rank first, or a sample without a same-ID
#' reference whose best match is as high as the true matches of other samples,
#' points to a sample mix-up. The percentage expected for a true match depends
#' on the genotyping error of the two datasets, so compare `Percent_1` with
#' `Percent_2` and with the `Own_percent` of samples known to be correct.
#'
#' @examples
#' ref <- data.frame(
#'   ID   = c("S1", "S2", "S3"),
#'   SNP1 = c(0, 1, 2),
#'   SNP2 = c(1, 1, 0),
#'   SNP3 = c(2, 5, 1),
#'   SNP4 = c(0, 2, 2)
#' )
#' tst <- data.frame(
#'   ID   = c("S1", "S2", "S3"),
#'   SNP1 = c(0, 2, 1),
#'   SNP2 = c(1, 0, 1),
#'   SNP3 = c(2, 1, 5),
#'   SNP4 = c(0, 2, 2)
#' )
#' # S2 and S3 are swapped in tst
#' match_id(
#'   tested_genos    = tst,
#'   reference_genos = ref,
#'   missing_code    = 5,
#'   top_n           = 2,
#'   min_markers     = 1,
#'   print_result    = TRUE
#' )
#'
#' # Save the results to a file
#' out <- tempfile(fileext = ".csv")
#' res <- match_id(tst, ref, missing_code = 5, top_n = 2, min_markers = 1,
#'                 output_file = out)
#' read.csv(out)
#'
#' @author Josué Chinchilla-Vargas
#'
#' @importFrom stats median
#' @importFrom utils write.table
#' @export
match_id <- function(tested_genos,
                     reference_genos,
                     missing_code = NULL,
                     snps_2_exclude = NULL,
                     top_n = 5,
                     min_markers = 10,
                     output_file = NULL,
                     verbose = FALSE,
                     print_result = FALSE) {

  #### Input checks ####
  for (input in c("tested_genos", "reference_genos")) {
    genos <- get(input)
    if (!is.data.frame(genos) || !"ID" %in% colnames(genos)) {
      stop(input, " must be a data frame with a column named ID.", call. = FALSE)
    }
    if (anyDuplicated(genos$ID) > 0) {
      stop(input, " has duplicated IDs: ",
           paste(unique(genos$ID[duplicated(genos$ID)]), collapse = ", "), call. = FALSE)
    }
  }
  for (arg in c("top_n", "min_markers")) {
    value <- get(arg)
    if (!is.numeric(value) || length(value) != 1 || is.na(value) || value < 1 || value != round(value)) {
      stop(arg, " must be a single positive integer.", call. = FALSE)
    }
  }

  # Find common SNPs
  common_snps <- setdiff(
    intersect(colnames(tested_genos), colnames(reference_genos)),
    c("ID", as.vector(unlist(snps_2_exclude)))
  )
  if (length(common_snps) == 0) {
    stop("tested_genos and reference_genos have no markers in common.", call. = FALSE)
  }

  tested_ids <- as.character(tested_genos$ID)
  reference_ids <- as.character(reference_genos$ID)

  # Numeric samples x markers matrix, missing as NA
  to_matrix <- function(genos, label) {
    geno_matrix <- as.matrix(genos[, common_snps, drop = FALSE])
    if (!is.numeric(geno_matrix)) {
      numeric_values <- suppressWarnings(as.numeric(geno_matrix))
      if (any(is.na(numeric_values) & !is.na(geno_matrix))) {
        stop(label, " has non-numeric genotype values.", call. = FALSE)
      }
      geno_matrix <- matrix(numeric_values, nrow = nrow(geno_matrix))
    }
    if (!is.null(missing_code)) {
      geno_matrix[!is.na(geno_matrix) & geno_matrix == missing_code] <- NA
    }
    geno_matrix
  }
  tested_matrix <- to_matrix(tested_genos, "tested_genos")
  reference_matrix <- to_matrix(reference_genos, "reference_genos")

  #### Compare every tested sample with every reference sample ####
  # markers called in both, and markers with the same genotype, as products of
  # 0/1 indicator matrices, one block of markers at a time to limit memory use
  block_size <- 20000
  n_both <- matrix(0, length(tested_ids), length(reference_ids))
  n_same <- n_both
  for (start in seq(1, length(common_snps), by = block_size)) {
    cols <- start:min(start + block_size - 1, length(common_snps))
    tested_block <- tested_matrix[, cols, drop = FALSE]
    reference_block <- reference_matrix[, cols, drop = FALSE]
    tested_called <- !is.na(tested_block)
    reference_called <- !is.na(reference_block)
    n_both <- n_both + tcrossprod(tested_called * 1, reference_called * 1)
    genotype_values <- unique(c(tested_block[tested_called], reference_block[reference_called]))
    for (value in genotype_values) {
      n_same <- n_same + tcrossprod((tested_called & tested_block == value) * 1,
                                    (reference_called & reference_block == value) * 1)
    }
  }

  percentage_match <- 100 * n_same / n_both
  percentage_match[n_both < min_markers] <- NA
  dimnames(percentage_match) <- list(tested_ids, reference_ids)
  dimnames(n_both) <- list(tested_ids, reference_ids)

  #### Own ID and best matches for each tested sample ####
  own_index <- match(tested_ids, reference_ids)
  own_percent <- rep(NA_real_, length(tested_ids))
  own_rank <- rep(NA_integer_, length(tested_ids))
  own_markers <- rep(NA_real_, length(tested_ids))
  top_index <- matrix(NA_integer_, length(tested_ids), top_n)

  for (i in seq_along(tested_ids)) {
    sample_percent <- percentage_match[i, ]
    ranked <- order(sample_percent, decreasing = TRUE, na.last = NA)
    top_index[i, seq_len(min(top_n, length(ranked)))] <- ranked[seq_len(min(top_n, length(ranked)))]
    if (!is.na(own_index[i])) {
      own_markers[i] <- n_both[i, own_index[i]]
      own_percent[i] <- sample_percent[own_index[i]]
      if (!is.na(own_percent[i])) {
        own_rank[i] <- as.integer(sum(sample_percent > own_percent[i], na.rm = TRUE) + 1)
      }
    }
  }

  result_df <- data.frame(
    Tested_ID = tested_ids,
    Markers_median = unname(apply(n_both, 1, median)),
    Own_percent = round(own_percent, 2),
    Own_rank = own_rank,
    Own_markers = own_markers,
    stringsAsFactors = FALSE
  )
  rows <- seq_along(tested_ids)
  for (k in seq_len(top_n)) {
    pair <- cbind(rows, top_index[, k])
    result_df[[paste0("Match_", k)]] <- reference_ids[top_index[, k]]
    result_df[[paste0("Percent_", k)]] <- round(percentage_match[pair], 2)
    result_df[[paste0("Markers_", k)]] <- n_both[pair]
  }

  #### Summary ####
  if (verbose) {
    has_own <- !is.na(own_rank)
    not_first <- tested_ids[has_own & own_rank > 1]
    message(sprintf("Compared %d tested samples with %d reference samples on %d markers.",
                    length(tested_ids), length(reference_ids), length(common_snps)))
    message(sprintf("Tested samples with a scored same-ID reference: %d; own ID ranked first: %d.",
                    sum(has_own), sum(has_own & own_rank == 1)))
    if (length(not_first) > 0) {
      message("Own ID not ranked first: ", paste(not_first, collapse = ", "))
    }
  }

  #### Save results ####
  if (!is.null(output_file)) {
    write.table(result_df, file = output_file, row.names = FALSE, col.names = TRUE, sep = ",")
    if (verbose) message("Results written to ", output_file)
  }

  if (print_result) {
    print(result_df)
    return(result_df)
  } else {
    invisible(result_df)
  }
}
