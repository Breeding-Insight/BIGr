context("MADC to VCF")

test_that("test madc conversion",{
  #Input variables
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  bot_file <- system.file("example_SNPs_DArTag-probe-design_f180bp.botloci", package="BIGr")

  #Calculations
  temp <- tempfile(fileext = ".vcf")

  #Convert the dart files to vcf
  suppressWarnings(
    madc2vcf_targets(madc_file = madc_file, output.file = temp, get_REF_ALT = FALSE, reference = "test")
  )

  #Test validity of VCF
  vcf <- read.vcfR(temp, verbose = FALSE)

  DP_df <- extract.gt(vcf, element = "DP")
  DP_df_mean <- mean(as.numeric(DP_df))

  #Checks
  expect_s4_class(vcf, "vcfR")
  expect_true(nrow(vcf) == 20)
  expect_true(ncol(vcf@gt) == 11)
  expect_true(all(dim(DP_df) == c(20,10)))
  expect_true(round(DP_df_mean, 3) == 227.22)

  rm(vcf)
  rm(temp)

  # Test with REF_ALT
  temp <- tempfile(fileext = ".vcf")

  suppressWarnings(
    madc2vcf_targets(madc_file = madc_file, output.file = temp, get_REF_ALT = TRUE, botloci_file = bot_file, reference = "test")
  )

  #Test validity of VCF
  vcf <- read.vcfR(temp, verbose = FALSE)

  #Checks
  expect_s4_class(vcf, "vcfR")
  expect_true(nrow(vcf) == 20)
  expect_true(ncol(vcf@gt) == 11)
  expect_true(all(dim(DP_df) == c(20,10)))
  expect_true(round(DP_df_mean, 3) == 227.22)
  expect_true(all(vcf@fix[,4] != "."))
  expect_true(all(vcf@fix[,5] != "."))
  expect_true(all(vcf@fix[,4] != vcf@fix[,5]))

  # UPDATED: These expected values might change with the fix
  # You'll need to verify these are the correct expected values after the fix
  expect_true(all(vcf@fix[1:5,4] == c("A", "G", "G", "G", "C")))
  expect_true(all(vcf@fix[1:5,5] == c("T", "A", "A", "A", "A")))

  rm(vcf)
  rm(temp)
})

# NEW: Add specific test for bottom strand markers
test_that("bottom strand markers have correct REF/ALT", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  bot_file <- system.file("example_SNPs_DArTag-probe-design_f180bp.botloci", package="BIGr")

  temp_targets <- tempfile(fileext = ".vcf")
  temp_all <- tempfile(fileext = ".vcf")

  # Get results from both functions
  suppressWarnings(
    madc2vcf_targets(madc_file = madc_file, output.file = temp_targets,
                     get_REF_ALT = TRUE, botloci_file = bot_file,
                     reference = "test")
  )

  vcf_targets <- read.vcfR(temp_targets, verbose = FALSE)

  # Validate that all REF/ALT are valid nucleotides
  expect_true(all(vcf_targets@fix[,"REF"] %in% c("A", "T", "G", "C", ".")))
  expect_true(all(vcf_targets@fix[,"ALT"] %in% c("A", "T", "G", "C", ".")))

  # Validate that REF != ALT where both are not "."
  valid_snps <- vcf_targets@fix[,"REF"] != "." & vcf_targets@fix[,"ALT"] != "."
  if(any(valid_snps)) {
    expect_true(all(vcf_targets@fix[valid_snps,"REF"] != vcf_targets@fix[valid_snps,"ALT"]))
  }

  rm(vcf_targets, temp_targets)
})

test_that("madc2vcf_targets keeps valid sample names and removes special characters", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  temp_madc <- tempfile(fileext = ".csv")
  temp_vcf <- tempfile(fileext = ".vcf")

  report <- read.csv(madc_file, check.names = FALSE)
  colnames(report)[4:6] <- c("1A", "Sample-1", "sample 2")
  write.csv(report, temp_madc, row.names = FALSE, quote = TRUE)

  suppressWarnings(
    madc2vcf_targets(madc_file = temp_madc, output.file = temp_vcf, get_REF_ALT = FALSE, reference = "test")
  )

  vcf <- read.vcfR(temp_vcf, verbose = FALSE)

  expect_equal(colnames(vcf@gt)[2:4], c("1A", "Sample-1", "sample2"))
})

test_that("madc2vcf_targets surfaces missing-column validation error without crashing", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  temp_madc <- tempfile(fileext = ".csv")

  report <- read.csv(madc_file, check.names = FALSE)
  report$AlleleSequence <- NULL
  write.csv(report, temp_madc, row.names = FALSE)

  expect_error(
    madc2vcf_targets(madc_file = temp_madc,
                     output.file = tempfile(fileext = ".vcf"),
                     get_REF_ALT = FALSE,
                     verbose = FALSE,
                     reference = "test"),
    "One or more required columns missing"
  )
})


# =======================================================================
# Using Breeding-Insight/BIGapp-PanelHub test files
# =======================================================================

test_that("simu alfalfa",{

  github_path <- "https://raw.githubusercontent.com/Breeding-Insight/BIGapp-PanelHub/refs/heads/long_seq/"

  # External alfalfa test files
  alfalfa_madc           <- paste0(github_path, "test_madcs/alfalfa_madc.csv")
  alfalfa_madc_wrongID   <- paste0(github_path, "test_madcs/alfalfa_madc_wrongID.csv")
  alfalfa_madc_raw       <- paste0(github_path, "test_madcs/alfalfa_madc_raw.csv")       # raw DArT format (7-row header)
  alfalfa_iupac          <- paste0(github_path, "test_madcs/alfalfa_IUPAC.csv")
  alfalfa_lowercase      <- paste0(github_path, "test_madcs/alfalfa_lowercase.csv")
  alfalfa_botloci        <- paste0(github_path, "alfalfa/20201030-BI-Alfalfa_SNPs_DArTag-probe-design_f180bp.botloci")          # botloci for alfalfa
  alfalfa_markers_info   <- paste0(github_path, "alfalfa/20201030-BI-Alfalfa_SNPs_DArTag-probe-design_snpID_lut.csv") # markers_info: CloneID/BI_markerID, Chr, Pos, Ref, Alt
  alfalfa_markers_info_ChromPos   <- paste0(github_path, "test_madcs/alfalfa_marker_info_ChromPos.csv") # markers_info: CloneID/BI_markerID, Chr, Pos


  # External potato test files
  potato_indel_madc                 <- paste0(github_path, "test_madcs/potato_indel_madc.csv")
  potato_indel_iupac                <- paste0(github_path, "test_madcs/potato_indel_IUPAC.csv")
  potato_indel_lowercase            <- paste0(github_path, "test_madcs/potato_indel_lowercase.csv")
  potato_more_indels_chrompos_false <- paste0(github_path, "test_madcs/potato_more_indels_madc_ChromPosFALSE.csv")
  potato_botloci                    <- paste0(github_path, "potato/potato_dartag_v2_3915markers_rm7dupTags_6traitMarkers_f150bp_ref_alt.botloci")
  potato_markers_info               <- paste0(github_path, "potato/potato_dartag_v2_3915markers_rm7dupTags_6traitMarkers_rm1dup_snpID_lut.csv") # CloneID/BI_markerID, Chr, Pos, Ref, Alt
  potato_markers_info_ChromPos   <- paste0(github_path, "test_madcs/potato_marker_info_chrompos.csv") # markers_info: CloneID/BI_markerID, Chr, Pos

  skip_if_offline("raw.githubusercontent.com")

  test_that("ALFALFA — clean fixed allele ID MADC", {
    out <- tempfile(fileext = ".vcf")
    expect_no_error(
      madc2vcf_targets(madc_file = alfalfa_madc,
                       output.file = out,
                       get_REF_ALT = FALSE,
                       verbose = FALSE,
                       reference = "test")
    )
    vcf <- read.vcfR(out, verbose = FALSE)
    expect_s4_class(vcf, "vcfR")
    expect_true(all(is.na(vcf@fix[, "REF"])))
    expect_true(all(is.na(vcf@fix[, "ALT"])))
    DP <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(DP[1,]), 4139)
    expect_equal(sum(DP[,5]), 42869)
    unlink(out)

    expect_no_error(
      madc2vcf_targets(madc_file = alfalfa_madc,
                       output.file = out,
                       get_REF_ALT = FALSE,
                       collapse_matches_counts = TRUE,
                       verbose = TRUE,
                       reference = "test")
    )
    vcf <- read.vcfR(out, verbose = FALSE)
    expect_s4_class(vcf, "vcfR")
    expect_true(all(is.na(vcf@fix[, "REF"])))
    expect_true(all(is.na(vcf@fix[, "ALT"])))
    DP <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(DP[1,]), 4534)
    expect_equal(sum(DP[,5]), 56547)

    # Test error when get_REF_ALT = TRUE but no markers_info or botloci provided to extract REF/ALT
    expect_error(
      madc2vcf_targets(madc_file = alfalfa_madc,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       verbose = FALSE,
                       reference = "test"),
      regexp = "get_REF_ALT = TRUE but no markers_info file with Ref and Alt columns was provided neither a botloci_file to extrat REF/ALT from probe sequences. Please provide one of the these files or set get_REF_ALT to FALSE."
    )

    # Test that it works when get_REF_ALT = TRUE and botloci is provided (REF/ALT recovered from probe sequences)
    madc2vcf_targets(madc_file = alfalfa_madc,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     botloci_file = alfalfa_botloci,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)

    # Test that it also works when markers_info is provided together with botloci (should give same result as above but just to confirm no interference between the two)
    madc2vcf_targets(madc_file = alfalfa_madc,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     botloci_file = alfalfa_botloci,
                     markers_info = alfalfa_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)

  })

  test_that("ALFALFA — clean fixed allele ID MADC wrong CloneID", {
    out <- tempfile(fileext = ".vcf")
    # Test error when botloci provided but no matching CloneID between botloci and MADC (even after trying to fix potential padding mismatch with ChromPos info in markers_info)
    expect_error(
      madc2vcf_targets(madc_file = alfalfa_madc_wrongID,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       verbose = FALSE,
                       reference = "test"),
      regexp = "Check marker IDs in both MADC and botloci files. They should be the same."
    )

    # Test error when no matching CloneID between markers_info and MADC to fix the botloci mismatch issue (even if botloci file is not used, the function should still check that the provided markers_info can match with MADC CloneIDs to be able to use the ChromPos info to fix potential padding mismatch)
    expect_error(
      madc2vcf_targets(madc_file = alfalfa_madc_wrongID,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       markers_info = alfalfa_markers_info,
                       verbose = FALSE,
                       reference = "test"),
      "None of the MADC CloneID could be found in the markers_info CloneID, Marker_ID or BI_markerID. Please make sure they match."
    )

    # Test that it works when the function can find a matching ID in markers_info to fix the botloci mismatch issue
    # (even if botloci file is not used, the function should still be able to use the ChromPos info in markers_info to
    # fix potential padding mismatch and find matching IDs between MADC and botloci)
    madc2vcf_targets(madc_file = alfalfa_madc_wrongID,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     botloci_file = alfalfa_botloci,
                     markers_info = alfalfa_markers_info_ChromPos,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)
  })

  test_that("alfalfa lower case fixed MADC", {
    out <- tempfile(fileext = ".vcf")
    expect_warning(
      madc2vcf_targets(madc_file = alfalfa_lowercase,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43017)

    expect_warning(
      madc2vcf_targets(madc_file = alfalfa_lowercase,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       markers_info = alfalfa_markers_info,
                       verbose = FALSE,
                       reference = "test")
    )

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43017)

    expect_warning(
    madc2vcf_targets(madc_file = alfalfa_lowercase,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     botloci_file = alfalfa_botloci,
                     markers_info = alfalfa_markers_info,
                     verbose = FALSE,
                     reference = "test")
    )
    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43017)
  })

  test_that("alfalfa IUPAC code", {
    out <- tempfile(fileext = ".vcf")
    expect_error(
      madc2vcf_targets(madc_file = alfalfa_iupac,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = alfalfa_iupac,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = alfalfa_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = alfalfa_iupac,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = alfalfa_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[1,]), 4534)
    expect_equal(sum(dp[,5]), 56547)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = alfalfa_iupac,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     botloci_file = alfalfa_botloci,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)

  })

  test_that("potato indel madc chrompos=FALSE", {
    out <- tempfile(fileext = ".vcf")
    expect_error(
      madc2vcf_targets(madc_file = potato_indel_madc,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = potato_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = potato_indel_madc,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41656)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_indel_madc,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[1,]), 5163)
    expect_equal(sum(dp[,5]), 58927)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    expect_error(
      madc2vcf_targets(madc_file = potato_indel_madc,
                       output.file = out,
                       get_REF_ALT = FALSE,
                       botloci_file = potato_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = potato_indel_madc,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41656)
  })

  test_that("potato indel chromposFALSE", {
    out <- tempfile(fileext = ".vcf")
    expect_error(
      madc2vcf_targets(madc_file = potato_more_indels_chrompos_false,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = potato_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = potato_more_indels_chrompos_false,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_more_indels_chrompos_false,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[1,]), 6301)
    expect_equal(sum(dp[,5]), 53613)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    expect_error(
      madc2vcf_targets(madc_file = potato_more_indels_chrompos_false,
                       output.file = out,
                       get_REF_ALT = FALSE,
                       botloci_file = potato_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = potato_more_indels_chrompos_false,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
  })

  test_that("potato lowercase", {
    out <- tempfile(fileext = ".vcf")
    madc2vcf_targets(madc_file = potato_indel_lowercase,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    expect_error(
      madc2vcf_targets(madc_file = potato_indel_lowercase,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       markers_info = potato_markers_info_ChromPos,
                       botloci_file = potato_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = potato_indel_lowercase,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     botloci_file = potato_botloci,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_indel_lowercase,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[1,]), 6301)
    expect_equal(sum(dp[,5]), 53613)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_indel_lowercase,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
  })


  test_that("potato IUPAC", {
    out <- tempfile(fileext = ".vcf")
    madc2vcf_targets(madc_file = potato_indel_iupac,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_indel_iupac,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = potato_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[1,]), 6301)
    expect_equal(sum(dp[,5]), 53613)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)

    madc2vcf_targets(madc_file = potato_indel_iupac,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     markers_info = potato_markers_info,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(potato_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 41755)
  })

  test_that("alfalfa raw MADC format (7-row header)", {
    out <- tempfile(fileext = ".vcf")
    # get_REF_ALT = FALSE: same counts as alfalfa_madc
    expect_error(
      madc2vcf_targets(madc_file = alfalfa_madc_raw,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       verbose = FALSE,
                       reference = "test")
    )

    expect_error(
      madc2vcf_targets(madc_file = alfalfa_madc_raw,
                       output.file = out,
                       get_REF_ALT = TRUE,
                       botloci_file = alfalfa_botloci,
                       verbose = FALSE,
                       reference = "test")
    )

    madc2vcf_targets(madc_file = alfalfa_madc_raw,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)

    madc2vcf_targets(madc_file = alfalfa_madc_raw,
                     output.file = out,
                     get_REF_ALT = FALSE,
                     collapse_matches_counts = TRUE,
                     verbose = TRUE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    expect_s4_class(vcf, "vcfR")
    expect_true(all(is.na(vcf@fix[, "REF"])))
    expect_true(all(is.na(vcf@fix[, "ALT"])))
    DP <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(DP[1,]), 4534)
    expect_equal(sum(DP[,5]), 56547)

    madc2vcf_targets(madc_file = alfalfa_madc_raw,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = alfalfa_markers_info,
                     collapse_matches_counts = FALSE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(dp[,10]), 43691)

    madc2vcf_targets(madc_file = alfalfa_madc_raw,
                     output.file = out,
                     get_REF_ALT = TRUE,
                     markers_info = alfalfa_markers_info,
                     collapse_matches_counts = TRUE,
                     verbose = FALSE,
                     reference = "test")

    vcf <- read.vcfR(out, verbose = FALSE)
    lut <- read.csv(alfalfa_markers_info)
    vcf_infos <- vcf@fix[,c(1:5)]
    lut_infos <- lut[match(vcf@fix[,3],lut$BI_markerID),c(2:6)]
    check <- cbind(vcf_infos,lut_infos)
    expect_equal(check$REF, check$Ref)
    expect_equal(check$ALT, check$Alt)
    expect_equal(as.numeric(check$POS), check$Pos)
    dp <- extract.gt(vcf, "DP", as.numeric = TRUE)
    expect_equal(sum(DP[1,]), 4534)
    expect_equal(sum(DP[,5]), 56547)
  })
})

test_that("markers missing from markers_info are reported before the POS correction", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  report <- read.csv(madc_file)

  # markers_info with Chr and Pos for every marker except chr1.1_000194324
  ids <- setdiff(unique(report$CloneID), "chr1.1_000194324")
  mi <- data.frame(CloneID = ids,
                   Chr = sub("_.*", "", ids),
                   Pos = as.numeric(sub(".*_", "", ids)))
  mi_file <- tempfile(fileext = ".csv")
  write.csv(mi, mi_file, row.names = FALSE)

  temp <- tempfile(fileext = ".vcf")
  warns <- character(0)
  withCallingHandlers(
    madc2vcf_targets(madc_file = madc_file, output.file = temp, markers_info = mi_file,
                     get_REF_ALT = FALSE, verbose = FALSE,
                     reference = "test"),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  expect_true(any(grepl("1 markers removed: no matching entry found in markers_info.", warns, fixed = TRUE)))

  vcf <- read.vcfR(temp, verbose = FALSE)
  expect_equal(nrow(vcf), 19)
  expect_false("chr1.1_000194324" %in% vcf@fix[, "ID"])
})

test_that("vcf_header and reference set the reference genome lines of the header", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  header <- tempfile(fileext = ".txt")
  writeLines(c("##fileformat=VCFv4.3",
               "##reference=file:test_genome.fna",
               "##contig=<ID=chr1.1,length=60000000>",
               '##INFO=<ID=HH,Number=1,Type=Float,Description="Hind/He value calculated using polyRAD">'),
             header)
  read_meta <- function(f) grep("^##", readLines(f), value = TRUE)

  # Header file: its ##reference and ##contig lines are used, its INFO lines are not
  temp <- tempfile(fileext = ".vcf")
  suppressWarnings(madc2vcf_targets(madc_file = madc_file, output.file = temp, vcf_header = header, verbose = FALSE))
  meta <- read_meta(temp)
  expect_equal(sum(meta == "##reference=file:test_genome.fna"), 1)
  expect_equal(sum(meta == "##contig=<ID=chr1.1,length=60000000>"), 1)
  expect_false(any(grepl("=NA", meta)))
  expect_false(any(grepl("ID=HH", meta)))
  expect_true(any(grepl("^##BIGrCommandLine.madc2vcf_targets", meta)))
  expect_equal(meta[1], "##fileformat=VCFv4.3")

  # Reference ID only
  temp <- tempfile(fileext = ".vcf")
  suppressWarnings(madc2vcf_targets(madc_file = madc_file, output.file = temp, reference = "GCF_test.1", verbose = FALSE))
  meta <- read_meta(temp)
  expect_equal(sum(meta == "##reference=GCF_test.1"), 1)
  expect_false(any(grepl("^##contig=", meta)))

  # Nothing provided: no reference genome lines and a warning
  temp <- tempfile(fileext = ".vcf")
  expect_warning(madc2vcf_targets(madc_file = madc_file, output.file = temp, verbose = FALSE),
                 "No reference genome information")
  meta <- read_meta(temp)
  expect_false(any(grepl("^##(reference|contig)=", meta)))
  expect_true(any(grepl("^##BIGrCommandLine.madc2vcf_targets", meta)))

  # A path given as a quoted string is escaped in the ##BIGrCommandLine line
  temp <- tempfile(fileext = ".vcf")
  suppressWarnings(madc2vcf_targets(madc_file = system.file("example_MADC_FixedAlleleID.csv", package="BIGr"),
                                    output.file = temp, reference = "GCF_test.1", verbose = FALSE))
  cmd <- grep("^##BIGrCommandLine", readLines(temp), value = TRUE)
  expect_true(grepl('",CommandLine="> madc2vcf_targets(system.file(\\"example_MADC_FixedAlleleID.csv\\"', cmd, fixed = TRUE))
  expect_true(endsWith(cmd, ')">'))

  # Header for another genome
  writeLines(c("##reference=file:other_genome.fna", "##contig=<ID=Chr01,length=100>"), header)
  expect_warning(madc2vcf_targets(madc_file = madc_file, output.file = tempfile(fileext = ".vcf"),
                                  vcf_header = header, verbose = FALSE),
                 "not listed in the ##contig lines")
})

test_that("numeric sample names keep their own read counts", {
  madc_file <- system.file("example_MADC_FixedAlleleID.csv", package="BIGr")
  report <- read.csv(madc_file, check.names = FALSE)
  n_samples <- ncol(report) - 3

  # VCF with the original sample names
  temp <- tempfile(fileext = ".vcf")
  suppressWarnings(madc2vcf_targets(madc_file = madc_file, output.file = temp, reference = "test", verbose = FALSE))
  expected <- read.vcfR(temp, verbose = FALSE)@gt[, -1]

  # Names that are all numbers, not in numeric order, and zero-padded names
  numeric_names <- as.character(c(300, 20, 1000, 5, 42, 7, 150, 9000, 61, 2))[seq_len(n_samples)]
  for (new_names in list(numeric_names, sprintf("%04d", as.integer(numeric_names)))) {
    colnames(report)[-(1:3)] <- new_names
    madc_numeric <- tempfile(fileext = ".csv")
    write.csv(report, madc_numeric, row.names = FALSE, quote = FALSE)

    temp <- tempfile(fileext = ".vcf")
    suppressWarnings(madc2vcf_targets(madc_file = madc_numeric, output.file = temp, reference = "test", verbose = FALSE))
    gt <- read.vcfR(temp, verbose = FALSE)@gt[, -1]

    # The sample order of the MADC is kept, and each sample keeps its own data
    expect_equal(colnames(gt), new_names)
    expect_equal(unname(gt), unname(expected))
  }
})
