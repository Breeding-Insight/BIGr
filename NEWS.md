# BIGr 0.11.1

- Fixed `madc2vcf_targets` writing read counts under the wrong sample when all sample names are numbers
- New `SpecialChar` check in `check_madc_sanity` for sample names with characters other than letters, digits, `_`, `.`, or `-`. The names found are returned in `special_char_samples`
- `madc2vcf_targets`, `madc2vcf_all`, and `madc2vcf_multi` now remove special characters from sample names before writing the VCF (e.g. `sample 2` becomes `sample2`). Names that become identical get a `_1`, `_2`, ... suffix

# BIGr 0.11.0

## Updates on `madc2vcf_multi`

- The VCF now has the target SNP ID in the ID column and the `targetSNP`, `DArTstrand`, and `hapID` INFO fields, which polyRAD does not keep. The `##SAMPLE` header lines written by polyRAD are removed
- Alleles of markers with indels are now aligned to the Ref allele before loading into polyRAD. Previously, polyRAD cut them to the length of the shortest allele
- New argument `align_indels` (default `TRUE`). Set it to `FALSE` to skip the alignment
- New argument `asSNPs` (default `FALSE`), passed to `polyRAD::RADdata2VCF`, to write one record per variable site instead of one record per marker
- Fixed bottom strand markers being treated as top strand
- Fixed the VCF position of markers whose `Chr` and `Pos` come from `markers_info`. POS was the target SNP position instead of the amplicon start
- Fixed the error "missing value where TRUE/FALSE needed" when the best overdispersion value was the lowest value tested
- Fixed the error "alleleDepth must be in integer format" when read counts are written as decimals (e.g. `12.0`)
- Fixed the error "'start' or 'width' cannot contain NAs" when CloneIDs do not follow the `Chr_Pos` format

## Updates on `filterVCF`

- New argument `keep.depth` (default `FALSE`). If `TRUE`, calls set to missing by `filter.DP` or `filter.MPP` keep their read counts and other FORMAT fields

# BIGr 0.10.0

## New functions `madc_summary` and `madc_plot`

- New function `madc_summary` to summarize a fixed allele ID MADC: read depth, missing rate, number of mHaps, and off-target reads per sample and per marker, missingness and depth threshold sweeps, an advisory QC status per marker, and optional summaries by sample category. Tables can be written as CSV or xlsx
- New function `madc_plot` to visualize a fixed allele ID MADC. `plot.type` selects a PCA, marker distribution, read depth or mHap heatmap, missing data boxplot, allele balance, depth distribution, or circos plot
- The circos plot requires `circlize` and the xlsx output requires `writexl`. Both are listed under `Suggests`

## Updates on `filterMADC`

- Now only accepts fixed allele ID MADC files (processed through HapApp). Raw DArT MADC files are rejected with an error
- Removed the `n.summary.columns` argument (breaking change)
- Replaced `min.mean.reads`/`max.mean.reads` with `min.locus.depth`/`max.locus.depth` (breaking change). Loci outside the depth window are removed whole, Ref and Alt together
- `max.mhaps.per.loci` and `target.only` now also remove `|Other` alleles
- `min.ind.with.reads` no longer removes the target `|Ref`/`|Alt` alleles

## Reference genome in the VCF header

- New arguments `vcf_header` and `reference` in `madc2vcf_targets`, `madc2vcf_all`, `madc2vcf_multi`, `dosage2vcf`, `updog2vcf`, and `filterVCF`:
    - `vcf_header`: path or URL to a VCF header file. Its `##reference` and `##contig` lines are written to the output VCF
    - `reference`: reference genome ID for the `##reference` line
- The `##reference=NA` and `##contig=<ID=NA,length=NA>` placeholder lines are no longer written because they break tools such as GIGWA. Without `vcf_header` or `reference`, these lines are left out with a warning. `filterVCF` removes them from VCFs written by earlier versions
- `madc2vcf_multi` now adds a `##BIGrCommandLine` line to the header
- `madc2vcf_all` now records `markers_info`, `add_others`, and the `others_*` arguments in the `##BIGrCommandLine` line
- Fixed the `##BIGrCommandLine` lines not following the VCF format when an argument was a quoted string

## Other fixes

- Fixed `madc2vcf_targets` removing markers with no match in `markers_info` without the "no matching entry found in markers_info" warning
- Fixed `filterVCF` reading the FORMAT fields from the first record only when applying `filter.DP` and `filter.MPP`
- `filterVCF` now gives an error when `filter.SAMPLE.miss` or `filter.SNP.miss` is outside 0 to 1
- `updog2vcf` now writes SNPs whose position cannot be read from the SNP ID with the SNP ID as CHROM and `1` as POS, with a warning

# BIGr 0.9.0

- `check_madc_sanity` updates: distinguish presence of IUPAC codes on REF/ALT (return logical variable IUPACcodes) from RefMatch/AltMatch/Others (returned logical variable IUPACcodes_MatchAlleles) and from Identical IUPAC code in identical positions in REF/ALT (returned logical variable IUPACcodes_IdenticalRefAlt)
- Two new arguments to the `madc2vcf_all` function:
    - `others_min_dist` (default 5bp)
    - `others_max_close_snps` (default 3 SNPs)
- By default, `Other` tags will be discarded if they have more than 3 SNPs with less than 5bp distance between them
- Adapt `madc2vcf_all` code to let pass identical IUPAC code in identical position in REF/ALT but ignore polymorphisms in Match or Other alleles at the same position
- `madc2vcf_targets` and `madc2vcf_multi` will only throw an error if different IUPAC are present in REF/ALT sequences (IUPACcodes = TRUE)

# BIGr 0.8.1

## Updates on `filterVCF`

- Fixed INFO values in scientific notation being misread (e.g. `PMC=4.78e-07` read as `4.78`), which removed SNPs that passed the `OD`, `BIAS`, and `PMC` filters
- INFO field names are now matched exactly. A field such as `XOD` was read as `OD`
- Fixed all-`NA` variants being written to the output when a filter value or the minor allele frequency could not be read. These variants are now removed with a warning
- Fixed the `OD`, `BIAS`, and `PMC` filters being skipped when the first variant did not have that INFO field
- When no variant has a readable value for a requested filter, all variants are now removed with a warning. Previously, the data were returned unfiltered
- Corrected the documentation. `filter.DP` and `filter.MPP` apply to each genotype call and set calls below the threshold to missing

## Other updates

- `madc2vcf_all` and `madc2vcf_targets` now write POS as an integer instead of scientific notation, and remove SNPs with a negative POS
- Removed `allele_freq_poly`, `solve_composition_poly`, `check_ped`, `find_parentage`, and `validate_pedigree` (breaking change). They are now part of the BIGpopA package: <https://github.com/Breeding-Insight/BIGpopA>
- Fixed the `madc2vcf_all` error "invalid substring arguments" with `add_others = TRUE`

# BIGr 0.7.2

-   Fixed manual text errors

# BIGr 0.7.1

-   Updated `check_ped()` to return corrected pedigree data in the result list instead of assigning objects to the global environment
-   Skipped long remote `madc2vcf_all` integration tests on CRAN while keeping them enabled in GitHub Actions

# BIGr 0.7.0

## Updates on `dosage2vcf`

-   Added support for DArT SNP/INDEL 1-row and 2-row report formats
-   `dosage2vcf` now validates marker and sample sets between report and counts files, then aligns counts to the report order before writing VCF genotypes
-   VCF `CHROM` and `POS` are derived from `Chrom`/`ChromPos` when present, otherwise from `MarkerName`; `MarkerName` is retained in the VCF `ID` field
-   Missing SNP/INDEL genotype calls (`-`/`NA`) are written as diploid missing genotypes (`./.`)

## New function `madc2vcf_multi`

-   New function `madc2vcf_multi` to convert a DArTag MADC file to a VCF using the polyRAD pipeline for multiallelic genotyping
-   Runs `check_madc_sanity` before loading the data and stops with informative errors if:
    -   Required columns are missing
    -   IUPAC (non-ATCG) codes are present in AlleleSequence
    -   Ref/Alt sequences are unpaired (`RefAltSeqs = FALSE`)
    -   Allele IDs have not been fixed by HapApp (`FixAlleleIDs = FALSE`)
    -   CloneIDs do not follow `Chr_Pos` format and no `markers_info` is provided
-   New argument `markers_info`: optional path or URL to a CSV with `CloneID`/`BI_markerID`, `Chr`, and `Pos` columns; required when CloneIDs do not follow the `Chr_Pos` format
-   Runs `check_botloci` to validate and reconcile CloneIDs between the MADC and botloci file, automatically fixing padding mismatches
-   A corrected temp file is written and passed to `readDArTag` only when needed (all-NA rows/columns detected, CloneIDs remapped by `check_botloci`, or botloci IDs remapped)
-   Accepts paths or URLs for `madc_file`, `botloci_file`, and `markers_info`
-   Estimates overdispersion with `polyRAD::TestOverdispersion`, iterates priors with `polyRAD::IterateHWE`, and exports the result with `polyRAD::RADdata2VCF`
-   `polyRAD` is a soft dependency (listed under `Suggests`); an informative error is raised if it is not installed

# BIGr 0.6.6

## Updates on `madc2vcf_all`

-   New arguments for controlling processing of `Other` alleles:
    -   `add_others`: if `TRUE` (default), alleles labeled "Other" in the MADC are included in off-target SNP extraction
    -   `others_max_snps`: discards Other alleles with more than this many SNP differences relative to the Ref sequence (default: 5)
    -   `others_rm_with_indels`: discards Other alleles containing insertions or deletions relative to the Ref sequence (default: `TRUE`)
-   Others alleles that carry a different base at the target SNP position are now reported as a 3rd allele in the VCF instead of being silently dropped
-   Target position is now correctly removed from Others alignments, preventing duplicate VCF positions and marker IDs
-   Fixed a bug where Others alleles with "Ref\_" or "Alt\_" in their AlleleID would corrupt the target SNP REF/ALT fields and read depth counts in `merge_counts`
-   Improved verbose messages throughout: counts of Other alleles found, kept, and discarded (by indel filter and by max SNP filter) are now reported; multiallelic target SNPs with a 3rd allele from Others are counted and reported
-   Debug-level message (level 3) listing each Other allele added and its genomic position

# BIGr 0.6.5

## Updates on madc2vcf functions

Details:

-   both functions targets and all (targets + off-targets) markers now have `check_madc_sanity` function implemented. It tests:
    -   [Columns] If MADC has the expected columns
    -   [allNArow \| allNAcol] Presence of columns and rows with all NA (happens often when people open the MADC in excel before loading in R)
    -   [IUPACcodes] Presence of IUPAC codes on AlleleSequence
    -   [LowerCase] Presence of lower case bases on AlleleSequence
    -   [Indels] Presence of Indels
    -   [ChromPos] If CloneID follows the format Chr_Pos
    -   [RefAltSeqs] If all Ref Allele has corresponding Alt and vice-versa
    -   [OtherAlleles] If "Other" exists in the MADC AlleleID
-   Better messages if `verbose = TRUE` in `madc2vcf_all`
-   `madc2vcf_all` support for Indels - markers_info with Indels position is required; only the target indel is extracted, off-targets are ignored for the tag
-   `madc2vcf_targets` doesn’t run if:
    -   MADC Column names are not correct
    -   Ignore Other alleles - but inform the user if they exist or not and direct them to `madc2vcf_all` in case they want to extract them as well
-   See the table for madc2vcf_targets requirements accordingly to MADC content:

|   | check status | get_REF_ALT | Requires |
|----|----|----|----|
| IUPAC | TRUE | TRUE | markers_info REF/ALT |
|   | TRUE | FALSE | \- |
|   | FALSE | TRUE | botloci or markers_info REF/ALT |
|   | FALSE | FALSE | \- |
| Indels | TRUE | TRUE | markers_info REF/ALT |
|   | TRUE | FALSE | \- |
|   | FALSE | TRUE | botloci or markers_info REF/ALT |
|   | FALSE | FALSE | \- |
| ChromPos | TRUE | TRUE | botloci or markers_info REF/ALT |
|   | TRUE | FALSE | \- |
|   | FALSE | TRUE | markers_info CHR/POS/REF/ALT or markers_info CHR/POS/ + botloci |
|   | FALSE | FALSE | markers_info CHR/POS |
| FixAlleleIDs | TRUE | TRUE | botloci or markers_info REF/ALT |
|   | TRUE | FALSE | \- |
|   | FALSE | TRUE | markers_info REF/ALT |
|   | FALSE | FALSE | \- |

# BIGr 0.6.4

-   Add function `vmsg` to organize messages printed on the console
-   Add metadata to VCF header from madc2vcf_targets
-   Add argument `madc_object` to `get_countsMADC` to avoid reading the MADC file twice and to get directly the MADC fixed padding output from `check_botloci`
-   Organize messages from `madc2vcf_targets` checks
-   Add argument `collapse_matches_counts` and `verbose` to `madc2vcf_targets` function

# BIGr 0.6.3

-   New function to check MADC files: `check_madc_sanity`. Currently, it checks for the presence of required columns, whether fixed allele IDs were assigned, the presence of IUPAC codes, lowercase sequence bases, indels, and chromosome and position information.
-   Added new argument `markers_info`, which allows users to provide a CSV file with marker information such as CHROM, POS, marker type, and position of indels. For BI species, this information is available from [PanelHub](https://github.com/Breeding-Insight/BIGapp-PanelHub).
-   Checked inputs for `madc2vcf_all`.
-   Updated affiliation in `DESCRIPTION`.

# BIGr 0.6.2

-   Fixed the doi and name list in the CITATION file

# BIGr 0.6.1

-   Added new functions for filtering MADC files and converting to relationship matrices
-   Added function thinSNPs to thin SNPs based on physical distance
-   Added bug fixes and improvements to existing functions

# BIGr 0.5.5

-   Updated DESCRIPTION
-   Added return value for merge_MADCs
-   Added optional seed for check_ped
-   Added verbose option

# BIGr 0.5.4

-   Updated dosage2vcf example

# BIGr 0.5.3

-   Updated madc2vcf_all example

# BIGr 0.5.2

-   madc2vcf function changed to madc2vcf_targets
-   get_OffTargets function changed to madc2vcf_all
-   Updates to testthat tests and function examples

# BIGr 0.5.1

-   Improvements of testthat tests
-   Add check_replicates and check_homozygous_trios for pedigree relationship quality check

# BIGr 0.5.0

-   Add imputation_concordance function to estimate accuracy of imputed and original dataset
-   Add get_OffTargets function to extract target and off-target SNPs from a MADC file
-   Add merge_MADCs function to merge two or more MADC files together
-   Improved documentation and examples for all functions
-   Add tests for all functions

# BIGr 0.3.3

-   Adapt updog2vcf to model f1, f1pp, s1 and s1pp

# BIGr 0.3.2

-   updog2vcf function option to output compressed VCF (.vcf.gz) - set as default
-   remove need for defining ploidy
-   add metadata at the VCF header
