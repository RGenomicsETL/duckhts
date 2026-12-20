library(tinytest)
library(DBI)
library(duckdb)
library(Rduckhts)

local({
con <- rduckhts_connect()
on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)

bcf_path <- system.file("extdata", "vcf_file.bcf", package = "Rduckhts", mustWork = TRUE)
vep_path <- system.file("extdata", "test_vep.vcf", package = "Rduckhts", mustWork = TRUE)
fmt_path <- system.file("extdata", "formatcols.vcf.gz", package = "Rduckhts", mustWork = TRUE)

# 1. rduckhts_bcf(..., include_raw_record = ...) validation and schema
expect_error(
  rduckhts_bcf(con, "bad_raw", bcf_path, include_raw_record = NA, overwrite = TRUE),
  "include_raw_record"
)
expect_error(
  rduckhts_bcf(con, "bad_raw", bcf_path, include_raw_record = "yes", overwrite = TRUE),
  "include_raw_record"
)

rduckhts_bcf(con, "bcf_default", bcf_path, overwrite = TRUE)
expect_false("RAW_RECORD" %in% DBI::dbListFields(con, "bcf_default"))

rduckhts_bcf(con, "bcf_raw", bcf_path, include_file_offset = TRUE, include_raw_record = TRUE, overwrite = TRUE)
raw_fields <- DBI::dbListFields(con, "bcf_raw")
expect_true("RAW_RECORD" %in% raw_fields)
expect_identical(which(raw_fields == "RAW_RECORD"), which(raw_fields == "FILE_OFFSET") + 1L)

# 2. Lossless passthrough to BGZF VCF.GZ and BCF
tmp_dir <- tempfile("duckhts_bcf_copy_")
dir.create(tmp_dir, recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

out_vcf_gz <- file.path(tmp_dir, "pass.vcf.gz")
out_bcf <- file.path(tmp_dir, "pass.bcf")

DBI::dbExecute(con, sprintf(
  "COPY (SELECT RAW_RECORD FROM bcf_raw ORDER BY FILE_OFFSET) TO %s (FORMAT vcf, HEADER_FROM %s, THREADS 2)",
  DBI::dbQuoteString(con, out_vcf_gz),
  DBI::dbQuoteString(con, bcf_path)
))
DBI::dbExecute(con, sprintf(
  "COPY (SELECT RAW_RECORD FROM bcf_raw ORDER BY FILE_OFFSET) TO %s (FORMAT bcf, HEADER_FROM %s, THREADS 2)",
  DBI::dbQuoteString(con, out_bcf),
  DBI::dbQuoteString(con, bcf_path)
))

# Verify BGZF magic bytes (1f 8b 08 04) on both outputs
expect_identical(readBin(out_vcf_gz, "raw", n = 4L), as.raw(c(0x1f, 0x8b, 0x08, 0x04)))
expect_identical(readBin(out_bcf, "raw", n = 4L), as.raw(c(0x1f, 0x8b, 0x08, 0x04)))

orig_df <- DBI::dbGetQuery(con, "SELECT CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO_TEST, FORMAT_GT_A, FORMAT_GT_B FROM bcf_default ORDER BY POS, ID NULLS LAST")
rduckhts_bcf(con, "rt_vcf_gz", out_vcf_gz, overwrite = TRUE)
rduckhts_bcf(con, "rt_bcf", out_bcf, overwrite = TRUE)
rt_vcf_df <- DBI::dbGetQuery(con, "SELECT CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO_TEST, FORMAT_GT_A, FORMAT_GT_B FROM rt_vcf_gz ORDER BY POS, ID NULLS LAST")
rt_bcf_df <- DBI::dbGetQuery(con, "SELECT CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO_TEST, FORMAT_GT_A, FORMAT_GT_B FROM rt_bcf ORDER BY POS, ID NULLS LAST")
expect_equal(rt_vcf_df, orig_df)
expect_equal(rt_bcf_df, orig_df)

# 3. vcfexpress-style VEP lambda filter + patch STRUCT -> BCF
out_vep_bcf <- file.path(tmp_dir, "vep_missense.bcf")
DBI::dbExecute(con, sprintf(paste(
  "COPY (",
  "  SELECT RAW_RECORD,",
  "         {'id': CHROM || '-' || (POS - 1) || '-' || REF || '-' || ALT[1],",
  "          'filter': 'HighImpact',",
  "          'info': {'SQL_TAG': 'missense', 'SQL_HIT': TRUE}}",
  "  FROM read_bcf(%s, include_raw_record := TRUE)",
  "  WHERE list_bool_or(list_transform(VEP_Consequence, lambda c: c LIKE '%%missense%%'))",
  ") TO %s (",
  "  FORMAT bcf,",
  "  HEADER_FROM %s,",
  "  ADD_HEADER [",
  "    '##FILTER=<ID=HighImpact,Description=\"Filtered in SQL\">',",
  "    '##INFO=<ID=SQL_TAG,Number=1,Type=String,Description=\"Tag\">',",
  "    '##INFO=<ID=SQL_HIT,Number=0,Type=Flag,Description=\"Hit\">'",
  "  ]",
  ")"
), DBI::dbQuoteString(con, vep_path), DBI::dbQuoteString(con, out_vep_bcf), DBI::dbQuoteString(con, vep_path)))

vep_out <- DBI::dbGetQuery(con, sprintf(
  "SELECT count(*) AS n, count(*) FILTER (WHERE INFO_SQL_HIT AND INFO_SQL_TAG = 'missense') AS n_tagged FROM read_bcf(%s)",
  DBI::dbQuoteString(con, out_vep_bcf)
))
expect_identical(as.integer(vep_out$n), 15L)
expect_identical(as.integer(vep_out$n_tagged), 15L)

# 4. Mode 2 direct SQL sites/INFO export + OVERWRITE false guard
out_sites <- file.path(tmp_dir, "sites.vcf")
DBI::dbExecute(con, sprintf(paste(
  "COPY (",
  "  SELECT 'chr1', 100::BIGINT, 'rs1', 'A', ['G'], 42.5, ['PASS'], {'DP': 30, 'FLG': TRUE}",
  ") TO %s (",
  "  FORMAT vcf,",
  "  ADD_HEADER [",
  "    '##contig=<ID=chr1>',",
  "    '##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">',",
  "    '##INFO=<ID=FLG,Number=0,Type=Flag,Description=\"Flag\">'",
  "  ]",
  ")"
), DBI::dbQuoteString(con, out_sites)))

sites_df <- DBI::dbGetQuery(con, sprintf(
  "SELECT CHROM, POS, ID, REF, QUAL, INFO_DP, INFO_FLG FROM read_bcf(%s)",
  DBI::dbQuoteString(con, out_sites)
))
expect_identical(sites_df$CHROM, "chr1")
expect_identical(as.integer(sites_df$POS), 100L)
expect_identical(sites_df$ID, "rs1")
expect_equal(sites_df$QUAL, 42.5)
expect_identical(as.integer(sites_df$INFO_DP), 30L)
expect_true(sites_df$INFO_FLG)

expect_error(
  DBI::dbExecute(con, sprintf(
    "COPY (SELECT 'chr1', 200::BIGINT, 'A', 'T') TO %s (FORMAT vcf, ALLOW_OVERWRITE false)",
    DBI::dbQuoteString(con, out_sites)
  )),
  "already exists"
)

# 5. Header fingerprint mismatch rejects mismatched SAMPLES
expect_error(
  DBI::dbExecute(con, sprintf(paste(
    "COPY (SELECT RAW_RECORD FROM read_bcf(%s, samples := 'B', include_raw_record := TRUE) LIMIT 1)",
    "TO %s (FORMAT bcf, HEADER_FROM %s)"
  ), DBI::dbQuoteString(con, bcf_path), DBI::dbQuoteString(con, file.path(tmp_dir, "mismatch.bcf")),
     DBI::dbQuoteString(con, bcf_path))),
  "RAW_RECORD header fingerprint does not match HEADER_FROM"
)

# 6. enable_external_access = false refuses COPY FORMAT vcf and bcf
con_locked <- rduckhts_connect()
on.exit(DBI::dbDisconnect(con_locked, shutdown = TRUE), add = TRUE)
DBI::dbExecute(con_locked, "SET enable_external_access = false")

expect_error(
  DBI::dbExecute(con_locked, sprintf(
    "COPY (SELECT 'chr1', 1::BIGINT, 'A', 'G') TO %s (FORMAT vcf)",
    DBI::dbQuoteString(con_locked, file.path(tmp_dir, "blocked.vcf"))
  )),
  "disabled by configuration|external_access|COPY FORMAT vcf"
)
expect_error(
  DBI::dbExecute(con_locked, sprintf(
    "COPY (SELECT 'chr1', 1::BIGINT, 'A', 'G') TO %s (FORMAT bcf)",
    DBI::dbQuoteString(con_locked, file.path(tmp_dir, "blocked.bcf"))
  )),
  "disabled by configuration|external_access|COPY FORMAT bcf"
)
})
