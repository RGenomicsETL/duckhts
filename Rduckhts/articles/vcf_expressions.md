# Variant expressions and VCF/BCF export in SQL

Variant filtering tools such as
[`vcfexpress`](https://github.com/brentp/vcfexpress) embed a scripting
language so users can write anonymous functions over genotypes and
`FORMAT` fields, load reusable prelude scripts, inspect VEP `CSQ`
annotations, and write filtered or edited VCF/BCF output.

With DuckHTS and DuckDB, the same workflow composes directly in SQL:

| Workflow step | DuckHTS + DuckDB SQL |
|----|----|
| Anonymous functions over samples / alleles | DuckDB `lambda x: ...` with `list_transform`, `list_filter`, `list_bool_and`, `list_bool_or`, `list_zip` |
| Reusable preludes | `CREATE MACRO ...` (or `.read prelude.sql`) |
| VEP / SnpEff / BCSQ annotation parsing | Built into `read_bcf(...)` as typed `VEP_*` columns |
| Per-sample `GT` and `FORMAT` access | `read_geno(..., format_fields := [...])` or `read_bcf(..., tidy_format := TRUE)` |
| Lossless VCF/BCF filtering, field patching, and export | `read_bcf(..., include_raw_record := TRUE)` + `COPY ... TO ... (FORMAT vcf \| FORMAT bcf)` |
| Tabular / analytical export | Built-in DuckDB `COPY` (BED / TSV / JSON / Parquet) and `duckhts_bcf_convert_parquet_sql` |

Every example below runs deterministically on the small fixtures bundled
with `Rduckhts`.

## Setup

``` r
library(DBI)
library(Rduckhts)

con <- rduckhts_connect()

bcf_path <- system.file("extdata", "vcf_file.bcf", package = "Rduckhts", mustWork = TRUE)
geno_path <- system.file("extdata", "geno_format.bcf", package = "Rduckhts", mustWork = TRUE)
vep_path <- system.file("extdata", "test_vep.vcf", package = "Rduckhts", mustWork = TRUE)
```

## 1. SQL “preludes” with `CREATE MACRO`

Reusable helpers for allele counting, log10 genotype-likelihood
posterior probabilities, and 1-df Hardy–Weinberg chi-square p-values are
plain DuckDB macros:

``` r
invisible(dbExecute(con, "
  CREATE OR REPLACE MACRO gt_alts(alleles) AS
    len(list_filter(alleles, lambda a: a IS NOT NULL AND a > 0));

  CREATE OR REPLACE MACRO genotype_prob(gl, alts) AS
    CASE
      WHEN gl IS NULL OR alts < 0 OR len(gl) < 3 OR alts >= len(gl) THEN 0.0
      ELSE pow(10.0, gl[alts + 1]) / list_sum(list_transform(gl, lambda x: pow(10.0, x)))
    END;

  CREATE OR REPLACE MACRO erfc_poly(t, x) AS
    ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592)
    * t * exp(-(x * x));

  CREATE OR REPLACE MACRO erfc_as(x) AS
    CASE
      WHEN x < 0 THEN 2.0 - erfc_poly(1.0 / (1.0 + 0.3275911 * (-x)), -x)
      ELSE erfc_poly(1.0 / (1.0 + 0.3275911 * x), x)
    END;

  CREATE OR REPLACE MACRO hwe_chi2_p(hom_ref, het, hom_alt) AS (
    SELECT
      CASE WHEN n = 0 THEN NULL
      ELSE erfc_as(sqrt((
        CASE WHEN e0 > 0 THEN pow(hom_ref - e0, 2) / e0 ELSE 0 END +
        CASE WHEN e1 > 0 THEN pow(het     - e1, 2) / e1 ELSE 0 END +
        CASE WHEN e2 > 0 THEN pow(hom_alt - e2, 2) / e2 ELSE 0 END
      ) / 2.0)) / 2.0
      END
    FROM (
      SELECT n,
             (1.0 - aaf) * (1.0 - aaf) * n AS e0,
             2.0 * (1.0 - aaf) * aaf * n   AS e1,
             aaf * aaf * n                 AS e2
      FROM (
        SELECT (hom_ref + het + hom_alt)::DOUBLE AS n,
               CASE WHEN hom_ref + het + hom_alt > 0
                    THEN (het + 2.0 * hom_alt) / (2.0 * (hom_ref + het + hom_alt))
                    ELSE 0.0 END AS aaf
      )
    )
  );
"))

dbGetQuery(con, "
  SELECT
    round(genotype_prob([-6.3, -2.1, 0.0], 0), 10) AS p_hom_ref,
    round(genotype_prob([-6.3, -2.1, 0.0], 1), 10) AS p_het,
    round(genotype_prob([-6.3, -2.1, 0.0], 2), 10) AS p_hom_alt,
    round(hwe_chi2_p(4, 4, 2), 6)                  AS hwe_balanced,
    round(hwe_chi2_p(2, 0, 4), 6)                  AS hwe_unbalanced;
")
```

    ##   p_hom_ref      p_het p_hom_alt hwe_balanced hwe_unbalanced
    ## 1 4.972e-07 0.00788068 0.9921188     0.299081       0.007153

## 2. Lambdas over structured genotypes and sample groups

`read_geno(..., format_fields := [...])` exposes arbitrary-ploidy
genotypes and requested `FORMAT` fields as typed structs per sample, so
`list_transform` and `list_bool_and` evaluate per-sample predicates in
one scan:

``` r
dbGetQuery(con, sprintf("
  SELECT
    CHROM, POS, ID,
    list_transform(calls, lambda c: gt_alts(c.alleles)) AS alt_counts,
    list_transform(calls, lambda c: c.format.DP)        AS dps
  FROM read_geno(%s, format_fields := ['DP'])
  WHERE list_bool_or(list_transform(calls, lambda c: c.format.DP IS NOT NULL AND c.format.DP >= 10))
", dbQuoteString(con, geno_path)))
```

    ##   CHROM POS    ID alt_counts    dps
    ## 1  chrG  10 multi       0, 2 15, 10
    ## 2  chrG  30 no_gt     NA, NA 17, NA
    ## 3  chrG  30 no_gt     NA, NA 17, NA

Sample-group predicates (carried in one group of samples, absent in
another) read cleanly in `tidy_format := TRUE` using sample names
directly:

``` r
dbGetQuery(con, sprintf("
  SELECT
    CHROM, POS, REF, ALT[1] AS ALT,
    string_agg(SAMPLE_ID || ':' || FORMAT_GT, ', ' ORDER BY SAMPLE_ID) AS calls
  FROM read_bcf(%s, tidy_format := TRUE)
  GROUP BY CHROM, POS, REF, ALT
  HAVING bool_and(
    CASE
      WHEN SAMPLE_ID = 'A' THEN FORMAT_GT NOT IN ('0/0', '0|0', './.', '.|.')
      ELSE FORMAT_GT IN ('0/0', '0|0')
    END
  )
  ORDER BY POS
  LIMIT 5
", dbQuoteString(con, bcf_path)))
```

    ## [1] CHROM POS   REF   ALT   calls
    ## <0 rows> (or 0-length row.names)

## 3. Native VEP `CSQ` filtering with lambdas

`read_bcf()` parses `INFO/CSQ` (as well as `ANN` and `BCSQ`) into
parallel typed `VEP_*` columns. `list_zip` + `list_filter` selects
matching transcripts without a separate parser:

``` r
dbGetQuery(con, sprintf("
  SELECT
    CHROM, POS, REF, ALT[1] AS ALT,
    list_distinct(list_transform(
      list_filter(
        list_zip(VEP_SYMBOL, VEP_Consequence),
        lambda t: t[2] LIKE '%%missense%%'
      ),
      lambda t: t[1] || ':' || t[2]
    )) AS missense_hits
  FROM read_bcf(%s)
  WHERE list_bool_or(list_transform(VEP_Consequence, lambda c: c LIKE '%%missense%%'))
  LIMIT 5
", dbQuoteString(con, vep_path)))
```

    ##   CHROM   POS REF ALT          missense_hits
    ## 1     1 69428   T   G OR4F5:missense_variant
    ## 2     1 69496   G   A OR4F5:missense_variant
    ## 3     1 69511   A   G OR4F5:missense_variant
    ## 4     1 69559   G   A OR4F5:missense_variant
    ## 5     1 69569   T   C OR4F5:missense_variant

## 4. Lossless VCF/BCF filtering and field patching with `COPY ... (FORMAT vcf | bcf)`

Passing `include_raw_record := TRUE` to `read_bcf()` adds
`RAW_RECORD BLOB`, which carries the htslib-packed BCF record payload
and a header-dictionary fingerprint. `COPY ... TO ... (FORMAT vcf)` and
`(FORMAT bcf)` write those records back losslessly — keeping all `INFO`
and sample `FORMAT`/`GT` blocks untouched — while an optional second
`patch STRUCT(...)` column updates `pos`, `id`, `ref`, `alt`, `qual`,
`filter`, or `info` fields.

### Filter and patch `ID`, `FILTER`, and `INFO` to BGZF `.vcf.gz` and `.bcf`

``` r
out_bcf <- tempfile("patched_", fileext = ".bcf")
out_vcf_gz <- tempfile("vep_missense_", fileext = ".vcf.gz")

invisible(dbExecute(con, sprintf("
  COPY (
    SELECT
      RAW_RECORD,
      {
        'id': CHROM || '-' || (POS - 1) || '-' || REF || '-' || ALT[1],
        'filter': CASE WHEN QUAL < 20 THEN ['LowQual'] ELSE FILTER END,
        'info': {'LOWQ_FLAG': QUAL < 20}
      }
    FROM read_bcf(%s, include_raw_record := TRUE, include_file_offset := TRUE)
    ORDER BY FILE_OFFSET
  ) TO %s (
    FORMAT bcf,
    HEADER_FROM %s,
    ADD_HEADER [
      '##FILTER=<ID=LowQual,Description=\"QUAL < 20\">',
      '##INFO=<ID=LOWQ_FLAG,Number=0,Type=Flag,Description=\"Tagged in SQL\">'
    ]
  )
", dbQuoteString(con, bcf_path), dbQuoteString(con, out_bcf), dbQuoteString(con, bcf_path))))

dbGetQuery(con, sprintf("
  SELECT CHROM, POS, ID, round(QUAL, 2) AS QUAL, FILTER, INFO_LOWQ_FLAG, FORMAT_GT_A, FORMAT_GT_B
  FROM read_bcf(%s)
  LIMIT 5
", dbQuoteString(con, out_bcf)))
```

    ##   CHROM     POS               ID  QUAL  FILTER INFO_LOWQ_FLAG FORMAT_GT_A
    ## 1     1 3000150    1-3000149-C-T  59.2    PASS          FALSE         0/1
    ## 2     1 3000151    1-3000150-C-T  59.2    PASS          FALSE         0/1
    ## 3     1 3062915 1-3062914-GTTT-G  12.9 LowQual           TRUE         0/1
    ## 4     1 3062915    1-3062914-G-T  12.6 LowQual           TRUE         0/1
    ## 5     1 3106154 1-3106153-CAAA-C 342.0    PASS          FALSE         0/1
    ##   FORMAT_GT_B
    ## 1         0/1
    ## 2         0/1
    ## 3         0/1
    ## 4           2
    ## 5         0/1

``` r
invisible(dbExecute(con, sprintf("
  COPY (
    SELECT RAW_RECORD
    FROM read_bcf(%s, include_raw_record := TRUE)
    WHERE list_bool_or(list_transform(VEP_Consequence, lambda c: c LIKE '%%missense%%'))
  ) TO %s (
    FORMAT vcf,
    HEADER_FROM %s
  )
", dbQuoteString(con, vep_path), dbQuoteString(con, out_vcf_gz), dbQuoteString(con, vep_path))))

dbGetQuery(con, sprintf("SELECT count(*) AS n_written FROM read_bcf(%s)", dbQuoteString(con, out_vcf_gz)))
```

    ##   n_written
    ## 1        15

### Direct SQL sites/INFO export (Mode 2)

You can also export freshly constructed SQL tables as sites-only VCF or
BCF without `RAW_RECORD`, passing 4, 7, or 8 columns (`INFO` as a typed
`STRUCT` or raw `VARCHAR`):

``` r
out_sites <- tempfile("sites_", fileext = ".vcf")

invisible(dbExecute(con, sprintf("
  COPY (
    SELECT * FROM (VALUES
      ('chr1', 100::BIGINT, 'rs1', 'A', ['G'], 50.5, ['PASS'], {'DP': 40, 'REVIEW': TRUE}),
      ('chr1', 250::BIGINT, NULL,  'C', ['T'], 12.0, ['PASS'], {'DP': 8,  'REVIEW': FALSE})
    ) t(chrom, pos, id, ref, alt, qual, flt, info)
  ) TO %s (
    FORMAT vcf,
    ADD_HEADER [
      '##contig=<ID=chr1>',
      '##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">',
      '##INFO=<ID=REVIEW,Number=0,Type=Flag,Description=\"Flagged in SQL\">'
    ]
  )
", dbQuoteString(con, out_sites))))

cat(readLines(out_sites), sep = "\n")
```

    ## ##fileformat=VCFv4.2
    ## ##FILTER=<ID=PASS,Description="All filters passed">
    ## ##contig=<ID=chr1>
    ## ##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
    ## ##INFO=<ID=REVIEW,Number=0,Type=Flag,Description="Flagged in SQL">
    ## #CHROM   POS ID  REF ALT QUAL    FILTER  INFO
    ## chr1 100 rs1 A   G   50.5    PASS    DP=40;REVIEW
    ## chr1 250     C   T   12  PASS    DP=8

``` r
unlink(c(out_bcf, out_vcf_gz, out_sites))
```

### Piping to Unix tools and polyglot DuckDB extensions

From the DuckDB CLI, writing to `'/dev/stdout'` (with
`COMPRESSION 'uncompressed'` for BCF) pipes directly into `bcftools` or
`bgzip`:

``` sql
COPY (
  SELECT RAW_RECORD
  FROM read_bcf('cohort.vcf.gz', include_raw_record := TRUE)
  WHERE QUAL >= 30
) TO '/dev/stdout' (
  FORMAT bcf,
  HEADER_FROM 'cohort.vcf.gz',
  COMPRESSION 'uncompressed'
);
```

Because DuckHTS stays a library-first extension with no baked-in
scripting runtime, specialised UDFs can still be composed alongside it
via DuckDB’s extension ecosystem (such as `luajit`, `quickjs`, or
`ducktinycc` for inline C JIT) while keeping the same SQL query and
`COPY ... (FORMAT vcf|bcf)` output contract.
