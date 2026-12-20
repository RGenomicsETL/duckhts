# DuckHTS Extension News

# duckhts 2.1.0.9000 (2.2.0 preview)

- Added native DuckDB `COPY ... TO '<path>' (FORMAT vcf)` and `(FORMAT bcf)` writers
  backed by htslib (`src/bcf_copy.c`), alongside an opt-in `include_raw_record := TRUE`
  parameter on `read_bcf()` that exposes `RAW_RECORD BLOB` (htslib-packed BCF record
  bytes plus an FNV-1a header-dictionary fingerprint).
  - **Mode 1 (record passthrough + optional patch STRUCT):** accepts `(RAW_RECORD)` or
    `(RAW_RECORD, patch STRUCT(...))` with `HEADER_FROM` (and optional `SAMPLES`),
    preserving INFO and sample FORMAT/GT payloads losslessly while selectively updating
    `pos`, `id`, `ref`, `alt`, `qual`, `filter`, or typed `info` subfields.
  - **Mode 2 (direct SQL sites/INFO):** accepts 4, 7, or 8 columns
    `(CHROM, POS, [ID,] REF, ALT [, QUAL, FILTER [, INFO]])` where `INFO` is a raw VCF
    string or typed `STRUCT`, with optional `HEADER_FROM` (sample columns stripped).
  - Supports `HEADER_FROM` (alias `HEADER_VCF`), `SAMPLES`, `ADD_HEADER` (single line or
    list), `COMPRESSION` (`auto`, `bgzf`, `uncompressed`), `THREADS`, `ALLOW_OVERWRITE`, atomic
    staged file publishing, `/dev/stdout` / `-` streaming, `SET duckhts_file_system` for
    `HEADER_FROM`, and refuses to bind while `SET enable_external_access = false`.

# duckhts 2.1.0

- While `SET enable_external_access = false`, the functions that write files refuse
  to bind on either `duckhts_file_system` route, with an error that names the
  function, as DuckDB's `COPY ... TO` does: `bgzip`, `bgunzip`, `bam_index`,
  `bcf_index`, `tabix_index`, `fasta_index`, `duckhts_mosdepth`,
  `duckhts_samtools_idxstats`, `genbank_to_fasta`, and `bcftools_score` with
  `log_path`. Their output is written outside DuckDB's file system, so
  `allowed_directories` does not govern it.
- Filter expressions (`include`, `exclude` of `bcftools_score`) follow bcftools 1.25
  `filter.c`, carried over from 1.23 with the DuckHTS changes kept: `!~` tests its
  pattern instead of passing every record, and MAF and MAC count each allele of a
  multiallelic site. `bcftools_norm_row` and `duckhts_bcftools_norm` follow bcftools
  1.25 `norm`: an IUPAC code in the FASTA reads as the first base it stands for,
  `<DEL>` and `<DUP>` take their length from END or SVLEN as htslib does, a single
  breakend passes through as Breakend, and a multiallelic row with a symbolic ALT
  passes through as SymbolicAllele. New SQL tests compare both with bcftools 1.25.
- The vendored htslib is 1.25, with its fixes to index loading, multi-region iterator
  cleanup, FORMAT strings with NUL bytes and CRAM decoding. A multi-region iterator now
  owns its region list also when it fails, as htslib 1.25 documents; the local patch
  that kept the list with the caller is dropped, and `bcf_scan.c` and
  `somalier_bam_extract_sql.c` free nothing after a failure. A new local patch loads
  the compressed `.crai` of a CRAM without records, which htslib 1.25 rejects, so a
  region query on such a CRAM works with its index. The backport of htslib d24ed09
  (tabix parses only the columns that locate a record) stays, since 1.25 does not
  contain it. `duckhts_roh_af_table_bcftools` follows htslib 1.25 in classing a single
  breakend allele (`A.`, `.A`) as BND, not as an indel.
- With `SET duckhts_file_system = 'duckdb'`, the search for an index beside the file
  takes a candidate only when htslib detects in it the format its suffix names (CSI, TBI,
  BAI or CRAI). In duckdb-wasm a missing name opens as a one-byte file
  (https://github.com/duckdb/duckdb-wasm/issues/2332), so the absent `.csi` hid the
  registered `.tbi` or `.bai` and region queries failed without `index_path`. A browser
  test now covers the route.
- The vcpkg manifest enables its `deflate` feature by default, so community extension
  binaries link htslib against libdeflate for BGZF and index (de)compression
  (https://github.com/RGenomicsETL/duckhts/issues/369). When CMake finds no libdeflate,
  it passes `--without-libdeflate` to htslib's configure, which ignores
  `--disable-libdeflate` and would still link a libdeflate it finds.
- `bcftools_munge_row` and `bcftools_liftover` are volatile. `PREPARE` and `EXPLAIN` of a
  call whose arguments are all constants read no file and build no `.fai`; the query does
  that when it runs. DuckDB evaluates each written call of a volatile function, so SQL
  that repeats one call to read several fields runs the function once for each: call it
  once in a subquery and read the fields of that result, as `duckhts_munge` and
  `duckhts_liftover` do. `bcftools_norm_row` is not volatile, because
  `duckhts_bcftools_norm` writes its call once for each output field and relies on DuckDB
  to evaluate identical calls once; a call of it with all-constant arguments is evaluated
  at planning, where it reads the FASTA and, with `duckhts_file_system = 'htslib'`, builds
  a missing `.fai`.
- The browser test lane (`make wasm-playwright-test`, `wasm-playwright.yml`) runs on
  duckdb-wasm `1.33.1-dev119.0` (DuckDB v2.0.0), the first lane runtime that loads the
  v1.5.6 C API extension. Its `base` bundle replaces `eh`: the staging script pins
  sha256 for `duckdb-browser.mjs`, `duckdb-browser-base.worker.js` and `duckdb-base.wasm`,
  and the local build image uses Emscripten 6.0.9. The wasm side module no longer imports
  `orig$lseek`, `orig$ftruncate`, `orig$strtoll`, `orig$strtoull`, `orig$atoll` or
  `orig$time`, which this duckdb-wasm does not export; it binds the plain i64 symbols.

- `SET duckhts_remote_block_size = N` sets the bytes htslib asks for in each read of a
  remote file, in every reader and on either file-access route, from 131072 to 268435456.
  The default, 0, keeps the size DuckHTS chooses by scan type. A value outside that range
  is an error that names the function.
- **Every reader can read through the DuckDB file system.** After
  `SET duckhts_file_system = 'duckdb'`, the alignment, VCF/BCF, tabix, GFF/GTF, BED,
  FASTA/FASTQ, GenBank and bigWig readers, the coverage, counting and metadata functions,
  `bcftools_score`, `bcftools_liftover`, `bcftools_norm_row` and `bcftools_munge_row` open
  their inputs through the file system of the connection, by an htslib file backend built on the DuckDB 1.5.6 C API. That covers
  the data file, its index, a FASTA with its `.fai` and `.gzi`, and the reference given to
  an alignment reader, CRAM included. DuckDB secrets, `enable_external_access`, httpfs and
  registered file systems then apply. The include and exclude expressions of
  `bcftools_score` read a `@file` sample list the same way. An error opening a data file
  ends with DuckDB's reason; `duckhts_somalier_bam_counts`, a CRAM reference and an
  unreadable `index_path` report their own text. The `panel_parquet` of
  `duckhts_somalier_bam_counts` is read under the connection's `enable_external_access`,
  `allowed_directories` and `allowed_paths`. The route is
  read-only: it looks for an index beside the file only, before the query string of a URL,
  never reads or writes the working directory while it does, and does not build a missing
  index, so `bcftools_liftover`,
  `bcftools_norm_row` and `bcftools_munge_row` fail on a FASTA without a `.fai` where
  htslib's file access builds one. A FASTA those three open through the DuckDB file system
  is closed when the query ends; with htslib's file access it stays open for later
  queries. Writers and index builders (`bgunzip`, `bam_index`, `bcf_index`, `tabix_index`,
  `fasta_index`) and everything a function writes keep htslib's file access; `bgzip`, and
  the `columns_file` and a summaries directory of `bcftools_score`, open local files with
  the C library. The default, `'htslib'`, is unchanged. "File access" under `read_bam` in the
  function reference states the contract.
  One module, `src/hts_file_access.c`, opens every input and index for both file systems;
  `make test-file-access-guard` fails when another source file calls a function that opens
  a file by name, from htslib, libBigWig or the C library, without an allow marker. `make test-duckdb-file-system` compares both routes for every reader on the
  committed fixtures, on full scans, region and index paths, and failing opens.
  `benchmarks/benchmark_duckdb_file_system.md` measures both routes for `read_bam` over
  HTTP on a loopback server; the other readers are not measured. For `read_bam`, the two
  routes take the same time on a local file. Over HTTP the DuckDB route is slower, and
  with DuckDB 2.0.0 much slower once each request has latency: there it sends one closed range per htslib block, 128 requests for a 10 Mb region where
  htslib's libcurl backend sends 22. With DuckDB 1.5.6 it sends 16. The report also
  measures `duckhts_remote_block_size` from 128 KiB to 64 MiB on both versions: on DuckDB
  2.0.0, 16 MiB cuts that region from 4.7 s to 1.4 s at 20 ms per request, and 128 KiB
  raises it to 20.7 s.
- **DuckDB 1.5.6 or newer is required.** The extension is built for the stable DuckDB C
  API v1.5.6, the last version of the v1 C API, in place of v1.2.0. DuckDB 1.5.0 to 1.5.5
  refuse to load it with an error that names both versions; DuckDB 1.5.6 and 2.0 load it.
  The vendored headers in `duckdb_capi/` are the unmodified v1.5.6 ones, and CMake stops
  the build when `TARGET_DUCKDB_VERSION` and the header's default API version differ.
  duckdb-wasm builds that embed a DuckDB older than 1.5.6, including `1.33.1-dev57.0`, do
  not load this extension.

- On Linux, the extension binds every reference to its bundled htslib at link time,
  lookup tables as well as functions. A host process that defines the same symbols, such
  as another htslib's `seq_nt16_str`, no longer changes DuckHTS results: with such a host,
  `read_fastq` returned the host table's characters for every base.
  `make test-extension-symbols` loads the extension beside a library that defines `hopen`
  and `seq_nt16_str` and checks the decoded reads.

- The `duckhts_mosdepth` catalog entry states that `processing_threads` of 0 or 1
  processes contigs sequentially; parallel contig workers start above 1.
- The catalog `returns` of twelve STRUCT-returning scalar and aggregate functions lists
  their fields and types (for example `duckhts_fastq_qc`, `reverse_variantkey`,
  `bcftools_norm_row` and `sam_flag_bits`). The R catalog test checks every scalar and
  aggregate `returns` against the type DuckDB registers.
- Catalog corrections checked against the source: `read_bed` skips any line that starts
  with `track` or `browser`, including a data line with such a chrom; `duckhts_roh`
  analyses a record such as ALT `[G, <*>]`; `bcf_index` defaults to `min_shift` 14 (CSI)
  for `.bcf` paths; `read_genbank` builds gene IDs from `/locus_tag` or else `/gene` and
  percent-encodes control characters; the `duckhts_depth_bins` scale includes
  `high_ratio` bins; and VariantKey also codes `XT` and `YT` as 23 and 24.
- A `functions.yaml` entry can set `details_from` to another entry's name to use that
  entry's `details` sections, followed by any headings of its own. Seventeen variant
  entries (`_map`, `_ref`, `_labelled`, the index and Parquet-conversion families, and
  the CIGAR helpers) use it in place of copied text. `scripts/render_function_catalog.py`
  rejects a missing target, a chain, and a repeated heading; the rendered reference is
  byte-identical.

- `read_bed` splits each line at its tabs once, up to the last projected column, and
  parses integer fields in place. Before, each projected column searched the line from
  its first byte, a separate pass counted the fields, and each integer was copied before
  `strtoll()` parsed it. Rows, NULLs and errors are unchanged. Integer fields follow
  `strtoll()` rules for the C locale whatever the locale of the host process.
  `make test-bed-line` compares the parser with `strtoll()` and the splitter with a
  `strchr()` walk.
- On Linux, a host process that carries its own htslib could replace functions of the
  htslib bundled in the extension, because the dynamic loader resolved the extension's
  internal calls against the host first. The extension now binds its own function calls
  at link time (`-Bsymbolic-functions`). `make test-extension-symbols` checks that no
  function defined in the extension is reached through a dynamic relocation, and links a
  host program with its own `hopen()` to confirm the bundled `hts_open()` does not call
  it. The exported symbols are unchanged. Not covered: macOS and Windows builds, which
  were not examined, and the R package build, which links htslib as a shared library.
- The R package build reads the DuckDB C API version for the extension footer from the
  bundled `duckdb_extension.h`. The previous shell parse matched a preprocessor guard
  line and always fell back to a hardcoded `v1.2.0`. The stamped version is unchanged.

- The optional GitHub mirror of R-universe R package binaries is now manual-only.
  Existing release assets are retained; the mirror is not a per-commit archive.
  Normal CRAN/R-universe installation and signed DuckDB extension distribution
  are unchanged.
- Manual R-universe mirror refreshes retain existing binaries and verify every
  downloaded release asset before updating the version pointer. Conflicting or
  unvalidated assets for the same package version stop publication for inspection.
- `benchmarks/benchmark_fragment_bin_counts.md` counts BED fragments by tile and cell
  barcode in SQL, with barcode selection, blacklisting and a sparse tile by cell matrix, on
  simulated single-cell fragments. At 4M fragments its queries match `bedtools intersect`
  plus `data.table` on every row, and so do the dbplyr and duckplyr counts. At 4 threads
  on 16M fragments, `one_bin` takes 4.68 s from an indexed `read_bed` file and 1.24 s from
  Parquet. `read_bed` is a single-threaded scan, so the query above it runs on one thread,
  and it also decompresses and parses text. Without a tabix index `read_bed` gives the
  planner no row estimate, and `tile_cell` peaks at 1,933 MiB against 673 MiB. Only the
  fragment count is scaled. Rducks runs an R rule inside the query. duckplyr needs four of
  its macros defined on the Rduckhts connection, because its own connection cannot load
  the unsigned bundled extension.

- `test/sql/score_reference.sql` computes `bcftools_score`'s GT and DS scores as one SQL
  query over `read_geno`, `read_bcf_samples`, `read_hts_header`, `read_tabix` and, for the
  summary header line and region/target files, `read_csv`, taking its inputs through
  session variables. `test/sql/score_sql_parity.test` compares it with the native function
  on 210 cases: the eight column presets, `#CHR`/`#ID` summary headers, indexed summaries,
  PRS file names (including one ending in `_CNT`), ID and position matching with native
  integer position syntax, thresholds with the log-p to P fallback, NaN
  dosages, samples, FILTER selection, region and target strings in htslib coordinate syntax
  (including contig names with colons) and files (BED, TSV, one expression per line, or no
  data rows) with their overlap modes, and the upstream multiallelic behaviour. Counts must match exactly; scores within a
  float32 summation bound derived for each case. HDS/AP/GP/AS, GWAS-VCF summaries and
  include/exclude expressions are outside the reference. A p-value within float32 `log10f`
  rounding of a `q_score_thr` threshold is an error, because native's choice there depends
  on the platform libm; weights converted from odds ratios widen the bound by native
  `logf`'s rounding. Under ID matching, a summary row without an ID is an error when the
  VCF also has records without IDs, because native matches a literal `.`. A summary whose
  first data row is shorter than the mapped header fields is an error, because `read_tabix`
  takes its column count from that row. A summary row with an empty field before a later
  field, or with a carriage return, is an error, because native collapses tab runs and
  `read_tabix` keeps every position. Like native, it rejects thresholds that repeat or
  format to the same column-name suffix, and headers without effect allele and weight
  columns even when the summary has no data rows. The parity comparator picks exact or
  bounded comparison from each column's type, not its name, and the benchmark's scaling
  gate checks the finiteness of every PRS score, not only the last. `benchmarks/benchmark_score.md` times it beside
  the native function
  and `bcftools +score`: at 500,000 variants × 100 samples, 19.4 s against 0.98 s native
  and 1.17 s upstream. Its 1×/2×/4× ladders of variants, samples and PRS files have time
  exponents of at most 1.0, and SQL peak RSS grows with variants × PRS files, not samples
  (739 MiB at 1,000,000 variants).
- `read_bcf` parses only the VCF fields that selected columns read, by setting htslib's
  `max_unpack` from the projection. A site-only scan of the 2,504-sample 1000 Genomes
  chr22 VCF parses no genotypes; results are unchanged. A text VCF field that no selected
  column reads is not checked, so its syntax and decode errors are not reported; read,
  decompression and allocation failures always error.
- The vendored htslib 1.24 carries a backport of htslib d24ed09 (2026-10-27): tabix
  stops parsing a record once the columns that locate it have been seen, instead of
  scanning every sample column of a VCF line. With the projection change above, a
  site-only region scan of the 2,504-sample chr22 VCF spent 65% of its time there.
- CRAM decoding is limited to the fields each function uses in `read_bam` (now also read
  names only when selected, MAPQ and mate fields only when selected or needed to link
  mates for generated read names), `bam_bin_counts`,
  `duckhts_bam_bed_coverage` and `read_pileup`. One helper, `duckhts_cram_require_fields`,
  sets them, keeps the mate fields CRAM 1.x needs for flag reconstruction, and replaces
  the hand-written calls in insert-size counts and idxstats; idxstats now reports a
  failure to configure CRAM.
- `bcftools_score` parses its `regions`, `targets` and region-file lists once, into sorted
  merged intervals, instead of re-parsing the whole list for every VCF record. A
  50,000-interval list on a synthetic VCF fell from 224 s to 0.112 s; the region and overlap
  semantics are unchanged.
- `duckhts_mosdepth(use_median := TRUE)` clears and scans only the depth counters a window
  used instead of all 65,536 per window; output files are byte-identical.
- Errors that were lost or reported as success:
  - `read_tabix`, `read_bed`, the `fasta_nuc` BED input and alignment-backed `read_fastq`/
    `read_fasta` treated an htslib read failure as end of file and returned a shorter
    result. They now fail with the path, line and htslib status, whatever `read_bed`'s
    `error_policy`, which covers only short lines.
  - `fasta_nuc` treated an allocation failure while reading a BED interval as the end of
    the BED file.
  - A failed macro-digest step during `LOAD` replaced DuckDB's error with a generic one and
    did not free the result.
  - A failing bigWig scan could return the rows of a partly filled chunk with its error.
  - `bcftools_norm_row` could return a passthrough result after failing to copy REF or ALT.
  - `bcftools_score` leaked a marker's allele on rows it skipped, dropped markers or rows when
    an allocation failed, and returned the markers read so far when a TSV or GWAS-VCF summary
    could not be read. Allocation and read failures now stop the query, naming the summary
    file and line; rows skipped for their data (missing allele or effect, unknown contig) are
    still skipped.
  - Messages from the reference cache, `read_bam`, `read_tabix` and the sequence readers now
    name the function and path, and keep long mate names instead of truncating them.
- `read_bcf(..., duplicate_names := 'suffix')` reads VCF/BCF files whose INFO keys,
  FORMAT keys or sample IDs differ only in case, such as `DP` and `dp` or samples `s1`
  and `S1`. VCF 4.3 and 4.5 allow them, while DuckDB column names ignore case. The first
  name in header order is kept and each later one becomes `name__2`, `name__3`. The
  default, `'error'`, still rejects such a schema at bind, now with a message naming both
  columns and the option instead of DuckDB's duplicate-column error. The same check
  catches wide FORMAT names that repeat because keys and sample IDs may contain `_`
  (key `A_B` with sample `C`, key `A` with sample `B_C`), and long names are no longer
  cut at 255 or 511 bytes.
- One bind-time helper, `src/column_names.c`, now checks result column names the way
  DuckDB compares them, for `read_bcf`, the GFF/GTF/GenBank `attributes` columns,
  `read_bam` named tags and `bcftools_score` output columns. `bcftools_score` now rejects
  PRS names that differ only in case with its own message instead of DuckDB's. Collision
  messages read "`A` and `B` name the same column (column names ignore case)".
- `src/include/duckhts_bind_params.h` reads named parameters for `read_bcf`,
  `duckhts_mosdepth` and `bcftools_score`, replacing 50 hand-written
  read/check/destroy blocks; the first of the shared host helpers that will separate the
  DuckDB C API from reader code. Their string parameters now report an allocation
  failure instead of being treated as absent.
- Fixes from a review of the whole first-party C tree. Each fix has a regression test
  that fails on the previous code.
  - Inputs that crashed or hung the host process now return errors:
    `duckhts_samtools_idxstats` and `bam_bin_counts` with an index holding fewer
    references than the BAM header; `reverse_variantkey` on a key whose REF/ALT length
    fields cannot come from `variantkey()` (stack overflow); `bcftools_score` with DS, AP
    or GP values that do not match the allele count (heap overflow); malformed
    include/exclude expressions such as `'="."'` (out-of-bounds token reads inherited from
    bcftools 1.23); `fasta_nuc(bin_width := ...)` on a FASTA with no sequences;
    `bam_index`, `bcf_index` and `tabix_index` with `min_shift` outside 0–30, the range
    `bcftools index -m` accepts (`min_shift := 100` looped forever); and a `LOAD` whose
    macro registration failed after taking its lock, which left every later `LOAD` in the
    process waiting.
  - Errors that were reported as success or as end of data: sequential
    `duckhts_mosdepth` reported success after a contig failed; `duckhts_bam_bed_coverage`
    and `read_pileup` treated an alignment decode error as the end of the data;
    `bgzip(p, output_path := p, overwrite := TRUE, keep := FALSE)` deleted the input and
    reported success, and input/output aliases are now rejected by file identity; and
    `overwrite := TRUE` deleted the existing output before writing, so a failed mosdepth,
    idxstats or bgzip run lost both. Replacements are now written beside the destination
    and renamed into place only after the writer and its indexes succeed.
  - Wrong rows or values:
    - parallel full scans of indexed BAM and BCF files dropped records with a reference
      and position 0, so they disagreed with `scan_mode := 'sequential'`;
    - `region := 'chr1:1,000-1,500'` split on the thousands separators and read the
      whole contig;
    - `read_hts_index` named TBI/CSI contigs by header order instead of index order;
    - VariantKey and RegionKey chromosome codes above 31 wrapped onto other
      chromosomes (`chr33` gave the key of `chr1`) and now return NULL;
    - a full `read_fasta` scan uppercased soft-masked bases and turned IUPAC codes into
      N, while a region query returned the raw text;
    - `read_fastq` and `read_fasta` rejected valid files that htslib's format sniffer
      refuses, such as a FASTQ whose first read has a `.` and protein FASTA;
    - `input_quality_encoding := 'auto'` guessed phred64 from ambiguous qualities (all
      `I`, so Q40 became Q9) and failed on zero-length reads; ambiguous evidence is now
      an error asking for an explicit encoding;
    - standard BAM tag columns invented values when a tag's stored type differed from
      its declared type, such as `NM:Z:abc` as 0;
    - `bam_bin_counts(rmdup := 'streaming')` repaired only the first record of each
      contig and could report negative GC bases;
    - `bcftools_liftover` read the base before contig position 1 and returned
      deletions there as insertions;
    - `bcftools_norm_row` left-aligned records mixing `*` with real ALTs, which
      bcftools 1.23 returns unchanged, and did not check REF on REF-only records;
    - unparseable or overflowing CSQ/ANN/BCSQ numeric subfields became numbers;
    - `bcftools_score` read BED region and target files as 1-based and could not
      parse quoted contig names such as HLA alleles;
    - `read_bcf` printed an integer-missing GT allele as `-65`, failed on a BCF with
      gaps in contig IDX, and silently dropped the typed columns of a CSQ header with
      more than 256 fields;
    - GFF/GTF in non-strict mode turned a `.` coordinate into 0;
    - `read_tabix(column_types := 'INTEGER')`, `bcftools_munge_row` positions,
      `extend_regionkey` sizes, `duckhts_bam_bed_coverage` depth thresholds and
      depth-state copy numbers wrapped out-of-range values.
  - `read_hts_header`, `read_hts_index` and `read_hts_index_spans` read their file at
    execution, not at bind, so `EXPLAIN` does not open it and a prepared statement sees
    the file as it is at each execution. Tabix and interval scans fill DuckDB's vector
    size instead of a fixed 2,048 rows.
  - Removed parameters that did nothing: `read_gff`/`read_gtf` `header`,
    `header_names`, `column_types` and `auto_detect` (also from
    `duckhts_gff_convert_parquet_sql`), and `duckhts_bam_bed_coverage`
    `bed_index_path`, `fragment_mode` and `processing_threads`.
  - `duckhts_cgranges_add` leaked two or three DuckDB logical types per row, about
    94 bytes: 2,000,000 rows peaked at 373 MB of memory against 186 MB now.
  - `read_pileup` documents htslib's 8,000-read depth limit per position.
  - `bam_bin_counts(rmdup := 'streaming')` now reads its contigs on one thread, in
    header order, to keep one deduplication state; the other modes still read contigs
    in parallel. No benchmark covers this mode.
- `read_bam(..., auxiliary_tags := ['UR', 'UB'])` returns one VARCHAR column per named
  tag, after the standard tag columns, instead of the `AUXILIARY_TAGS` map. Each value is
  formatted exactly like the map value and is NULL when a record lacks the tag; no map is
  built per record. `auxiliary_tags` still accepts BOOLEAN, and the strings and integers
  DuckDB used to cast to it. Names must be two characters, `[A-Za-z][A-Za-z0-9]`, at most
  64, unique ignoring case, and with `standard_tags := TRUE` not a standard tag column
  ignoring case, because DuckDB column names ignore case and SAM tag names do not (`cm`
  and `CM`). On 4,000,000 10x PBMC reads the named columns equal the map lookups for every
  record. `test/sql/bam_named_tags.test` checks every SAM AUX type against the map and the
  SAM text, a CRAM, and each rejection.
- An indexed full-file scan of a BGZF BAM now cuts a reference with more than 16 MiB of
  indexed data into up to 256 byte-balanced pieces, placing each boundary by bisection
  on the BAI/CSI offsets, so a
  file whose data sits on one reference, such as a single-chromosome or coordinate-prefix
  BAM, scans on several DuckDB threads. A record belongs to the piece that holds its start
  position and is returned once. CRAM and the reads without coordinates keep their
  previous paths. The shared native helper `src/bam_partition.c` is tested by
  `test/scripts/bam_partition_test.c` on generated BAMs with BAI and CSI, spliced reads
  across piece boundaries, placed-unmapped and unplaced reads, and reads confined to the
  first 0.4% of a 500 Mb reference, where no piece may hold a quarter of the reads;
  dropping the ownership rule, leaving a gap between pieces, or sampling boundaries over
  the declared reference length fails it. Planning reads only the index: 0.029 s at bind
  for the 86-reference exome BAM. On the 4,000,000-read PBMC BAM the split
  scan returns exactly the records of a sequential scan, `FILE_OFFSET` included. DuckDB
  runs the pieces in parallel when the plan allows it: an aggregate, or `CREATE TABLE AS`
  with `preserve_insertion_order = false`. `design/better_scans.md` replaces the planned
  weighted contig claiming with this contract.
- The `bam-split-scan` benchmark workload stages the 1000 Genomes phase 3 exome BAM of
  HG00403 and its unmapped-read BAM, with indexes, through the `duckhtsbench` registry
  with supplier sizes and MD5 checksums. `benchmarks/benchmark_bam_split_scan.Rmd` is the
  driver; its rendered report follows the measurement.
- `bam_bin_counts` scanned the whole BAM/CRAM while the query was bound, kept its rows
  and emit cursor in the bind data, and ran up to 16 threads of its own. On DuckDB 1.5,
  which keeps a bound plan, a prepared statement returned its bins at the first execution
  and no rows after it; `EXPLAIN` scanned the file (1.85 s on a 30x chr20 BAM, now
  0.001 s); and the scan ignored `SET threads`. The scan now runs when the query
  executes, on DuckDB worker threads that claim one reference each, heaviest first; the
  thread that finishes the last claim stitches the streaming duplicate state across
  references and emits the rows. Bins are byte-identical to the previous implementation
  on the 30x HG00403 chr20 BAM and the ONT E. coli BAM for `rmdup` none, flag and
  streaming with `stats := 'gc,mq'` and unmapped reads, at 1 and 4 threads.
  `test/sql/bin_counts.test` executes a prepared statement twice.
- `duckhts_bam_bed_coverage` read the BED file and computed all coverage while the query
  was bound. On DuckDB 1.5 a prepared statement kept the regions and coverage of
  `PREPARE`, so a rewritten BED file was not seen. The BED file and alignments are now
  read when the query executes; input errors are execution errors.
  `test/sql/bam_bed_coverage.test` rewrites the BED file between two executions.
- `duckhts_cgranges_overlaps` runs its query and keeps its cursor per execution instead
  of in the bind data. The index it reads is still the one pinned at bind; a finalized
  index cannot change, so results are unchanged.
- `STYLE.md` states the rule these broke: bind data is immutable once bind returns, and
  reading the input, computing results and emit cursors belong to init or scan state.
- Function catalog: four scalar signatures documented `name := default` arguments that
  do not exist. DuckDB ignores a `name :=` label on a scalar argument and binds the value
  by position, so the documented defaults and argument order were wrong. `regionkey` and
  `duckhts_ancestry_proportions` now show their optional last argument as `[, strand]`
  and `[, sum_to_one]` and state its value when omitted (0 and true).
  `bcftools_norm_row` and `bcftools_munge_row` now show all 9 and 29 arguments as
  positional and required. The `bcftools_munge_row` example passed 24 arguments and
  failed to bind; it now passes 29.
- `duckhts_alt_to_list(alt)` is in the catalog. It was registered but undocumented. It
  returns a VCF ALT as `VARCHAR[]`: a VARCHAR is split on commas, `.` gives an empty
  list, and a `VARCHAR[]` passes through.
- The R catalog test now also checks the reverse direction. Every function that loading
  DuckHTS adds to a plain DuckDB connection must be in `functions.yaml`, apart from the
  `__duckhts_` and `duckhts__` internal helpers. A scalar or aggregate signature may not
  use `:=`.
- README: a "What you can do" table near the top maps 13 tasks to the functions to
  start from. Its render stops if a listed function is missing from the catalog.
- A hex sticker (`r/Rduckhts/man/figures/logo.svg`) heads the README, the project site
  and the Rduckhts pkgdown site. The site build keeps the sticker when it drops the
  README title, copies relative README images next to the landing page, and links the
  landing page to the Rduckhts favicons. `r/Rduckhts/man/figures/logo.R` generates the
  sticker.

# duckhts 2.0.2

- `duckhts_mosdepth`, `duckhts_samtools_idxstats`, `bam_index`, `bcf_index`,
  `tabix_index` and `fasta_index` do their work during query execution, not binding
  (https://github.com/RGenomicsETL/duckhts/issues/358). DuckDB 2.0 binds a prepared
  statement again at every `EXECUTE`, so these functions wrote their files at `PREPARE`
  and `EXPLAIN`, and `duckhts_mosdepth` and `duckhts_samtools_idxstats` then failed with
  "already exists" on a fresh output path. Binding, `PREPARE` and `EXPLAIN` without
  `ANALYZE` now write no file, and each execution writes once. A missing or unreadable
  input to the index builders is now an execution error, not a binder error.
  `test/sql/writer_no_clobber.test` and the DuckDB 2.0 load check cover the six
  functions. The `read_bcf` index-snapshot tests used `bcf_index`'s bind-time write to
  replace an index after the reader bound; they now place `bcf_index` on the build side
  of a cross product, which DuckDB finishes before the reader scans, and a `read_blob`
  control checks that order.
- The Somalier duplicate-record stress test fixes `threads = 2` before its 128MB memory
  limit. DuckDB gives each worker thread its own buffers, so a fixed limit without a fixed
  thread count was wrong in the test. The stress input puts 1M records at one panel site,
  and `duckhts_somalier_vcf_counts` materializes and unnests all of them before it reports
  the duplicate. On DuckDB 2.0.0 that query needs about 8 MiB plus 2.3 MiB per thread
  (153 MiB at 64 threads); on 1.5.2 it needs 10 to 23 MiB from 1 to 64 threads. The same
  growth appears in plain SQL without DuckHTS on both engines. Measured with the DuckDB
  2.0.0 and 1.5.2 Python wheels.

# duckhts 2.0.1

- DuckDB 2.0 binds a prepared statement again at every `EXECUTE`, so a prepared
  BCF/VCF scan reads an index that was changed after `PREPARE`; the retained-plan
  behaviour described for DuckDB 1.5 no longer applies there. A replaced index is a new
  bind and gives what a fresh query gives, including an error for an index that does not
  match the data file (`Invalid BGZF header`), and a region query without its index
  fails at bind. Reproduced with the DuckDB 2.0.0 Python wheel against the release
  build; the same replacement sequence is exact on DuckDB 1.5.2.
- `duckhts_somalier_sex` documents that `x_hom_ref` and `x_hom_alt` count A/B panel
  genotypes. Reviewed against Somalier 0.3.5 and 0.3.6: the golden-section constant of
  0.3.6 is already 0.618 here and its two-site witness is pinned by the native test;
  imputing unknown genotypes as reference, seeded pair subsampling and unmatched-path
  errors have no counterpart in these functions.
- The distribution pipeline builds with the toolchain duckdb/community-extensions uses
  for DuckDB 2.0 (extension-ci-tools v2.0-cyanoptera at DuckDB commit d54cbbe3 until the
  v2.0.0 tag exists, Emscripten 6.0.9) and also runs on pushes to `develop`, so a wasm
  link or toolchain failure is caught here rather than on a community pull request. The
  `extension-ci-tools` submodule moves to that branch; its C API makefiles are unchanged.
- `duckhts_cgranges_add()` no longer writes to unallocated label storage when an index
  starts with NULL labels and a typed label is added later (a segmentation fault); the
  earlier intervals keep their NULL label.
- Low-pass compatibility benchmarks record matched 1×/2×/4× workloads on DuckDB
  1.5 and 2.0, with memory ceilings and exact keyed result comparisons.
- SQL and R conformance checks cover DuckDB 2.0 grouping, delimiter-CTE plans,
  and invalid-SQL diagnostics while checking the same results and rejection cases.
- BGZF compression and decompression run during query execution, not binding.
  Prepared queries support DuckDB 2.0 rebinding without duplicate file writes or
  premature input removal. Overwrite protection and failure cleanup remain in effect.
- Low-pass count-mixture queries support DuckDB 2.0 window binding while retaining
  block-size validation and the existing block assignment.
- Cgranges mutators reject NULL names and coordinates and retain intervals with
  NULL labels, including constant NULL arguments under DuckDB 2.0.
- Rduckhts 2.0.1.0.1.0 enforces the open upper endpoint of
  `af_clamp` with an explicit `< 0.5` comparison and checks the package under
  a pinned R-devel runtime configured with `--disable-long-double`.
- BCF conformance tests rewrite indexes between reader binding and scanning,
  with before-bind controls, and keep matching data/index pairs across prepared
  executions. The scanning contract documents DuckDB 2.0's C table-function
  rebinding and the index snapshot lifetime.

# duckhts 2.0.0

- DuckDB-Wasm side-module link under Emscripten 6: the community-extensions
  toolchain for DuckDB 2.0 (extension-ci-tools v2.0-cyanoptera, Emscripten 6.0.9)
  renames compiler-rt's archive to `libclang_rt.builtins.a` and no longer ships its
  relocatable variant prebuilt, so `emcc --print-file-name=libcompiler_rt.a`
  returned a bare name and the `wasm_eh` link failed
  (https://github.com/duckdb/community-extensions/pull/3119). The Makefile now
  builds the relocatable builtins on demand and resolves the archive under either
  name, so the side module still embeds the long-double helpers instead of
  importing them. Emscripten 3.1 builds are unchanged.
- Copy-number state model over corrected bins
  (https://github.com/RGenomicsETL/duckhts/issues/343, phase 2): a port of the
  ichorCNA v0.6.1 hidden Markov model with HMMcopy's forward-backward and
  Viterbi passes, as a native kernel behind two table macros.
  `duckhts_depth_state_solutions` fits normal fraction and ploidy from every
  start of a grid, ranks the starts by their objective and applies upstream's
  guard; `duckhts_depth_state_segments` returns each solution's Viterbi
  segments with the state and the integer-corrected copy number. One sample,
  clonal states up to `max_cn`, upstream defaults; the kept upstream quirks
  and the one optimizer difference are listed in
  `design/depth_fraction_lane.md`. SQL and R tests recover a planted normal
  fraction of 0.7 within 0.05 and ploidy 2 within 0.15 and call planted
  whole-chromosome and arm changes. The model holds about `max_cn * 28 + 40`
  bytes per bin, bounded by `max_bins`.
  `benchmarks/benchmark_depth_state_model.md` runs the unmodified upstream
  code on the same corrected bins of 16 real low-pass composites: where both
  land on the same optimum they agree to four decimals with every bin in the
  same state; on flat objectives (no change, a single small event) the two
  optimizers reach different local maxima, and a single altered chromosome
  does not identify the fraction in either; latency is linear in bins.

- `duckhts_somalier_bam_counts` reads its panel when the query is bound, on
  the calling thread, instead of in the scan's global init on a DuckDB worker
  thread. Closing the private panel instance on a worker left a DuckDB
  `thread_local` that Rtools-built hosts destroy on freed memory when the
  worker exits, which ended the R process with `0xC0000005` at
  `dbDisconnect(shutdown = TRUE)` on Windows Server 2022. A prepared
  statement now keeps the panel it was bound with. The README runtime
  section documents the host hazard.

- Windows Server 2022 CI checks R-devel and R 4.5.3 and verifies native
  exception capture with a disposable crash probe. The full R 4.5.3 tinytest
  suite also runs under a debugger to locate native process exits;
  failed checks retain BAM/CRAM extraction and connection shutdown traces.

- Rduckhts webR and r-universe builds put the bundled htslib 1.24 headers
  ahead of toolchain include paths, matching the static htslib archive linked
  into the bundled extension.

- Regional depth fractions test bin midpoints without integer overflow or
  loss of precision at large coordinates. Sex-depth calibration counts only
  reference samples contributing an X or Y level, including when leaving
  the tested sample out of its own reference set, and rejects NULL contigs
  instead of including them in the autosomal baseline.

- Insert-size metrics clamp the histogram cutoff to the maximum supported
  insert size before integer conversion, accepting large finite deviations
  without overflow.

- Depth correction rejects `gc_step` below `1/2147483647` before processing
  bins, including empty inputs, so GC stratum numbers fit the integer output.

- Depth normalization centers on eligible autosomal bins with positive reads.
  Empty bins retain zero ratios instead of collapsing the normalization when
  at least half the autosomal bins are empty. Training quantiles stay within
  the observed rate range, so interpolation rounding cannot discard all bins
  of a constant-rate sample. Depth benchmark staging requires cached alignment
  and reference bytes, validates their registered identities before deriving
  counts, and records their actual SHA-256 values in the receipt.

- The insert-size benchmark times tool processes directly: DuckDB CLI and
  riker, with outputs written to disk and parity checked afterward in R.
  Scaling uses single invocations on registered 1×/2×/4× BAM and CRAM inputs,
  with independent oracle outputs for each size and both doubling exponents.
  Timed DuckDB runs report buffer memory and spill from JSON profiles.
  The untimed keyed parity check retains every actual count row and rejects
  duplicates, missing/extra rows and changed counts.
  A reported-only DuckDB work duration separates process setup from queries.
  The first R-worker race and its verdicts remain retained evidence; targets
  are unchanged. The available CLI v1.5.1 differs from the first race's
  duckdb-R v1.5.5, so cross-race differences cannot isolate harness overhead.

- `duckhts_bam_insert_size_counts()` uses per-worker native reducers;
  `duckhts_bam_insert_size_counts_sql()` composes projected binary-CIGAR reads
  and flag/length kernels in SQL. Both return sparse BAM/CRAM orientation counts;
  `duckhts_insert_size_metrics()` summarizes them in SQL. Native takes the
  unsuffixed name by measurement in `benchmarks/benchmark_insert_size_counts.md`.
  In the direct-tool race at `d29b378f`, native meets every declared 1× timing
  target for BAM and CRAM at 1/2/4/8 threads; projected SQL matches the oracle
  but misses every timing target. All 216 parity checks and RSS budgets pass,
  with zero DuckDB spill; evaluated doubling exponents are at most 1.002.
  In the retained R-worker race, native CRAM meets all declared 1× timing
  targets; native BAM meets only the 2-thread target. SQL misses all timing
  targets on this single-reference workload.
  Semantics credit Fulcrum Genomics riker 0.4.1 (MIT), the executable oracle:
  reject first-segment and QC-fail records, use POS + TLEN for the forward
  read's mate end, and label equal strands `TANDEM`. These upstream rules
  supersede the design note's draft rules. Picard is context only.

- `benchmarks/benchmark_count_mixture_lowpass_genome.md` evaluates 90 autosomal
  low-pass strata with 200 replicates each and both error calibrations. At 5%
  share, positive interval limits occur in 199–200/200 unrelated and
  160–165/200 IBD1 replicates at 0.1x, and 200/200 across tested relationships
  at 0.4x. Only 30/75 primary strata meet every unchanged release criterion;
  null calibration and matched-diagnostic failures preclude a universal
  detection-limit claim. Independent oracles, zero-depth QC and lossless
  per-replicate tables are retained. Native code is unchanged.

- `benchmarks/benchmark_count_mixture_lowpass.md` records linked chr20
  recovery, count thinning and fresh-process scaling. Its 50-replicate strata
  expose point-accuracy and null-calibration failures. The catalog documents
  both regional and autosomal validation limits.

- Low-pass mixture moments use exact binary sums with fixed-size
  per-block accumulators, preserving results across input and worker order.
  SQL validation and join memory remains input-sized; the native byte budget
  does not cover DuckDB's SQL workspace.


- Add a declared parent/child read-mixture benchmark for a related second
  genome, comparing relative and unrelated count fits and FROH erosion, with
  a registered public 30x donor slice and network-free staging checks.
- `benchmarks/benchmark_roh_ancestry.md` has the genome-wide evaluation
  (#349): the six ROH arms over the 22 autosomes for the 377 trio children,
  one chromosome per query. The truth marks runs of low heterozygosity, so
  the report compares arms within each population only, and FROH is
  `froh_assembly`, a fraction of the whole assembly. The declared criterion
  does not hold genome-wide: against single-population frequencies,
  ancestry-tuned frequencies do not give fewer unsupported runs of at least
  1 Mb in ACB, CLM, MXL, PEL and PUR, and ASW fails against pooled
  frequencies and on truth coverage. The four controls pass. The 42
  per-chromosome reference rows of the benchmark registry are pinned to the
  SHA-256 of their staged outputs, and `prepare_genome_references.R` checks
  every autosome against them. `summarise_genome.R` writes a receipt with
  the SHA-256 of every result table, and the report reads a table only when
  it matches.

- Copy-number fractions from read depth in fixed bins
  (https://github.com/RGenomicsETL/duckhts/issues/343, phase 1; contract in
  `design/depth_fraction_lane.md`). Three table macros over caller-named
  relations, for low-pass, cell-free DNA and mosaic uses:
  `duckhts_depth_bins` corrects bin counts (for example from `bam_bin_counts`,
  with GC from `fasta_nuc`) by the median read rate of each GC stratum and
  returns each bin's expected count, depth ratio, log2 ratio and whether it is
  kept, with the reason when not; an optional `mappability` column filters
  bins. The outlier quantiles that select its training bins are taken over
  autosomal bins with at least one read, so empty bins do not move them. `duckhts_depth_region_fraction` estimates the share of cells with a
  one-copy gain or loss of each named region as twice the relative depth
  shift against the other autosomes, with a quasi-Poisson interval from the
  bins or, with a reference set, a leave-one-out t interval.
  `duckhts_depth_sex_fraction` estimates the share of a second genome of the
  other sex from X and Y depth, from each chromosome and combined, with an
  optional reference set of XX and XY samples that calibrates the copy levels.
  SQL tests plant a GC bias, one-copy changes in 10% to 30% of cells and
  mixtures of XX and XY genomes at 10% and 20%, and recover them within the
  declared tolerances. `benchmarks/benchmark_depth_fraction.md` measures the
  three macros at 1x/2x/4x samples and bins (linear in time; the correction
  holds about 290 bytes a bin in memory, the sex estimator streams) and checks
  them on 0.1x, 0.4x and 1x read-name subsamples of three 1000 Genomes 30x
  genomes, with planted chr18 gains and emulated XX/XY mixtures, against a
  leave-one-out reference of the other genomes. The benchmark invokes the
  named reference macro and reports DuckDB CLI failures directly. The state
  model of the issue is not implemented.

- `benchmarks/benchmark_roh_truth_and_mixtures.md` tests the ROH decodes
  where the answer is known. Synthetic chr20 children of two unrelated
  founders of one population (100 children, five populations) carry planted
  autozygous segments, genotype errors at 1% and read counts simulated with
  known depth, read error, contamination, allele balance and a 0.3% share of
  artefactual sites. `duckhts_count_error_fit` recovers the simulated numbers,
  and `duckhts_roh_counts_fitted` with the fit finds 99.9% of the planted
  bases, as the true numbers do, against 48% for the scalar defaults of
  `duckhts_roh_counts`. The background of two unrelated founders still holds
  long homozygous stretches; a second version of the truth counts them, and
  both versions' verdicts are reported. Read-level mixtures of two 30x chr20
  slices (registered as `roh_mixture_*_chr20_cram`) at 1 to 10% give a fitted
  contamination that rises with the share, and the contamination term keeps
  FROH within 0.003 of the unmixed receiver where its absence erodes it by up
  to 0.13. `benchmarks/roh_counts_stage.R` exposes its counting query so that
  staging and the mixtures count with the same SQL.

- `duckhts_roh_counts_fitted` reads `counts_table` once. It read it a
  second time to check the fit of every sample, and when the relation held a
  join (a view filtered by a long `IN` list, or counts joined to their
  frequencies) DuckDB kept every row and column of it as a materialized CTE:
  1.8 GiB of buffer for 100 samples of 108,757 sites, against 0.5 GiB for
  `duckhts_roh_counts`. Each site list now checks its sample's fit before
  it is decoded, and the genetic-map overload joins the map with a left join
  so that a sample whose chromosomes the map drops is still checked. The
  runs and the errors are unchanged.

- `duckhts_count_mixture_lowpass` separately estimates a conditional second-genome
  share from low-pass read and discordant-pair moments, with required external
  calibration, bounded native block state and block-jackknife/score limits.
  Matched frequencies admit an IBD1 hypothesis but retain an unresolved
  relationship diagnostic. Fewer than 30 informative blocks gives NULL limits;
  `min_blocks` can be lowered for small-fixture checks. Count-error fit outputs
  are unchanged.

- `duckhts_count_error_fit` reports `artefact_weight_sd`, after
  `artefact_weight`: each block that is refitted for contamination is also
  refitted for the artefact weight alone, the other numbers held at the
  whole-sample fit, and the interval is the standard deviation of the block
  estimates over the square root of their number, NULL with fewer than three
  blocks, as for `contamination_sd`. No other output value changes. The fit
  of a sample does one more one-parameter refit per block.
  `duckhts_roh_counts_fitted` reads `artefact_weight_sd` from the fit relation
  (a required column; NULL counts as 0, a negative or non-finite value is an
  error) and adds `stable_fraction` to each run. Each sample is decoded three
  times from one collection of its sites, at its artefact weight w and at
  w - and + `artefact_weight_sd`, kept in [0, 0.05]; `stable_fraction` is the
  share of the run's bases that both other decodes also call. `gained_bases`
  guards the other direction: the bases that the decode at
  w + `artefact_weight_sd` calls next to the run (in a run that shares a base
  with it or abuts it) but outside every run at w, each counted once. Runs
  that the higher weight calls apart from every run at w have no row and are
  not reported. The run columns are unchanged. The decode takes about three times as long, with the same
  site lists and kernel workspace. `duckhts_roh_counts` has no interval and
  keeps its columns. The real-data check of the fitted emission
  (`benchmarks/benchmark_roh_fitted_emission.md`) found the runs most
  sensitive to the artefact weight: halving or doubling it moved FROH by up to
  0.0065 on one chr20 30x sample.

- `duckhts_roh_af_table_bcftools` takes `af_order := NULL`, the name of a
  column of `af_table` that gives the order of its lines: a line number the
  caller adds, or `FILE_OFFSET` when the frequencies come from `read_bcf`.
  With it, several rows may share a position, and the row with the least
  value is used, as `bcftools roh --AF-file` reads only the first line of a
  position. A NULL value, a value repeated within a position (each error names
  the position) and a name that is not a column of `af_table` are errors.
  Without it, several rows at a position stay an error, and the plan is
  unchanged. On `roh_repeated_af.tsv.gz` in its own order and with its two
  lines at one position swapped, the macro gives the runs of bcftools 1.24.

- The read-count ROH emission takes the allele balance and the artefact weight
  of `duckhts_count_error_fit`
  (https://github.com/RGenomicsETL/duckhts/issues/329,
  https://github.com/RGenomicsETL/duckhts/issues/332).
  `duckhts_roh_counts` gains `allele_balance := 0.5` (the share of a
  heterozygote's reads that show the counted allele) and
  `artefact_weight := 0.0` (the chance that a site's counts are uniform on 0
  to depth, whatever its genotype). Each genotype's likelihood is then
  `(1 - artefact_weight) * binomial + artefact_weight / (depth + 1)`, the form
  of the fit, so one site at depth d changes the odds between the two states
  by at most `1 + (d + 1)(1 - w) / w`, as `gt_error` bounds one genotype call.
  The defaults give the previous runs and qualities bit for bit.
  `duckhts_roh_counts_fitted` now reads `allele_balance` and `artefact_weight`
  from the fit relation as well; a fit relation without them is an error.
  `allele_balance` outside [0.35, 0.65] and `artefact_weight` outside
  [0, 0.05] are errors, never clipped, also for empty input. New SQL tests
  check the emission against an independent SQL oracle and bound how far the
  runs of the titration fixture move under allele balance +-0.01 and artefact
  weight up to 0.004 (they do not move). The counts overload of
  `duckhts_roh_segments` keeps 0.5 and 0.

- Documentation: the README and the catalog entries of `duckhts_count_error_fit`,
  the ROH macros and `duckhts_somalier_matched_contamination` describe two
  known DuckDB 1.5.x issues. An out-of-memory error in a hash aggregate whose
  states have a destructor can end the process
  (https://github.com/duckdb/duckdb/issues/26441), and a query that fails with
  5 or more threads can keep those states, and their native buffers, until
  the process ends (https://github.com/duckdb/duckdb/issues/26871). The README
  says what to do on 1.5.x.

- `read_bam` on a CRAM asks htslib only for the fields that the projected
  columns need. SEQ and QUAL are decoded only when SEQ, QUAL, CIGAR, MD, NM
  or `AUXILIARY_TAGS` is projected (htslib makes MD and NM from the
  reference), and tag data only when CIGAR, a tag column, `READ_GROUP_ID` or
  `SAMPLE_ID` is projected (a long CIGAR can be stored as a placeholder with
  a CG tag, which htslib restores only from tag data and SEQ). No projected column changes value. With decompression threads,
  a projection without SEQ, QUAL and tags no longer grows in memory with the
  alignments read, and one without SEQ and QUAL loads no reference for a
  slice that covers one reference. A projection with tag data still grows toward a bound, and one
  with SEQ and QUAL still loads the whole contig reference;
  `decompression_threads := 0` avoids both. A CRAM whose slices each cover one
  reference can now be read without its reference when SEQ, QUAL, CIGAR, MD,
  NM and `AUXILIARY_TAGS` are not projected.

- Internal consolidation, no output change: `read_bed`, `fasta_nuc`,
  `duckhts_mosdepth` and `duckhts_bam_bed_coverage` now parse BED lines through
  one shared native helper
  (https://github.com/RGenomicsETL/duckhts/issues/298).

- `read_gff`, `read_gtf` and `read_genbank` `attributes_map`, `read_bam`
  `AUXILIARY_TAGS` and `read_hts_header` `key_values` leave out a pair whose key
  is not valid UTF-8. Such a key used to become a NULL MAP key, which a DuckDB
  MAP does not allow. A value that is not valid UTF-8 is still NULL.

- Added `duckhts_roh_af_table_bcftools`, which takes the arguments of
  `duckhts_roh_af_table` and chooses the record of a repeated listed position
  as `bcftools roh --AF-file` does
  (https://github.com/RGenomicsETL/duckhts/issues/329). In file order
  (`FILE_OFFSET`), a record of the other indel class than the frequency row is
  passed over when the next record of the file has the same POS, on any
  contig, since bcftools compares POS only; a record without exactly one
  non-symbolic ALT claims nothing; and the first remaining record claims the
  position, which is skipped unless its alleles equal the row's. A claiming
  record whose first ALT is symbolic is skipped as well, where bcftools would
  decode its second allele. It needs one frequency row per position (more is
  an error naming the position) and a sorted BGZF file, which it reads a second
  time without samples; records at unlisted positions are only counted per
  contig. `duckhts_roh_af_table` is unchanged. The private macro
  `duckhts_htslib_is_indel(ref, alts)` ports HTSlib's indel class and is checked
  against `bcftools query -f '%TYPE'`. On fixtures of repeated positions, one of
  them across two contigs, the macro gives the runs of bcftools 1.24; the
  fixtures come from `test/scripts/prepare_roh_repeated_fixture.R`.

- `read_bcf(..., include_file_offset := true)` adds a `FILE_OFFSET UBIGINT`
  column after `FILTER`: the BGZF virtual position just after each record, as
  `read_bam` defines it. Sequential, indexed, parallel, region and
  typed-region scans of one file give a record the same value, and it
  increases strictly in file order, so `ORDER BY FILE_OFFSET` restores file
  order, also among records at one position, which a hash join does not keep
  (https://github.com/RGenomicsETL/duckhts/issues/329). Input that is not
  BGZF-compressed returns NULL; BCF written by `bcftools -Ou` is level-0 BGZF
  and has positions. The column is absent unless requested.
  `test/scripts/prepare_bcf_offset_fixtures.R` derives the expected positions
  of the test fixtures from their BGZF blocks and record lengths, without
  HTSlib.

- Internal consolidation, no output change: `read_gff`, `read_gtf` and
  `read_genbank` (`attributes_map`), `read_bam` (`auxiliary_tags`) and
  `read_hts_header` (`key_values`) now write their MAP columns through one
  shared native row writer
  (https://github.com/RGenomicsETL/duckhts/issues/298).

- The genome-wide drivers of the ROH ancestry evaluation are back in
  `benchmarks/roh_ancestry/`, with the fixes that review asked for in
  https://github.com/RGenomicsETL/duckhts/issues/329. `truth_genome.R` counts
  the called genotypes of each 100 kb window and uses the chr20 rule, so a
  window without one breaks a run: on chr21 and chr22 the withdrawn truth gave
  every child a run over the short arm, 762 and 761 intervals, and the fixed
  truth has 7 on each. `q_genome.R` and `truth_genome.R` reuse a cached batch
  or window table only when its marker records the same SHA-256 for every
  input, the extension and the driver. The per-chromosome long references and
  AF sites are `r/duckhtsbench` artifacts, staged by
  `duckhts_bench_stage_roh_ancestry_references()` with a network-free test.
  No callable-base mask is registered, so FROH is reported as
  `froh_assembly`, a fraction of the whole GRCh38 autosome length.
  `run_autosome_arm.R` decodes one chromosome per query with the shipped
  macros, and every arm decodes chr20 itself instead of reading the chr20
  evaluation's outputs. `ROH_GENOME_CHROMOSOMES` limits a smoke run to some
  autosomes; a run on chr20 alone reproduces the chr20 evaluation's segments,
  child metrics and criterion exactly. The genome-wide evaluation itself has
  not been rerun, so no genome-wide result is reported.

- The `*_convert_parquet_sql` builders store the header in the Parquet
  metadata (`vcf_header`, `sam_header`, `gff_header`) with its line breaks.
  `duckhts_raw_header_text()` joined the header lines with the SQL literal
  `'\n'`, which DuckDB keeps as a backslash and an n, so the stored header
  was one line.

- Added `duckhts_bam_mate_overlap_counts()`: read 1 and read 2 of one fragment
  compared at each reference position where both mates have an aligned base,
  counted by the two base qualities and the two bases. A real allele shows in
  both mates and a sequencing error usually in one, so the disagreement rate
  is about twice the instrument error rate, with no reference, mask or
  contamination model. The scan is one pass over a coordinate-sorted file; the
  first mate of a pair is held until its mate arrives, at most `max_pending`
  at once, and the counters are fixed. Held names use the qname table of the
  BAM site counts, which now exports its steps for this. SQL tests check
  hand-derived counts and an independent count in SQL from `read_bam()` and
  `cigar_aligned_blocks()`. This is counting model 3 of
  https://github.com/RGenomicsETL/duckhts/issues/332.

- `duckhts_somalier_relatedness_all_pairs()` compares pairs on DuckDB's
  threads and caps its output. The checked sketches form one list in
  `sample_id` order, and the pairs are numbered so that a run of numbers is a
  block of pairs. DuckDB scans at most 65,536 blocks in chunks of 2,048, one
  chunk per task, so up to 32 threads compare pairs. Each thread copies the
  sketch list once per chunk of blocks and reads both sketches of a pair in
  place from that copy, so its workspace grows with samples times sites and
  not with pairs. The rows do not change with the thread count.
  `benchmarks/benchmark_somalier_cohort_scaling.md` measures time and memory.
  The new `max_pairs` argument (default 50,000,000) makes a relation with
  more pairs an error before any pair is compared; it must be a positive,
  finite whole number. Open items of the SQL scaling audit,
  https://github.com/RGenomicsETL/duckhts/issues/298.

- `duckhts_count_error_fit()` evaluates the beta-binomial through sums of
  `log1p` terms instead of differences of `lgamma` values. Near the binomial
  limit those differences lost about 1e-6 per term, which over millions of
  sites inflated the log-likelihood (by 19 on a 10-million-site test) and let
  the optimizer prefer a spread that only the error supported. The optimizer
  now measures the width of the simplex over all its vertices, not only the
  best and worst. The R tests check the native log-likelihood against the
  independent oracle directly.

- `duckhts_bam_mismatch_counts()` counts a read base written as `=` (the SAM
  sign for the reference base, as `samtools calmd -e` writes it) as a match;
  it was left out. A VCF mask now leaves out the last base of a deletion that
  states its span by SVLEN when a reference window starts at that base:
  htslib's tabix ends such a record one base before its parsed span, so the
  mask query starts one base earlier. A BCF mask was not affected. The
  catalog no longer says that the sample columns of a VCF mask cost nothing:
  they are not parsed, but each line is read whole.

- ROH decoding packs Viterbi traceback into two bits per site, reducing per-thread
  site workspace from 38 to approximately 36.25 bytes per site. Emissions and
  forward/posterior probabilities remain doubles; output values are unchanged.

- GenBank named qualifiers are resolved once per feature, reusing their values
  across joined-location segments. Reader documentation explains that requested
  keys absent from every feature yield all-NULL columns in GenBank, GFF and GTF,
  and shows how to assert key presence without a bind-time scan.

- `duckhts_roh_counts_fitted` decodes each sample using a caller-named fit relation's
  `seq_error` and `contamination`; `rduckhts_roh_counts(fit_table = ...)` exposes it
  in R. A missing fit, a NULL parameter or a duplicate fit row of a decoded sample
  is an error; fit status filtering remains
  caller SQL, and spreads and artefact weight do not enter the emission model.

- Added `duckhts_count_error_fit()`: the read error, the share of reads of a
  second genome, the allele balance at heterozygous sites, two spreads, an
  artefact weight and an excess of homozygosity of each sample, fitted by
  maximum likelihood from allele read counts at sites of known population
  frequency, the relation `duckhts_roh_counts()` takes. The fit runs on a
  histogram of (block, frequency bin, depth, alt count) cells that DuckDB
  builds and the native code holds in a bounded buffer (`max_cells`,
  `max_cell_bytes`), so its state does not grow with the sites. Each 10 Mb
  block is refitted for the share, and the spread of the block estimates gives
  an interval; the same cells are fitted with a parent or child as the second
  genome, which the unrelated model puts at half its share. SQL tests recover
  known parameters from deterministic synthetic counts, and the R tests check
  the native optimum against an independent fit in R. This is counting model 1
  of https://github.com/RGenomicsETL/duckhts/issues/332 and the first step of
  its estimator.

- Added `duckhts_bam_mismatch_counts()`: the aligned read bases of a SAM, BAM
  or CRAM file counted against the reference by mate, cycle, base quality and
  substitution, in one pass with fixed memory. A `mask` of known variants (a
  BCF or a bgzip-compressed VCF) leaves those positions out, so the mismatches
  that remain are mostly errors of the read, the library or the alignment,
  with the variants that the mask does not hold. This is the count for the
  read-error and contamination work
  (https://github.com/RGenomicsETL/duckhts/issues/332): at a site where no genome in the
  sample varies, a second genome adds no mismatch, so the rate is an upper
  bound on the error rate, and it is the error rate when the mask holds every
  variant site of those genomes. Bases next
  to a gap or a soft clip are left out by `indel_flank`. Contig names are
  compared byte for byte, and a contig that the reference or the mask does not
  know is an error. SQL tests check the function against hand-derived counts
  and against the same counts made independently in SQL.
  `benchmarks/benchmark_bam_mismatch_counts.md` measures it on chr1 of a
  public 30× CRAM with the chr1 panel records as the mask: 7.05 billion
  counted bases in 60 s on one thread (117 million a second), time linear in
  the bases, and peak RSS from 68.1 MiB at a quarter of the contig to 81.9 MiB
  at the whole contig, where the step is htslib holding the reference of one
  18 Mb CRAM slice over the sparse 1q12 region. Mask records alone are read
  at 1.4 million a second, linear in the records, with no change in memory.
  The inputs are registry artifacts staged by
  `benchmarks/bam_mismatch_stage.R` with the RBCFTools binaries, with a
  network-free staging test (`make test-bam-mismatch-staging`).

- The function reference now states how each function compares contig names
  across two sources, under "Contig names": `duckhts_roh()`,
  `duckhts_roh_af_table()` and `duckhts_roh_counts()` compare byte for byte, so
  a frequency table or a genetic map that says `1` where the VCF says `chr1`
  gives no rows and no error; `bcftools_score()`, `bcftools_liftover()`,
  `bcftools_norm_row()` and `bcftools_munge_row()` each state their lookup
  order; `variantkey()` states that its chromosome code is not a contig key.
  `duckhts_contig_key()` is documented as the explicit key for such joins, with
  what it does not map. No function changes its behaviour. The R wrapper
  `rduckhts_ancestry_proportions()` uses that key, counts duplicates by the
  same key as its join, and compares numbers for a reference of any integer
  type.

- `duckhts_bam_mismatch_counts()` stops with an error when a kept alignment
  ends past the length of its contig in the reference, instead of leaving the
  bases past the end out of the counts; the reference does not match the
  alignment header in that case. For CRAM input, `reference_index_path` now
  reaches the CRAM decoder too, through the same `reference##idx##index`
  locator that `duckhts_somalier_bam_counts()` builds, so a FASTA index that is
  not next to the FASTA is read and none is built beside it. The reference
  window stays at 1 MiB: it moves along an alignment that reaches past it, for
  example over a reference skip of more than 1 MiB, in place of growing to the
  alignment's span, and the walk over an alignment keeps no list of its gaps.
  So the state of the function does not grow with the span or the number of
  CIGAR operations of an alignment, and no span is refused. A VCF mask line
  is parsed by htslib, so a record has one span as VCF and as BCF, also when
  a symbolic allele states it by `SVLEN` or a reference block by `FORMAT/LEN`;
  the line is read up to INFO unless its FORMAT names `LEN`, so the sample
  columns of a population VCF are not parsed.

- Added `duckhts_roh_ancestry()` for per-sample ancestry-weighted allele frequencies from long reference and proportion relations, with allele-orientation handling and optional frequency clamping.

- Added `duckhts_roh_counts()` and a read-count overload of `duckhts_roh_segments()`:
  runs of homozygosity from allele read counts, for example BAM/CRAM counts at panel
  sites, with a binomial read model, a per-read sequencing error and an optional
  contamination fraction (#318). Contaminant reads at homozygous sites look
  heterozygous and erode runs; with the contamination term, a synthetic 10%
  titration recovers the uncontaminated runs. The emission is a DuckHTS
  extension, since `bcftools roh` has no read-count mode. SQL tests check it
  against the same model computed independently in SQL and rounded to PL.

- Added `duckhts_somalier_relatedness_all_pairs(sketches_table, max_sites := 1000000)`:
  relatedness for every unordered sample pair of a sketch relation. It checks the
  contents of each sketch once and then compares the checked sketches, where
  `duckhts_somalier_relatedness` over a self-join checked both sketches for every pair.
  The rows are the same. `benchmarks/benchmark_somalier_cohort_scaling.md` measures the
  sketch and all-pairs stages over 1×/2×/4× samples and sites with gated memory
  budgets: 124,750 pairs of 17,000 sites take 0.73 s on one thread, against 4.40 s for
  the per-pair function before this change.

- `duckhts_somalier_relatedness` is faster with unchanged results: it checked each
  sketch's contents twice per pair and now checks them once, it tests mask words for
  NULL in bulk, and the bit counts are inlined instead of one library call per word.

- The `max_site_bytes` contract of the ROH functions is stated exactly: a decode does
  not grow a buffer when the bytes held by all ROH decodes in the process would pass
  its own `max_site_bytes`. Decodes that run at the same time with different values
  each apply their own. The behaviour is unchanged.

- ROH decoding has explicit memory limits (#329). `duckhts_roh`, `duckhts_roh_af_table`,
  `duckhts_roh_ancestry` and `duckhts_roh_counts` now hold the sites of each sample and
  chromosome in native buffers of 16 bytes per site (24 for read counts), where a DuckDB
  list held about 240. Two new arguments bound them, each with an explicit error:
  `max_sites` for one sample and chromosome, and `max_site_bytes` for all the buffers
  held at once. The runs are unchanged: the chr20 evaluation reproduces its segments
  exactly. `benchmarks/benchmark_roh_scaling.md` gates both macros on their memory
  budget and compares this revision with the previous one.

- An out-of-memory error in the ROH macros could abort the host process: while
  cancelling the query, DuckDB re-pins evicted blocks to destroy list-aggregate states,
  and that fails inside a destructor. The site lists are no longer DuckDB aggregate
  state, and `duckhts_roh_ancestry` builds its reference without ordered list
  aggregates (903 MB to 159 MB for the chr20 reference). A 64-sample chr20 decode
  that aborted under a 3 GB DuckDB limit now completes.

- `read_bcf` gives the planner its indexed row count, so a join to a small relation
  no longer builds its hash table on the call rows.

- ROH input contracts: model parameters and limits are checked even when the input
  has no record; `duckhts_roh_counts` rejects fractional read counts, which were
  rounded, and accepts a relation in any order; a repeated position keeps the first
  record to arrive.

- `benchmarks/benchmark_roh_counts_validation.md` checks `duckhts_roh_counts` on real
  chr20 read counts of three 1000 Genomes samples (#329), with metrics and tolerance
  declared before decoding. Against the VCF genotype path, the overlap of all runs
  meets the tolerance (Jaccard 0.82 to 0.88), but the read-count FROH is 0.03 to 0.06
  lower and fails it, and the one VCF-path run of at least 1 Mb is split into shorter
  read-count runs. In a count-level contamination titration at 1% to 10%, the decode
  with the contamination term keeps the receiver's runs (Jaccard at least 0.91, FROH
  within 0.01); without the term FROH falls by 0.02 to 0.08 at 5% and by 0.12 to 0.27
  at 10%. The FROH gap of the first check comes from the error parameters: `gt_error`
  is an error of the site and lets a run pass one heterozygous call, and `seq_error` is
  an error of one read and does not. The two decodes agree within 0.002 FROH at
  `gt_error := 150`, and the function documentation now states this relation.

## Breaking changes

- Each SQL macro name has one signature. Calls with an extra positional table
  argument move to explicit names, with all named options unchanged:
  `duckhts_roh(path, af_tag, genetic_map, ...)` -> `duckhts_roh_map(...)`,
  `duckhts_roh_af_table(path, af_table, genetic_map, ...)` -> `duckhts_roh_af_table_map(...)`,
  `duckhts_roh_af_table_bcftools(path, af_table, genetic_map, ...)` -> `duckhts_roh_af_table_bcftools_map(...)`,
  `duckhts_roh_ancestry(path, reference_table, proportions_table, genetic_map, ...)` -> `duckhts_roh_ancestry_map(...)`,
  `duckhts_roh_counts(counts_table, genetic_map, ...)` -> `duckhts_roh_counts_map(...)`,
  `duckhts_roh_counts_fitted(counts_table, fit_table, genetic_map, ...)` -> `duckhts_roh_counts_fitted_map(...)`,
  `duckhts_depth_region_fraction(bins_table, regions_table, reference_table)` -> `duckhts_depth_region_fraction_ref(...)`,
  `duckhts_depth_sex_fraction(bins_table, reference_table)` -> `duckhts_depth_sex_fraction_ref(...)`, and
  `duckhts_cgranges_from_table(name, table_name, chrom_col, start_col, end_col, label_col)` -> `duckhts_cgranges_from_table_labelled(...)`.
  Base signatures remain under their original names; R wrapper signatures and
  behavior are unchanged.

- Private SQL helpers use the `duckhts__` prefix:
  `duckdb_munge_preset_map` -> `duckhts__munge_preset_map`,
  `duckdb_munge_resolved_map` -> `duckhts__munge_resolved_map`,
  `duckhts_htslib_is_indel` -> `duckhts__htslib_is_indel`,
  `duckhts_json_path_key` -> `duckhts__json_path_key`,
  `duckhts_parquet_copy_sql` -> `duckhts__parquet_copy_sql`,
  `duckhts_parquet_ident_list` -> `duckhts__parquet_ident_list`,
  `duckhts_parquet_metadata_args` -> `duckhts__parquet_metadata_args`,
  `duckhts_quote_ident` -> `duckhts__quote_ident`,
  `duckhts_quote_string` -> `duckhts__quote_string`, and
  `duckhts_raw_header_text` -> `duckhts__raw_header_text`.

- SQL macros `duckdb_liftover`, `duckdb_munge`, and `duckdb_munge_metal` are
  renamed to `duckhts_liftover`, `duckhts_munge`, and `duckhts_munge_metal`,
  respectively, without aliases. R wrapper names and arguments are unchanged.

- DuckHTS supports DuckDB 1.5.0 or newer, and `LOAD` now fails on older runtimes
  (it used to admit 1.4). The stable C API target `C_STRUCT` v1.2.0 recorded in
  the extension metadata is an ABI floor, not a statement of supported DuckDB
  versions.

- Consequence prediction has moved to the
  [DuckVEP extension](https://github.com/RGenomicsETL/DuckVEP), its single
  source. DuckHTS no longer ships the DuckVEP functions and macros
  (`duckvep_ensembl_regions`, `duckvep_ensembl_transcripts`,
  `duckvep_ensembl_regulation_features`, `duckvep_model_receipt`,
  `duckvep_model_load`, `duckvep_model_drop`, `duckvep_allele_geometry`,
  `duckvep_transcript_projection`, `duckvep_repeat_alleles`,
  `duckvep_breakend_geometry`, `duckvep_haplotypes`, `duckvep_phase_call`,
  `duckvep_annotate`, `duckvep_so_terms`), their conformance tests, corpora and
  benchmarks. Load DuckVEP alongside DuckHTS for annotation. Parsing of existing
  CSQ, ANN and BCSQ annotations in `read_bcf()` is unchanged.

- `LOAD` installs SQL macros only when the default database is writable and in
  memory. For file-backed or read-only defaults, native functions load without
  catalog writes; execute the ordered `TEMP` statements from
  `duckhts_macro_definitions()` on each connection that needs macros. These
  shadow persistent macros in existing files without deleting them.

- `duckhts_cgranges_from_query(...)` and `duckhts_cgranges_overlaps_bulk(...)`
  are removed, because each ran a query on a private connection. Replacements
  run on the caller's connection:
  - `duckhts_cgranges_from_table(name, table_name, chrom_col, start_col, end_col[, label_col])`
    is now a table macro (it was an unimplemented scalar) that creates, fills
    and finalizes the index in one statement and returns one `indexed` row, so
    `SELECT * FROM duckhts_cgranges_from_table(...)` replaces
    `SELECT duckhts_cgranges_from_query(...)` plus `duckhts_cgranges_index(...)`.
    Build the relation from a query with `CREATE TEMP VIEW`; TEMP tables, views
    and uncommitted rows are visible. Without `label_col`, labels and ordinals
    follow insertion order, which a parallel scan of a large table does not fix.
    A failure while filling leaves the partly filled entry for
    `duckhts_cgranges_destroy(...)`.
  - Bulk probing is
    `SELECT ..., unnest(duckhts_cgranges_overlaps_list(name, chrom, start, end))`.
    Expand in the SELECT list: `CROSS JOIN UNNEST` over the same list was about
    six times slower. Hits equal `duckhts_cgranges_overlaps_bulk` hit for hit;
    the list returns labels as text with a `label_type` column.

- `duckhts_somalier_bam_counts` reads its panel from Parquet only. The panel is
  read on a private in-memory DuckDB instance opened and closed for that call,
  so `panel_table` (which needed a retained connection into the caller's
  database) is rejected: pass NULL and set `panel_parquet` to a local Parquet
  file, for example one written with `COPY panel TO 'panel.parquet'`.
  `panel_parquet` no longer reads remote URLs through the caller's `httpfs`. The
  shared preparation slot and its busy/recursive error are gone. The panel
  validation macro is defined once and installed in the private instance.

- The Somalier panel now carries X/Y sites, and its identity changes.
  `duckhts_somalier_import_sites()` keeps records on the exact Somalier v0.3.4
  X/Y aliases (it used to drop them) and numbers every autosomal site before any
  X/Y site; a sites file still needs an autosomal record. There is no PAR
  filtering on import or count extraction, as in Somalier, so choose X sites
  outside the PAR when selecting the file. `duckhts_somalier_panel_sha256()`
  accepts X/Y regions, requires autosomal `site_index` values to precede them,
  and uses a new versioned domain, so every panel, frequency and sketch digest
  differs from earlier builds even for autosomal-only panels: recompute
  persisted digests and sketches. `duckhts_somalier_vcf_counts()` and
  `duckhts_somalier_bam_counts()` count every panel site in one pass; X/Y sites
  ignore `filter_policy`, as Somalier extraction does. Sketches, verification,
  the frequency digest, CHARR and matched contamination ignore X/Y panel and
  evidence rows, and their numeric results on the autosomal sites are unchanged.

## New features

- Runs of homozygosity (#318, first phase). The native scalar
  `duckhts_roh_segments(positions, af, pl, map_pos, map_cm, rec_rate, hw_to_az,
  az_to_hw)` and its GT-dosage overload (with `gt_error`) decode one sample's
  sorted per-chromosome lists into `STRUCT(start, "end", n_markers, quality)[]`.
  It is a port of the `bcftools roh` model (`vcfroh.c` and `HMM.c`, MIT, Genome
  Research Ltd): autozygous and Hardy-Weinberg states, per-base-pair transitions
  compounded over physical distance, an optional genetic map or constant rate,
  Viterbi segments and forward-backward quality. On the test fixture, start, end,
  length and marker counts equal `bcftools roh` in PL, `-G`, `--AF-file`, `-M`,
  `-m` and `-a`/`-H` modes; quality equals the one decimal bcftools prints.
  Sites bcftools skips (missing or zero AF, missing or uninformative genotype
  evidence, repeated position) are skipped, and malformed lists are errors that
  name the problem.

- New `duckhts_roh(path, af_tag, [genetic_map,] ...)` and
  `duckhts_roh_af_table(path, af_table, [genetic_map,] ...)` macros read a
  VCF/BCF, build the lists per sample and chromosome and return `(sample,
  chrom, start, "end", length, n_markers, quality)`. Frequencies come from an
  INFO tag or a `(chrom, pos, ref, alt, af)` relation; the optional map is a
  `(chrom, pos, cm)` relation; `gt_error`, `rec_rate`, `hw_to_az`, `az_to_hw`
  and `samples` are named arguments. GT mode needs no FORMAT/PL.

- `read_bcf()` and `read_geno()` take `regions := STRUCT(chrom VARCHAR, start
  BIGINT, "end" BIGINT)[]`: 0-based half-open intervals (VCF position `p` is
  `[p - 1, p)`) read in one indexed scan built from contig ids, without region
  strings. Contig names are literal, so `HLA-A*01:01` needs no braces. NULL keeps
  the ordinary scan and an empty list returns no records. Combining it with
  `region`, a missing index or `scan_mode := 'sequential'` is an error. Overlapping
  and adjacent intervals are merged; the caps are 1,000,000 intervals and 128 MiB.
  Build the list with `SET VARIABLE` on the calling connection and pass
  `regions := getvariable('name')`; the function catalog shows the exact-allele
  join.

- New `duckhts_somalier_sex(counts_table, panel_table, ...)` reports, per
  sample, X and Y depth relative to autosomal depth, usable X site and
  het/hom-alt counts, an XX, XY or ambiguous call from documented thresholds,
  a Y signal, review flags, a status, and the panel identity, following
  Somalier v0.3.4 `relate.nim`. It is review evidence, not a diagnosis.
  Somalier's Y check depends on the cohort; `y_gate := 'sample'` (default) uses
  the sample alone and `'cohort'` reproduces it. Integer counts equal the
  pinned Somalier `extract` and `relate` output on VCF and BAM fixtures
  (`test/scripts/somalier_sex_differential.R`). The count of public macros is
  now 24.

- `duckhts_ancestry_proportions()` estimates reference-group ancestry proportions by
  bigsnpr's `snp_ancestry_summary` method. SQL aggregates the PC projections of matched
  variants; the native solver applies a bounded nearest-positive-definite repair and the
  constrained fit, invariant to uniform rescaling of the projections. The three-argument
  call applies sum-to-one constraints. Coefficients keep full precision for the
  correlation gates; for a fixed input, the returned seven-decimal proportions are
  stable across calls and thread counts.
  - Inputs are allele frequencies from summary statistics, dense diploid
    genotypes, or BAM/CRAM allele counts. Reference loci touching any input locus
    must be unique; matched loci need finite loadings and frequencies in [0, 1];
    positions are positive whole numbers and PC identifiers are consecutive whole
    numbers. Every sample returns a row for every reference group, with NULL
    proportions when no variant matches. Group identifiers round-trip exactly.
    Matching audits count reversed sites (including strand-flipped reversals, read
    as `1 - f`) and flipped sites.
  - BAM/CRAM site panels capped at `max_sites` keep one site per contig (only the
    largest `max_sites` contigs when there are more contigs than that) and share
    the remaining sites in proportion to each contig's eligible sites minus that
    one. Site eligibility (one allele pair, every group and PC exactly once) is
    checked with constant per-locus state instead of distinct aggregates,
    selecting the same sites: on bigsnpr's full reference a one-thread build takes
    38 s and 1.7 GiB instead of 115 s and 16 GiB with 2.5 GiB of spill, and four
    threads no longer run out of memory at 16 GB
    (`benchmarks/benchmark_ancestry_panel.md`).

- Somalier panel selection (`rduckhts_somalier_find_sites()`) selects sites from
  caller-visible population relations, including TEMP tables, with per-call filters
  and site caps; include and exclude intervals use `chrom`, `start`, `end` as
  `read_bed()` returns them. `duckhts_somalier_spacing()` applies greedy
  minimum-distance spacing over an ordered chromosome. Somalier v0.3.4 mode keeps
  input order for equal AF scores and selects X/Y without spacing; lexical ties and
  enforced X/Y spacing are opt-in. Nearby-variant exclusion runs in ordered position
  passes, and only qualifying sites are retained during the scan.

- `read_genbank(attributes := [...])` adds one VARCHAR column per requested
  qualifier key, on the shared named-attribute helper that `read_gff` and
  `read_gtf` use. Each column equals `attributes_map[key]` byte for byte,
  including GenBank's comma-joined repeated qualifiers, the synthesized `ID`,
  `Name` and `Parent`, and NULL for an absent key. Values are computed only for
  projected columns, so a query needing one qualifier no longer builds the whole
  `attributes_map`. Bind rejects empty, duplicate, and reserved names.

- `read_gff` and `read_gtf` accept `attributes := ['key', ...]` to expose requested
  attribute keys as projected VARCHAR columns with values matching `attributes_map`.
  Empty, duplicate and fixed/optional column names are rejected at bind.

- `read_bed` accepts `error_policy := 'error'` (default), `'skip'`, or
  `'report'` for short data lines. Report mode exposes physical line numbers,
  raw rejected lines, and error text in three additional columns; it requires
  a full-file scan.

- Add `cigar_aligned_blocks(cigar, pos)`: extracts contiguous aligned segments
  (M, =, X) from a CIGAR string or binary array into a STRUCT of parallel
  lists (`ref_start`, `query_start`, `width`). Use it to convert alignments
  into genomic intervals for coverage, junction, and range overlap analysis
  without custom SQL loops.

- The CIGAR metrics, operator test and aligned-block functions take an optional
  final `strict` BOOLEAN. Its default is FALSE; TRUE raises an error for invalid
  input under the checked grammar below. Diagnostics identify the function and
  1-based packed-op index or text operation-start byte where available. SQL NULL
  arguments and no-CIGAR sentinels retain their per-function outcomes.

- Emscripten builds accept read-only `blob:` URLs through the htslib XHR backend,
  including local File reads and explicit `index_path` object URLs for indexed
  regions. Missing auto-discovered sidecars allow streaming; callers own URL
  revocation. Range-ignoring transports retain the full-body JavaScript cache
  fallback, copying only requested chunks into Wasm memory. DuckDB VFS
  registrations remain separate and invisible to htslib. Chromium 148.0.7778.96
  worker-synchronous XHR measurements show `HEAD blob:` fails with `NetworkError`
  (status 0), ranged GET returns 206 with the total in `Content-Range`, and ranges
  crossing EOF are truncated; out-of-range and revoked URLs fail with
  `NetworkError` (status 0). Browser tests cover these observations.

- The wasm HTTP policy is reachable in duckdb-wasm: the extension reads
  `globalThis.duckhtsWasmHttpConfig` in the thread running DuckDB (set it in the
  duckdb-wasm worker), as `Module.duckhtsWasmHttpConfig` could only be set in
  webR. With `enforceHostAllowlist`, `blob:` URLs (no hostname, no network
  request) are exempt from the host allowlist and never receive custom headers.

- New `duckhts` npm package under `js/` for `@duckdb/duckdb-wasm`
  (https://github.com/RGenomicsETL/duckhts/issues/246). It ships the signed
  community-repository wasm builds byte for byte, staged by `js/scripts/stage.mjs`
  against pinned sha256 values in `js/artifacts.json`, and a
  `loadDuckhts(conn, { baseUrl })` loader that picks the build for `PRAGMA platform`,
  so web applications can serve the extension from their own origin with unsigned
  extensions disallowed. The package is GPL-2.0-or-later and ships `js/LICENSE`
  and `js/THIRD_PARTY_NOTICES.md`, which reproduce the licences of everything
  linked into the wasm binaries (HTSlib, htscodecs, libBigWig, cgranges,
  VariantKey, zlib, bzip2, liblzma). The peer range is
  `@duckdb/duckdb-wasm` `1.33.1-dev57.0 || >=1.33.1`: npm compares prerelease tags
  as text, so a `>=` prerelease floor admitted older builds such as `dev6`, and a
  bare install gets stable 1.32.0, which cannot load this extension (#247).
  A Playwright test loads it into duckdb-wasm `1.33.1-dev57.0` (DuckDB v1.5.4)
  and reads BED and GFF over same-origin HTTP. An `npm` `dev` channel carries
  sha256-pinned unsigned wasm builds from a named GitHub Actions run; its loader
  requires an explicit DuckDB unsigned-extension setting, and exposes `SIGNED` and
  blob-capable `localFileUrl` (`latest` keeps signed community binaries and
  rejects local object URLs). Development versions map to npm numeric prereleases.

## Fixes

- `read_bam`, `read_tabix`, `read_gff`, `read_gtf` and `read_bed` now give
  DuckDB's planner the whole-file row count from the index as an estimate.
  Without one the planner took the scan for one row and could build a hash join
  on the reader's rows instead of on the smaller relation. The estimate is
  reported only for a whole-file indexed scan: no region, no
  `scan_mode := 'sequential'`, and for `read_bed` the default
  `error_policy := 'error'`. `read_tabix` and `read_bed` need complete index
  statistics. `read_bam` sums the statistics the index has, so a BAM whose index
  lacks them for references without reads still gets an estimate. An index that
  lacks them for a reference with alignments, an index with no statistics, and
  a CRAM index give none.

- `read_bam` now returns the right rows for the region items `*` (the reads
  without coordinates) and `.` (the whole file) whatever statistics the index
  has. htslib locates both from the optional per-reference statistics of a BAI
  or CSI. Without them, `region := '*'` failed with "failed to read
  SAM/BAM/CRAM record" or returned no rows, and `region := '.'` could return no
  rows; an all-unplaced BAM failed even with a normal index. For a BAM,
  `read_bam` now reads these two items itself: from the position where the
  reads without coordinates start when the index locates it, otherwise
  sequentially. `samtools view -M` has the same failures. Named regions and
  CRAM are unchanged. `make test-bam-scan-matrix` compares `read_bam` with
  samtools over every indexed fixture, index variant and region list (964
  cells).

- A `read_bam` region query no longer walks every reference of the index at
  bind. The index totals and the split-by-reference check describe the whole
  file, so only a full-file scan computes them. No timing is claimed: no
  checked-in benchmark separates the bind time of a region query.

- `read_bam` no longer repeats rows when a BAI or CSI has alignments of a
  reference and no statistics for it. The SAM specification makes those
  statistics optional, and htslib uses them to find where the reads without
  coordinates start. Without them a full-file scan split by reference started
  its last partition at the wrong place: a 5-record file returned 5, 6 or 8
  rows depending on the thread count. Such an index now gives one sequential
  scan. Region queries were not affected.

- `read_bam`, `read_hts_index` and `read_hts_index_spans` no longer read BAI/CSI
  fields from a CRAM index. htslib returns a CRAM index as a smaller object
  behind the same pointer type, and these readers read its reference count and
  metadata past the end of that object. The results were unchanged on the test
  files (`read_bam` returned its rows, the index readers returned none), but the
  read was undefined behaviour; valgrind reported it and reports none now.

- A closed database is now released. `LOAD` used to open private connections
  into the loading database for cgranges and for Somalier BAM/CRAM panel reading
  and keep them until the process ended. Each connection referenced the database
  instance, so the instance outlived the client shutdown: it kept a database file
  open (Windows could not reopen it in the same process) and never freed its
  memory. `LOAD` now keeps no connection, and a regression test closes a file
  database after using both function families and reopens it.

- `duckhts_somalier_vcf_counts()` streams the VCF into its panel join and keeps
  call payloads only for panel coordinates, so peak memory follows the panel
  rather than the VCF length. Counts, statuses and validation are unchanged.

- DuckHTS loads on DuckDB 2.0; SQL lambdas use the `lambda x:` syntax
  (DuckDB >= 1.3). Native functions are registered before dependent SQL macros,
  complete native overload sets are registered, and initialization failures are
  reported through DuckDB with their underlying diagnostics.

- CIGAR handling validates complete text and packed CIGARs with shared checked
  decoding and consumed-span arithmetic. Metrics and presence checks return NULL for
  malformed suffixes or lengths/spans outside BIGINT, including invalid suffixes after
  an operator match. Unsupported requested operators return NULL in both forms.
  Requested-operator case folding is ASCII and locale-independent. Full-input
  checking adds validation work to operator-presence calls.
  `cigar_aligned_blocks` bounds child-list growth geometrically for text CIGARs,
  including long runs of leading zeroes, and decodes each text CIGAR once.

- Scan tabix, GFF3 and GTF fields once up to the last projected field; parsed
  attribute outputs include the attributes field, and strict GFF3 checks count
  the entire line. Values, NULLs and strict diagnostics retain their existing
  contracts.

- Report a scan error when `read_hts_header` cannot reserve or size its parsed
  `key_values` MAP list, rather than writing child values after a failed request.

- Enforce no-overwrite at file creation for bgzip, bgunzip, idxstats, and
  mosdepth output files, including CSI indexes. Failed writes clean up only
  paths opened by that invocation; newly created files retain the process
  umask's permissions. On POSIX, `overwrite := TRUE` replaces an existing
  symlink entry with a new file without writing through to its referent. On
  Windows, output overwrite removes a file symlink without writing through to its
  target.

- Keep Somalier CHARR count-error diagnostics consistent between the public SQL
  validation and native aggregate, regardless of which rejects the input first.

- Do not save a `blob:` index to a local file. `HTS_IDX_SAVE_REMOTE` made htslib copy
  an explicit `blob:` `index_path` into the Emscripten worker's in-memory filesystem and
  keep it, leaving one UUID-named copy per object URL. A shared
  `duckhts_index_save_remote_flag()` (in `src/include/hts_io_tuning.h`) now withholds the
  flag when the data or index path is a `blob:` URL, at every index load that set it
  (tabix readers, mosdepth, `duckhts_bam_bed_coverage`, `duckhts_samtools_idxstats`).
  Network paths keep htslib's behaviour, and native behaviour is unchanged.

- Read an empty `blob:` File as an empty input, as native htslib reads a zero-byte
  file (`read_bed` / `read_gff` return zero rows). Chromium rejects every Range request
  on an empty Blob with the same `NetworkError` as a revoked URL, so after a failed
  open-time peek a plain `GET` now tells them apart: 200 with no bytes means empty.

- The function catalog documents `bam_bin_counts(include_unmapped := FALSE)` and
  its synthetic no-coordinate row, and names the type-probe macro's parameter as
  registered: `duckhts_duckdb_type_supported(candidate_type_name)`.

## Documentation and tooling

- Licences are declared consistently: the DuckDB extension is MIT (top-level `LICENSE`),
  the R packages are GPL (>= 2) and the npm package is GPL-2.0-or-later.

- Catalog tests compare every entry with a registered overload of the loaded
  extension: kinds, scalar and aggregate argument counts, native table options,
  and macro parameter names.

- The DuckHTS README is the project landing page and the Rduckhts pkgdown site is
  published under `/Rduckhts/`, with redirects for previous package documentation
  URLs. The README footer shows contributor avatars and credits Ryan Ward / Nurture
  Bio for GenBank support, with links to upstream acknowledgements.

- Benchmarks: matched all-column BAM, BCF, VCF, FASTQ and FASTA reader timings
  (`benchmarks/benchmark_init_readers.md`); checked CIGAR projection costs on
  matched ONT and synthetic long-CIGAR inputs, including all strict modes
  (`benchmarks/benchmark_cigar_validation.md`); the GenBank named-attribute
  comparison (`benchmarks/benchmark_genbank_named_attributes.md`), measured on
  the first four RefSeq release 237 plasmid parts joined 1, 2 and 4 at a time,
  with row-level parity against `attributes_map`, an independent expectation
  for each workload computed through the other representation, every
  observation in a fresh process under a rotated workload order, and a memory
  ceiling declared before measuring; a
  registry-staged, parity-checked GFFBase feature-database comparison using SQL
  over `read_gff`. The aligned-block benchmark oracle is NULL-aware and compares
  every physical record before timing, with duplicate/NULL corruption controls.
  The benchmark registry pins bigsnpr's reference frequencies and loadings, staged
  once as a checksum-bound sorted Parquet product whose receipt certifies unique
  loci and complete, in-range values, together with the epilepsy summary statistics
  and GRCh37 phase-3 chr22 genotypes used for parity with bigsnpr and 30x CRAM
  comparisons.

- Benchmark staging: the tabix-split BED artifact is staged through a
  checksum-validated temporary file, rebuilding corrupt cached outputs. Staged ONT
  BAMs are reused only when receipt source hashes match the verified reference and
  reads (receipts record the BAM SHA-256 and byte size, and the index is validated
  against its receipt); missing identities and changed inputs require derivation.
  Staging uses samtools bundled by the optional RBCFTools package when it is absent
  from PATH.

- npm and CI: dev artifacts are staged from GitHub Actions one at a time so cached
  platforms are reused; expired or missing pins are detected before downloading
  (pull-request checks report them and skip dev browser/pack steps; dev publishing
  requires available, checksum-verified binaries). Package identities are checked
  against the checkout's release or development version, pull requests test both
  channel runtimes, and dispatch requires a matching channel. npm package checks run
  on pull requests that change `description.yml`. Native test for the "readers take
  URLs, not only paths" contract (`test/sql/htslib_contract.test`): `read_bed` over
  `data:` URLs and `preload:` of a committed fixture; browser builds cover `blob:`
  in `test/wasm/blob-readers.spec.ts`.

# duckhts 1.5.2

DuckHTS 1.5.2 and Rduckhts 1.5.2-0.1.5 share the same extension release.

## Sample identity and contamination

- Document a runnable R workflow from bundled VCF `FORMAT/AD` extraction through
  packed sketches, relatedness, CHARR, and directional matched contamination.
- Add `duckhts_somalier_import_sites()` to turn an already selected sites
  VCF/BCF into one canonical panel and population-frequency relation. Lexical
  A/B orientation and population frequency are transformed together; this
  importer does not claim Somalier `find-sites` population-panel selection.
- Add `duckhts_somalier_bam_counts()` for complete panel-aligned BAM/CRAM
  A/B/other extraction. A committed panel relation or Parquet source is
  prepared once, then `worker_count` controls native DuckDB scan jobs while
  each job owns its reader, index, reference, pileup, and overlap state;
  overlap names use a bounded hash index, and `decompression_threads`
  separately controls htslib workers per handle.
  Indexed requests use resolved reference IDs, so valid contig names that
  contain region-expression punctuation remain exact.
  Reference/header availability, measured zero depth, read/base filters,
  overlap policy, resource limits, and remote-cache settings remain per-call.
  Parallel SQL output is unordered; caller TEMP panels and uncommitted changes
  are not visible through the retained preparation connection.
- Preserve the alignment file's original `@SQ` lengths during CRAM count
  extraction, and honor a non-colocated explicit FASTA index without creating
  or requiring a `${reference}.fai` sidecar.
- Add `duckhts_somalier_vcf_counts()` for complete sample-by-panel count
  extraction from projected VCF/BCF `FORMAT/AD`. Exact allele-slot mapping,
  multiallelic declared-other counts, FILTER policy, unavailable evidence and
  physical record/sample provenance remain explicit typed columns.
- Add panel-verified, Parquet-persistable count evidence sketches and fused
  Somalier-derived relatedness/concordance statistics. Canonical A/B allele
  order, site geometry, classification settings and sample identity are checked;
  requested pairs borrow reusable packed masks without per-pair allocation.
- Add `duckhts_somalier_verify_relatedness()` to recompute typed pair results
  against their sealed sketches and reject altered identities, denominators,
  metrics or status-dependent NULL values.
- Add `duckhts_somalier_verify_sketches()` to rebuild persisted sketches from
  retained count evidence. Raw-count receipts distinguish unavailable from
  measured zero and detect count changes that preserve the genotype mask;
  invalid retained classification settings return false instead of reaching
  the rebuild aggregate as settings.
- Add distinct per-sample CHARR and directional matched-anchor contamination
  methods over measured A/B/other counts and panel-aligned population frequency.
  Both retain usable-site denominators, filter/search settings and numerical
  status; no usable evidence is not reported as zero contamination. CHARR uses
  an exact fixed-size scaled accumulator so parallel reduction order does not
  change its estimate or persisted result.
- Bound Somalier sample and assembly identities to 1,024 bytes before
  aggregate-state allocation and when reading persisted sketches and matched
  profiles, including parallel sketch and CHARR reductions. Panel assembly
  and region are checked before hash encoding can expand their bytes.
- Preserve strict binomial-tail cutoffs with exact small binary-rational cases
  and outward-rounded comparisons. CHARR and matched contamination certify
  each distinct measured depth once per query under the per-call
  `max_threshold_work` limit, then share prepared thresholds across samples.
  Exhaustion errors without publishing partial results; sketches persist
  their normalized classification settings.
- Preserve the pinned Somalier v0.3.4 numerical counterexamples: stable
  high-depth CHARR tail evaluation and a full-grid matched search can differ
  from upstream's underflow-prone threshold and fixed search sequence. The
  supported depth limit and retained witness values are stated in the catalog.
- The matched method prepares one site profile per selected sample and one
  frequency profile, then evaluates requested ordered pairs over borrowed
  arrays. Panel/evidence cardinality limits are checked before profile lists
  are built. The supported first scope assumes diploid, biallelic autosomal
  SNPs and is not a Somalier CLI or `.somalier` storage replacement.

## GenBank annotations

- Add `read_genbank()` for GenBank flat-file features in `read_gff()`'s column
  shape, so a GenBank record substitutes for a GFF without a schema change.
  `join()`/`order()` locations give one row per segment in biological order,
  `complement(...)` sets strand `-`, and the GFF3 phase of each CDS segment is
  carried from `/codon_start` across segments. `Parent` links a feature to the
  gene sharing its `/locus_tag` wherever that gene appears in the record,
  repeated qualifiers become one key with comma-joined values, and valueless
  qualifiers read `true`. The record-level `source` feature is dropped, and
  `/translation` is omitted as redundant with ORIGIN.
- `read_genbank()` streams one record at a time, so memory follows the largest
  record rather than the file. A record without a terminating `//`, a FEATURES
  table not followed by a sequence section (ORIGIN, CONTIG, BASE COUNT, WGS,
  TSA or TLS), a malformed or unsupported location, or a `/codon_start` outside
  1..3 is an error naming the feature and line rather than a short result.
  Edge rules follow BioPython's GenBank scanner: an
  origin-spanning span on a circular record wraps into two segments, a between
  site `n^m` is the zero-length site at `n`, and the reader is diffed against
  BioPython by `make test-genbank-oracle`. The reproducible memory-scaling
  report separates cumulative record count from largest-record growth and
  retains fresh-process RSS, DuckDB profiler counters, and exact parser capacity.
- Add `genbank_to_fasta()` to write each record's ORIGIN sequence as FASTA under
  the same name `read_genbank()` reports as `seqname`, so feature coordinates
  land on the contig of that name. Input is read through htslib's hFILE layer,
  so bgzipped records need no separate decompression step. Nothing is written
  at bind time, so `EXPLAIN` and `PREPARE` leave no file behind; the FASTA is
  written beside `output_path` and renamed into place only after a clean read,
  so a failure never leaves a partial output and an existing file is never lost.

## Genotype and variant readers

- Add `read_geno()` for record-major, arbitrary-ploidy GT/PS calls and
  `read_bcf_samples()` for original-header sample identities. Sample selection
  retains original sample indices; sparse scans omit calls without a called ALT,
  not the physical variant records.
- Select additional typed FORMAT fields with
  `read_geno(format_fields := ['AD', 'DP', 'GQ'])`. Values follow header types
  and cardinalities, preserve missing elements, and remain available on records
  without GT. `read_bcf()` and `read_geno()` share projected FORMAT decoding.
- Add `read_geno(include_filter := true)` for projection-aware access to the
  same physical record's FILTER state. PASS, unapplied dot, and named failures
  remain distinct without a coordinate/order join to `read_bcf()`.
- Preserve an unapplied VCF/BCF FILTER dot as NULL in `read_bcf()` instead of
  conflating it with `[PASS]`; named filter lists remain header-faithful.
- Preserve original VCF genotype spelling with `read_geno(raw_gt := true)`,
  including leading phase markers and missing alleles. BCF rejects this option
  because it does not retain the original text. `read_bcf()` GT formatting
  also preserves HTSlib's VCF 4.4 phase markers.
- Preserve CSQ/ANN/BCSQ on every tidy sample row, including records spanning
  output chunks. Selected-sample PS decoding retains scalar values despite BCF
  vector-end padding. Malformed numeric scalar INFO/FORMAT values follow
  `decode_error_policy` instead of being truncated.
- Preserve duplicate records and literal colon-bearing contigs in indexed full
  scans. Indexed VCF planning uses the Tabix contig dictionary, including with
  non-colocated indexes and incomplete headers. Prepared BCF/VCF scans retain
  their parsed indexes; changing an index afterward does not change the plan.
  Data/header contents must remain unchanged and the initial index must match.

## DuckVEP independent-event annotation

- Fuse consequence annotation with typed transcript projection for complete
  field exports. This removes the intermediate annotation table and second
  projection pass while preserving the existing 17-field and VEP-CSQ output
  contracts.
- Add `duckvep_transcript_projection()` for typed transcript/CDS/protein ranges,
  exon/intron ordinals, transcript distance, quality flags and codon/amino-acid
  display from existing annotations and prepared models. Selected transcripts
  share decoded sequences; per-event codon display uses local sequence spans.
- Correct SNV, MNV and indel consequences around phase-padded CDS starts,
  exon/CDS transitions, partial terminal codons and transcript ends. Physical
  REF validation remains distinct from VEP feature coordinates; unavailable
  required transcript flanks produce unresolved results.
- Use pinned VEP-116 codon consensus in N-containing coding contexts. Matching
  N in retained indel anchors/padding is validated literally; this does not
  make an ambiguous changed allele a known sequence.
- Correct source-sensitive protein HGVS duplication, extension, frameshift and
  transcript-end handling. Reference translation, alternate translation and
  curated reference-peptide edits retain their distinct VEP-116 rules.
- Match VEP-116 transcript HGVS for literal SNPs when coding begins after a
  noncoding exon, clipped coordinate ordering, and reverse-strand insertions
  shifted immediately outside transcript start. HGVS result columns remain
  accession-free bodies; retained model identifiers supply serialized prefixes.
- Add `duckvep_breakend_geometry()` for paired and single raw BND ALT forms,
  returning exact mate names/positions, orientation and replacement sequence.
  Replacement sequence includes retained local bases; it is not inserted-only
  sequence. Correct the paired-BND consequence union when one endpoint supplies
  truncation and another defaults to intergenic.
- Add `duckvep_repeat_alleles()` for bounded preparation of exact ordered
  reference and alternate repeat descriptions, including interruptions. One
  fact returns both sequences, base lengths, signed length change and length
  direction. Summary-only, incomplete and fractional-count descriptions
  return explicit statuses instead of an invented event.

## DuckVEP haplotype foundation — alpha

- Add `duckvep_phase_call()` and `duckvep_haplotypes()` for phased
  transcript/sample sequence replay. Decoded calls use explicit `strict` or
  `vep116_compat` policies; `input_mode := 'source_records'` retains original
  GT text, complete ALT lists and source-record ordering.
- Return shared CDS/protein paths with carrier identities, all contributors,
  coding blocks, local coding status and aligned CDS/protein differences.
  Physical edits and downstream contributors remain visible after a stop or
  frame restoration. `nominal_length_diff` is distinct from rebuilt CDS length;
  `stop_in_displaced_frame` does not establish protein rescue.
- Preserve noncoding contributors, missing/unphased evidence, overwritten
  sources and conditional raw replay explicitly. Known REF slots are distinct
  from selected skipped ALTs. Invalid model storage or coding REF does not
  become a successful compatibility result.
- Provide opt-in protein HGVS with explicit unsupported states and per-call
  operation, text and reference-workspace limits. Native replay and alignment
  capacities fail explicitly without approximate results or dropped output.
  DuckDB-owned input sorting and output memory are outside the native limit.
- Reuse host-neutral projection, translation, alignment and reference-peptide
  kernels. Model/haplotype preparation returns a busy error for nested or
  concurrent use of the retained preparation connection; completed scans have
  independent state. Empty known contigs and short/invalid CDS models are
  handled without corrupting the registry.

This is sequence replay and local coding analysis, not complete whole-haplotype
SO/IMPACT/NMD, compound DNA HGVS, structural composition or altered-splicing
prediction. Decoded and raw-source policies are not interchangeable. Full
compound prediction remains in https://github.com/RGenomicsETL/duckhts/issues/92.

## Reader correctness and host safety

- Retain no-coordinate BAM/CRAM reads exactly once in automatic full-file scans,
  including older indexes without tail counts. Read/iterator failures return
  query errors rather than incomplete results or duplicate fallback scans.
- Reject empty region-list items and malformed known-contig intervals instead
  of widening or partially executing a scan. NULL/empty-string selection still
  means no filter; repeated FASTA requests still produce repeated rows. Quoted
  FASTA requests preserve literal comma/colon contig names.
- Define BAM `FILE_OFFSET` as the post-record virtual offset for BGZF BAM only;
  SAM, CRAM and uncompressed BAM return NULL. SQL ordering remains explicit.
- Report reader-state, BAM CIGAR/AUX/SAMPLE_ID, BCF INFO/FORMAT/GT and output-list
  allocation failures as recoverable query errors. Distinguish allocation
  failure from decoded-capacity overflow; preserve owned buffers for cleanup.
- Share thread-owned normalization/munging reference caches, bounded to eight
  handles and eight 64-KiB windows per thread. Independent handles do not
  serialize fetches. Preserve caller-specific aliases, end-of-contig behavior
  and remote-I/O settings.
- Make `fasta_nuc()` fail on reference-fetch errors instead of omitting
  intervals; check FASTA index arithmetic. Bound liftover clip-pad alignment to
  4,194,304 cells and return recoverable errors for malformed bcftools filters.

## R packaging and migration

- Separate concise function-catalog summaries from linked SQL reference sections
  covering signatures, return schemas, usage contracts and examples.
- Add R wrappers for genotype/sample reading and haplotype replay, with per-call
  sample/FORMAT selection and DBI-safe quoting of paths, values and identifiers.
- Record the actual compiled package architecture and verify it against the
  bundled extension metadata during binary publication. Package configure
  scripts own compilation; dependency installation is an explicit maintainer
  action rather than a side effect of an offline build.
- Keep connection-safety tests independent of DuckDB error wording while
  checking rejection, live driver/connection validity and unchanged unsigned-
  extension policy, including the upcoming DuckDB R source tested for
  https://github.com/RGenomicsETL/duckhts/issues/219.
- Remove experimental `read_bcf_v2`, `read_bcf_appender` and the unsupported
  R `duckhts_build()` compiler. Use `read_bcf()` with SQL projection,
  `scan_mode := 'sequential'` where needed, and DuckDB CTAS/INSERT/COPY for
  materialization. Experimental-only arguments are not compatibility aliases.
- Custom DuckVEP model queries must use the 13-column complete-flank or
  11-column CDS-only contract. The 12-column short-tail form and
  `post_cds_bases` column are removed.
  Alpha coding-block provenance uses `event_indices`, not a count-only field.

## Compatibility, validation and performance

- Ensembl VEP 116 is the compatibility authority. [ERRATA.md](ERRATA.md)
  separates executable behavior, HGVS nomenclature and suspected upstream
  defects; a discrepancy alone is not evidence that VEP is biologically wrong.
- The existing 41-entry VEP registry, exact-span SV, paired-BND and regulatory/
  motif annotation do not imply complete structural support. Raw STR
  reconstruction, structural/BND HGVS, mate-identity validation, real fusion
  acceptance and phased structural composition remain open in
  https://github.com/RGenomicsETL/duckhts/issues/98. Confidence intervals remain
  provenance; the pinned VEP consequence predicates use nominal coordinates.
- Circular origin-crossing annotation is not implemented
  (https://github.com/RGenomicsETL/duckhts/issues/150). Broader species acceptance
  (https://github.com/RGenomicsETL/duckhts/issues/119) and provenance-labelled
  MANE-on-GRCh37 mappings (https://github.com/RGenomicsETL/duckhts/issues/141)
  remain separate from existing genetic-code support and native GRCh37 annotation.
- Revision-labelled [conformance](benchmarks/duckvep_conformance.md) and
  [phased replay](benchmarks/duckvep_haplotypes_indel.md) reports retain
  inputs, measured scope, disagreements and failure controls. Results from one
  source revision or input distribution do not certify another; raw-versus-
  independent contrasts and grouped-metadata disagreements remain explicit.
- Performance is workload-specific, with mixed timing results. See the
  [genotype FORMAT](benchmarks/benchmark_genotype_format_raw_gt.md),
  [cohort](benchmarks/benchmark_genotypes_raw_gt.md) and
  [raw BND](benchmarks/duckvep_throughput.md#raw-alt-preparation-and-endpoint-union-correction)
  reports and their source revisions. No general speedup is claimed.
- Benchmark/corpus staging uses the shared artifact registry and verified source
  identities. Native tests are split by family with strict C11 diagnostics;
  conformance publication verifies retained observations and rejects altered
  comparison inputs. Existing Python tooling remains where required; new
  statistical/benchmark drivers are R-native.
- The [DuckVEP/FastVEP benchmark](benchmarks/benchmark_duckvep_fastvep.md)
  distinguishes compact, native-tab and common-CSQ workloads, with repeated
  one-/four-core timings, explicit memory limits and complete source-ALT checks.
  Pinned-source builds verify Git objects and clear inherited compiler overrides,
  including case-insensitive Windows environment names.
  Registered caches accompany the measurements.
  Field comparisons preserve every discrepancy; isolated-record replay checks
  those same cells without changing the alleles or model. Independent-event HGVS
  gaps remain tracked in https://github.com/RGenomicsETL/duckhts/issues/223.
- Add registered, network-free benchmark inputs with real non-null integer
  `FORMAT/PS` values, exact GT/PS multiset comparisons and mutation controls;
  the derived VCF.gz and BCF must declare the same semantic workload identity,
  and report publication rechecks their observed region, PS type, denominators
  and source/index identities against that provenance.
  FastVEP staging can now derive its GFF3 from the exact DuckVEP transcript
  inventory and records bidirectional transcript, exon and CDS geometry proofs
  before constructing a cache; reuse recomputes those counts, digests and six
  bidirectional comparisons instead of trusting the retained receipt. Matched
  cache staging also rebuilds and verifies the DuckVEP model receipt before
  derivation and again before publication.
  The source-bound whole-GIAB campaign retains three one- and four-core runs for
  each declared output contract, with all 4,095,611 eligible source ALT alleles
  covered. Complete-field timings expose the current materialized SQL projection
  path separately from the faster compact annotation path.

# duckhts 1.5.1
- mark Rduckhts as requiring compilation because its configure scripts build
  target-specific DuckHTS and htslib artifacts outside the conventional R
  `src/` directory. This prevents binary repositories from serving an amd64
  package artifact to Linux ARM64 consumers. Add a native Linux ARM64 clean-
  tarball install/load job alongside the Windows ARM64 package contract
- make Rduckhts package-owned DuckDB connections explicitly permit the locally
  compiled bundled extension while disabling implicit installation/loading of
  unrelated known extensions. This keeps package examples and tests executable
  with current `duckdb` builds that otherwise disable extension loading on
  Linux libc++ toolchains. File-backed connections reject a reused DuckDB
  driver whose creation policy cannot be changed, and failed new connections
  release their driver
- make native DuckHTS CMake builds and explicit CI profiles promote package-owned
  compiler diagnostics to errors while released R package builds preserve the
  warning policy supplied by R and the installation environment. Vendored htslib
  headers are system includes in Unix-like package builds, and the macOS package
  check now reproduces CRAN M1Mac's conversion-warning flags
- derive Windows package extension metadata from R's target and require the
  compiler target to agree, rather than trusting the MSYS shell architecture.
  Add native Windows ARM64 package coverage that loads the resulting
  `windows_arm64_mingw` extension and validates its bundled htslib receipt
- initialize the `bcftools_norm_row` shared out-of-memory cleanup count before
  any allocation can fail, avoiding an indeterminate cleanup-loop bound
- patch pinned libBigWig's `bwCleanup` definition to match its public
  `bwCleanup(void)` declaration, keeping Clang strict-prototype builds
  warning-clean
- reproduce VEP 116 on expanded gVCF input without per-row SQL regular
  expressions: omit `<NON_REF>`, bare `*`, and `.` ALT rows; retain real
  literal ALTs from mixed records; and annotate the distinct `<*>` catch-all
  allele as `coding_sequence_variant`, `start_retained_variant`, or
  `stop_retained_variant` without HGVS. Record-level `INFO/END` remains
  provenance rather than changing a literal ALT or `<*>` into a structural
  event. An executable differential splits and compares both `T,<*>` and
  `<*>,T` source orders against VEP 116 and pins its long-REF `<*>`
  allele-length quirk, which can emit an ablation term on complete feature
  overlap. The reusable native variant-tile builder accepts the same exact
  `<*>` event shape
- make pedantic extension builds warning-clean in DuckHTS-owned sources: initialize
  liftover alias storage, remove unused legacy helpers, retain portable allocation
  overflow checks, and omit ELF visibility attributes on MinGW
- recast the retained DuckVEP/FastVEP whole-genome comparison as an illustrated,
  evidence-first report. On the declared complete GIAB HG002 workload, DuckVEP
  records 2.55-fold and 2.12-fold same-core wall-time advantages at one and four
  pinned physical cores while matching all 56,998 held-out VEP 116 transcript
  pairs, consequence sets, and HGVSc/HGVSp suffixes. The report keeps its exact
  workload, output, run-count, and peak-RSS qualifications, directly benchmarks
  FastVEP fastSA and DuckDB on the same dated ClinVar payload and 4,095,611
  HG002 allele queries, and retains measured multi-provider AlphaMissense,
  assembly-correct REVEL, and phyloP BigWig workloads. It also explains the shared
  sweep/fact/rule design, late SQL presentation/provider joins, and layered test
  infrastructure, and plots the latest checked 5,100,500 randomized property
  trials plus 100,268-pair generated VEP differential. It does not extend the
  result to unmeasured predictors
- bounds-check htslib's in-place `BQ`/`ZQ` tag rename before writing the tag
  name, avoiding GCC 11's zero-size-region diagnostic while preserving BAQ
  behavior
- clarify the public DuckVEP model contract before release: the native kernel is
  transcript-source-neutral, while the supplied builder compiles the Ensembl core set;
  transcript-to-genome sequence corrections and circular-origin geometry remain
  unsupported, GENCODE Basic/Primary membership is retained for SQL filtering, and path
  projection or phased composition is never implicit
- make the Fedora CRAN-reproduction job install the suggested `Rtinycc` package before
  strict dependency checks instead of failing before Rduckhts is built
- document DuckVEP's exact sequence-path contract for X/Y pseudoautosomal regions,
  patches, and alternate haplotypes. Ensembl `assembly_exception` projections,
  `alt_allele` gene-equivalence metadata, and path-specific transcript rows are distinct;
  the current model loader performs no implicit path projection. Also reclassify official
  Ensembl Variation release-VCF `VE` comparisons as release-product audits rather than
  VEP executable oracles after a release-116 X/Y PAR witness showed the two products can
  differ while DuckVEP matches the pinned executable
- reproduce VEP 116's peptide-endpoint test before protein-HGVS 3-prime
  shifting. An in-frame insertion that copies the final translated residue can
  remain an HGVSp insertion rather than being promoted to a protein duplication,
  even when HGVSc is a transcript duplication. Add the minimized held-out
  differential witness and record the helper ordering in the compatibility errata
- make the executable rare-state campaign pass its generated maximum allele length
  through to the VEP differential, including the retained VCF anchor base. A 100-base
  campaign can no longer be reported from the runner's former 50-base default subset;
  the eligibility audit must retain the requested long-allele strata
- centralize the executable-language leaks required for Ensembl VEP 116 HGVS
  parity in one named compatibility policy instead of embedding release-specific
  codon-table and Perl-string behavior in individual algorithms. Consequence
  projection and HGVS now consume one borrowed per-event/transcript fact object,
  including one shared transcript edit and one shared terminal-partial-insertion
  state. Add `duckvep_allele_geometry(...)` so SQL provider joins can use the exact
  raw VCF span, VEP feature span, minimized edit span, and insertion point interpreted
  by the native engine. The held-out 100,000-trial UBSan campaign exposed an
  out-of-range read in the independent HGVS-shift test oracle; repair the oracle,
  preserve the failing seed, and require the same seed to pass before recording the
  campaign
- register the scalar and list forms of `duckhts_alt_to_list(...)` and
  `bcftools_norm_row(...)` as real DuckDB overload sets. Derived-query normalization
  can now consume the `VARCHAR[]` ALT column returned by `read_bcf()` instead of
  failing at bind time despite the documented list signature
- preflight the peak intermediate CDS length before applying an exact-alias
  multi-edit haplotype. A high-coordinate insertion followed by a lower-coordinate
  deletion can now return `BUFFER_TOO_SMALL` without mutating the caller buffer even
  when the final CDS length would fit. Also relabel the historical pair-level
  Clopper--Pearson calculation in the conformance report as descriptive under an
  independent-pair model; clustered transcript/object pairs and deliberately targeted
  generators are not presented as a deployment error-rate bound, while every observed
  mismatch, unresolved state, extra row, or missing row remains a release failure
- expose `duckhts_htslib_version()`, `duckhts_htslib_features()`, and
  `duckhts_htslib_feature_string()` as immutable runtime diagnostics for the htslib
  actually loaded with the extension. Rduckhts now publishes a versioned installed
  htslib linking receipt with exact headers/library paths, static dependencies,
  configured features, and source/build identity; its public accessor rejects
  source/header/runtime version disagreement and is exercised by an in-memory
  Rtinycc-built downstream C consumer that opens bundled BAM, CRAM, BCF, and VCF files,
  using the active SDK system headers on macOS. An omitted link mode selects the
  shared or static contract chosen when Rduckhts was configured; the compatibility
  `htslib_rpath()` helper follows that same configured contract and returns an empty
  loader path for static-only installations
- add `read_bigwig(path, region := NULL, blocks_per_iteration := 64)` for
  projection-aware scans of stored zero-based, half-open BigWig signal intervals.
  Comma-separated htslib-style regions are merged and deduplicated; full scans claim
  nonempty contigs and region scans claim merged ranges across DuckDB workers, with one
  mutable handle and iterator per worker. Vendor libBigWig 0.4.8 at commit
  `43c294ef1721a73b760803ca5e9410d581b98f17`, route its read-only I/O through DuckHTS's
  htslib `hFILE` transport for local, native remote, and browser-wasm access, and retain
  libBigWig's upstream correctness fixture and license. Oversized chromosome tables,
  malformed chromosome-tree IDs, truncated zoom headers, unreadable R-tree indexes,
  oversized block allocations, and truncated data blocks are rejected before indexed
  storage or interval decoding
- correct the real-WGS regulatory-provider plan after `EXPLAIN` showed that the
  documented chromosome equality forced a hash join with range residuals rather than
  IEJoin. Two packed RegionKey inequalities encode chromosome plus half-open coordinates
  exactly for the supported contigs and produce the identical 745,252 overlap pairs and
  414,813 matched alleles in 0.770 seconds instead of 83.960 seconds; the measured
  cgranges bulk alternative takes 1.144 seconds with lower peak RSS and remains the path
  for arbitrary contig names. Replace the 88-million-row retained consequence table and
  global ordered write with a direct four-writer Parquet stream under a 4 GB DuckDB memory
  limit. The full rich/HGVS plus ClinVar, ClinvArbitration, AlphaMissense, gene-constraint,
  and regulatory composition now writes 88,392,840 rows in 28.841 seconds with 5.31 GiB
  process high-water RSS; an order-independent full-row fingerprint matches the earlier
  46.87 GiB retained-intermediate run, which remains in the benchmark receipt as the
  diagnosed failure
- replace the root DuckVEP fixture-led narrative with a real human annotation flow over
  a public HG002 40x DeepVariant GRCh38 whole-genome callset, the complete Ensembl 116
  GRCh38 transcript/regulation model, collision-safe ClinVar and ClinvArbitration joins,
  AlphaMissense, gnomAD gene constraint, and an
  IEJoin-compatible regulatory interval provider. Show how each reusable provider Parquet
  relation is built from its declared release artifact, then present the case workflow as
  separately timed SQL stages and tabulate the resident-engine and FastVEP
  comparisons. Explain the continuing sorted transcript/feature sweep, immutable-model
  versus per-worker memory,
  relation-native supplementary-provider contract, and the fixed/property/statistical/
  executable/corpus conformance ladder. Record a timed whole-genome run over
  chromosomes 1--22, X, Y, and MT in the rendered throughput report, including its peak
  process memory, and distinguish extension-build, README-render, and optional VEP-oracle
  prerequisites
- document the end-to-end DuckVEP corpus and release-upgrade workflow: separate source,
  model, oracle, and comparison identities; preserve original-record-to-analysis-allele
  lineage and every pair denominator; inventory the generated, GIAB, ClinVar, GRCh37,
  non-human, regulatory, SV/BND, official Ensembl release-VCF, and HPRC lanes; and state
  exactly what is portable today versus what still needs a published external model/corpus
  pack. Limit large-artifact byte hashing to acquisition, publication, transfer, or an
  explicit release audit rather than presenting repeated full-file hashing as biological
  rigor. Add an optional `{targets}` campaign DAG that tracks
  corpus/model/reference/receipt paths, skips unchanged campaigns using its native file
  tracking, branches at coarse named campaigns, retains saved error workspaces, builds the
  clean release extension once, and reuses its revision-bound receipt across branches.
  Keep `blit` as the quoted shell-script execution layer for targets-to-runner and
  micromamba/VEP commands instead of growing a second command runner or generic digest
  cache; each executed evidence run hashes the artifacts it actually consumes, rejects
  caller-supplied precomputed digests, and publishes complete campaign outputs through an
  atomic directory replacement with interrupted-run recovery. Add focused contracts for
  traversal/symlink rejection, case-sensitive path identity, two-stage Windows batch
  quoting, atomic publication, and both recoverable interruption states. Require
  cache-backed campaigns to carry an acquisition/install receipt for the complete
  species/release/assembly cache leaf. The receipt binds the upstream checksum or immutable
  object identity plus `info.txt`, file count, byte total, and a deterministic
  relative-path/size/modification/change-time inventory. A cue-always cache-state target
  cheaply restates that inventory before reuse, detecting incomplete, replaced, or ordinarily edited shards
  without repeatedly hashing the 49 GB cache contents. Keep the staged
  annotation path separate from its stable published identity so methodology audits do
  not retain a temporary path after atomic publication
- close three rare consequence/HGVS states. VEP's start-loss predicate directly evaluates in-frame
  deletion before its generic start test; DuckVEP's staged classifier now establishes
  that dependent fact first, and the offset-based start test requires a 5-prime UTR. A pure
  insertion inside an incomplete terminal codon now exposes the empty-reference,
  insertion-only peptide to consequence predicates while preserving the codon-rounded
  edited-CDS view required by HGVSp. Fixed C witnesses plus exact public SQL and R
  regressions reproduce the remapped `ENST00000650713` state, including
  `c.280_281insAGT`, `p.Ter94=`, and its one-base 3-prime shift against a reference
  fixture that preserves the required downstream sequence. The large-corpus harness now
  spills pair evidence through Parquet,
  releases the resident model before comparison, asserts pair-key uniqueness, and keeps
  every HGVS discordance as an unconditional failure. The statistical executable-oracle
  audit now also fails on every consequence mismatch, missing/extra row, DuckVEP
  unresolved state, a status outside the explicit
  `supported`/`not_applicable`/`unresolved` vocabulary, or a status/value/reason
  inconsistency after preserving the complete pair and summary artifacts. Begin the
  machine-checkable whole-engine state model with a connected transition inventory that
  names observed dimensions, implementation and VEP authority, deterministic/property/
  executable evidence, and honest proof status. The generated check keeps haplotype
  mechanics and unimplemented combined classification visibly outside independent-event
  consequence claims. Make rare-state coverage requirements executable: selected
  statistical states must occur, zero counters require a named fixed C witness, and every
  failed campaign retains its complete seed-specific log. Treat held-out SV/BND and
  HPRC/pangenome campaigns as counterexample-guided state exploration rather than optional
  representativeness checks. Give newly discovered reachable rare classes dedicated
  generator strata instead of depending on accidental sampling. Document the pinned
  upstream VEP and Ensembl Variation test lineage as separate oracle-health and extracted-
  fixture gates. Preserve all 49 release-116 VEP tests, the two release-116 Variation
  consequence/HGVS authorities, and the five release-89 monolithic VEP tests under
  repository/ref-preserving paths with exact source commits and per-file SHA-256 receipts;
  the offline build check rejects changed, omitted, or unreceipted mirrors, while the
  release-source check compares every byte and complete suite inventory with the exact
  declared Git objects. Record the reproducible VEP-oracle self-test environment separately:
  the pinned 49-file suite passes 1,977 assertions with 293 explicit skips under a
  checked-in Linux-64 explicit Conda lock containing VEP 116.0, Perl 5.32.1, and BioPerl
  1.7.8; optional Perl modules can change the suite's dynamic assertion denominator, so the
  receipt preserves the complete solved environment without redundantly hashing its
  Git-tracked lock file.
  Add one explicit release-conformance audit target that requires the exact Git-backed
  mirror check as well as current executable-campaign evidence; the ordinary build remains
  network-free. Pin the two Variation semantic-source filenames rather than accepting any
  two tests from that release. Commit the verbose upstream TAP receipt and make its exact
  executed-file inventory, plans, assertions, per-file passes, skip reasons, and final
  result checksum- and content-verified; any `not ok` is fatal. Harden statistical
  history publication against excluded tests, untracked or mid-run source changes,
  concurrent campaigns with different ledger names, and process termination during
  journal cleanup; stale journals are recovered before the clean-worktree gate and one
  recoverable lock per destination directory prevents concurrent
  custom ledger pairs from replacing a shared output file. Official campaigns invoke the
  committed root Makefile with inherited GNU Make controls and optional property compiler
  flags cleared, then recheck source provenance after consuming the final evidence input. Dead
  publication owners are now detected from `pskill(..., signal = 0)`'s returned status,
  so their journals can actually be recovered.
  Define current campaign evidence by unchanged implementation and executable-conformance
  inputs since the measured ancestor revision, so the later commit that records a receipt
  does not make that receipt stale while any semantic source or harness change still does;
  the comparison now covers the complete extension/readers/vendor/build-helper closure,
  upstream semantic mirrors, and pinned build submodule. Staged, unstaged, compiler-like
  untracked inputs or a dirty build submodule make the strict audit fail.
  Checked executable campaigns likewise invoke explicit committed Makefiles with inherited
  GNU Make controls cleared, distclean vendored htslib, and reject ignored or untracked
  compiler inputs before rebuilding the receipt-bound extension.
  Clear inherited compiler, CMake, DuckDB, vcpkg, and toolchain controls from the checked
  build and regenerate its platform/version metadata through the committed configure helper
  before compilation.
  The smaller
  legacy monolithic VEP suite is not a hidden conformance authority, and VEP's
  “subversion” is its point-release number rather than SVN. Split
  alternative transcript, structural, interval, NMD, HGVS, and haplotype execution paths
  and require every implemented path's inputs and declared terminal state to be reachable.
  Resolve randomized properties, executable corpus campaigns, and explicit fail-closed
  error/status outcomes through checked manifests; report the unimplemented combined
  haplotype classifier as a structurally connected planned path, never as an executable
  one. Pin the rare complete-first-codon deletion and terminal partial-codon insertion
  through the public rich-plus-HGVS relation as well as the kernel and executable
  differential; the public reduction retains the no-UTR absence of `start_lost` and the
  apparently contradictory stop-gain consequence with `p.Ter5=` rendering.
- make HGVS differentials unconditionally fail closed: the corpus harness no longer
  accepts a flag that converts unresolved, mismatched, missing, or extra HGVS rows into a
  successful run. Reproduce two VEP 116 protein-formatting states exposed by the complete
  ClinVar mitochondrial shard: the late `fsTer`/`extTer` stop search uses BioPerl's
  implicit standard codon table even when the transcript peptide uses mitochondrial table
  2, and cached `stop_lost` plus a deletion-form peptide takes precedence over the later
  frameshift formatter. The fail-closed complete mitochondrial ClinVar rerun is exact for
  all 67,828 transcript pairs, including 3,294 present HGVSc and 2,354 present HGVSp
  values; the 25 initial HGVSp disagreements remain the discovery witness
- close rare HGVS states found by a 100,000-random-allele executable VEP 116
  differential, rather than by the C property suite alone. Shifted in-frame
  start-loss insertions perform VEP's sequence-dependent peptide-level 3-prime
  rotation before selecting flanking reference residues; a shifted frameshift
  at protein position 1 retains `Ter?`, while later positions can perform VEP's
  late stop search at the original CDS coordinate with the restored unrotated
  allele; and a
  minimized differing base just outside a transcript remains eligible for
  complete-feature clamping, allowing terminal `CG>CC` to render `c.*10dup`.
  Fixed SQL witnesses preserve the positive and negative rotation states and
  the exact HGVSc/HGVSp strings
- add a fail-closed official Ensembl release-VCF conformance runner for literal
  SNVs. It maps each lossless `VE` row to a VCF ALT through the producer's
  zero-based allele Index, aggregates
  consequence sets per transcript, runs the public rich DuckVEP relation against
  a receipt-matched model, and rejects mismatched, missing, extra, oracle-less,
  or unsupported rows. The documented non-SNV follow-up is pinned to Ensembl
  Variation release/116's GVF `Variant_seq`/`Index` plus `gvf2vcf.pl` lineage.
  Document that the release CSQ presentation overwrites repeated consequence
  terms for one allele/feature and therefore is not a full-set oracle; non-SNV
  ownership must not be guessed from padded VCF ALT strings
- let the deterministic DuckVEP corpus stager select every primary-contig tile
  for full GIAB/ClinVar performance gates, and record a caller-declared corpus
  name plus the dense-versus-full selection mode in its receipt. The historical
  density-ranked default remains unchanged
- extend the unified `duckvep_annotate(...)` relation with `rich := TRUE`.
  The fixed public schema retains the compact SO/region masks, IMPACT/status/
  reason codes, positions, amino-acid bytes, NMD codes, and object ordinals
  while adding VEP-facing consequence, IMPACT, region, amino-acid, NMD, and
  overlap-object text plus explicitly named `duckvep_status` and
  `duckvep_reason` audit fields. `rich := TRUE, hgvs := TRUE` fuses candidate
  discovery, consequence classification, and independent-event HGVSc/HGVSn/
  HGVSp in one native pass. Add mixed small/SV/BND and rich-plus-HGVS SQL
  regressions, extend the receipt-bound throughput driver to all four output
  choices, and replace the root README's synthetic-first DuckVEP overview with
  the Ensembl relation compiler, canonical event, conformance, performance,
  supplementary-join, and fair FastVEP comparison contracts
- make the unified `duckvep_annotate(...)` relation fail when a supported
  symbolic ALT disagrees with an explicit structural type, rather than
  silently reinterpreting the event, and make explicit `hgvs := NULL` follow
  the documented `FALSE` default instead of dropping small-variant rows
- replace the separate public small-variant, structural-event, breakend, compact,
  rich, and HGVS entry points with one pipe-friendly
  `duckvep_annotate(events_table, model_name, hgvs := false, ...)` relation.
  The canonical narrow event schema derives and validates each event family,
  dispatches to private native lanes, and returns one fixed compact schema with
  nullable HGVS fields. Add `duckvep_so_terms()` as the generated mask-decoding
  relation, public SQL/R regressions, and rendered root/package README examples
- measure all four public output contracts on all 4,095,611 model-addressable
  GIAB HG002 v4.2.1 literal alleles against the complete Ensembl 116 GRCh38
  model, including 1,383,580 regulatory/motif features. At checked revision
  `6c640890` the relation emits 47,835,851 rows at 964,354 compact, 346,030 rich,
  238,325 HGVS, and 180,495 fused rich-plus-HGVS alleles/s on one pinned core;
  four pinned cores reach 3,192,214, 1,513,530, 858,619, and 637,846 alleles/s.
  Five complete passes checksum the full output denominator and separate
  full-row fingerprints prove one-thread/four-thread equality for every output
  contract. See the rendered `benchmarks/duckvep_throughput.md` evidence
- extend the rendered VariantKey/RegionKey supplementary-annotation benchmark with
  isolated peak-RSS measurements and real dense exact providers. Official AlphaMissense
  v2 GRCh38 (71,697,556 rows), a receipted REVEL v1.3 GRCh37 projection (77,966,138
  rows), ClinvArbitration Zenodo record 16792026 GRCh38 (3,647,840 rows), ClinVar,
  GIAB HG002, Ensembl regulation, and gnomAD constraint are staged as typed Parquet
  projections. A deterministic genome-spanning REVEL key sample prevents favorable
  leading-row-group pruning. On one/four pinned i5-13500 performance cores, REVEL
  processes 1.27/4.44 million probe alleles/s, AlphaMissense 1.52/5.19 million/s, and
  ClinvArbitration 13.84/48.76 million/s. Fresh-process serving peaks remain 175--190
  MiB for those exact joins; one-time AlphaMissense and REVEL preparation peaks at
  1.10 and 1.25 GiB. The 643,528-interval string-labelled cgranges build plus full-GIAB
  probe peaks at 146 MiB versus 665/712 MiB for the per-contig, EXPLAIN-confirmed
  DuckDB IEJoin plan.
  Synthetic cgranges construction peaks at 129 MiB per million intervals without
  labels, 145 MiB with BIGINT labels, 197 MiB with VARCHAR labels, and 1.25 GiB for
  ten million BIGINT-labelled intervals. Narrow key-plus-payload storage projects to
  1.82--4.33 GB for 705,486,649 TOPMed Freeze 8 rows and 3.03--7.20 GB for
  1,172,689,405 live dbSNP Build 157 RefSNP rows. Twelve equally dense exact providers
  project to 27--32 minutes and 46--53 minutes respectively on four cores; these are
  explicit logical-time projections, not measured population runs. The accompanying
  design contract requires assembly/normalization receipts, collision-safe reversible
  and hashed lanes, sequential provider scans, and RSS-bounded chromosome/tile tasks
  rather than full-catalog cgranges indexes or twelve concurrently resident providers.
- add `duckhts_contig_key(...)` as the conservative chromosome/contig join authority for
  VCF, dbSNP, and DuckVEP preparation: remove one non-empty leading `chr` prefix,
  normalize mitochondrial `M`/`MT` spellings to `MT`, uppercase `X`/`Y`, and preserve all
  other suffixes. Numeric sex chromosomes, accessions, patches, and alternate loci are not
  guessed; DuckVEP callers must still reject model-side key collisions and the model
  compiler retains exact same-name, same-length reference matching
- add a rendered, receipt-pinned end-to-end DuckVEP/FastVEP comparison that
  includes compressed GIAB VCF decoding and real 17-column tab output. On one
  pinned i5-13500 performance core, DuckVEP also enforced the sorted-input
  contract inside the measured query and completed 4,048,342 records in a
  three-run median 64.54 seconds, versus 164.38 seconds for the current FastVEP
  native build. These are explicitly different native output contracts, not an
  engine-only speedup claim. The report separately controls FastVEP Rayon
  threads and DuckDB task threads. At four pinned physical performance cores,
  DuckVEP completes the same workload in a three-run median 32.06 seconds
  versus FastVEP's 68.09-second observation, a measured 2.12-fold
  same-core-count wall-time advantage. DuckVEP scales 2.01-fold from one to
  four threads at 251% median aggregate CPU use; measured process RSS rises
  only from 5.47 to 5.57 GiB, which rules out a fourfold total-RSS increase but
  is not per-allocation attribution. The report also records FastVEP's
  2.81-fold six-core speedup and 289% aggregate CPU use, retains output
  digests, and compares both engines with the same executable VEP 116 HGVS
  oracle instead of treating speed as evidence of semantic parity
- reset worker-local point and normalized-span exon ranks before reusing a workspace
  after a non-monotone prepared-event vector. A later variant can skip a transcript
  after an earlier forward jump, leaving that transcript's rank ahead even when the
  next DuckDB vector begins after the prior vector's final coordinate. A deterministic
  two-vector pure-C regression compares the reused workspace with a fresh workspace
  and preserves the exon consequence
- fix cumulative HGVS rendering for transcript or protein strings larger than
  the worker's initial scratch buffer. Renderers now report the exact required
  capacity and return `BUFFER_TOO_SMALL` before the adapter retries; the adapter
  also preserves DuckDB's checked UTF-8 rejection and validates every HGVS text-
  arena slice before materialization. Pure-C, SQL, and R regressions include a
  1,405-base inserted sequence matching the long-allele class found by the full
  ClinVar run and independent transcript/protein strings beyond the initial
  scratch capacity. At the exact fixed revision, pinned one-core complete-corpus runs
  process 4,438,467 literal ClinVar alleles at 391,848/s compact, 174,984/s rich,
  and 90,594/s with cumulative HGVS (126,733,707 rows), while 4,095,611 GIAB
  HG002 alleles run at 921,190/s, 447,266/s, and 244,222/s respectively
  (47,629,345 rows). The checked rendered report records five passes, the
  5,000-base transcript distance, CPU affinity, input and output denominators,
  and the absence of resident regulation/motif features. The throughput driver
  now also permits the cumulative HGVS surface to load the resident
  regulation/motif relation: interval-feature rows pass through the same
  consequence sweep with NULL HGVS fields, as pinned by SQL and R regressions,
  rather than requiring a second annotation scan. With all 1,383,580 resident
  RegulatoryFeature/MotifFeature intervals loaded, the full-corpus core-VEP
  rates are 387,944/s compact, 173,439/s rich, and 92,806/s HGVS for ClinVar,
  and 1,121,164/s, 468,230/s, and 249,004/s for GIAB. Each exact-head row now
  requires a vendored-htslib `distclean` followed by an in-tree release rebuild
  and retains its extension digest,
  physical/logical model, reference, staged-corpus, and original-VCF digests
  plus a full-public-row fingerprint. Executable HGVS pair artifacts carry the
  same source/binary/model/reference lineage, including separate source and exact
  sampled-VEP-input digests, and the checked history rejects
  unbound diagnostics. Capacity-one pure-C and greater-than-64-row SQL
  regressions prove that transcript, RegulatoryFeature, and MotifFeature
  observer callbacks resume without replay or loss when the result arena grows
- preserve declared source record IDs, `IMPRECISE`, `CIPOS`, and `CIEND` when the executable-
  VEP structural differential rebuilds its sampled VCF. A checked-in GRCh38 witness pairs
  nominal and imprecise CNV, DEL, DUP, tandem-DUP, INV, and INS records: VEP 116 and
  DuckVEP matched all 466 transcript pairs, and each engine produced identical nominal and
  imprecise consequence multisets for all six event kinds. This pins the intentional
  nominal-`POS`/`END` consequence contract while retaining confidence intervals as source
  evidence
- accelerate the shared DuckVEP consequence/HGVS execution path without adding a
  second biological authority: pack splice facts, use generated SO-impact masks,
  prepare normalized codons once, and let the cumulative HGVS adapter observe the
  consequence pass instead of replaying transcript classification. Stable active-set
  compaction now preserves `annotation_index` across DuckDB vector and disjoint ordered
  partition starts. The dense-region benchmark driver records arbitrary transcript
  distances, explicit ordered input partitions, full public-row multiset fingerprints, corpus
  receipts, and composition. On 517,097 annotation-dense GRCh38 alleles, one pinned
  i5-13500 P core emits 26,518,787 compact rows in 2.106 seconds at the 5,000-base
  distance (245,535 alleles/s); four pinned P cores and four disjoint ordered partitions
  take 0.632 seconds (818,191 alleles/s) with the same row-multiset fingerprint. Source
  ownership keeps the resident model immutable and shared; GNU `time -v` observed process
  peak RSS rising from 5,446,084 to 5,453,280 KiB, without a model-sized step, but that
  process measurement is not allocation attribution. Zero-, 10,000-, and 50,000-base
  runs retain exact one/four-worker row-multiset fingerprints; the
  50,000-base case emits 88,784,213 rows with an 8.2 MiB four-worker RSS premium. The
  fixed VEP breakend overlap-allele admission distance remains separate from the
  caller-configurable transcript search distance
- add `duckvep_annotate_hgvs(...)`, a cumulative independent-event surface that returns
  the compact consequence row together with transcript `c.`/`n.` and default-VEP protein
  `p.` HGVS suffixes, structured status/reason fields, and the applied transcript-direction
  shift without repeating candidate discovery. `duckvep_model_load(...)` can now bind an
  existing indexed reference FASTA through an exact ordinal/name/length relation; model
  validation never creates or modifies an index and pins open read descriptors for the
  validated FASTA, `.fai`, and optional `.gzi`. Linux workers reopen those descriptors,
  Windows retains a resolved source under deny-write sharing, and other POSIX workers open
  the resolved source independently with identity checks rather than sharing `/dev/fd` seek
  state. Each annotation worker owns
  its mutable faidx handle and a forward-read-ahead reference window reused by contained
  sorted alleles. External in-place mutation of a loaded source is outside the model
  contract and is rejected when descriptor metadata or the resolved source identity changes
  around a fetch. Explicit NULL
  for an optional model relation or reference is equivalent to omission. One prepared event/CDS edit authority
  feeds consequence evaluation and the HGVS-facing transcript edit; DNA placement, repeat
  rotation, and alternate-protein reconstruction then consume that same edit, while bounded
  allocation-free renderers keep VEP's default unparenthesized HGVSp distinct from its
  optional prediction display. Deterministic, SQL, R/DBI, and randomized pure-C coverage
  spans both strands, reference mismatch, missing-reference state, repeat shifting, mixed
  models in one DuckDB vector, ordinary peptide replay, and extended frameshift translation.
  Transcript rows admitted only through an upstream/downstream distance now report HGVS
  `not_applicable`, matching VEP's absent HGVSc, instead of presenting transcript-external
  edit geometry as an unresolved projection. HGVSc numbering also preserves VEP 116's
  representation-specific phase asymmetry: a literal exonic SNP uses the phase-aware CDS
  start, while intronic SNPs, indels, and multi-base features continue through VEP's
  phase-neutral generic transcript-coordinate path. Protein HGVS now returns
  `not_applicable` when VEP's first or last genomic-to-peptide mapper item is a Gap, instead
  of presenting an ordinary CDS-overlap/no-HGVSp state as a reconstruction failure. When
  transcript HGVS fails reference validation, protein status now uses VEP's cached
  complete-feature coding predicate rather than the original region label; a 5-prime-UTR
  insertion that could shift into coding coordinates remains unresolved instead of being
  mislabeled not applicable.
  A no-reference model now fails closed as `missing_reference` when retained uploaded REF
  padding or an anchor cannot be checked by the prepared CDS; it cannot validate only the
  minimized differing REF and emit supported HGVS for a different uploaded allele. Protein
  replay also reproduces VEP 116's `_trim_incomplete_codon` assignment bug: edited CDS
  strings of one or two bases are dropped before appending the 3-prime UTR, while every
  edited CDS of at least three bases remains wholly untrimmed. Reference-backed HGVS now
  keeps VEP's exact constrained +/-1000 genomic shift slice separate from the wider lookup
  view used to validate complete uploaded REF padding and identify adjacent copied sources;
  retained padding cannot change the shift, and insertions copied from more than 1000
  adjacent bases retain `dup` syntax instead of silently degrading to `ins`. Statistical runs publish
  named state-distribution counters so a passing total cannot hide unvisited edit shapes.
  A strict executable-VEP 116 chromosome-21 ClinVar differential matched all 56,998
  consequence rows and found zero HGVSc/HGVSp differences: 20,782 pairs matched both
  strings, 24,089 matched HGVSc with no protein string on either side, and 12,127 had
  neither string. This closes the exercised independent literal-small-variant matrix, not
  genomic HGVS, RefSeq RNA edits, exact structural/BND HGVS, or phased/compound HGVS;
  ferro-hgvs v0.9.0 is a pinned independent
  specification/corpus oracle, not a C/CRAN/Wasm dependency or replacement for VEP 116
  behavior. HGVS execution now consumes the kernel-prepared transcript, exon, and sequence
  views as its canonical model; derives and validates each reference CDS first-stop once at
  model open; projects the transcript edit before lazily attaching CDS edits; scans a
  virtual single-edit CDS without rebuilding the complete alternate sequence; and renders
  through one reusable worker buffer with retry only when the result exceeds its capacity.
  Consequence sidecars remain a cache rather than a second coding authority: an absent
  frameshift bit is conclusive only for length-preserving CDS edits, while length-changing
  splice overlaps run the full peptide delta unless the sidecar positively proves a
  frameshift. Exact VEP regressions include the ClinVar splice-overlapping deletions that
  render `p.Gly180AspfsTer36` and `p.Ala359PhefsTer8` despite lacking a consequence-side
  frameshift term. The production throughput driver accepts `chrom` as the sequence-region
  name column used by the final staged Ensembl model, so the HGVS workload is reproducible
  from that canonical staging relation rather than requiring a benchmark-only alias. On
  the pinned one-thread, 200,000-allele mixed-coding workload, cumulative HGVS execution
  falls from 32.106 to 4.579 seconds: 43,678 input alleles/s and 1,257,200 generated
  transcript-HGVS rows/s. The matched rich lane is 2.067 seconds, reducing the incremental
  HGVS tax from 15.79-fold to 2.22-fold while preserving the same 5,756,720 output rows and
  byte checksum. The sequence-pool first-stop cache extends the public standalone model
  view and advances the kernel ABI to 0.17.0
- match VEP 116 for complete transcript overlap by ordinary long literal
  alleles: a normalized deletion now enters the same tier-1
  `transcript_ablation` predicate as a symbolic deletion, while an equal-length
  uploaded span keeps VEP's four-comparison predicates on otherwise-empty UTR
  intervals and suppresses `coding_sequence_variant` even when sequence
  evaluation independently produced an unknown-coding fact. Add fixed C, SQL,
  and R witnesses plus checksum-pinned HPRC pangenome long-allele differential
  coverage; the configured 5,000-base upstream/downstream distance affects only
  candidate admission outside transcripts, not these overlapping states
- keep paired-BND result materialization linear in the dominant transcript-row
  count: transcript and interval-feature evaluators remain separate sorted
  streams, only the smaller feature stream is ordered by object kind, and a
  worker-owned merge buffer combines them in variant-major order. Models with
  no resident regulation features now retain the original transcript-only fast
  path instead of sorting an already ordered expansion
- tighten the DuckVEP statistical consequence oracle around VEP 116 terminal-codon
  insertions: the insertion-length-aware endpoint reconstruction is now modeled only for
  empty or `X`-containing local alternate peptides, while concrete local peptides retain
  VEP's `ref_eq_alt_sequence` path. A held-out reverse-strand regression discovered after
  93,064 generated cases now pins the resulting
  `frameshift_variant&stop_gained` state
- keep VEP's fixed 5000-base BND overlap-allele admission independent of the
  caller-selected transcript window in both directions: with a zero directional distance,
  an admitted local allele whose upstream/downstream predicate is disabled now contributes
  default `intergenic_variant` beside mate-derived `feature_truncation`. Add C, SQL, R, and
  executable-VEP regressions at zero, intermediate, default, and wider distances so the
  shared 5000-base default cannot hide this allele-row union
- close the remaining typed VEP-116 structural consequence inputs without inventing semantics for unused payloads: `duckvep_annotate_sv(...)` and its compact form now accept structural tandem repeats as `STR`/`TANDEM_REPEAT`/`CNV:TR`, preserve that event identity, and reproduce VEP's tandem-duplication gain/insertion predicates; bounded repeats expanded to literal alleles continue through the small-variant path. Paired-BND annotation now queries resident RegulatoryFeature and MotifFeature indexes at both the shifted local point and verbatim mate point and reproduces VEP's asymmetric feature semantics: local exact hits keep the base regulatory/motif term, mate-only exact hits use generic HIGH-impact `feature_truncation`, a same-contig shifted local point outside but within VEP's fixed 5000-base admission distance adds `intergenic_variant` to that mate-discovered object, and the local base term wins when both points hit one object exactly. Mixed transcript/regulation BND batches are restored to variant-major order before DuckDB list materialization, preserving one result list per input event. The executable oracle collapses byte-identical object rows, unions distinct allele-level consequences per object, and rejects conflicting non-consequence state. Add one shared explicit event/object-pair kernel path, SQL/R mixed-vector regressions, randomized all-feature BND/STR oracles, and executable-VEP breakend generation that targets feature starts, midpoints, and ends in raw-local, verbatim-mate, both-exact, mate-exact/local-close, exact-5000, and beyond-5000 forms. Fixed C/SQL/R regressions use a 10000-base caller window to prove it cannot widen VEP's separate fixed structural-allele cap; randomized sweep windows span 0 through 65535 bases instead of stopping at the shared default. Bump the standalone kernel ABI to 0.15.0. Exact VEP 116 source audit confirms that `CIPOS`/`CIEND` and structural inserted sequence do not alter its registered 41-term consequence predicates, so they remain relational provenance and future HGVS/round-trip inputs rather than ignored hot-kernel parameters
- keep unprojected FASTQ query names outside the BAM publishing limit: direct `read_fastq(...)` scans now accept long headers when `NAME` / `PAIR_ID` are neither returned nor needed for paired-file comparison, while name-producing scans retain the htslib-compatible limit. Also make an explicit `duckhts_fastq_qc(..., max_cycles)` value below 128 cap the aggregate's initial per-group cycle allocation instead of allocating the default 128-entry growth quantum
- add `duckhts_fastq_qc(sequence, quality [, max_cycles])`, a bounded aggregate over canonical FASTQ strings that emits exact global read/base/Q20/Q30/Q40/base-composition totals and compact per-cycle sufficient statistics without relationally expanding every base. The shared scalar kernel is the correctness oracle; AVX2, ARM NEON, and wasm SIMD128 slots use the existing per-kernel dispatch and preserve exact scalar results. Add SQL/R aggregate regressions, seeded standalone SIMD contracts, target-compilation checks, and a pinned one-core HG001 exome comparison against current fastp
- accelerate `read_fastq(...)` by parsing FASTQ records directly over htslib transport into only the projected DuckDB columns, removing the temporary `bam1_t` round trip while preserving multiline sequence/quality framing, htslib-style query names, paired/interleaved checks, string and packed nt16/Phred output, quality-encoding conversion, and count shortcuts. Truncated sequence or quality blocks now raise precise DuckDB errors instead of being mistaken for clean EOF. Add SQL/R multiline, packed-output, and truncation regressions plus a pinned one-core before/after benchmark and a separately labelled current-fastp QC comparison
- repair the installed R package's `duckhts_build(...)` fallback so it gets the DuckVEP kernel source list from the same helper as package bootstrap instead of referencing a bootstrap-local variable
- update the checksum-pinned vendored htslib dependency to 1.24 and use its native BCF/tabix multi-region iterators for indexed `read_bcf(...)`, `read_bcf_v2(...)`, `read_gff(...)`, `read_gtf(...)`, `read_tabix(...)`, and every `read_bcf_appender(...)` path. Overlapping or repeated region requests now emit each matching record once. The appender's `region_threads` partitions work only by primary contig and keeps every interval for that contig in one native iterator, so thread count no longer changes the target schema or row multiset; remove the thread-only `duckhts_region_idx` column and retain opt-in `FILE_OFFSET` as the file-order token. `read_bam(...)` already used the equivalent deduplicating `sam_itr_regarray(...)`; add a spanning-alignment regression across disjoint intervals. Keep BCF work claiming iterative and bounded to 16 workers, with a materializing regression over 256 leading header-only contigs plus appender checks across empty requested contigs. Build vendored htslib as GNU C17 so GCC 16 does not compile this pre-C23 dependency under its new GNU C23 default. Add SQL/R regressions and a Fedora GCC 16 R-devel check matching CRAN's `r-devel-linux-x86_64-fedora-gcc` environment
- emit Ensembl VEP 116's six regulatory-region and transcription-factor-binding-site consequences directly from the main small-variant and exact structural adapters. `duckvep_ensembl_regulation_features(...)` prepares a source-identified relation from release-matched funcgen tables and excludes EMAR rows exactly where VEP's source does; `duckvep_model_load(...)` keeps its five hot columns in a separate immutable SoA and cgranges seed index, while stable IDs and metadata remain relational. Transcript and feature sweeps advance together through the same generic sorted-interval helper and resumable output cursor; rich and compact rows identify the overlap object and its dense feature ordinal. The original eight-argument `duckvep_model_receipt(...)` call remains valid, with regulation_features_table as an optional named relation whose geometry is validated, counted, and hashed. The networked fixture recipe now pins and checksum-verifies exact Ensembl-116 core and funcgen manifests, folds them into a canonical source-manifest hash, and ships three real MotifFeature rows on the 1,143-base `KI270395.1` region for offline SQL/R tests. A brute-force all-pairs oracle checks one-row cursor resumption across 3,000 randomized small-allele scenes and 3,000 exact-SV scenes. Executable VEP 116 agrees on all 14,955 annotation-object pairs from 1,196 chromosome-21 GIAB sites and all 120,224 pairs from 2,700 generated exact structural events, covering every new SO term with no unresolved, extra, missing, or discordant row. The standalone kernel ABI is 0.14.0
- add dedicated paired-BND consequence functions `duckvep_annotate_breakend(...)` and `duckvep_annotate_breakend_compact(...)`. Both raw VCF loci enter one event; candidate discovery queries the resident cgranges index around both, while ordinary topology reproduces VEP 116's shifted local position and mate-aware `feature_truncation`. Results union VEP's endpoint-overlap consequence sets once per transcript; mate-only rows expose NULL rich region / zero compact region mask. The surrounding relation retains raw ALT, orientation, identity, and provenance. A seeded five-chromosome campaign covering all four bracket orientations generated 1,004 events and matched all 91,428 isolated executable-VEP transcript pairs with no disagreement, extra row, or missing row. The oracle uses one BND per VEP input buffer because VEP 116's chromosome-blind mate-coordinate interval tree otherwise lets neighboring breakends change the result. The new paired-event columns and explicit candidate-pair entry point make the standalone kernel ABI 0.13.0
- re-audit the two retained full-model GRCh38 ClinVar samples against the indexed VEP 116 cache after the cross-assembly consequence fixes: the coding-enriched sample now matches all 287,836 transcript pairs and the cross-chromosome sample all 316,397, with no unresolved, extra, missing, or discordant rows. Keep the previous nonzero runs in the append-only ledger so the rendered report shows that current evidence supersedes, rather than erases, the earlier frontier
- add typed exact structural-span annotation through `duckvep_annotate_sv(...)` and `duckvep_annotate_sv_compact(...)`: span operations use one-based inclusive coordinates, while INS uses `start = end = P` for the interbase site after reference base P; callers also supply DEL/DUP/TDUP/INV/INS/CNV/UNKNOWN operation and explicit copy direction, and contradictory metadata fails closed. Extend the pinned VEP-116 Sequence Ontology registry from the 34 transcript terms to all 41 registered terms, with regulatory-region and transcription-factor-binding-site facts evaluated by a separate interval-feature predicate producer rather than fake transcripts. Add seeded executable-VEP structural exploration across transcript/exon/intron/splice/UTR/CDS/start/stop states and allow independent campaigns to share one model database through read-only attachment. Eight GRCh38 chromosome/seed campaigns generated 40,375 events and matched all 2,140,911 executable-VEP transcript pairs. A separate held-out seed generated 100,000 random small events across SNV, MNV, insertion, deletion, and delins shapes; together with 268 fixed witnesses, all 100,268 transcript pairs matched executable VEP 116
- match the pinned VEP Plugins release/116 NMD implementation's separate feature geometry. Consequence and sequence changes still use the minimized edit, but NMD CDS coordinates and exon-end rules now use the complete VEP `VariationFeature`; retained bases in an equal-length allele can therefore change an early-CDS or penultimate-exon decision without changing the applied edit. Pure insertions reuse VEP's one-flank exon-edge projection and preserve the parent `TranscriptVariation`'s reversed CDS range, rather than the expanded allele range rendered in VEP JSON; the valid `1,0` range immediately before CDS base 1 remains defined and escapes by the plugin's early-CDS rule. Reuse the sequence classifier's cached `CDS end <= 101` fact only when the minimized edit and VEP feature span are identical. Pure-C tests pin both strands, exon edges, internal mapper gaps, and cached-versus-exhaustive behavior. The corpus differential executes checksum-pinned `NMD.pm` with a coordinate observer, retains the prediction confusion matrix, and renders it from the same append-only conformance ledger as SO terms; plugin-free and NMD-ineligible rows stay out of the NMD audit when one engine omitted the corresponding consequence row. The complete 48,967-allele ClinVar chromosome-21 run matched all 68,554 eligible NMD transcript predictions—including 29,416 mutually unresolved pairs—and all 1,331,664 core consequence sets
- avoid resolving the same exon-pair intron twice while evaluating VEP mismatch islands, and skip the shared intron predicate when neither the cached intron nor any splice/short-intron window can contribute. Keep that predicate inlined so the sorted point-classifier machine code remains unchanged; the checked-in benchmark reports the coding-SNV control separately as measurement noise rather than claiming an SNV speedup
- prepare each validated transcript's CDS-to-cDNA origin, end, starting exon, and phase once when opening an immutable DuckVEP model, so coding projection reuses those numeric relations instead of binary-searching both CDS endpoints for every variant/transcript pair. Topology-only transcripts whose CDS is not sequence-projectable retain the established exhaustive path. Keep one-time derived-model preparation out of the per-candidate instruction layout and align that hot loop to a 64-byte cache line on supporting compilers, preventing cold model changes from regressing the sorted-SNV lane. The extended standalone model ABI is version 0.12.0
- record the retained exact GRCh37 and *P. falciparum* VEP-cache artifacts in the checked-in DuckVEP conformance ledger, and render the newest tested source ancestor independently for each named corpus so a later run of one expensive corpus neither hides nor implicitly updates the evidence for another
- rebuild multi-edit DuckVEP CDS haplotypes in one linear reverse-coordinate pass over distinct reference and worker-scratch buffers, replacing one CDS-tail `memmove` per edit while preserving reverse-order coordinates, strand orientation, REF validation, exact input/output alias compatibility, and the independent randomized rebuild oracle. A second randomized gate proves that maximal differing islands, separate phased SNVs, and one equivalent uploaded MNV produce identical alternate CDS, peptides, and coding facts on both strands across start, body, and terminal codons
- match all 40,732 transcript consequence sets emitted by the indexed Ensembl Genomes VEP 63 cache for the retained 8,444-allele *P. falciparum* corpus, with every pair resolved and no disagreements, extra rows, or missing rows; the generic CDS-boundary fixes also closed the previous non-human frontier without organism-specific branches
- match all 486,464 transcript consequence sets emitted by the indexed VEP 116 cache for a deterministic 65,616-allele cross-chromosome GRCh37 sample, with every pair resolved and no disagreements, extra rows, or missing rows. This round reproduces VEP's independent start-lost/start-retained predicates; coordinate-only terminal-stop overlap; `cds_start_NF` frameshifts through a synthetic `X`; prepared-CDS partial terminal codons; the distinction between `coding_unknown&missense` and an `X`-suppressed synonymous call; exact-exon rechecking inside short frameshift introns; the inclusive short-intron splice/PPT edge; the unusual co-occurrence of retained-stop and protein-altering predicates; CDS-boundary insertion UTR exceptions; and supported generic coding results for equal-length features crossing the outer 5-prime transcript boundary
- expose VEP-style directional annotation windows on `duckvep_annotate(...)` and `duckvep_annotate_compact(...)`: five arguments retain the 5,000-base upstream/downstream default, a sixth value applies symmetrically, and a seventh value lets callers set upstream and downstream distances independently; zero disables the corresponding direction
- reproduce VEP 116's reverse-strand insertion-length terminal-stop fallback: an insertion whose added genomic span reaches the stop is reconstructed through the original CDS endpoint before deciding whether that stop is retained; materialized and borrowed coding contexts now preserve the same strand/orientation facts
- reproduce VEP 116's independent `coding_unknown` and `missense_variant` predicates for equal-length edits on `cds_start_NF` transcripts; a leading unknown codon may coexist with proven downstream amino-acid changes
- match VEP 116's mature-miRNA boundary predicate for pure insertions. VEP tests the minimized reversed `VariationFeature` interval `(P+1,P)`, rather than the transcript-relative placement point, so an insertion after the last mature-miRNA base now remains `non_coding_transcript_exon_variant`; the frozen GRCh37 indexed-cache differential removed all 3,667 false mature-miRNA calls exposed by this boundary case
- source DuckVEP codon tables from Ensembl `seq_region_attrib`, with VEP 116's table-1 default and the complete BioPerl-supported NCBI table set instead of chromosome-name inference. The Ensembl compiler now retains valid single-residue `initial_met`, `_selenocysteine`, `amino_acid_sub`, and `_stop_codon_rt` Translation SeqEdits as a sparse reference-peptide relation; the immutable model loader validates and packs that relation, and the consequence kernel applies it only to VEP's reference peptide while leaving alternate codon translation unchanged. Unsupported edit shapes and transcript RNA edits remain explicit sequence-withholding states. Attribute values are cast at the importer boundary, so official dumps whose numeric-only columns are inferred as integers remain valid inputs. Model receipts now hash and count mature-miRNA segments and peptide edits, the offline GRCh38/GRCh37 fixtures include their real sequence-region attributes and mitochondrial edit witnesses, and the extended standalone model ABI is version 0.11.0
- match every transcript consequence set emitted by the indexed VEP-116 cache for a deterministic 4,246-allele ClinVar chromosome-21 sample (seed 1, at most 1,000 alleles per shape/length bin): 126,320/126,320 exact pairs, with no unresolved, extra, or missing rows. The Ensembl builder now applies VEP's core-transcript selection before assigning model ordinals and projects each mature-miRNA cDNA attribute into genomic exon segments; `duckvep_model_load(...)` accepts those segments as an optional packed side relation, and the generated rule table gives `mature_miRNA_variant` VEP's precedence over generic non-coding exon terms. The same round fixes insertion placement at transcript/exon boundaries, VEP's empty-UTR endpoint predicate, and coding edits on `CDS_END_NF` transcripts with a one- or two-base partial terminal codon. Bump the standalone kernel ABI to 0.10.0. The cache differential remains a declared chromosome-21 workload rather than a claim of complete VEP behavior, while the corpus runner now records the cache/core/variation build provenance and the production throughput driver can load complete coverage, transcript flanks, and mature-miRNA segments
- add `duckvep_annotate_compact(...)`, the numeric materialization of the same sorted consequence kernel used by `duckvep_annotate(...)`, so transcript/gene ordinals, SO and region masks, status/reason codes, coordinates, amino-acid bytes, and NMD codes can be filtered or joined before text rendering. Cache DuckDB vector data/validity once per chunk, skip the coarse splice-region pass while applying the public per-call reaches directly to the exact generic VEP predicate, return default-window deep-intron states without rescanning irrelevant splice gaps, and generate a sparse fact-to-SO lookup from the existing rule ledger while retaining the rule interpreter as the test oracle. On the pinned one-thread Ensembl-116 GRCh38 topology/GIAB sample (644,292 transcripts, 5,078,384 exon memberships, 100,957 sorted alleles, 1,179,465 output rows), an already-ordered table scan measured 100 ms median across nine compact CLI passes (about 1.01 million input alleles/s and 11.79 million output rows/s). Restating `ORDER BY` at the timed SQL boundary measured 106 ms median in the CLI (about 0.95 million alleles/s) and 107 ms through the checked-in R/DBI driver (about 0.94 million alleles/s); the corresponding rich CLI projection measured 208 ms median. These are workload-specific materialization measurements, and the separate figures distinguish the sorted-kernel floor from SQL order enforcement rather than making a universal throughput claim
- make one edit/CDS/peptide context authoritative for length-changing small variants; production annotation no longer retries a failed context through a shape-specific classifier. Complete transcript-oriented sequence before and after the CDS is packed in one immutable cold byte pool, allowing the allocation-free evaluator to reproduce VEP 116's independent start/stop predicates, endpoint-mapper-Gap behavior, and transcript-associated default `intergenic_variant` without guessing from a short tail. The transcript loader accepts the original 11 columns, the legacy 12-column short-tail form, or a complete 13-column projection; older models fail closed as `missing_transcript_flank`. Bump the standalone kernel ABI to 0.9.0. The regenerated differential is exact for all 268 fixed pairs and all 401,072 pairs across four frozen 100,000-case distributions, with zero unresolved, missing, extra, or discordant rows
- match VEP 116 for equal-length uploaded features that cross from 5-prime UTR into the start codon. DuckVEP now applies the contiguous CDS slice through the shared coding context but evaluates only VEP's start predicates: changing the start emits `start_lost` without a co-occurring stop term, while preserving `ATG` emits `start_retained_variant` even when later coding bases in the same feature change. The 262-row fixed differential is exact for all 252 supported pairs. Pairwise comparison against the previous engine over three frozen 100,000-case distributions shows 3,016, 3,138, and 3,136 mismatch-to-match transitions, zero match-to-mismatch transitions, no remaining unresolved MNVs, and 14, 13, and 11 fewer supported disagreements
- match VEP 116 when retained bases in an equal-length uploaded feature widen the peptide-predicate window beyond its prefix/suffix-trimmed edit. Paired start- and terminal-stop witnesses now distinguish `start_lost&start_retained_variant`, `stop_retained_variant`, `missense_variant`, and `stop_gained` for records that apply the same one-base CDS change but carry different uploaded spans; retained REF mismatches and ambiguous widened windows fail closed instead of retrying the smaller edit. All 248 supported pairs in the expanded 258-row fixed VEP differential are exact, with 10 unsupported contexts remaining explicit. Three frozen 100,000-case distributions reduced resolved disagreements from 674 to 546, 669 to 550, and 682 to 578 through 351 mismatch-to-match transitions with no match-to-mismatch regression
- match VEP 116 when an equal-length uploaded feature crosses from CDS into the transcript-oriented 3-prime UTR. DuckVEP now preserves VEP's unavailable peptide-mapping state and emits `coding_sequence_variant` instead of translating a smaller prefix/suffix-trimmed edit; paired CDS-only and CDS-to-UTR witnesses on both strands prevent blanket stop-predicate suppression. The 252-row fixed differential is exact for all 242 supported pairs, and three independent 100,000-case distributions reduced supported disagreements from 742 to 661, 723 to 660, and 758 to 674
- match VEP 116 when a lengthening replacement's ALT-only mismatch island reaches an intron even though its REF-shaped feature remains exonic. DuckVEP now reproduces VEP's three-base interval-tree intron prefilter before applying the essential-site exclusion; paired fixed witnesses pin both sides of the cache boundary, and two independent 100,000-case held-out differentials reduced supported disagreements from 955 to 742 and from 933 to 723
- reproduce VEP 116's codon-local predicates for length-changing edits instead of classifying from a whole-protein diff or net length alone. `inframe_insertion` now sees the alternate peptide truncated at its first stop while `protein_altering_variant` sees the untruncated peptide, so a local `Y` to `*QCY` change is correctly `stop_gained` alone; shortening delins use VEP's separate codon-string deletion predicate and can be `protein_altering_variant` despite a minus-three-base change. Paired fixed witnesses and randomized delins properties prevent blanket term suppression or modulo-three classification
- reproduce VEP 116's terminal-stop insertion state machine instead of inferring the consequence from length modulo three. Insertions inside or immediately before the terminal codon can now emit VEP's unusual combinations of `inframe_insertion` with `coding_sequence_variant`, `stop_lost`, `stop_retained_variant`, or `stop_gained`; the local trailing-partial-codon `X` exception and predicate order are pinned in a compatibility errata ledger and executable VEP witnesses. The expanded fixed corpus is exact for all 239 supported pairs, with 11 further pairs remaining explicitly unresolved
- match VEP 116's three distinct allele geometries: preserve the uploaded VCF span, derive the parser's one-anchor-removed `VariationFeature` span for transcript candidate and splice predicates, and use the fully trimmed edit only for sequence application. Multi-base splice alleles now follow VEP's differing-region islands and predicate accumulation, start-overlapping length changes can emit `start_retained_variant` alongside their coding consequence, and terminal frame changes follow VEP's stop precedence. The standalone kernel ABI is 0.8.0
- add a deterministic large-state DuckVEP gate combining the independent pure-C property oracles with generated alleles concentrated around transcript boundaries and sampled throughout the transcript. Seeds, generator bounds, exact alleles, pair-level VEP 116 comparisons, unresolved reasons, and statistical summaries are retained per run; the R generator now uses preallocated typed columns so six-figure and larger campaigns do not spend their time growing one-row data frames. The rendered conformance report selects the nearest tested ancestor of the current commit, shows every corpus recorded there, and uses its largest corpus for detailed disagreement tables
- distinguish the existing VEP core `NMD_transcript_variant` biotype consequence from variant-induced nonsense-mediated-decay prediction. `duckvep_annotate(...)` now applies the pinned VEP Plugins release/116 NMD policy to stop-gained, frameshift, splice-donor, and splice-acceptor consequences, returning `triggering`, `escaping`, or explicit `unresolved` state plus independent intronless, early-CDS, last-exon, and penultimate-exon-end escape reasons. The standalone kernel ABI is 0.7.0; on the 64-bit release ABI the compact result remains 56 bytes by using former alignment padding
- `read_bcf()` and `read_bcf_v2()` now recognize the `Format=...` CSQ schema
  spelling used by Ensembl variation release VCFs, exposing their consequence
  fields through the same typed `VEP_*` columns as ordinary VEP output
- add a reproducible typed-Parquet measurement for official Ensembl consequence VCFs.
  Release-116 chr22 contains 14,920,904 records and 30,199,106 CSQ entries; Zstandard
  Parquet is 82.7% of the already BGZF-compressed source for all 51 reader columns and
  58.7% for the 14-column consequence projection
- retain the versioned RefSeq accession carried by each Ensembl MANE Select or MANE Plus Clinical attribute in the prepared transcript relation while keeping only its selection bit in the resident C model; reject empty or conflicting MANE mappings. Give `duckvep_model_receipt(...)` stable provenance column names, and add paired offline Ensembl-116 acceptance fixtures for GRCh38 and the archived GRCh37/GENCODE-19 model. The roughly 116 KiB fixtures exercise real MANE, ordinary coding, and mitochondrial fail-closed paths; explicit staging verifies both dump manifests, reference hashes, and deterministic model receipts while normal tests remain network-free
- document the current DuckVEP Ensembl-model build as a concept-to-code map: staged core relations plus FASTA, relation validation and sequence reconstruction, deterministic receipts, immutable model publication, failure behavior, ownership, and the exact boundary of work not yet implemented. Link the project architecture and DuckVEP contract from the generated README
- add `duckvep_ensembl_regions(...)`, `duckvep_ensembl_transcripts(...)`, and `duckvep_model_receipt(...)`: DuckDB now builds the resident consequence model directly from pinned Ensembl core relations plus tiled matching FASTA sequence, preserves stable/source identifiers and transcript attributes, verifies assembly/contig/exon/translation invariants, and emits a deterministic receipt over both region coverage and transcript content. Ensembl RNA/peptide edits not yet implemented by the kernel retain their flags and CDS span while withholding CDS bytes with an explicit reason, including `_rna_edit` records carried by either transcript or translation attributes. A complete local Ensembl-116/GRCh38-primary build validated 194 regions, 646,577 current transcripts, 5,087,789 exon memberships, and 370,580 sequence-backed coding transcripts through the resident model loader
- accept Ensembl exon phase `-1` for a sequence-backed CDS when translation starts after 5-prime UTR in the same exon. Ensembl and VEP treat that state as zero prepended phase bases; positive phases still prepend one or two `N` bases and the shared model validator still checks the resulting prepared-CDS length exactly
- match VEP 116's terminal-stop precedence for frame-changing edits: when the first affected reference codon is the terminal stop, DuckVEP now emits `stop_lost` or `stop_retained_variant` instead of `frameshift_variant`. The resident transcript query may add an optional twelfth `post_cds_bases` BLOB with up to three transcript-oriented reference bases; this costs three bytes per transcript and is sufficient to reconstruct the original translation endpoint for short terminal deletions. Models without the needed bases fail closed as `missing_transcript_tail`. Bump the standalone kernel ABI to 0.6.0; the real VEP differential is exact for all 210 resolved pairs, with 32 explicitly unresolved pairs and no supported disagreements
- match VEP 116 insertion placement at exon, CDS, and transcript boundaries. The consequence engine now projects a pure insertion through either genomic flank, so an intronic VCF padding base no longer hides a coding insertion at the next exon; splice predicates still use VEP's interbase interval. Real VEP witnesses now cover coding+splice, CDS-to-UTR, and transcript-to-downstream boundaries
- bump the standalone DuckVEP kernel ABI to 0.5.1 and preserve coding failure causes through the compact C result and SQL adapter: unresolved rows now distinguish missing or ambiguous sequence, reference mismatch, non-contiguous edits, unsupported compound effects, invalid projection, and internal capacity failures. Protein coordinates and scalar amino-acid values now have independent validity, so frameshifts and in-frame indels return NULL amino acids instead of empty strings
- make `duckvep_model_open(...)` the canonical fail-closed validator for both standalone and SQL-loaded resident models. It now rejects invalid transcript strand/span, exon order or envelope, discontinuous/non-length-preserving cDNA coordinates, invalid phase, non-exonic CDS boundaries, prepared-CDS length mismatches, unsupported codon tables, and non-ACGTN sequence before annotation can run
- make DuckVEP model coverage an explicit trust contract. Ordinary `duckvep_model_load(...)` calls are partial and now return an unresolved `sequence_variant` with reason `no_feature_in_loaded_model` when no loaded transcript is found. The named parameter `transcript_coverage_complete := TRUE` requires a `sequence_length` column in the sequence-region query, rejects out-of-contig spans, and only then permits supported `intergenic_variant` synthesis
- prepare each ordinary DuckVEP allele once per input row before transcript expansion. Event kind now follows the trimmed differing region, so padded one-base substitutions take the SNV path; an explicit interbase boundary and anchor side support VCF position-1 insertions/deletions whose mandatory padding base follows the event. The cursor retains its bounded-output contract, with C property, SQL, and R regressions covering padded SNVs and right-anchored indels
- consolidate the standalone DuckVEP kernel ABI as 0.5.0: remove ignored supplementary-track and HGVS arguments, placeholder consequence bytes, and impossible route states; keep the still-used direct coding fallback explicit and measured while the shared edit/CDS/peptide interpreter is completed
- accelerate sorted SNV annotation with one compact exon cursor per transcript and worker, retained across adjacent input chunks and reset on coordinate rewind. The point path shares the exact splice predicates with the span classifier and does not alter the existing MNV/indel/SV span classifiers or grouped-haplotype edit core. Sparse Sequence Ontology masks now avoid scanning all assigned terms during impact selection and single-term rendering
- make release and debug builds refresh extension metadata from the authoritative root `description.yml`, preventing a previously generated version file from leaking the prior release number into a new artifact
- emit VEP-116 `NMD_transcript_variant` alongside the ordinary regional consequence when a variant lies inside a transcript whose imported biotype is `nonsense_mediated_decay`; the upstream/downstream halo does not receive the term
- add `duckvep_model_load(...)`, `duckvep_model_drop(...)`, and `duckvep_annotate(...)`. Several named immutable transcript models can coexist; each is validated and narrowed once from three committed sorted DuckDB queries, keeps prepared coding sequences resident, and builds one cgranges transcript index. Annotation reads biallelic small-variant columns directly through the stable DuckDB extension API, reuses adapter and kernel storage, seeds each sorted run once, then advances through transcripts and exons. Missing sequence facts are returned as explicit unresolved rows instead of being counted as supported behavior
- port the pure-C consequence kernel and its testing framework from `duckvep-c` commit `9f922c8`. Fixed biological cases and randomized properties check interval sweeps, strand-aware projection, genetic codes, sequence edits, consequence composition, phased edit grouping, and bounded output against independent oracles; normal, AddressSanitizer, UndefinedBehaviorSanitizer, and 100,000-trial targets exercise rare states. Add deterministic boundary/codon witnesses and a large-VCF runner that compares the union of DuckVEP and VEP-116 `(variant, transcript)` rows, retains every mismatch/missing/extra/unresolved row, and reports exact binomial upper bounds by consequence and allele shape
- add append-only DuckVEP correctness, randomized-property, and throughput ledgers plus rendered R Markdown reports. Correctness rows come only from real VEP 116 runs, retain the exact Ensembl build and artifact hash, and split both by full consequence set and individual Sequence Ontology term. The property ledger records every theft target, seed, requested/passed/duplicate count, compiler, and suite result from a successful pure-C run. The stable-API throughput baseline consumes ten million sorted inputs and is explicitly labeled as a one-transcript hot-path measurement rather than a whole-genome claim
- make the vendored DuckVEP property runner build on MinGW by applying an explicit test-build patch that disables theft's optional POSIX fork/timeout path on Windows; the in-process property path used by DuckVEP remains identical across platforms, while requesting fork mode on Windows fails explicitly
- remove the discarded DuckVEP R/SQL model builder and replace its planning documents with the current source-data, resident-model, sorted-sweep, phased-edit, and statistical-test contract. Make extension metadata regeneration take its version from root `description.yml`, preventing release builds from retaining the stale generated version or falling back to a Git commit

# duckhts 1.4.0 (2026-07-10)
- implement `bam_nt16_counts` and `nt16_gc_counts` for AArch64 NEON and DuckDB-Wasm SIMD128, eliminating their scalar fallback on those targets while preserving the scalar contracts for odd packed tails, IUPAC buckets, invalid unpacked codes, and empty inputs. DuckDB-Wasm enables SIMD128 only for its backend translation unit; its real-browser test now requires concrete SIMD128 selection and compares both long unpacked nt16 input and a no-index BAM scan against scalar. Emscripten `bam_bin_counts(...)` disables unavailable htslib worker threads for that synchronous scan path. Replace the broken x86-only kernel microbenchmark with a normally linked backend contract runner covering deterministic boundary, tail, alignment, invalid-code, odd-padding, and randomized cases before benchmarking both nt16 kernels; remove signed-overflow-prone AVX2 loop bounds; and prevent retained Wasm builds from reusing a host curl-enabled htslib `config.status`
- add the private DuckVEP annotation-model foundation: a normalized 26-relation DuckDB/Parquet schema with an R validator that distinguishes structural, model-candidate, and fail-closed conformance checks; wide half-open edit primitives with semantic trimming and explicitly tagged VEP compatibility runs; deterministic 12,000-case property tests; and complete extension/R-package build wiring. No public SQL annotation surface is introduced yet
- overload the `cigar_*` family (`cigar_has_soft_clip`, `cigar_has_hard_clip`, `cigar_left_soft_clip`, `cigar_right_soft_clip`, `cigar_query_length`, `cigar_aligned_query_length`, `cigar_reference_length`, `cigar_has_op`) to accept a `UINTEGER[]` binary CIGAR — the packed `oplen<<4|op` list `read_bam(cigar_representation := 'binary')` emits — and overload `seq_hash_2bit(...)` to accept a `UTINYINT[]` of htslib nt16 codes, both via DuckDB scalar-function sets that resolve by argument type. The binary/nt16 paths decode the packed values directly (BAM op order `M=0,I=1,D=2,N=3,S=4,H=5,P=6,==7,X=8`) and are bit-identical to the text path (verified 0 mismatches across all cigar metrics and `seq_hash_2bit` over 3.2M reads, plus empty/`*`/non-ACGT edge cases). This completes the decode-free `seq_*`/`cigar_*` binary-overload family so BAM pipelines analyze projection-pushed binary columns without a text round-trip. `seq_kmers(...)` stays text-only (DuckDB table functions cannot overload by argument type); nt16 callers compose `seq_kmers(seq_decode_4bit(SEQ), k)`
- add a `nt16_gc_counts` logical SIMD kernel and route the nt16 `seq_gc_content(UTINYINT[])` overload through the capability-mask dispatch framework (snapshotting the immutable dispatch table once per chunk). Each row's contiguous nt16 codes are classified by the dispatched backend; a branchless scalar reference is the correctness oracle (results unchanged, byte-identical to the text path), and an AVX2 backend lands alongside it (`cmpeq` against A/C/G/T/N, bit-identical to scalar). Measured on an in-memory nt16 column (single-threaded, ~3.3 GB of codes): the classify runs ~7x faster on AVX2 than the scalar kernel (~1.5 -> ~10.6 GB/s); `duckhts_simd_kernel_info()` now reports the `nt16_gc_counts` kernel. The kernel runs for the common case (no NULL bases, i.e. a NULL child validity mask); rows whose list child carries a validity mask fall back to the scalar per-base path so a NULL base is treated as invalid. Follows the SIMD workflow (scalar oracle, backend-agnostic scalar-vs-auto SQL/R tests)
- optimize the nt16 `seq_gc_content(UTINYINT[])` overload by hoisting the per-base list-child validity probe out of the inner loop: the child validity mask is loop-invariant and BAM `SEQ` has no NULL bases, so the common case now folds the branch away instead of calling `duckdb_vector_get_validity()` per base. Results are byte-identical (0 mismatches over 3.2M reads); the gc_content-attributable time drops ~3.2x on an exome BAM (~540 -> ~1700 MB/s of nt16 codes, single-threaded). Also the prerequisite for a vectorized nt16 classify kernel (tracked as a follow-up); the same hoist applies to the `seq_revcomp`/`seq_canonical` nt16 paths once those land
- overload `seq_revcomp(...)` and `seq_canonical(...)` to accept BAM nt16 sequences: alongside the existing `VARCHAR`->`VARCHAR` signatures they now take a `UTINYINT[]` of htslib nt16 codes (from `read_bam(sequence_encoding := 'nt16')`) and return `UTINYINT[]`, via DuckDB scalar-function sets. The nt16 paths reverse-complement / canonicalize the codes directly (comparing by decoded base order for `seq_canonical`, since nt16 code order differs from base order at `N`) and reject any non-ACGTN code as NULL, exactly like the text path; both are bit-identical to the text result after decoding (verified 0 mismatches over 3.2M reads plus IUPAC/empty/rev-wins edge cases). BAM pipelines can now reverse-complement and canonicalize without leaving the nt16 encoding. Continues the `seq_*`/`cigar_*` binary-overload family
- overload `seq_gc_content(...)` to accept BAM nt16 sequences: alongside the existing `VARCHAR` signature it now takes a `UTINYINT[]` of htslib nt16 codes as produced by `read_bam(sequence_encoding := 'nt16')`, registered via a DuckDB scalar-function set so DuckDB resolves by argument type. The nt16 overload classifies codes directly against htslib's fixed `A=1,C=2,G=4,T=8` encoding (`called` ⇔ A/C/G/T, `gc` ⇔ C/G) and is bit-identical to the text path (verified 0 mismatches over 3.2M reads), so projection-pushed BAM pipelines compute GC without decoding sequences back to text. Scalar reference only for now; a nt16 SIMD backend and further `seq_*`/`cigar_*` binary overloads are tracked as follow-ups
- add `benchmarks/benchmark_riker_wgs.Rmd` (rendered `.md` + ggplot figures) plus the harness `scripts/stage_riker_wgs_bam.sh` (downloads + transcodes the input BAM) and `scripts/riker_wgs_benchmark.py` (cold-cache, core-pinned sweep), a harmonized three-way WGS coverage comparison of `riker 0.4.0` `wgs` vs native `duckhts_mosdepth(...)` vs upstream `mosdepth 0.3.13` on a 30x 1000 Genomes BAM (HG00188/ERR3240174), following the [fulcrumgenomics/riker benchmark pipeline](https://github.com/fulcrumgenomics/riker/tree/main/benchmark-pipeline) methodology (identical read selection, cold page cache per run, physical-core pinning, 3 reps). Records that `duckhts_mosdepth` is byte-identical to `mosdepth` under the harmonized flags, that riker wins single-threaded (one sequential SIMD pass, `u16` capped-250 depth) while `duckhts_mosdepth` scales to 1.70x faster at 4 threads via contig-parallel workers, and documents the decompressor (libdeflate vs zlib) and coverage-cap asymmetries plus the whole-contig `int32` memory that tiling (`design/coverage_memory_footprint.md`) would bound
- add `decode_error_policy := 'null'|'warn'|'error'` to `read_bcf(...)`, `read_bcf_v2(...)`, and `read_bcf_appender(...)` for corrupt BCF header-vs-payload FORMAT/INFO type clashes; the default `null` policy materializes NULLs, `warn` emits a DuckHTS warning and materializes NULLs, and `error` raises a DuckDB error. FORMAT and INFO decode now preflight BCF encoded types before htslib helpers under every policy (including the default `null`), so corrupt inputs neither terminate the process with `exit(1)` nor leak raw bytes; in particular an INFO field whose header claims `Type=String` over a numeric payload previously returned truncated garbage under the default policy because htslib's string path copies the payload without checking the encoded type, and now materializes NULL. Add corrupt-BCF regression fixtures (including a reverse String-header/numeric-payload clash) plus SQL/R coverage while keeping valid mixed-ploidy `Number=G` FORMAT records accepted
- add a headless Playwright smoke test for the duckdb-wasm extension build (`make wasm-playwright-test` locally and a `wasm-playwright` GitHub Actions job on pull requests), reusing the existing `scripts/start_duckdb_wasm_local_test.sh` Docker build path (now split into build-only via `SERVE=0`); the test loads the wasm extension in a real browser and asserts the SIMD dispatch kernels resolve on wasm (e.g. `bam_nt16_counts` falling back to scalar) plus an end-to-end `seq_gc_content(...)` check. The local Docker harness now excludes/removes stale host `configure/venv` copies before rebuilding inside the container and launches Chromium with `--no-sandbox` for root-run dev/CI containers. This supports a one-PR-per-optimization cadence where the full CI matrix (build pipeline + wasm builds + R CMD check + browser smoke test) validates each SIMD/reader optimization
- add a `bam_nt16_counts` logical SIMD kernel and route `bam_bin_counts(...)` GC base counting through the capability-mask dispatch framework (snapshotting the immutable dispatch table once per bind, shared read-only across worker threads); base classification follows htslib BAM nt16 semantics (`A=1,C=2,G=4,T=8,N=15`, reconciling to `seq_nt16_int` so `called` is exactly A+C+G+T as samtools/htslib would count). A branchless scalar backend is the correctness oracle (GC results unchanged) and an AVX2 backend lands alongside it (bit-identical to scalar; ~10x kernel throughput vs the scalar reference on an AVX2 host in the standalone microbenchmark). Add `make bench-simd-kernels` (`test/scripts/bench_simd_kernels.c`), a DuckDB/R-free C microbenchmark that gates every compiled backend against the scalar oracle and reports scalar-relative throughput per logical kernel. See `design/packed_state_kernels.md`
- surface malformed-record BCF/VCF scan failures from `read_bcf(...)`, projected `read_bcf_v2(...)` scans, and the non-parallel `read_bcf_appender(...)` path as DuckDB errors instead of treating htslib parse/read failures as EOF; run `read_bcf_appender(...)` writes in an internal transaction so malformed input rolls back target-table side effects; add a malformed-POS fixture plus SQL/R regression coverage
- restore the experimental `read_bcf_v2(...)` table function from recovered local work, preserving `read_bcf(...)` schema compatibility while adding sample pushdown, INFO/FORMAT/VEP field filters, projection-aware VCF unpacking, persistent decode caches, and count-only shortcuts for benchmarking; document the DuckVEP/`bcftools csq` implementation roadmap, `read_bcf` vs rendered/recovered `read_bcf_v2` optimization evidence, and TigerStyle/runtime-safety cleanup backlog under `design/`; add DuckVEP fixture plumbing for BCSQ parsing plus DuckDB exact/range annotation joins, add SQL/R coverage for malformed `additional_csq_column_types` errors, and keep generated R extension C sources synchronized from top-level `src/`
- add the initial experimental `read_bcf_appender(...)` benchmark helper, which read BCF/VCF and appended a narrow tidy table through DuckDB's chunk appender API for comparison against `read_bcf(...)` query pipelines; at introduction, the single-stream path ran inside an internal transaction while the `region_threads > 1` path was explicitly best-effort and lacked rollback (the current development entry above records its later transactional, thread-invariant contract)
- add the experimental `hts_region_union_query(reader, path, regions, params := '')` scalar macro, which generates a `UNION ALL BY NAME` query string reading one HTS file through separate per-region table-function scans (adding `filename`, `duckhts_region_shard_id`, and `duckhts_region_shard` columns); the generated query does not deduplicate records, so overlapping shards can duplicate boundary-spanning rows
- fix `read_bcf_appender(...)` so a region query that matches no records (absent contig or out-of-range coordinates) still creates and commits the empty target table instead of jumping to cleanup with the internal transaction open, which previously rolled back the `DROP`/`CREATE TABLE` and could leave a stale prior table under `overwrite := true` or never create the advertised table; add SQL coverage for the empty-region and overwrite-replacement cases
- harden the bcftools filter try/recovery shim so a `try_begin` env-stack overflow unwinds into the deepest active recovery frame instead of returning a sentinel that callers would mistake for a longjmp and then double-pop, which previously could unbalance the recovery stack on nested-at-max-depth use; extend the shim error-path probe with overflow-unwind coverage
- update the vendored DuckDB C API headers to DuckDB v1.5.3 while keeping the stable extension ABI metadata at v1.2.0; the refreshed headers include `DUCKDB_TYPE_GEOMETRY` and `DUCKDB_TYPE_VARIANT`
- add runtime DuckDB type-support probe macros `duckhts_duckdb_type_supported(...)`, `duckhts_duckdb_supports_variant()`, and `duckhts_duckdb_supports_geometry()` for version-safe SQL feature gating
- simplify the generated `duckhts_bcftools_norm(...)` site-preserving table-macro query shape by removing the extra correlated scalar `LATERAL` subquery around `bcftools_norm_row(...)`, eliminating the site-preserving `LEFT_DELIM_JOIN` plan overhead; preserve caller columns even when their names collide with DuckHTS helper-column names used internally by earlier macro forms, add regression coverage for DuckDB's suffixed behavior when callers already have normalized-output column names, and tune normalization benchmark/conformance drivers to use explicit full-file `read_bcf(..., scan_mode := 'sequential')` streaming by default
- add explicit `scan_mode := 'auto'|'sequential'` controls to the primary reader table functions (`read_bcf`, `read_bam`, `read_fasta`, `read_fastq`, `read_bed`, `read_gff`, `read_gtf`, and `read_tabix`), allowing callers to force full-file streaming/counting instead of index-backed count or parallel scan paths where applicable; sequential mode is rejected for region queries, which remain index-backed
- optimize `bcftools_norm_row(...)` for already-normalized plain ACGTN allele rows by skipping kstring left-realignment setup when right/left trim predicates prove the row is unchanged; avoid per-row FASTA path duplication after the vector-local cache is established, reuse larger bounded per-thread reference windows, and document/defensively serialize htslib FASTA fetches while keeping the normalization reference cache thread-local to avoid the faidx cache race class fixed in https://github.com/RGenomicsETL/duckhts/issues/17 / https://github.com/RGenomicsETL/duckhts/pull/18
- make `duckhts_bcftools_norm(...)` gVCF-aware for vt/vcfnorm-style row normalization: `<NON_REF>` and `<*>` reference-block alleles now pass through with `GVCFReferenceBlock`, and mixed real-plus-gVCF-symbolic alleles normalize the real alleles while preserving symbolic alleles and caller-supplied reference-block `END` in site-preserving output; mixed `*` plus real alleles now follows the same ignored-symbolic path, while `*`-only rows remain `SpanningDeletion`; add phased GT/PL/GP/DS/PS FORMAT fixtures, including haploid/triploid/tetraploid `Number=G` cardinality cases, and reader regression coverage that pins phase-separator preservation and documents that row normalization/liftover macros are not full-record genotype-remapping VCF rewrite pipelines; add a non-render-time-networked `stage-norm-1000g-dragen-gvcf` helper and optional benchmark section for a 10 Mb 1000 Genomes DRAGEN HG00096 chr22 gVCF slice
- add extension-owned Parquet conversion SQL builders `duckhts_bcf_convert_parquet_sql(...)`, `duckhts_bam_convert_parquet_sql(...)`, `duckhts_gff_convert_parquet_sql(...)`, and `duckhts_tabix_convert_parquet_sql(...)`, plus thin R/DBI conversion wrappers that execute the generated `COPY ... TO ... (FORMAT PARQUET)` statements with DuckHTS write-format metadata, preserved raw headers (`vcf_header`, `sam_header`, `gff_header`, `tabix_header`), optional corrected header text, SQL-filter provenance, selected-column/partition metadata, arbitrary user metadata via `metadata := map(...)`/R named lists, optional caller-managed JSON-file metadata when DuckDB's `json` extension is available, and partitioned-output support for DuckLake-style registration of premade Parquet files
- include the final VCF `#CHROM`/sample header line in `read_hts_header(..., mode := 'raw')`, so VCF/BCF header metadata is sufficient for future spec-compliant VCF/BCF regeneration

# duckhts 1.3.0 (2026-05-29)
- add a real-BAM SIMD GC-content benchmark (`scripts/benchmark_simd_bam_gc.py`, `benchmarks/benchmark_simd_bam_gc.Rmd`, and `make bench-simd-bam-gc`) that compares scalar/auto/concrete backend requests for both end-to-end `read_bam(...)` scans and materialized BAM `SEQ` strings
- replace the initial backend-wide SIMD ops table with a NumKong-style capability-mask dispatch design: logical kernels are generated from `duckhts_simd_kernels.def`, concrete backends register only the kernels they implement, initialization builds immutable dispatch tables for `auto`/`scalar`/concrete backend policies, runtime selection swaps an atomic table pointer, `auto` resolves the best implementation per kernel, and new `duckhts_simd_kernel_info()` diagnostics report the selected backend/capability for each logical kernel; add a design note plus SQL/R conformance coverage and benchmark reporting for the selected `seq_base_counts` kernel backend
- harden SIMD dispatch follow-up behavior: initialize the SIMD ops table with an atomic one-time state machine so an in-flight initialization cannot overwrite an explicit backend selection, keep per-kernel scalar fallback dispatch for future ops-table growth, clarify `selectable` versus `available` diagnostics, and render the generated SIMD backend catalog call with Markdown code ticks so ASCII SQL quotes survive README/function-catalog generation
- remove htslib autoconf `HAVE_*` macro guards from all SIMD backend translation units (`duckhts_simd_avx2.c`, `duckhts_simd_avx512.c`, `duckhts_simd_neon.c`, `duckhts_simd_wasm_simd128.c`, `duckhts_simd_dispatch.c`): the design intent is always-compile all ISA backends and dispatch at runtime via CPU feature detection, so static compile-time gating on autoconf-generated macros was both wrong by design and fragile across out-of-tree builds; the compile-time guard is now `defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(DUCKDB_WASM_EXTENSION)` for x86 backends and `defined(__aarch64__)` / `defined(__wasm_simd128__)` for NEON/wasm, which are universally available from the compiler without autoconf; `DUCKHTS_POPCOUNT32` now unconditionally expands to `__builtin_popcount` on x86; add scalar-vs-auto backend SQL correctness tests covering GC=0/0.5/1.0 sequences, embedded-N calling, and soft-masked lowercase bases

# duckhts 1.2.1 (2026-05-07)
- add an eager runtime SIMD dispatch scaffold for byte-oriented DuckHTS kernels, organized as a small dispatch core plus per-backend sources under `src/simd/`; expose backend-agnostic diagnostics and explicit selection through `duckhts_simd_backend()`, `duckhts_simd_requested_backend()`, `duckhts_simd_backend_available(...)`, and `duckhts_simd_set_backend(...)`; route `seq_gc_content(...)` through the new scalar/optional-AVX2 base-count vtable; add AVX-512, ARM NEON, and wasm SIMD128 backend translation units with runtime-gated availability; keep the R package bootstrap/manual rebuild paths wired to the SIMD sources; document the scalar/auto SIMD flow in the README; and add `scripts/benchmark_simd_seq_gc.py` plus `benchmarks/benchmark_simd_seq_gc.Rmd`/`make bench-simd-seq-gc` for scalar-vs-auto process-isolated benchmarking that skips unavailable platform-specific backends on ARM/wasm/scalar-only builds
- fix `bcftools_liftover(...)` / `duckdb_liftover(...)` source/destination FASTA contig alias resolution during reference validation and sequence fetches, and align spanning-deletion `*` allele handling with upstream `bcftools +liftover`: inputs such as `23`, `24`, `26`, `X`, `Y`, `MT`, and `chr*` aliases now follow the same canonicalization path instead of validating `23` only against `23`/`chr23`, removing spurious `SourceRefMismatch` rejects for X/Y/MT indels when the chain uses canonical contig names but the FASTA uses `chrX` / `chrY` / `chrM`; `*`-allele rows now follow upstream non-symbolic swap/ref-add semantics instead of being short-circuited as symbolic, full-file HG001/HG002/HG006 GIAB conformance is now exact against installed `bcftools +liftover`, and new SQL/R regression coverage pins the `23 -> chrX`, `SWAP=2`, and `SWAP=-1` cases
- vendor the official VariantKey / RegionKey C API (Nicola Asuni, 2018; <https://doi.org/10.1101/473744>) and add new scalar SQL helpers for both the high-level bcftools-style and raw upstream numeric surfaces: `variantkey(...)` now mirrors bcftools `%VKX` / `+add-variantkey` on 1-based VCF rows while preserving the official hashed nonreversible mode for large, ambiguous, and symbolic alleles, `regionkey(...)` adds official 0-based half-open span keys plus overlap helpers, raw encode/extract/decode functions are exposed for the underlying unsigned integer fields, SQL/R regression coverage now pins reversible, hashed, symbolic, and overlap cases, and new real-callset conformance tooling (`scripts/variantkey_conformance.sh`, `benchmarks/benchmark_variantkey_conformance.Rmd`) validates full downloaded GIAB whole-WGS VCFs against installed bcftools `%VKX`
- fix `duckhts_bcftools_norm(..., split_multiallelic := true)` so ref-only and empty-ALT rows are preserved instead of disappearing when the ALT side normalizes to an empty list: `ALT='.'`, NULL ALT values, and empty ALT lists now survive split-mode output with row-preserving `RefOnly` / `NullInput` status, SQL/R regression coverage pins the edge cases, `read_bcf(...)` now exposes `decompression_threads := 0` for explicit htslib worker-thread control on bgzipped VCF/BCF scans, the rendered normalization benchmark now uses fairer `bcftools norm -Ou` timing plus full-file local GIAB conformance cases, and the root/package READMEs now include concrete normalization examples
- return resolved default sidecar/output paths from helper writers when callers omit them: `fasta_index(...)` now reports the generated `.fai` path instead of an empty string, and regression coverage now also pins the default-path return behavior for FASTA indexing, BGZF compression/decompression, and tabix/BAM/BCF index builders
- add `bcftools_norm_row(...)` plus the table macro `duckhts_bcftools_norm(...)` for bcftools/vt-style FASTA-backed allele normalization over SQL tables or derived queries: the new surface preserves original columns, appends `pos_normed`, `end_pos_normed`, `ref_normed`, `alt_normed`, `normed`, and `norm_status`, accepts ALT as either comma-delimited `VARCHAR` or `VARCHAR[]`, optionally splits multiallelic rows before normalization, and handles symbolic `<DEL>`/`<DUP>` rows when `end_pos_col` / `svlen_col` are supplied; add SQL/R regression coverage and real-upstream conformance hooks for GIAB/gnomAD-style callsets
- fix `bcftools_liftover(...)` / `duckdb_liftover(...)` indel parity in two exact upstream rewrite points: (1) the source-side repeat-run extension path now keeps extending across the cached source-reference window boundary instead of stopping early, and (2) the clip-pad `Needleman-Wunsch` path now keeps the best shift even when all candidate alignment scores are negative, matching upstream `clip_pad()` / `nw()` instead of silently leaving the padded interval unshifted; together these restore upstream-compatible `REF/ALT` and `swap` results for the remaining repeat-heavy indel mismatches, add focused SQL/R regression fixtures, and bring real-callset conformance to exact parity against installed `bcftools +liftover` on GIAB HG001 chr20 plus the full HG006 GRCh37 benchmark VCF
- reject `bcftools_liftover(...)` / `duckdb_liftover(...)` rows whose source `REF` cannot be validated during the upstream indel/difficult-SNP source-fasta path: instead of fabricating padded lifted alleles or aborting the query, the scalar/table liftover surfaces now preserve the row schema with `mapped = false` and `reject_reason = 'SourceRefMismatch'`; update SQL/R regression coverage and README examples accordingly
- refresh liftover benchmarking/conformance tooling to use the installed `bcftools +liftover` plugin directly instead of an unpacked zip artifact, and add `scripts/liftover_conformance.sh` for side-by-side DuckHTS vs upstream comparisons on synthetic inputs or real callsets such as sliced GIAB HG001/HG006 VCFs; the conformance path now queries lifted BCF output directly instead of assuming the upstream output can always be indexed/sorted after liftover. Add a curated real-case table at `scripts/conformance_case_table.tsv` plus `scripts/liftover_conformance_batch.sh` so the same conformance workflow can be run reproducibly across multiple GIAB benchmark VCFs now and future known-sites/site-only VCF sets (for example gnomAD) later
- add `read_pileup(...)` for region-scoped BAM pileups backed by htslib's pileup engine, returning per-position `chrom`, `pos`, `depth`, `bases`, and `quals` after SAM-flag and MAPQ filtering; also add `read_bam(..., cigar_representation := 'binary')` to expose packed BAM CIGAR ops as `UINTEGER[]`, and add explicit `gzi_path := '...gzi'` support to `read_fasta(...)` and `fasta_nuc(...)` for bgzipped FASTA sidecars that are not colocated with the FASTA
- speed up `fasta_nuc(...)` nucleotide counting on capable x86_64 hosts with an AVX2+popcnt fast path selected via htslib-style runtime dispatch, while keeping scalar behavior as the fallback on non-AVX2 or non-x86 builds
- apply principled remote-I/O tuning across long-running HTS scan paths and `bam_index(...)`: native remote reads/index builds now raise htslib block/cache sizes for streaming vs indexed-region access patterns, while Emscripten/browser builds apply the same policy with smaller wasm-safe budgets; add a minimal vendored htslib patch exposing a pre-opened `sam_index_build4(...)` entry point so DuckHTS can tune `bam_index(...)` before the remote scan starts
- fix `read_bcf` scanner crash on certain VCF/BCF files where `FILTER` list elements were written without reserving list-vector capacity (`duckdb_list_vector_reserve` was missing before `duckdb_list_vector_set_size`), which could corrupt allocator state and abort with `double free`/`invalid pointer`; `FILTER` now reserves space before writing list entries and is stable for full-table scans including PASS and explicit filter tags
- compile DuckHTS extension sources with `-Wpedantic` in the CMake and R-package build paths while keeping vendored `htslib` on its own upstream warning flags
- keep the non-Emscripten `wasm_http_hfile.c` translation unit non-empty so native pedantic builds do not warn about an empty source file
- harden Windows R-package `libcurl` probing so htslib remote URL support is enabled only when `curl_easy_init` links successfully with the detected `pkg-config` dependency closure; otherwise the configure path disables libcurl/S3/GCS cleanly instead of passing a false-positive `-lcurl`

# duckhts 1.2.0 (2026-05-07)
- add richer parsed attribute outputs for `read_gff(...)` and `read_gtf(...)`: `attributes_list := true` returns `MAP(VARCHAR, VARCHAR[])` with grouped multi-values and GFF3 percent-decoding, while `attributes_pairs := true` returns `LIST<STRUCT(key VARCHAR, value VARCHAR, idx INTEGER)>` for exact key/value/index records; keep `attributes_map := true` as the backward-compatible raw scalar map and make it skip duplicate keys instead of constructing invalid DuckDB maps
- add `read_gff(..., strict := true)` for GFF3 structural validation during scans: strict mode rejects malformed rows with the wrong number of fields, invalid coordinates (including nonpositive concrete end coordinates), invalid strand/phase/CDS phase, invalid scores, empty seqids/features, whitespace-containing feature types, and malformed attribute segments; strict count-only scans validate records instead of using index metadata, while default `read_gff(...)` remains permissive for existing ingestion workflows
- add a reproducible GFF3 conformance/performance benchmark against GFFBase v0.1.0 (`scripts/gffbase_conformance_benchmark.py`, `benchmarks/benchmark_gffbase_conformance.Rmd`, `make bench-gffbase`), auditing GFFBase Rust-vs-Python parser fallback/parity and reporting DuckHTS default-vs-strict validation plus attribute-semantics gaps alongside direct scan/parser throughput, with optional `GFFBASE_HUMAN_GFF` real human-scale inputs
- extend `bcftools_score(...)` to accept multiple TSV/SSF summary files as a DuckDB LIST/array or via `summaries_list_file`, producing one PRS column per summary file in a single genotype scan; add `log_path` audit output with loaded, matched, allele-mismatch, and duplicate-marker counts per PRS; make `summaries_list_file` directory scans deterministic and sidecar-safe; validate generated score/count column names for uniqueness; align score accumulation with upstream `bcftools +score` float32 summation; and update score conformance/benchmark workflows to use the bundled `bcftools` and `score` plugin from `RGenomicsETL/RBCFTools`
- collapse the generated top-level README function catalog behind a disclosure widget so the README opens on the overview and examples instead of a long function table
- refresh release documentation for the community-extension path: generated README SQL examples now load `build/release/duckhts.duckdb_extension` by relative path instead of embedding a machine-local absolute build path
- add `duckhts_cgranges_overlaps_list(...)`, a vectorized scalar overlap expander that returns LIST-of-STRUCT hit records so provider rows from `read_bed(...)`, `read_bam(...)`, `read_bcf(...)`, or tables can be expanded with `UNNEST(...)` without generated bulk-probe SQL; SQL/R tests cover one-row-per-hit streaming expansion, and the existing `duckhts_cgranges_overlaps_bulk(...)` probe path now also handles DuckDB string vector lengths safely
- fix `duckhts_cgranges_from_query(...)` ingestion of DuckDB string vectors by respecting string lengths instead of assuming NUL-terminated buffers; this fixes bulk cgranges construction from providers such as `read_bed(...)` with longer chromosome names and adds SQL/R regression coverage
- rework the cgranges benchmark scripts and rendered benchmark report around the new streaming-provider scalar probe path: `scripts/cgranges_benchmark.py`, `scripts/cgranges_benchmark_real.py`, and `scripts/cgranges_benchmark_cli.sh` now avoid generated bulk-query SQL / one-query-per-probe loops, compare DuckHTS scalar filtering/counting against `bedtk flt`, include `bedtools intersect -u/-c` when available, and render refreshed benchmark results under `benchmarks/benchmark_cgranges.md`
- add vectorized scalar cgranges probe helpers `duckhts_cgranges_has_overlap(...)` and `duckhts_cgranges_count_overlaps(...)`, so rows from streaming providers such as `read_bed(...)`, `read_bam(...)`, or `read_bcf(...)` can be filtered/count-annotated directly against an already-finalized session cgranges index without routing through the materializing `overlaps_bulk` query-string path; add SQL/R coverage for overlap, contain, and NULL probe semantics
- add `duckhts_cgranges_overlaps_bulk(...)`: streams a SQL query of overlap probes through a finalized cgranges index in one table-function invocation, supports `mode := 'overlap'|'contain'`, accepts an optional `query_row_id_col`, and defaults `query_row_id` to the 1-based probe row ordinal when no id column is supplied; add SQL/R coverage for the new bulk path and its generated row ids
- expand cgranges conformance and documentation: add typed/null/contain/error SQL coverage for `duckhts_cgranges_*`, add a `bedtk`-based overlap-existence parity script under `test/scripts/cgranges_bedtk_conformance.py`, publish the cgranges entry points in `functions.yaml`, and add root/package README examples for row-wise and `from_query(...)` construction
- fix `fasta_nuc(...)` GC/AT percentage denominators for intervals containing `N`: `pct_gc` and `pct_at` now divide by informative `A/C/G/T` bases only instead of total sequence length, so ambiguous bases no longer dilute bin/interval composition percentages; add SQL and R regression coverage
- add C-built bulk cgranges population through `duckhts_cgranges_from_query(...)`, executing the source query on an extension-owned DuckDB connection and building the cgranges index in C before publishing it to the session registry; keep `duckhts_cgranges_from_table(...)` deferred for now and add SQL coverage for the new query-ingest path plus overlap queries
- vendor htslib 1.23.1 for its upstream CRAM decoder and GZI validation security fixes, which matter for DuckHTS's native and wasm/browser-exposed parsing paths
- add native `duckhts_bam_bed_coverage(...)`: computes samtools coverage-like per-BED-region summaries for indexed BAM/CRAM input, returning one row per target interval with pre/post-filter `numreads`, `covbases`, `coverage`, `meandepth`, `meanbaseq`, and `meanmapq`, plus read-mode strand-specific post-filter summaries (`numreads_fwd/rev_post`, `covbases_fwd/rev_post`, `coverage_fwd/rev_post`, `meandepth_fwd/rev_post`); add SQL/R coverage tests on bundled fixtures and reserve `fragment_mode` / `processing_threads` for later phases
- reduce `duckhts_bam_bed_coverage(...)` peak memory by allocating and freeing per-base working depth buffers during scan processing instead of holding them for the entire BED load, and tile large target intervals in fixed 1 Mb windows when computing covered-base breadth; region scans are now single-pass again after the tiled rewrite, `min_depth > 1` mean-depth behavior is pinned to match `samtools coverage`, strand-specific depth scratch is skipped when `strand_outputs := FALSE`, and a new `decompression_threads` parameter makes htslib decode worker counts explicit for BAM/CRAM input
- add native `duckhts_samtools_idxstats(...)`: writes samtools idxstats-compatible TAB-delimited output for BAM/CRAM/SAM inputs, uses BAM index metadata (`hts_idx_get_stat(...)`) on indexed BAM fast paths, falls back to a streaming scan for CRAM/SAM/unindexed BAM, supports explicit `output`, `index_path`, `threads`, and `overwrite`, and adds SQL/R conformance coverage for BAM fast-path, CRAM fallback, custom index paths, and overwrite errors
- clean repo hygiene for local development: fix stale ignore rules that still referenced the old `duckdb_extension` package path, ignore documented wasm/webR harness outputs plus benchmark/conformance byproducts, and add `make clean_local` to purge the reproducible local spill files
- add `processing_threads` parameter to `duckhts_mosdepth(...)` for parallel contig processing: each worker opens independent BAM file handles via index queries, claims contigs atomically, and writes output in header order using an ordered-completion pattern; on the NA12878 16 GB WGS benchmark (4 decompression threads, 2 processing threads), fast mode is 1.38x faster than mosdepth v0.3.13, default mode 1.40x faster, and fragment mode 1.61x faster, all with byte-identical output; default is now `processing_threads := 2`
- change `duckhts_mosdepth(...)` defaults to `threads := 2` (decompression) and `processing_threads := 2` (parallel contigs) for better out-of-the-box WGS performance; previous defaults were `threads := 0, processing_threads := 0` (single-threaded)
- ship htslib public headers (`htslib/*.h`) and `libhts.a` in the installed R package under `inst/duckhts_extension/htslib/{include,lib}/`; add `inst/htslib_config.R.in` template (substituted at configure time into `inst/htslib_config.R`) providing `htslib_cflags()`, `htslib_libs()`, `htslib_rpath()`, and `htslib_version()` helpers for downstream R packages that need to link against the bundled htslib
- fix `configure.win` to stage htslib headers and `libhts.a` into `include/htslib/` and `lib/` (matching the Unix configure), so Windows installs also ship the headers for downstream linking
- add peak RSS memory reporting to `mosdepth_benchmark.py` using GNU `/usr/bin/time -v` for accurate per-process measurement; the benchmark summary table now includes peak RSS alongside timing
- optimize `duckhts_mosdepth(...)` BED output formatting: replace `ksprintf` with direct `kstring.h` integer/string formatters (`kputs`, `kputc`, `kputw`, `kputll`) in all hot BED-writing paths, eliminating ~16% CPU overhead from printf format parsing; on the NA12878 16 GB WGS benchmark (4 threads), default mode is now at parity with upstream mosdepth v0.3.13 (1.02x faster), fragment mode is 1.07x faster, fast mode gap narrows from 1.35x to 1.15x, and fast+500bp windows from 1.26x to 1.07x
- fix `duckhts_mosdepth(...)` conformance and benchmark scripts to perform full BED interval comparison (including zero-depth regions) instead of filtering to non-zero bins only; verified byte-identical output against upstream mosdepth v0.3.13 on the 16 GB NA12878 low-coverage WGS BAM (172 M reads, 3.1 Gbp) across fast, default, fragment, and windowed modes
- change native `bam_bin_counts(...)` to emit a dense fixed-bin layout across each selected contig span, including zero-count bins up to the contig end instead of only observed bins; this makes the function a principled binning primitive for downstream CNV/sample serializers, keeps `start`/`end` coordinates aligned to the full header-defined span, and updates the SQL/R docs and conformance tests accordingly
- add native `bam_bin_counts(...)` for fixed-width BAM/CRAM read-start binning: returns per-bin `count_total`, `count_fwd`, and `count_rev`, supports `mapq`, `require_flags`, `exclude_flags`, and `rmdup := 'none'|'flag'|'streaming'` (including WisecondorX-style larp/larp2 streaming duplicate suppression), and can optionally emit one-pass per-bin GC and MAPQ sufficient statistics via `stats := 'gc'`, `'mq'`, or `'gc,mq'`; reference GC is included when `reference := '...'` is provided. Also bundle the tiny WisecondorX BAM/CRAM fixtures in `test/data/` and `r/Rduckhts/inst/extdata/`, add SQL/R conformance coverage for duplicate modes, flag filtering, CRAM, and GC/MQ outputs, and add top-level README examples for native fixed-bin counting
- add `duckhts_mosdepth(...)` examples to the top-level README, including windowed fragment coverage output and read-back of the generated BED.gz files, and refresh the generated function-catalog text so the mosdepth description matches the current v0.3.13 parity surface
- extend native `duckhts_mosdepth(...)` coverage parity to the pinned local `mosdepth 0.3.13` surface: `fragment_mode := TRUE` now matches upstream `--fragment-mode` full-fragment insert coverage for proper pairs, default mode (`fast_mode := FALSE`) performs CIGAR-aware coverage with mate-overlap correction, `read_groups := '...'` filters RG tags, `min_frag_len` / `max_frag_len` filter absolute template length, and `use_median := TRUE` switches `by := '<window|bed>'` outputs from mean to median; regenerate the public function catalog and add SQL/R/native conformance coverage for BAM and CRAM fixtures across fast, fragment, default, overlap, read-group, quantize, threshold, and median cases
- extend `duckhts_mosdepth(...)` fast-mode parity with `quantize := '...'`, writing mosdepth-style `.quantized.bed.gz` + CSI output, and add native/SQL/R conformance coverage for quantized output plus explicit `by := '<bed>'` validation against upstream mosdepth
- extend `duckhts_mosdepth(...)` fast-mode parity with `thresholds := '...'` for `by := '<window|bed>'`, writing mosdepth-style `.thresholds.bed.gz` + CSI output; also align window/BED mean accumulation and window-region distribution bucketing with upstream mosdepth's current implementation behavior, and add SQL/R/native-conformance coverage for the new outputs
- import upstream mosdepth edge-case fixtures (`big`, `empty-tids`, `overlapping-pairs`, `ovl`, `nanopore`, and related BED files) into `test/data/` and `r/Rduckhts/inst/extdata/`, add a native conformance-suite runner for them, and record Brent Pedersen as the original mosdepth author in the R package metadata/copyright bundle
- switch `scripts/mosdepth_conformance.py` and `scripts/mosdepth_benchmark.py` to the native `duckhts_mosdepth(...)` table function only; the old pure-SQL mosdepth reconstruction path is removed from the validation/benchmark workflow, and larger WGS validation runs can now be driven directly from real BAM/CRAM inputs through the native writer
- expand `duckhts_mosdepth(...)`: the native mosdepth-compatible fast-mode rewrite now accepts indexed CRAM input via `fasta := ...` when required by htslib, and exposes `precision_digits := 2` as an explicit function argument instead of relying on the `MOSDEPTH_PRECISION` environment variable; add bundled SQL/R coverage for BAM and CRAM outputs plus explicit precision validation
- expand the source READMEs with runnable compression/indexing examples covering `bgzip(...)`, `bgunzip(...)`, `bam_index(...)`, `bcf_index(...)`, and `tabix_index(...)`, and regenerate the rendered README outputs
- make `read_bam(...)` htslib decompression workers configurable via `decompression_threads := 2`; the previous hardcoded thread count is now the documented default, and `decompression_threads := 0` disables per-file htslib worker threads
- speed up zero-column `COUNT(*)` scans across the HTS readers: `read_bam(...)`, `read_bcf(...)`, `read_tabix(...)`, `read_gff(...)`, `read_gtf(...)`, and indexed `read_bed(...)` now use index metadata for full-file count-only scans when DuckDB projects no output columns; `read_fasta(...)` uses `faidx` sequence counts when an index is available and otherwise counts FASTA headers directly; `read_fastq(...)` continues to count raw FASTQ records directly when no projected columns are needed, while preserving paired/interleaved validation errors
- add `hts_union_query(reader, pattern, params)` SQL scalar macro: generates a `UNION ALL BY NAME` query string that reads every file matching a glob pattern through any named reader function (`read_bam`, `read_bcf`, etc.), with a `filename` column identifying each row's source file; pass the result to `query()` to execute
- add R multi-file reading wrappers: `rduckhts_bam_multi`, `rduckhts_bcf_multi`, `rduckhts_fastq_multi`, `rduckhts_fasta_multi`, `rduckhts_bed_multi`, `rduckhts_tabix_multi`, `rduckhts_gff_multi`, `rduckhts_gtf_multi`; each follows the standard `(con, table_name, files, ..., overwrite)` convention, creates a DuckDB table with a `filename` column, and accepts an optional `.params` data.frame for per-file parameter overrides (e.g. per-sample regions or index paths)
- clarify the package README's browser/webR documentation: `r/Rduckhts/README.Rmd` now documents the full `Module.duckhtsWasmHttpConfig` parameter set (`headers`, `allowHosts`, `enforceHostAllowlist`, `withCredentials`, `allowInsecureAuth`), explicitly notes that webR consumers can set that config from R via `webr::eval_js()` without editing the host page, and covers practical wasm/browser behaviors such as same-origin setup, CORS requirements, `.csi` to `.tbi` fallback, and non-fatal `Range` warnings under the local `http.server` harness
- fix DuckDB community-extension wasm side-module ABI parity with the working `webR` build: the top-level `Makefile` now preserves `-sWASM_BIGINT` alongside `-fwasm-exceptions`, and both wasm build paths now share one extension-owned Emscripten compat header from `src/include/`; the CMake duckdb-wasm path additionally remaps htslib and extension-level native i64 libc calls (`lseek`, `ftruncate`, `strtoll`, `strtoull`, `atoll`, `time`) onto duckdb-wasm's `orig$...` exports while the webR/package path keeps the default symbols. Together this removes the wasm-only socket drift and DuckDB host ABI mismatches that were causing browser `LOAD` failures (`indirect call signature mismatch`, then `env.ftruncate` / `env.strtoll` signature mismatch) without affecting native builds
- align the local duckdb-wasm browser harness with the current extension build line: `scripts/start_duckdb_wasm_local_test.sh` now defaults to `@duckdb/duckdb-wasm` `1.31.0` (the first DuckDB `v1.4.x` runtime line instead of the older `1.29.0` / DuckDB `v1.1.1` default), and `scripts/duckdb-wasm-local-test.html` now logs `SELECT version()` before `LOAD` so runtime/header mismatches show up immediately in the page log
- separate the two browser wasm harnesses so they no longer stage artifacts into overlapping code-owned areas: `scripts/start_duckdb_wasm_local_test.sh` now defaults to `.duckdb-wasm-local-artifacts/` for its built extension and served site, while `scripts/start_webr_local_test.sh` now defaults to `.webr-local-artifacts/` for its built package tarball, local repo, and served site
- make the bundled `Rduckhts` wasm extension self-contained with respect to `htslib`: the Emscripten/webR path in `r/Rduckhts/configure` now builds only `libhts.a`, links `duckhts.duckdb_extension` directly against that static archive, and skips bundling or requiring shared `libhts.so*` files on wasm
- add a browser-native wasm `http` / `https` backend in `src/wasm_http_hfile.c`: the DuckDB side-module path now bypasses libcurl sockets entirely and uses synchronous XHR from the webR worker, which makes same-origin and CORS-enabled remote HTS URLs readable in browser wasm builds while keeping vendored `htslib` `libcurl`, `S3`, and `GCS` disabled on wasm
- keep `libcurl` disabled on wasm in `r/Rduckhts/configure`: `r-wasm/webr` ships `/opt/webr/wasm/lib/libcurl.a`, but libcurl socket calls from a SIDE_MODULE still hit a webR Emscripten message-bus failure (`resolved is not a function`) on first network use, so the package-owned XHR backend is now the supported wasm HTTP path
- harden wasm browser HTTP range behavior at EOF in `src/wasm_http_hfile.c`: cache remote object size from `Content-Range`/`Content-Length`, clamp range ends when size is known, short-circuit reads at/after EOF, and add `SEEK_END` size discovery fallback via `GET Range: bytes=0-0` when `HEAD` metadata is unavailable; this avoids cross-origin 416 `Requested Range Not Satisfiable` failures on `.tbi` index probes (e.g. GTEx tabix in webR/browser)
- harden non-Range wasm/browser HTTP fallback in `src/wasm_http_hfile.c`: when a server answers ranged requests with `200 OK`, cache the full object per open handle and serve subsequent reads from that in-memory cache (instead of re-downloading on every seek/read), while also emitting one-time warnings that Range is ignored and that large fallback payloads (>=64 MiB) are being used
- add optional wasm/browser request-header configuration in `src/wasm_http_hfile.c` via `Module.duckhtsWasmHttpConfig`: supports custom headers (including bearer auth), host allowlisting, optional `withCredentials`, and a default HTTPS-only guard for `Authorization` headers unless explicitly overridden (`allowInsecureAuth`)
- extend `Module.duckhtsWasmHttpConfig` with `enforceHostAllowlist`: when enabled, wasm HTTP requests are denied for hosts not matched by `allowHosts` (in addition to scoped header injection), giving a hard outbound-host policy for browser runtimes
- add a dedicated duckdb-wasm local test harness (`scripts/start_duckdb_wasm_local_test.sh`, `scripts/duckdb-wasm-local-test.html`) to validate the generic community-extension wasm path separately from webR, including extension load, local HTTP smoke reads, and runtime `Module.duckhtsWasmHttpConfig` header/auth config wiring
- add a project-owned local duckdb-wasm build image (`scripts/docker/duckdb-wasm-local.Dockerfile`) and wire `scripts/start_duckdb_wasm_local_test.sh` to use it when `emcmake` is unavailable on the host, so local wasm harness testing follows extension-ci-tools style `emsdk` + `vcpkg` provisioning instead of relying on a generic Emscripten image
- improve local duckdb-wasm harness isolation and browser compatibility: `scripts/start_duckdb_wasm_local_test.sh` now builds in an isolated mirror worktree in Docker mode (leaving host native `build/` and `cmake_build/` trees untouched), stages duckdb-wasm runtime assets locally, and `scripts/duckdb-wasm-local-test.html` loads those local runtime files to avoid cross-origin worker security errors
- switch `scripts/start_duckdb_wasm_local_test.sh` to a Docker-only workflow and move more setup into `scripts/docker/duckdb-wasm-local.Dockerfile` for cache-friendly local iteration (pre-provisioned `emsdk`, pinned `vcpkg`, and duckdb-wasm runtime assets baked into the image)
- refine duckdb-wasm harness runtime loading to avoid both bare-specifier ESM failures and cross-origin worker/module issues: stage `duckdb-browser.mjs`/worker/wasm locally, add browser import-map resolution for `apache-arrow`, and load all runtime artifacts from the local harness origin
- clarify current wasm/browser support scope: local-file workflows now work end-to-end in a real browser webR worker, including `rduckhts_load()`, bundled FASTQ/FASTA smoke tests, the installed `tinytest` suite, and same-origin browser HTTP tabix/GFF reads served by the local harness; cross-origin remote URLs still depend on normal browser CORS policy
- fix the bundled `Rduckhts` wasm side-module final link in `r/Rduckhts/configure`: the extension link now preserves `${LDFLAGS}` so the webR/Emscripten `SIDE_MODULE` settings actually reach `duckhts.duckdb_extension`, and it exports `duckhts_init_c_api` explicitly for DuckDB's loader; this fixes browser/webR `LOAD` failures where the package shipped a wasm file containing the symbol name but no usable init export
- adjust the bundled `Rduckhts` extension metadata trailer for wasm/browser builds to encode `linux_i686_musl` instead of `wasm_mvp` when `r/Rduckhts/configure` detects the Emscripten/webR path
- harden the bundled `Rduckhts` WebAssembly build path: the package `configure` script now preserves `rwasm`/r-universe `NAME=VALUE` cache overrides, forwards explicit `--build` / `--host` triplets into the vendored `htslib` `./configure`, forwards webR's Emscripten port flags for `zlib`/`bzip2`, seeds wasm-safe Autoconf cache results for `zlib`/`bzip2`/socket probes, injects a tiny Emscripten-only socket compatibility shim for `recv`/`send`/`closesocket`, and disables the optional `htslib` features that are not available in the stock webR/r-universe wasm toolchain (`libcurl`, `S3`, `GCS`, `lzma`, `plugins`); this fixes the original `ac_cv_func_getrandom=no: command not found` failure and subsequent nested `htslib` cross-compile probe failures without changing non-Wasm targets
- fix top-level DuckDB wasm packaging without changing `extension-ci-tools`: the CMake wasm build now rebuilds `libduckhts.a` as a fat archive containing vendored `htslib` (and any static archive dependencies CMake can see), so the downstream DuckDB wasm packager no longer wraps a bare extension archive with unresolved `htslib` symbols such as `bcf_readrec`

## duckhts 1.1.6 (2026-04-09)

- implement real `read_hts_index_spans(...)` chunk expansion for binning indexes: replace the previous SQL macro placeholder rows with a native table function that enumerates CSI/TBI/BAI chunk records from the bundled `htslib` index structures, populating `bin`, `chunk_beg_vo`, `chunk_end_vo`, `chunk_bytes`, `seq_start`, and `seq_end` with real values for low-level index inspection; avoid spurious `tbx` probe errors on BCF indexes by loading BCF indexes directly
- add `FILE_OFFSET UBIGINT` column to `read_bam(...)`: exposes the BGZF virtual file offset after reading each record via `bgzf_tell()` (a zero-cost macro over already-open BGZF struct fields). The offset is monotonically increasing within a sequential BAM scan and correctly encodes block address and block offset as `(block_address << 16) | block_offset`. This enables `ORDER BY FILE_OFFSET` in SQL window functions to reproduce exact BAM file order, which is required to faithfully replicate position-based streaming deduplication algorithms (such as WisecondorX's larp/larp2 state machine) without writing C or R loops.

## duckhts 1.1.5 (2026-04-08)

- fix `bcftools_liftover(...)` / `duckdb_liftover(...)` cache and realignment hardening: bound the per-thread chain/FASTA context cache instead of retaining every distinct context for the lifetime of DuckDB worker threads, and restore failure-safe scalar realignment handling so left-alignment does not reuse stale traceback state after allocation/zero-length alignment failures
- fix indexed parallel full scans with leading empty contigs in `read_bam(...)` and `read_bcf(...)`: replace recursive contig claiming with iterative retry loops so worker threads do not recurse/starve across long runs of empty contigs, and keep `read_bam(...)` filling the current DuckDB chunk after a successful contig handoff instead of returning an empty chunk that terminates the scan early

- switch the top-level extension `README.Rmd` examples from `R`/`DBI` wrapper execution to a custom knitr `sql` engine that runs `duckdb -unsigned` directly, matching the built extension workflow used in `DuckTinyCC`; point the liftover example at bundled fixtures instead of generating temporary FASTA/chain files in `R`
- fix Windows GNU CI path selection in vendored `htslib` CMake builds: pass the explicit DuckDB platform (`windows_amd64_mingw` vs `windows_amd64_rtools`) into CMake and treat the two MinGW/Rtools paths differently during `htslib ./configure`; keep `windows_amd64_mingw` close to `configure.win` with a small configure-time `LIBS` set, but restore the fuller static-libcurl dependency closure for `windows_amd64_rtools`, which still needs it during `htslib` feature probes; keep `CURL_STATICLIB` on the actual MinGW build objects rather than on `./configure` test programs

- fix Windows `windows_amd64_rtools` CMake toolchain selection: the top-level `Makefile` now asks `R CMD config` for `CC`/`AR`/`RANLIB` and passes those into the initial CMake configure, preventing mixed `C:/mingw64` compiler vs `Rtools` library setups during vendored `htslib` builds; simplify the MinGW `htslib` `ExternalProject` path back to separate configure/build steps instead of inlining `./configure && make` into one shell command; define `CURL_STATICLIB` for MinGW static-libcurl builds so vendored `htslib` and the extension link against Rtools static `libcurl.a` without `__imp_curl_*` import-symbol failures

- fix `read_bcf(...)` fixed-count INFO/FORMAT arrays: `Number=2`, `Number=4`, and other exact-cardinality fields now map to DuckDB list types instead of being truncated to the first element as scalar values
- fix `read_bcf(...)` string FORMAT lists such as DRAGEN `FORMAT/LAA`: non-`GT` string FORMAT fields with `Number != 1` now populate `VARCHAR[]` columns instead of incorrectly writing scalar `VARCHAR` values into list vectors, which caused DuckDB internal assertion failures on queries such as `SELECT *` against DRAGEN multi-sample gVCFs

- fix `bcftools_munge_row(...)` / `duckdb_munge(...)` multithreaded FASTA fetch races: stop sharing one cached `faidx_t` across DuckDB worker threads, keep FASTA index handles thread-local, and synchronize FASTA fetches in `munge`, eliminating intermittent `fai_retrieve` errors and aborts seen with `fasta_ref` under `PRAGMA threads > 1`

- expand `bcftools_score(...)` test coverage: add FORMAT/AS integer dosage fixture, missing DS value fixture, and seven GWAS summary preset fixtures (REGENIE, SAIGE, BOLT, METAL, PGS, SSF/GWAS-SSF); add SQL test cases for TSV counts without threshold, GWAS-VCF with `q_score_thr`, mutual-exclusion error checks (`include`+`exclude`, `regions`+`regions_file`, `targets`+`targets_file`); expand conformance scenarios from 3 to 8 cases (DS, HDS, AP dosage modes, PLINK2 preset, `use_variant_id`)

- fix `scripts/conformance/scenarios/score.sh` unbound variable crash: replace bare `BCFTOOLS_PLUGINS` self-reference with `SCORE_PLUGIN_DIR="${SCORE_PLUGIN_DIR:-}"` so the script runs correctly under `set -u`

- add `no_left_align` BOOLEAN parameter to `bcftools_liftover(...)` and `duckdb_liftover(...)`: when `true`, skips post-liftover left-alignment (Step 8), mirroring `bcftools +liftover --no-left-align`; default is `false`, preserving existing behavior

- make `bcftools_score(...)` filter-expression error handling safer in embedded DuckDB/R contexts: `bcftools_filter.c` now traps parse/eval failures internally and returns structured status/error strings instead of unwinding across extension frames with an external shim `setjmp`/`longjmp` path; this targets CI-only Linux/Windows score test crashes
- expand `bcftools_score(...)` API with explicit bcftools-style filtering controls: `regions`, `regions_file`, `regions_overlap`, `targets`, `targets_file`, `targets_overlap`, `apply_filters`, plus `include`/`exclude` expression filtering over core VCF fields (`POS`, `QUAL`, `CHROM`, `ID`, `REF`, `ALT`, `FILTER`)
- improve `bcftools_liftover(...)` multiallelic semantic parity with upstream: run the full indel/reference/left-alignment pipeline over dynamic allele arrays (not only biallelic scalar slots), preserve all ALT alleles when a new reference is introduced (`swap=-1`), normalize duplicate/ref-equal ALT alleles from output, and treat `ALT='.'` as no alternate alleles; add SQL coverage for multiallelic forward/reverse cases
- add GWAS-VCF multi-PRS scoring to `bcftools_score(...)`: when the summary file is a VCF with `FORMAT/ES` and `FORMAT/LP` per sample, each GWAS-VCF sample is treated as an independent PRS, producing per-PRS output metrics alongside the existing TSV summary scoring path
- add INFO/END liftover support to `bcftools_liftover(...)` and `duckdb_liftover(...)`: when an `end_pos` column is provided, the END position is lifted through the chain alongside the primary position with contig/strand/ordering validation; the output gains a `dest_end` column
- add mitochondria passthrough to `bcftools_liftover(...)` and `duckdb_liftover(...)`: when `lift_mt := false` (default), MT/chrM contigs with matching source/destination lengths are renamed without chain lifting, matching upstream `bcftools +liftover` behavior; `lift_mt := true` forces chain-based lifting
- harden `rduckhts_liftover()` argument validation for CI consistency: reject negative `max_snp_gap`/`max_indel_inc` in R before SQL execution so tinytests see stable wrapper-level errors across platforms/runners
- add fai-only mode to `bcftools_munge_row(...)` and `duckdb_munge(...)`: when `fasta_ref` is NULL, alleles pass through as-is without reference matching or allele swapping, matching upstream `bcftools +munge --fai`-only behavior

- port full indel liftover pipeline from upstream `bcftools +liftover` (Tier 3 — Algorithmic Completeness): allele extension framework (`scalar_realign_t`, `extend_alleles`, `pad_left`/`pad_right`/`pad_from_left`/`pad_from_right`), Needleman-Wunsch re-alignment with BWA-MEM affine gap scoring (`scalar_nw`, `scalar_clip_pad`, `scalar_get_shift`), sophisticated 3-phase `find_reference` with interior matching, SNP rescue hack, and anchor update, left-alignment post-liftover via VT normalization (`trim_right`/`trim_left`/`shift_left`/`is_left_aligned`), and SNP retry-as-indel dispatch restructure — adds ~630 lines of new C code with edge-of-contig bounds checking not present in upstream
- restructure liftover dispatch to match upstream 8-step pipeline: try `liftover_bp()` for ALL variants first, retry failed SNPs ("difficult SNPs") via the indel path with allele extension — SNPs at chain boundaries can now be rescued by extending into chain range (**breaking**: some previously-rejected edge-of-chain SNPs now map successfully with `note = 'Padded'`)

- harden `bcftools_score(...)` preset column parity: add `SCORE_HDR_UNUSED` sentinel and 45 missing column entries across all 8 presets (PLINK, PLINK2, REGENIE, SAIGE, BOLT, METAL, PGS, SSF) so that non-scoring columns (A2, FRQ, SE, N, INFO, etc.) are recognized and silently consumed during header matching, exactly matching upstream `score.h` preset definitions
- add gzipped summary file support to `bcftools_score(...)`: replace `fopen`/`fgets` with `hts_open`/`hts_getline`/`kstring_t` for transparent `.gz`/`.bgz` decompression of PGS Catalog and public GWAS summary files, also removing the fixed 32KB line buffer limitation
- fix `bcftools_score(...)` PRS name derivation to strip multiple known extensions iteratively (`{gz,txt,tsv,vcf,bcf}`), so `PGS000001.txt.gz` → `PGS000001` instead of `PGS000001.txt`, matching upstream `score.c:729-737`
- add validation for explicitly requested `use` tag in `bcftools_score(...)`: when user specifies `use := 'DS'` (or GT/HDS/AP/GP/AS), verify the tag exists in the VCF header and error if absent instead of silently scoring zero, matching upstream `score.c:767-795`
- fix `bcftools_score(...)` CNT column naming to match upstream: when `q_score_thr` and `counts` are both active, count columns are now named `<prs>_CNT_p<thr>` (upstream pattern) instead of `<prs>_p<thr>_CNT` (**breaking** column name change for q_score_thr + counts queries)
- fix `bcftools_score(...)` threshold boundary precision to match upstream: parse `q_score_thr` values with `strtof`→double promotion before `-log10`, reproducing the exact float→double comparison asymmetry in upstream `bcftools +score`; markers at exact P-value boundaries may now be excluded where they were previously included
- add `scripts/score_conformance.sh` end-to-end conformance test that runs both DuckHTS and upstream `bcftools +score`, UNPIVOTs to long format, and FULL OUTER JOINs with numeric tolerance to catch any output divergence
- fix `bcftools_score(...)` wrong-result bugs: remove incorrect METAL `Zscore → P` and SSF `standard_error → P` column mappings that produced wrong PRS scores, add haploid GT support for chrX male samples, and fix memory leak when summary markers are skipped due to missing effect sizes
- fix `duckdb_liftover(...)` wrong-result bugs: skip reverse complement for symbolic alleles (`<DEL>`, `*`, multi-alt) that cannot be complemented, and detect insertions (1-bp ref, multi-bp alt) as indels so they route through the indel liftover path instead of the SNP path
- fix `duckdb_munge(...)` wrong-result bugs: emit rows with `filter := 'MissingContig'` instead of aborting the query when FASTA ref fetch fails for unknown chromosomes/scaffolds, and propagate NAN correctly when swapping AC with missing NS (matches upstream arithmetic)
- harden `bcftools_score(...)` upstream parity: port `bcf_hdr_name2id_flexible()` for flexible chromosome name resolution (chr prefix strip/prepend, 23→X, 24→Y, 26/MT→chrM aliases), port numerically stable `-log10(p)` parsing for very small p-values via mantissa/exponent splitting, and handle `NA`/`.` as missing values in summary stats fields (BETA, OR, P, LP)
- add comprehensive `bcftools_score(...)` test coverage: DS/HDS/AP/GP dosage modes with real FORMAT values, OR-to-beta conversion, PLINK2 preset with LOG10_P, custom columns_file mapping, allele mismatch (zero-match), missing genotype (`./. `) handling, NA in summary stats, chr-prefix flexible matching, auto-detection priority, and small p-value threshold precision
- tighten `bcftools_score(...)` TSV matching parity: enforce marker-ID column requirements for `use_variant_id := true`, keep SNP-ID fallback behavior explicit when CHR/BP are unavailable, and add SQL coverage for rsID-vs-CHR/BP matching paths
- add METAL meta-analysis output support: `duckdb_munge_metal(...)` macro emits `si` (imputation info), `i2` (Cochran's I²), `cq` (Cochran's Q -log10 p), and `ed` (effect direction) columns from METAL-specific input fields (`INFO`/`HET_I2`/`HET_P`/`HET_LP`/`DIRE`); `ed` direction strings are correctly flipped on allele swap; `cq` is computed from `HET_LP` (precedence) or `-log10(HET_P)`; the base `duckdb_munge(...)` macro omits these four columns for non-METAL presets
- clarify orientation semantics by renaming `swapped` to `alleles_swapped` in `bcftools_munge_row(...)` / `duckdb_munge(...)`
- add `bcftools_munge_row(...)` and `duckdb_munge(...)` entries to `functions.yaml` so munge APIs are documented in the generated function catalog and community extension descriptor
- add `benchmark_munge.Rmd` and `make bench-munge` to benchmark DuckHTS munge against `bcftools +munge` with normalized output-group parity checks
- harden liftover error handling and diagnostics: `duckdb_liftover(...)` and `bcftools_liftover(...)` now raise explicit SQL errors for invalid required inputs, liftover load failures surface the underlying chain/FASTA cause, macro registration no longer fails silently, and new SQL error-stress tests cover 1,000,000-row invalid-input paths
- harden liftover upstream parity: port full IUPAC complement table (`rev_nt()`) so reverse-complement handles all ambiguity codes (R/Y/S/W/K/M/B/V/D/H/N) instead of collapsing unknowns to N; add `replace_iupac_codes()` to sanitize fetched reference sequences (non-ACGTN→N) matching upstream `fetch_sequence()`; add contig aliases `25→X` and `26→MT` to match upstream `bcf_hdr_name2id_flexible()`; add chain ID dedup via khash so Ensembl-duplicated chains are skipped (chains with id=0 are never deduplicated); add chain coverage validation rejecting malformed chains where block sizes don't fully cover target/query intervals; change regidx payload from `int` to `uint64_t` matching upstream
- align liftover result semantics more closely with `bcftools +liftover` by splitting the old `warning` field into `reject_reason` for rejected rows and `note` for emitted rows with extra annotations, using upstream-style reject names such as `MissingContig`, `UnmappedAnchors`, `MismatchAnchors`, and `MissingFasta`
- add README liftover examples and expand impossible-liftover coverage so unmapped rows and invalid-input error paths are exercised in both SQL and package-level tests
- add a `liftover(...)` table macro for score-style variant rows (`chrom`, `pos`, optional `ref`/`alt`) backed by a new `liftover_variant(...)` scalar kernel that uses UCSC chain files plus destination/source FASTA references to return lifted coordinates, lifted alleles, reverse-complement/swap indicators, and liftover status annotations
- source the generated community extension descriptor `version` field from the repo-level `description.yml` instead of duplicating it in `functions.yaml`
- add `quality_representation := 'phred'` to `read_bam(...)` and `read_fastq(...)` so base qualities can be returned as `UTINYINT[]` raw Phred values instead of SAM/FASTQ text
- add `input_quality_encoding := 'phred33' | 'auto' | 'phred64' | 'solexa64'` to `read_fastq(...)`; default to modern `phred33`, with optional legacy decoding and canonical Phred output on read
- add `detect_quality_encoding(...)` to inspect FASTQ quality ASCII ranges and report compatible encodings plus a heuristic guessed encoding
- add `sequence_encoding := 'nt16'` parameter to `read_bam(...)`, `read_fasta(...)`, and `read_fastq(...)` to return sequence data as `UTINYINT[]` using htslib nt16 4-bit codes (`=ACMGRSVTWYHKDBN` → 0-15) instead of decoded `VARCHAR` strings; defaults to `'string'` for backward compatibility
- refactor `seq_encode_4bit(...)` / `seq_decode_4bit(...)` to use htslib's `seq_nt16_table[]` and `seq_nt16_str[]` directly instead of custom switch tables; `U` (RNA) now encodes as `T` (code 8) and code 0 (`=`) is accepted; **breaking**: unknown characters (e.g. `!`) now map to `N` (code 15) instead of returning NULL, matching htslib behavior — all encoding paths (UDF + reader `sequence_encoding := 'nt16'`) are now unified on the same shared code
- stop advertising unsupported `attributes_map := TRUE` on generic `read_tabix(...)`; parsed attribute maps remain available on `read_gff(...)` and `read_gtf(...)`
- centralize CSQ/ANN/BCSQ subfield typing for `read_bcf(...)` with builtin rules derived from `bcftools +split-vep`, conservative ANN defaults, and an `additional_csq_column_types := ...` override parameter using bcftools-style `PATTERN TYPE` entries
- add BGZF compression and decompression table functions: `bgzip(...)` and `bgunzip(...)`, both defaulting to preserving the source file unless `keep := FALSE` is requested
- add HTS index builders: `bam_index(...)`, `bcf_index(...)`, and `tabix_index(...)`
- add HTS metadata readers: `read_hts_header(...)`, `read_hts_index(...)`, `read_hts_index_spans(...)`, and `read_hts_index_raw(...)`
- add interval readers/helpers: `read_bed(...)` for BED3-BED12 input and `fasta_nuc(...)` for bedtools nuc-style FASTA interval composition over BED intervals or fixed-width bins
- add sequence helpers: `seq_encode_4bit(...)`, `seq_decode_4bit(...)`, `seq_gc_content(...)`, and `seq_kmers(...)`
- add SAM flag decoders: `sam_flag_bits(...)` for bulk struct output and `sam_flag_has(...)` for direct mask checks
- rename ambiguous SAM flag helpers to explicit/spec-aligned names: `is_paired(...)`, `is_proper_pair(...)`, `is_next_segment_unmapped(...)`, and `is_next_segment_reverse_complemented(...)`
- add `is_forward_aligned(...)` as a strand helper with SAM-spec semantics for mapped segments
- add `CIGAR utils` scalar helpers for soft clips, operator detection, and query/reference length calculations
- extend `read_bam(...)` with `standard_tags := TRUE` typed SAM tag columns and `auxiliary_tags := TRUE` for the remaining tags as a map
- improve `read_tabix(...)`, `read_gff(...)`, and `read_gtf(...)` with header-based column names, basic type inference, explicit column type overrides, and tabix metadata-aware parsing
- harden region-query behavior for files with incomplete contig metadata by returning empty results with a warning instead of failing
- add SQL coverage for BED reading, FASTA composition metrics, the new metadata readers, sequence/SAM-flag helpers, typed tabix parsing, and BGZF/index round-trips

## duckhts 0.1.1.9000 (2026-02-10)

- validate paired FASTQ mate files by exact QNAME match and equal record counts
- detect odd-length interleaved FASTQ input and raise an error
- return empty results (with warning) for region queries when contig headers are missing
- add non-conforming VCF fixture without ##contig for region query tests
- generic tabix reader now respects tabix header/meta configuration when inferring columns
- read_tabix supports header-based column names via header := true and header_names
- read_bam supports standard_tags (typed SAMtags columns) and auxiliary_tags (map of remaining tags)
- standard_tags + auxiliary_tags demo added to README R examples
- read_tabix supports auto_detect for basic numeric inference and column_types overrides
- added SQL/R demos and tests for tabix type inference and column overrides
