Resubmission of 2.1.0.0.1.1, which the incoming pre-test flagged for an overall check
time of 11 minutes on r-devel-windows-x86_64. Seven long-running test files now exit
early on CRAN; they still run in our CI. Local tests take about 44% less time.

This release bundles htslib 1.25, which fixes seven published security advisories in
the bundled code: use-after-free and double free on file close and CRAM
out-of-memory paths, out-of-bounds index reads, and an uninitialised pointer free
while loading indexes. It also follows bcftools 1.25 for filter expressions and
variant normalization, and adds an opt-in route that opens files through the
file system of the DuckDB connection.

The previous release was six weeks ago; we submit now for the security fixes.

## Test environments

- Local Linux, R 4.6.0 with `--as-cran`: 2 NOTEs, the number of updates in the
  past 6 months and `-mno-omit-leaf-frame-pointer` from the local R build flags.
- GitHub Actions: Ubuntu (release, devel), macOS (release), Windows (release,
  devel, 4.5.3, ARM64), Linux ARM64, Fedora 44 Clang 22, Fedora GCC 16 (R-devel)
  and R-devel without long double: OK.

There are no reverse dependencies on CRAN.
