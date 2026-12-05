# Generate man/figures/logo.svg, the DuckHTS hex sticker.
# Run from r/Rduckhts: Rscript man/figures/logo.R
#
# Three tracks, read downward, in the halftone strokes of the DuckDB 2.0
# artwork. Sequencing reads, one column of them carrying a red mismatch. Three
# ducks, the round-headed ducks of the Rducks sticker, each a SQL clause that
# reads them. The result: a coverage track and a row of copy-number segments,
# one segment in red.

set.seed(7)

ink <- "#b3a300"
dark <- "#1b1f2a"
accent <- "#e8492a"
bill <- "#ff8a1f"
mono <- "'DejaVu Sans Mono', 'Menlo', 'Consolas', monospace"

bead <- function(x, y, r) sprintf('<circle cx="%.1f" cy="%.1f" r="%.2f"/>', x, y, r)
capsule <- function(x0, x1, y, h) {
  sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.2f" rx="%.2f"/>',
          x0 - h / 2, y - h / 2, x1 - x0 + h, h, h / 2)
}

# Mark class of a shade: 0 blank, 1 dot, 2 hairline, 3 line, 4 capsule.
mark_class <- function(s) findInterval(s, c(0.12, 0.3, 0.5, 0.72))
mark_height <- c(0, 0, 1.0, 1.9, 3.4)

# One halftone row: samples every `step` pixels inside `keep`, consecutive
# samples of one class merge into a stroke, broken now and then into dashes.
halftone_row <- function(xs, y, s) {
  cls <- mark_class(s)
  out <- character()
  k <- 1L
  while (k <= length(xs)) {
    c0 <- cls[[k]]
    run <- 1L
    max_run <- sample(4:14, 1L)
    while (k + run <= length(xs) && cls[[k + run]] == c0 &&
           xs[[k + run]] - xs[[k + run - 1L]] < 3 && run < max_run) {
      run <- run + 1L
    }
    x0 <- xs[[k]]
    x1 <- xs[[k + run - 1L]]
    if (c0 == 1L) {
      for (x in seq(x0, x1, by = 3)) out <- c(out, bead(x, y, 0.7))
    } else if (c0 >= 2L) {
      out <- c(out, capsule(x0, max(x1 - 1.5, x0), y, mark_height[[c0 + 1L]]))
    }
    k <- k + run
  }
  out
}

step <- 2

# Reads: staggered rows of capsules; the odd rows that cover the mismatch
# column carry a red base there.
mismatch_x <- 262
reads <- character()
mismatches <- character()
for (k in 1:4) {
  y <- 102 + (k - 1) * 9
  x <- 128 + stats::runif(1, 0, 30)
  while (x < 362) {
    x1 <- min(x + stats::runif(1, 40, 80), 392)
    reads <- c(reads, capsule(x, x1, y, 4.2))
    if (k %% 2 == 1 && mismatch_x > x && mismatch_x < x1) {
      mismatches <- c(mismatches, sprintf(
        '<rect x="%.1f" y="%.1f" width="5" height="5" rx="1" fill="%s"/>',
        mismatch_x - 2.5, y - 2.5, accent))
    }
    x <- x1 + stats::runif(1, 8, 22)
  }
}

# Ducks: a round head with a bill, labelled with the clause it stands for.
duck <- function(cx, cy, r, label, size) {
  c(sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="%.1f" fill="%s"/>',
            cx + r * 0.6, cy - r * 0.28, r * 0.9, r * 0.56, r * 0.28, bill),
    sprintf('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="#ffffff" stroke="%s" stroke-width="%.1f"/>',
            cx, cy, r, dark, max(4, r * 0.13)),
    sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="%s" font-size="%d" font-weight="700" fill="%s">%s</text>',
            cx - r * 0.04, cy + size * 0.36, mono, size, dark, label))
}
duck_x <- c(140, 252, 364)
clauses <- c("SELECT", "JOIN", "GROUP")
wires <- c(
  sprintf('<path d="M%.1f 140 L%.1f 182" stroke="%s" stroke-width="2.5" stroke-linecap="round" fill="none"/>',
          duck_x, duck_x, ink),
  sprintf('<path d="M%.1f 266 L%.1f 312" stroke="%s" stroke-width="2" stroke-linecap="round" stroke-dasharray="2 5" opacity="0.8" fill="none"/>',
          duck_x, c(160, 260, 360), ink))
ducks <- unlist(Map(duck, duck_x, 222, 38, clauses, c(13, 16, 13)))

# The track draws from its own stream so the reads above do not shift it.
set.seed(20)
# Coverage track: per column a stack of rows whose height follows depth, the
# top rows lighter, drawn with the same marks.
depth_at <- function(x) {
  2 + 13 * exp(-((x - 196) / 30)^2) + 10 * exp(-((x - 300) / 22)^2)
}
track <- character()
for (y in seq(404, 330, by = -3.3)) {
  xs <- seq(60, 460, by = step)
  height <- depth_at(xs) * 3.3 + stats::rnorm(length(xs), sd = 2)
  keep <- 404 - y <= height
  if (!any(keep)) next
  top <- pmin(1, (height[keep] - (404 - y)) / 14)
  track <- c(track, halftone_row(xs[keep], y, 0.2 + 0.6 * top))
}

segments <- c(
  capsule(64, 160, 424, 6),
  capsule(176, 236, 416, 6),
  capsule(252, 330, 424, 6),
  capsule(346, 456, 432, 6)
)
segment_accent <- sub("<rect ", sprintf('<rect fill="%s" ', accent), segments[[2L]])
segment_accent <- sub("<rect ", sprintf('<rect fill="%s" ', accent), segments[[2L]])

hexagon <- "260,6 514,153 514,447 260,594 6,447 6,153"
svg <- c(
  '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600" width="520" height="600" role="img" aria-labelledby="title">',
  '  <title id="title">duckhts</title>',
  '  <defs>',
  '    <linearGradient id="bg" x1="0" y1="0" x2="0" y2="1">',
  '      <stop offset="0" stop-color="#fff100"/>',
  '      <stop offset="1" stop-color="#fff7a8"/>',
  '    </linearGradient>',
  '  </defs>',
  sprintf('  <polygon points="%s" fill="url(#bg)"/>', hexagon),
  sprintf('  <g fill="%s">', ink),
  paste0("    ", c(reads, track, segments[-2L])),
  '  </g>',
  paste0("  ", c(mismatches, segment_accent, wires, ducks)),
  sprintf('  <text x="260" y="512" text-anchor="middle" fill="%s" font-family="%s" font-size="50" font-weight="700">duckhts</text>', dark, mono),
  sprintf('  <polygon points="%s" fill="none" stroke="%s" stroke-width="12" stroke-linejoin="round"/>', hexagon, dark),
  '</svg>'
)
writeLines(svg, "man/figures/logo.svg")
