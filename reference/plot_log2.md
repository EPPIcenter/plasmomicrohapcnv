# Plot log2 ratios by call

A boxplot of the per-sample log2 ratio, split by the call, with the null
centre and the expected duplication level drawn in. This is the first
plot to look at after calling: it shows at a glance whether the two
groups separate, where the threshold fell, and how much of the spread is
null width rather than signal.

## Usage

``` r
plot_log2(
  calls,
  l2r_col = "l2r",
  group_col = NULL,
  dup_l2r = 0.9,
  jitter = TRUE,
  title = NULL
)
```

## Arguments

- calls:

  A tibble from `MicrohapCNV$call()` or `$call_segment()`.

- l2r_col:

  Column holding the log2 ratio. For a segment result, name the locus
  column you want, e.g. `"geneA_l2r"`.

- group_col:

  Column to split on. Defaults to `cov_call` when present, otherwise
  `is_dup`.

- dup_l2r:

  Expected log2 ratio of a duplication, drawn as a dashed line.

- jitter:

  Overlay individual points for the duplicated group.

- title:

  Plot title.

## Value

A `ggplot` object.

## Details

Read it as a check on the *shape* of the result, not as the result:

- Overlap between `dup` and `no_dup`:

  expected when `dup_sep` is small. If they overlap badly at a large
  `dup_sep`, something upstream is wrong – usually probes at the locus
  left in the normalisation set.

- `dup` sitting well below `dup_l2r`:

  the events are subclonal, mixed, or the locus is partly covered. A
  perfect duplication in a clonal sample lands near the dashed line.

- A long upper tail in `no_dup`:

  the threshold may be too lax, or one probe is dragging the pooled
  score; check `profile_probes()`.

Points are overlaid for the called group only, which is usually small;
at high prevalence set `jitter = FALSE`.

## Examples

``` r
if (FALSE) { # \dontrun{
calls <- cnv$call("geneA")
plot_log2(calls)
plot_log2(cnv$call_segment(c("geneA", "geneB")), l2r_col = "geneA_l2r")
} # }
```
