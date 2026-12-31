# Getting started

``` r

library(plasmomicrohapcnv)
```

Microhaplotype panels are built to genotype, but their coverage can also
be used to detect copy number. A duplicated gene can have two, three or
more copies, and its depth rises with each one. With two copies it is
sequenced about twice as often as a single-copy gene, so its targets sit
at roughly twice the depth they would have with one copy, or about one
log2 unit higher after normalisation; three copies would be about 1.6
units higher.

The difficulty is that coverage varies for many reasons that have
nothing to do with copy number — DNA template amount, library prep, how
well each probe amplifies — and all of those can hide the duplication
signal. This package aims to remove that variation so duplications can
be called accurately, and reports a sample as not callable when the data
cannot support a call.

## The example data

`cnv_example` is a small anonymised amplicon run. Two adjacent loci,
`geneA` and `geneB`, sit inside the same amplified segment.

``` r

str(cnv_example, max.level = 1)
#> List of 4
#>  $ counts:Classes 'tbl_df', 'tbl' and 'data.frame':  26371 obs. of  3 variables:
#>  $ panel :Classes 'tbl_df', 'tbl' and 'data.frame':  67 obs. of  7 variables:
#>  $ batch : Named chr [1:400] "B1" "B1" "B1" "B1" ...
#>   ..- attr(*, "names")= chr [1:400] "S0001" "S0002" "S0003" "S0004" ...
#>  $ truth : Named logi [1:400] FALSE FALSE FALSE FALSE FALSE FALSE ...
#>   ..- attr(*, "names")= chr [1:400] "S0001" "S0002" "S0003" "S0004" ...
```

The panel carries coordinates, so the geometry of the loci is a question
you can just ask:

``` r

panel <- cnv_panel(cnv_example$panel)
locus_span(panel, c("geneA", "geneB"))
#> # A tibble: 2 × 8
#>   locus chrom n_probes  start    end span_bp max_probe_gap_bp gap_to_next
#>   <chr> <chr>    <int>  <dbl>  <dbl>   <dbl>            <dbl>       <dbl>
#> 1 geneA chr3         6 398299 400615    2316              985       27040
#> 2 geneB chr3         1 427655 427864     209               NA          NA
```

`geneA` is tiled with six probes over a couple of kilobases; `geneB` is
a single probe about 27 kb away. That distance is the reason both are
worth calling: agreement across a gap that wide is hard to produce by
accident.

## One object, one pipeline

``` r

cnv <- microhap_cnv(
  cnv_example$counts, panel,
  counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
  batch        = cnv_example$batch,
  exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 41 for a panel of 67 targets.

cnv
#> <MicrohapCNV>
#>   coverage: 399 samples x 66 targets
#>   sample QC: 399 of 400 pass (0 below 41 targets, 1 below 2000 counts)
#>   target QC: 66 of 67 pass
```

`exclude_loci` is the argument to get right. Normalisation works by
assuming the targets it is built from are single-copy; any probe inside
the duplication that is left in that set helps normalise away the very
signal you are measuring. Name the locus, its neighbours in the segment,
and every other locus known to vary in copy number in your population —
deletions count too.

## Check what QC dropped

Creating the object applies sample and target QC, before anything is
normalised. Samples covering too few targets, or with too few counts,
are dropped first; then targets covered in too few of the remaining
samples. Dropped samples get no row in the calls. Printing the object
gives the totals, and `$get_qc()` gives the measurements as two tables,
one row per sample and one per target:

``` r

qc <- cnv$get_qc()
qc$samples[!qc$samples$pass, ]
#> # A tibble: 1 × 6
#>   specimen_name n_targets total_counts pass_targets pass_counts pass 
#>   <chr>             <dbl>        <dbl> <lgl>        <lgl>       <lgl>
#> 1 S0065                48         1910 TRUE         FALSE       FALSE
qc$targets[!qc$targets$pass, ]
#> # A tibble: 1 × 7
#>   target_name in_panel qc_hard excluded frac_samples min_frac pass 
#>   <chr>       <lgl>    <lgl>   <lgl>           <dbl>    <dbl> <lgl>
#> 1 t022        TRUE     FALSE   TRUE            0.353      0.4 FALSE
```

If a threshold does not suit the data, change it and look again.
`$set_qc()` starts from the full matrix each time, so nothing is lost by
trying:

``` r

cnv$set_qc(min_counts_per_target = 10)   # a target needs 10 reads to be covered
#> min_targets_per_sample set to 41 for a panel of 67 targets.
cnv
#> <MicrohapCNV>
#>   coverage: 399 samples x 66 targets
#>   sample QC: 399 of 400 pass (0 below 41 targets, 1 below 2000 counts)
#>   target QC: 66 of 67 pass
cnv$set_qc(min_counts_per_target = 1)    # back to the default
#> min_targets_per_sample set to 41 for a panel of 67 targets.
```

The target cutoff and the number of latent factors scale with the panel,
and a message says so when they do. See
[`?default_cnv_params`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md)
for every threshold.

## Look at the probes before pooling

``` r

cnv$profile_probes("geneA")
#> n_svd set to 6 for 60 normalisation targets.
#> # A tibble: 5 × 12
#>   probe depth null_centre null_sd dispersion_vs_panel dup_sep callable z_used
#>   <chr> <dbl>       <dbl>   <dbl>               <dbl>   <dbl> <lgl>     <dbl>
#> 1 t019   1074      0.0328   0.240                1.11   3.74  FALSE     1.87 
#> 2 t020    487     -0.0326   0.306                1.41   2.95  FALSE     1.47 
#> 3 t024    166     -0.0804   0.377                1.74   2.39  FALSE     1.19 
#> 4 t023    183      0.0459   0.623                2.87   1.45  FALSE     0.723
#> 5 t021    205     -0.0835   1.56                 7.21   0.576 FALSE     0.288
#> # ℹ 4 more variables: headroom <dbl>, coherent <lgl>, threshold <dbl>,
#> #   null_exceedance <dbl>
```

`dup_sep` is the number the whole method turns on: how many null
standard deviations separate one copy from two, at this probe, in this
dataset. It is a property of the assay, not of any sample. Below about 4
there is no threshold that separates the two states reliably, and the
locus is not callable on its own.

Two things stand out here. Probe quality varies a lot — from `dup_sep`
3.7 down to 0.6 — and the worst probe has around seven times the panel’s
typical dispersion. Averaging that probe into a pooled score does not
dilute it; it dominates it.

``` r

plot_probe_power(cnv$profile_probes("geneA"))
```

![](getting-started_files/figure-html/unnamed-chunk-8-1.png)

## Calling

``` r

calls <- cnv$call("geneB")
calls[1:5, c("specimen_name", "l2r", "z", "dup_sep", "cov_call", "callable")]
#> # A tibble: 5 × 6
#>   specimen_name     l2r       z dup_sep cov_call callable
#>   <chr>           <dbl>   <dbl>   <dbl> <chr>    <lgl>   
#> 1 S0001          0.185   1.55      5.93 no_dup   TRUE    
#> 2 S0002         -0.214  -1.24      4.87 no_dup   TRUE    
#> 3 S0003         -0.0585 -0.207     4.91 no_dup   TRUE    
#> 4 S0004          0.0353  0.0189    3.61 NA       FALSE   
#> 5 S0005         -0.376  -1.96      4.16 no_dup   TRUE
```

Every sample gets one of three answers, not two. `dup`, `no_dup`, and
`not_callable` — the last for samples where the depth simply does not
support the distinction. Those belong in neither the numerator nor the
denominator of a prevalence, which is why
[`prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/prevalence.md)
insists on the callable denominator:

``` r

prevalence(calls)
#> # A tibble: 1 × 5
#>   n_callable n_dup   prev     lo    hi
#>        <int> <int>  <dbl>  <dbl> <dbl>
#> 1        328    28 0.0854 0.0575 0.121
```

``` r

plot_log2(calls)
```

![](getting-started_files/figure-html/unnamed-chunk-11-1.png)

The dashed line is where a clean duplication should land; the dotted
line is the threshold actually used.

## Using a second locus, if available

If the panel covers two loci in the same segment, you can require them
to agree. This is optional, and how much it helps depends on the panel.
Here is what it does on the example data:

``` r

seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
truth <- cnv_example$truth[seg$specimen_name]

ppv <- function(p) c(TP = sum(p & truth), FP = sum(p & !truth),
                     PPV = round(sum(p & truth) / max(1, sum(p)), 2))
rbind(geneA = ppv(seg$geneA_above),
      geneB = ppv(seg$geneB_above),
      both  = ppv(seg$is_dup))
#>       TP FP  PPV
#> geneA 19 14 0.58
#> geneB 29 10 0.74
#> both  19  3 0.86
```

At these thresholds the loci give 14 and 10 false positives on their
own, and requiring both cuts that to 3. The cost is sensitivity: `geneB`
alone finds 29 of the 30 duplications, and both together find 19,
because `geneA` is a weak locus here. A second locus is most useful when
it is about as good as the first and the first gives too many false
calls alone.

`call_segment()` uses each locus’s threshold rather than its standalone
call, so a locus that cannot be called by itself, like `geneA`, can
still contribute.

## Where to go next

- [`vignette("basic-approach")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/basic-approach.md)
  — analysing your own data, step by step.
- [`vignette("method")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/method.md)
  — what each stage does and why.
