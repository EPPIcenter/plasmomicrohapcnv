# Basic approach

``` r

library(plasmomicrohapcnv)
```

This article goes through an analysis of your own data step by step:
describe the panel, choose what to leave out of normalisation, create
the object, check that your locus can be called, then call it.
[`vignette("getting-started")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/getting-started.md)
runs a shorter version on the example data.

The package works on molecular inversion probe panels with UMI counts
and on amplicon panels with read counts, from around fifty targets to
several hundred. How well it can call your locus depends on how many
targets your panel has there and how consistently they amplify, so step
5 checks that before you call anything.

The code uses placeholder names: `my_counts` is your allele table,
`my_targets` your table of targets, `my_gene` the gene you want to call
and `neighbour` a gene next to it.

## 1. Describe the panel

[`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md)
takes a table with one row per target and lets you say which column is
which.
[`read_panel_bed()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/read_panel_bed.md)
reads an insert BED file directly.

``` r

panel <- cnv_panel(my_targets,
                   target_col = "probe", gene_col = "gene",
                   chrom_col = "seqnames", start_col = "from", end_col = "to")
```

Only the target name is required, but include coordinates if you have
them. They tell you how far apart your targets are, which is what makes
agreement between them meaningful:

``` r

locus_span(panel, c("my_gene", "neighbour"))
```

Two probes 200 bp apart agreeing is nearly one observation. Two probes
30 kb apart agreeing is two.

## 2. Mark problem targets

Some targets should not be used, or not for everything. There are two
levels:

``` r

panel <- cnv_panel(my_targets,
                   hard_qc = c("t042"),                 # never use, anywhere
                   soft_qc = tandem_repeat_targets,     # not for normalisation
                   qc_reason = reasons)
```

**Hard QC** is for targets that are wrong: mismapping, a known artefact,
a probe that failed. They are dropped everywhere.

**Soft QC** is for targets that are poor *references* but perfectly good
*measurements*. Tandem repeats are the usual case, since their copy
number varies for reasons unrelated to the event you care about. They
are left out of normalisation and batch clustering, and can still be
called.

Keep the two apart. On one panel, dropping tandem repeat targets from
calling as well left 4 of 23 probes at a densely tiled gene, all within
a single kilobase: enough to measure one position, not enough to test
whether a duplication spans the gene.

## 3. Choose what to exclude from normalisation

Normalisation assumes the targets it uses have one copy. `exclude_loci`
names the ones that may not:

1.  the locus you are testing;
2.  **every other locus in the same amplified segment**. If you don’t
    know how far the segment extends, look at which neighbouring targets
    rise together in the samples you suspect;
3.  every other locus that varies in copy number in your population,
    **including deletions**.

The second is the easiest to miss. On one panel, seven of nine probes at
a neighbouring gene sat inside the duplication and were normalising it
away. The gene looked unremarkable until it was excluded, and then
turned out to be the second-best locus on the panel.

Name loci by gene id, target name or region, in any mix (see
[`?resolve_locus`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)):

``` r

exclude <- list("my_gene", "neighbour",
                "chr2:1500000-1640000")    # a region with no gene annotation
```

A target with no gene annotation takes its target name as its gene id,
so it can be named directly. A region covers a whole run of them at
once, and
[`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md)
groups them under one locus from a table.

Excluded targets also get a more relaxed target QC threshold
(`goi_min_sample_frac`), which matters for a target that is truly absent
in some of your samples. You get a warning if an entry matches nothing.

## 4. Create the object and check it

``` r

cnv <- microhap_cnv(my_counts, panel,
                    sample_col = "sample", target_col = "target",
                    counts_col = "reads",
                    batch = my_runs,           # named by sample; optional
                    exclude_loci = exclude)
cnv                                            # how much passed QC
```

`$get_qc()` shows which samples and targets were dropped and why, and
`$set_qc()` changes the thresholds.

Give real batch labels, such as sequencing runs, if you have them. If
you don’t, batches are inferred from the coverage, and you should check
the result rather than trust it:

``` r

b <- cnv$get_batches()
b$inferred
adj_rand(b$batch, my_other_labels)      # if you have anything to compare to
```

After calling, `check_inferred_batches(b$batch, calls)` is the more
important check. Inferred labels that disagree with your records but
give the same `dup_sep` have done their job; labels that agree well but
include a cluster with 40% duplication prevalence have not.

`auto_min_n` and `auto_k_max` set the smallest batch and the largest
number of batches to look for. Set them from the number of samples per
run and the number of runs. If `auto_min_n` is too high, fewer batches
are found than you really have, and batch effects are left in the data.

## 5. Check that your locus can be called

Do this before calling anything:

``` r

probes <- cnv$profile_probes("my_gene")
probes
plot_probe_power(probes)
```

`dup_sep` is the number to look at: how many null standard deviations
separate one copy from two, at each probe. Roughly:

| `dup_sep` | what it means |
|----|----|
| ≥ 6 | comfortable. A strict threshold costs almost no sensitivity. |
| 4–6 | callable; the threshold sits at the one-/two-copy midpoint. |
| 3–4 | not callable alone, but can support another locus in the same segment. |
| \< 3 | no. Report the locus as unassessable rather than calling it. |

A locus below the bar is a limit of the panel, not a failure of the
analysis, and changing the threshold will not fix it. Say so plainly
when you report it: calling a low-power locus anyway gives
confident-looking noise.

Look at `dispersion_vs_panel` too. An unusually noisy probe does not get
diluted when it is averaged into a locus, it dominates: a single probe
at 13x the panel dispersion made one pooled score worse than useless,
while the same locus called from its best probe alone worked well.
`$call()` warns when a probe exceeds `max_dispersion_ratio` times the
panel median. Prefer one good probe to five mixed ones.

## 6. Call it, using a second locus if available

``` r

calls <- cnv$call("my_gene")
plot_log2(calls)
```

For a locus with a comfortable `dup_sep` this is usually all you need.

If your panel also covers another locus in the same segment, you can
require both to agree:

``` r

cnv$call_segment(c("my_gene", "neighbour"))
```

How much this helps depends on the panel. It helps most when your locus
gives many false calls alone: on one amplicon panel it removed most of
them and lost very few real duplications. Where one locus already
separates well there is little to gain, and if the second locus is weak
you will miss real duplications.

If your locus is borderline and there is no second one, look for other
evidence before relying on individual calls: heterozygosity at that gene
in an otherwise clonal sample, or an independent assay.

## 7. Report prevalence over callable samples

``` r

calls$site <- my_sites[calls$specimen_name]   # my_sites is named by sample
prevalence(calls, by = "site")
```

Samples that are not callable belong in neither the numerator nor the
denominator. Leaving them in the denominator biases prevalence down;
forcing them to a call biases it in whichever direction the threshold
happens to lean.

## When your run is too small

The null width, the dispersion model and the latent factors all come
from the cohort. A run of a few dozen samples estimates them badly, and
most of it ends up not callable. If a larger set has been run on the
same panel, with the same kind of counts, fit yours together with it:

``` r

cnv <- microhap_cnv(my_run, panel, reference = large_cohort,
                    exclude_loci = c("my_gene", "neighbour"))
cnv$call("my_gene")                       # your samples only
```

If the larger set already has its own object, give that instead. Its
sample QC and its batches, recorded or inferred, come with it:

``` r

large <- microhap_cnv(large_cohort, panel, batch = large_batches)
cnv   <- microhap_cnv(my_run, panel, reference = large,
                      exclude_loci = c("my_gene", "neighbour"))
```

`exclude_loci` and the tuning parameters are not taken from it, so give
them here.

Each set is centred on itself, since probes amplify differently between
laboratories; everything else is estimated from both. Two things to
check:

- **Is your set large enough to centre on itself?** That takes
  `batch_min_n` samples through QC, 50 by default. Below it your samples
  take the centre of everyone, which is mostly the reference, and any
  difference in how a probe amplifies between the two is left in the
  scores. A warning says so. Lowering `batch_min_n` centres your samples
  on themselves again, at the price of a noisier centre.
- **Are your samples about as noisy as the reference?** They share its
  null. If they are noisier, too many are called:

``` r

all <- cnv$call("my_gene", include_reference = TRUE)
tapply(all$z, all$set, mad)               # both should be near 1
```

Leave out plate controls from both sets unless they are meant to define
one copy. Deletion calls ignore the reference, because what a probe
yields in another laboratory does not say what yours could have shown.

## Common mistakes

- **Leaving part of the duplication in the normalisation set.** It
  normalises the signal away. `$call()` warns when probes at the locus
  itself are still in the set, but it cannot know about the rest of the
  segment.
- **Pooling every probe at a locus without looking.** One noisy probe
  can hide what the good ones show.
- **Trusting inferred batches unchecked.** A batch made mostly of
  duplicated samples looks normal once it has been centred on itself.
- **Counting samples that are not callable as negative.** A shallow
  sample with no call is not evidence of one copy.
