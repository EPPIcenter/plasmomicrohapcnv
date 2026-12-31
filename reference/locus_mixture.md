# Split a locus score into two copy-number components

Partitions a per-sample locus score into a low and a high component by
exact one-dimensional 2-means, and reports what fraction of samples sit
in the high one. That fraction is an estimate of the prevalence of the
event at this locus, obtained without any known negatives.

## Usage

``` r
locus_mixture(
  v,
  dup_l2r = 0.9,
  gap_tol = 0.5,
  min_frac = 0.02,
  min_ratio = 3,
  max_gap_mult = 3,
  min_elevation = NA_real_
)
```

## Arguments

- v:

  Named numeric vector of per-sample locus scores, typically the `l2r`
  column of a call.

- dup_l2r:

  Log2 ratio a one-copy gain produces, used only to judge whether the
  two components are far enough apart to be real.

- gap_tol:

  Fraction of `dup_l2r` the gap must reach. Deliberately permissive at
  0.5, because `min_ratio` is the discriminating test and a real gain
  attenuates in polyclonal samples.

- min_frac:

  Smallest component, as a fraction of samples, that is reported as a
  mixture rather than as a tail.

- min_ratio:

  Gap divided by the wider component's spread, below which the split is
  treated as a cut through one distribution. Discriminating on a pooled
  score, close to useless on a single-probe one.

- max_gap_mult:

  Multiple of `dup_l2r` the gap may not exceed. Guards against a dropout
  tail being read as the one-copy component; the default of 3 admits up
  to about six copies and rejects the 3.7-to-8.3 gaps that zero-coverage
  samples produce.

- min_elevation:

  Absolute floor on `centre_hi`, in log2 above the score's zero point.
  Every other gate is relative, so a subgroup that is merely *depressed*
  can take the one-copy slot and leave the ordinary majority reported as
  carriers. `NA` (the default) disables the check, which is required on
  any score whose zero point is not one copy.

## Value

A list with `prevalence` (fraction in the high component, `NA` when the
components are not separated), `separated`, `gap`, `ratio`, `reason`
(why a split was rejected, `"separated"` when it was not), `centre_lo`,
`centre_hi`, `n_lo`, `n_hi`, and the member names `low` and `high`.

## Details

The split is exact rather than iterative: for a sorted vector the
optimal 2-means partition is a single cut point, so every cut is scored
in one pass over the prefix sums and the best is taken. There is no seed
and no restart policy to get wrong, and repeated calls on the same data
give the same answer.

## Why two separation checks

2-means always returns two clusters, including on pure noise, so a split
on its own is not evidence of anything. Two things have to hold before
the prevalence is reported.

The first is scale: a genuine one-copy difference puts the centres about
`dup_l2r` apart, so `gap` must reach `gap_tol` of it. The second, and
the one that does the real work, is **resolution**: `gap` divided by the
wider component's own spread. Cutting a unimodal distribution at its
optimal 2-means point yields a ratio near 2.2 almost regardless of the
distribution, because the two halves are each about as wide as the
distance between them. A real mixture is nowhere near that. Measured:

|                                  |      |              |
|----------------------------------|------|--------------|
| score                            | gap  | ratio        |
| unimodal noise, five draws       | 0.20 | 2.21 to 2.30 |
| a weak locus with no event       | 0.45 | 2.17         |
| a real duplication at 11%        | 1.02 | 4.03         |
| an attenuated one-copy gain      | 0.70 | 4.03         |
| a clean one-copy gain, 5% to 80% | 0.88 | 5.78 to 6.63 |

Hence `min_ratio = 3`, with a wide margin on both sides. The gap check
alone is not enough: the weak locus above cleared it and was still
noise.

**`min_ratio` is not the general discriminant, despite the above.** On
real panels it holds with margin for a score pooled over many probes –
across 31 pooled loci the ratio spanned 1.95 to 2.36, none separating –
and fails badly for a single-probe score, where 33% of 228 targets
cleared it. What stops those is `min_frac`, and on a single-probe locus
a resolution gate cannot help: a dropout tail is genuinely, cleanly
separated. See the next section.

## Dropout is not a copy-number state

A sample with no coverage at the locus still has a score – a large
negative one – and 2-means will happily cut those off as the low
component, leaving the entire rest of the cohort as the "high" one.
Measured on a real amplicon cluster of 127 samples of which 3 had zero
reads at the probe: prevalence 0.976, gap 4.14, ratio 18.07, and both
original gates cleared by a wide margin. `min_frac` did not stop it
either, because 3/127 is 2.4%.

Two things prevent it. **Filter the input** to samples that could
actually be measured at the locus – callers inside this package pass
only samples with coverage on enough probes – and **bound the gap from
above**: one extra copy is about 0.9 and even six copies is 2.6, so a
gap of 4 or 8 is not a copy number difference at all. On the same panel
the seven genuine splits ran 0.94 to 1.18 while the dropout ones ran
3.69, 4.14 and 8.27, which is what `max_gap_mult` is set to separate.

## What it cannot tell you

Which component is one copy. Coverage fixes the *distance* between the
two states, not their absolute level, so a cohort that is 80% duplicated
and one that is 20% deleted produce the same picture. Everything here
assumes the lower component is the unduplicated state, which is the
right assumption for a duplication screen and the wrong one if the locus
is deleted in a minority. Read `locus_mixture()` as "these samples
differ by about one copy, and this many are in the upper group".

## Examples

``` r
set.seed(1)
v <- stats::setNames(c(stats::rnorm(800, 0, 0.15), stats::rnorm(200, 0.9, 0.15)),
                     sprintf("s%04d", 1:1000))
m <- locus_mixture(v)
round(m$prevalence, 2)
#> [1] 0.2
```
