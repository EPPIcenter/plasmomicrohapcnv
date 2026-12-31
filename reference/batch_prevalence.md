# Per-batch prevalence at a locus

Estimates the carrier rate **within each batch** and flags any batch
whose rate is high enough to have biased its own centre. This is the
failure that
[`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md)
cannot see, and the two are not interchangeable.

## Usage

``` r
batch_prevalence(
  l2r,
  batch = NULL,
  raw_l2r = NULL,
  dup_l2r = 0.9,
  max_batch_prev = 0.3,
  min_n = 30,
  eligible = NULL,
  min_probe_frac = 0.4,
  min_elevation = NA_real_
)
```

## Arguments

- l2r:

  Named numeric vector of per-sample locus scores, or a call tibble from
  `$call()` carrying `specimen_name`, `l2r` and `batch`.

- batch:

  Named vector of batch labels. Taken from `l2r` when it is a call
  tibble.

- raw_l2r:

  Optional named vector of the same scores computed **before** per-batch
  centering, used to report `low_offset`. Without it `low_offset` is
  `NA`; per-batch centering has by construction already removed the
  offset from `l2r`, so it cannot be measured there.

- dup_l2r:

  Log2 ratio a one-copy gain produces.

- max_batch_prev:

  Within-batch rate above which the batch is flagged. The default of
  0.30 sits below where measurable damage began (0.40).

- min_n:

  Batches smaller than this are reported without flags.

- eligible:

  Samples that could actually be measured at this locus. Samples with no
  coverage still carry a large negative score, and a split will read
  that tail as the one-copy component and report the rest of the cohort
  as carriers – see
  [`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md).
  Derived from `n_probes_covered` when `l2r` is a call tibble; **must**
  be supplied when it is a bare vector.

- min_probe_frac:

  Used only to derive `eligible` from a call tibble; match the parameter
  set.

- min_elevation:

  How far above the cohort's zero point the upper component must sit,
  measured on `raw_l2r`. `NA` (the default) disables the test; see the
  section above for why it is off. Ignored when `raw_l2r` is absent.

## Value

A tibble, one row per batch, flagged rows first.

## Why a cohort-level check is not enough

Centering is per batch, so the reference a sample is measured against is
its own batch's median. A batch that is majority-carrier therefore has a
median that is itself a carrier, and centering subtracts the signal from
exactly the samples that have it. The cohort rate can stay low the whole
time. Measured on a simulated cohort of 8 batches with a 5% background
and one hot batch:

|                |             |                      |          |
|----------------|-------------|----------------------|----------|
| hot batch rate | cohort rate | recall in that batch | callable |
| 0.20           | 7%          | 1.000                | 1.00     |
| 0.40           | 10%         | 0.855                | 0.97     |
| 0.60           | 12%         | 0.062                | 0.94     |
| 0.80           | 15%         | 0.000                | 1.00     |

Note the last column. Callability stays high, so the usual safety net –
a locus that cannot be resolved reporting itself as such – does not
catch this. The samples are confidently called `no_dup`. That is why it
needs its own check.

## The flag, and the two scores it needs

`FLAG_mixed` marks a batch that is internally a mixture, with more than
`max_batch_prev` in the upper component. It recovered planted rates of
0.400, 0.600 and 0.800 exactly on simulation, and on real panels – once
the input is restricted to samples that could be measured, see
[`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md)
– fired on no batch of either amplicon panel while still recovering the
genuine per-batch rates of 2-5%. One real false positive remains; see
the next section for what it is and why the obvious fix does not work.

## The absolute test that does not work here

Every gate is **relative** – gap, resolution, the component fractions –
so a subgroup that is merely *depressed* rather than absent can take the
one-copy slot and leave the ordinary majority reported as carriers. On
real data a batch with one under-amplified subgroup, carrying nothing,
reported 81%.

The obvious fix is to require the upper component to be genuinely
elevated. It needs a trustworthy zero point, and neither available score
has one:

|  |  |  |
|----|----|----|
| case | `centre_hi` centred | `centre_hi` pre-centering |
| real carriers, 30% of a batch | 0.881 | 1.008 |
| real carriers, 60% | 0.273 | 0.905 |
| real carriers, 80% | 0.092 | 0.949 |
| a depressed subgroup, simulated | 0.095 | -0.019 |
| the same, on a real panel | -0.070 | **+1.304** |

On the **centred** score the information is destroyed: per-batch
centering puts each batch's median at zero, so a majority-carrier batch
has its carriers at zero by construction and looks exactly like a
depressed subgroup. Rows 3 and 4 differ by 0.003.

On the **pre-centering** score the reference frame is corrupted instead.
The simulation says the two are 0.97 apart, and on a real panel the same
case read +1.304 – because probe-by-batch amplification bias exceeds one
copy, and that batch's whole level sat more than a copy high before any
split was taken. This is the same obstruction that removed the flag on
`low_offset`.

So `min_elevation` defaults to `NA`. It is correct in principle and
usable on a panel whose between-batch spread is small relative to a copy
– check that first with `low_offset` – but on these panels it either
disables the guard or fails to fire, depending on which score it is
given. On simulation it recovered planted rates of 0.400, 0.600 and
0.800 exactly, with no false flag on any background batch; on real
panels, once the input is restricted to samples that could be measured
(see
[`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md)),
it fired on no batch of either amplicon panel while still recovering the
genuine per-batch rates of 2-5%.

## Why there is no flag on the batch level

`low_offset` is reported and **not** thresholded. It was intended to
catch a batch in which *every* sample carries the event – one clean
component, so the mixture sees nothing, and only the absolute level
gives it away. On real panels that cannot be made to work, and the
reason is a property of the data rather than a choice of cut point:

- The probe-by-batch amplification bias this statistic is made of is
  several times one copy. Across batches at loci that are **not**
  duplicated the level ranged over 2 log2, and a fixed half-copy rule
  flagged at least one batch on **12 of 12** normalisation targets –
  loci that are one copy in every sample by construction.

- Scaling the cut to the panel's own between-batch spread helps but does
  not fix it: still 3 of those 12.

- Asking instead whether a batch is odd *at this locus specifically*,
  against its own spread across targets, has no power. One copy is 2.95
  standard deviations in those units, while 72% of clean targets already
  exceed 2 on at least one batch.

So an all-carrier batch is **not detectable** by this route on panels
with this much probe-by-batch bias. Read `low_offset` as a description,
and treat a batch whose level sits a long way from the rest as worth
looking at, not as a call.

## What a flag means, and what to do

A flag is not proof of an artefact. A batch really can carry more of the
event, because carrier status tracks geography and geography tracks the
shipment that became a plate. **Do not drop flagged batches
automatically**: a genuinely high-prevalence batch is a finding, and
removing it takes the highest-prevalence samples out of the denominator
and biases the prevalence estimate down exactly where the signal is.
Treat a flag as a statement that this batch's calls are not trustworthy
in either direction, and resolve it with known negatives (`ref_neg`)
rather than by exclusion.

A batch where every sample carries the event cannot be rescued by any
choice of null: it is indistinguishable from a batch with different
amplification efficiency. Report it as unassessable.

## See also

[`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md),
which guards the opposite failure – a cluster defined *by* the event.

## Examples

``` r
if (FALSE) { # \dontrun{
r <- cnv$call("my_gene")
cnv$batch_prevalence("my_gene")
} # }
```
