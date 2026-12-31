# Infer sequencing batches from coverage profiles

For datasets where the processing batch is not recorded. Samples are
clustered by k-means on the leading principal components of the log2
ratio matrix restricted to `feature_targets`.

## Usage

``` r
infer_batches(
  R_raw,
  feature_targets,
  n_pc = 20,
  min_n = 50,
  k_max = 20,
  stable_frac = 0.25,
  seed = 1
)
```

## Arguments

- R_raw:

  Globally centred log2 ratio matrix.

- feature_targets:

  Targets used as clustering features.

- n_pc:

  Principal components retained.

- min_n:

  Minimum samples per cluster.

- k_max:

  Largest number of clusters considered.

- stable_frac:

  Fraction of the least-dispersed probes to cluster on. `NULL` or 1 uses
  all of them.

- seed:

  Random seed for k-means.

## Value

A named character vector of cluster labels.

## Details

Two details matter. **The feature set is the safeguard**: because
`feature_targets` excludes every locus under test, a duplication cannot
influence cluster membership — a cluster defined *by* the duplication
would carry a high internal prevalence and within-cluster centering
would then subtract the very signal being measured. Verify with
[`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md).
**`stable_frac` matters more than it looks**: per-probe dispersion spans
a 20-fold range on real panels, and the noisiest probes dominate the
principal components without carrying batch information.

`k` is the largest value for which at least 80% of clusters clear
`min_n`. The whole range is scanned rather than stopping at the first
failure, because k-means minimum cluster size is not monotone in `k`.

This is not guaranteed to work. Compare the null width with no batch
term against the inferred one; if they match, the clustering has not
found batch.
