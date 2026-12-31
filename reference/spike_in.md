# In-silico spike-in

Poisson-resamples a locus's counts at `cn` copies in a sample of
reference samples. Pushing the result back through the identical
pipeline measures sensitivity, the attenuation of the recovered ratio,
and a matched false-positive operating point, without needing any
external truth.

## Usage

``` r
spike_in(cov_mat, probes, ref_samples, cn = 2, n_spike = 250, seed = 1)
```

## Arguments

- cov_mat:

  Count matrix.

- probes:

  Probes belonging to the locus.

- ref_samples:

  Reference sample names.

- cn:

  Copy number to simulate.

- n_spike:

  Number of samples to spike.

- seed:

  Random seed.

## Value

A list with the modified count matrix and the spiked sample names. The
caller re-runs normalisation with the spiked samples excluded from the
reference set.
