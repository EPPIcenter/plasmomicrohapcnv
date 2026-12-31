# Does a deletion candidate survive tightening the sample gate?

Sweeps `max_sample_dropout` and reports the candidate's zero rate beside
the control floor at each value. This is the most useful discriminator
found between a real deletion and accumulated dropout, and it works
without any truth set.

## Usage

``` r
dropout_sensitivity(
  cov,
  probes,
  control_probes,
  norm_targets,
  gates = c(0.5, 0.2, 0.1, 0.05, 0.02, 0.01),
  ...
)
```

## Arguments

- cov:

  Sample x target count matrix.

- probes:

  Targets at the candidate locus.

- control_probes:

  Named list of probe sets at loci believed present.

- norm_targets:

  Targets used for the size factor.

- gates:

  Values of `max_sample_dropout` to try, loosest first.

- ...:

  Passed to
  [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md).

## Value

A tibble, one row per gate.

## Details

The logic is that dropout and deletion should respond differently to
excluding poor-quality samples. A real deletion is a property of the
parasite and is spread across sample quality roughly evenly, so
tightening the gate removes candidates in proportion to the samples it
removes. Dropout is a property of the specimen and is concentrated in
the samples the gate removes first, so its apparent rate collapses much
faster than the sample count does.

On development data a locus of real clinical interest looked like a
finding at a loose gate – five times the control floor. Tightening the
gate from 0.10 to 0.01 discarded 4% of samples and 95% of its apparent
deletions, while the control floor barely moved. That is the signature
of artefact. A locus whose rate holds steady as the gate tightens, while
the control floor stays flat beneath it, is the signature to look for
instead.

## Examples

``` r
if (FALSE) { # \dontrun{
dropout_sensitivity(cov, candidate_probes,
                    list(ctrlA = a, ctrlB = b), norm_targets)
} # }
```
