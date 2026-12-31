# plasmomicrohapcnv: Copy Number Variation from Microhaplotype Panel Coverage

Calls gene-level copy number from targeted amplicon or molecular
inversion probe (microhaplotype) panel coverage, for panels where a
locus is tiled by several probes. Coverage is rebuilt from an allele
table, normalised with median-of-ratios size factors, per-target
centering within sequencing batch, latent-factor removal and a
negative-binomial dispersion model, then compared against a
depth-stratified null so that each sample is judged against samples of
its own depth. Duplication calls are made in units of null standard
deviations, with an explicit callability criterion so a locus the assay
cannot resolve is reported as such rather than called either way.
Batches can be inferred from the coverage profiles when they are not
recorded. Column defaults follow the Portable Microhaplotype Object
(PMO) convention (<https://plasmogenepi.github.io/PMO_Docs/>).

## See also

Useful links:

- <https://github.com/EPPIcenter/plasmomicrohapcnv>

- <https://eppicenter.github.io/plasmomicrohapcnv/>

- Report bugs at
  <https://github.com/EPPIcenter/plasmomicrohapcnv/issues>

## Author

**Maintainer**: Nicholas Hathaway <nickjhathaway@gmail.com>
([ORCID](https://orcid.org/0000-0001-9639-2894))

Authors:

- Nicholas Hathaway <nickjhathaway@gmail.com>
  ([ORCID](https://orcid.org/0000-0001-9639-2894))
