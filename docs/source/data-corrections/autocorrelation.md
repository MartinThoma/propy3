# Moreau-Broto and Geary autocorrelation

| | |
|---|---|
| Corrected | 2026-12-26 |
| Affected versions | 1.0.0a0 – 2.0.1 (every release until the correction) |
| Affected descriptors | `MoreauBrotoAuto...2` to `MoreauBrotoAuto...30`, all `GearyAuto...` |
| Not affected | `MoreauBrotoAuto...1`, all `MoranAuto...` |

These are default descriptors. **`GetALL()`, `GetMoreauBrotoAuto()` and
`GetGearyAuto()` return different values than before.**

Unlike the asparagine correction, this one concerns the formulas and not a table
of values. Both errors were already in the original propy code. `PyBioMed`
contains the same two lines.

## What was wrong

**Normalized Moreau-Broto.** The descriptor for lag `d` is the mean product of the
property values of residues that are `d` positions apart:

```text
ATS(d) = sum(P[j] * P[j + d] for j in 1..N-d) / (N - d)
```

propy multiplied each residue with its direct neighbour, `P[j] * P[j + 1]`, for
every lag. Only lag 1 was correct. The values for lag 2 to 30 were all nearly the
same as the value for lag 1, so 232 of the 240 default descriptors did not contain
the information that their name promises.

**Geary.** The denominator is the sample variance of the property values,
`sum((P[j] - mean) ** 2) / (N - 1)`. propy multiplied it by another `N / (N - 1)`,
so all values were too low by the factor `(N - 1) / N`.

The corrected results agree with those that the R package
[protr](https://cran.r-project.org/web/packages/protr/vignettes/protr.html)
documents for UniProt P00750. The definitions are given there as well, and
[iFeature](https://github.com/Superzchen/iFeature) uses the same ones.

## How large is the effect

**Moreau-Broto: large.** For 799 reviewed human and *E. coli* UniProt sequences of
100 to 800 residues and the eight default properties, old and new values for lag 2
to 30 compare as follows:

| Measure | Value |
|---|---|
| Pearson *r*, old vs. new | 0.47 on average (0.12 to 0.70) |
| Mean change | 0.8 standard deviations of the descriptor |
| Different sign | 34 % of the values |

**Geary: small.** The values increase by 1 % for a protein of 100 residues and by
0.1 % for one of 800 residues.

## What to do

* **Do not mix** descriptors from before and after the correction. A model that was
  trained on the old values needs the old version of propy, or has to be trained
  again.
* **Geary** values can be converted: multiply the old value by `N / (N - 1)`, where
  `N` is the length of the sequence.
* **Moreau-Broto** values for lag 2 to 30 have to be computed again from the
  sequence.
* **If you published results** that use these descriptors, name the propy version
  and compute them again. Interpretations of individual Moreau-Broto lags are not
  valid. The performance of a model was measured correctly for the features it was
  given, but these were not the features that were described.
