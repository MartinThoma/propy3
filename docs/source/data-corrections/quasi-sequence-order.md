# Quasi-sequence-order, composition part

| | |
|---|---|
| Corrected | 2026-12-27 |
| Affected versions | 1.0.0a0 – 2.2.0 (every release until the correction) |
| Affected descriptors | `QSOgrant1` to `QSOgrant20`, `QSOSW1` to `QSOSW20`, and `QSO1` to `QSO20` for user-defined distances |
| Not affected | the quasi-sequence-order descriptors with a number above 20, all coupling numbers (`tau...`) |

These are default descriptors. **`GetALL()`, `GetQSO()` and `GetQSOp()` return
different values than before.**

## What was wrong

The first 20 quasi-sequence-order descriptors are the frequencies of the amino
acids, divided by a denominator that grows with the squared distances between the
residues:

```text
QSO(r) = f(r) / (1 + weight * sum(tau))
```

For the Grantham distances, the denominator is so large that the results are
between about 1e-10 and 1e-7. propy rounded them to 6 decimals, so that
**`QSOgrant1` to `QSOgrant20` were 0**. For the Schneider-Wrede distances, only two
or three digits were left. The frequencies were rounded to 3 decimals as well,
before the division.

The frequencies are not rounded any more, and the results have 6 significant digits.
For the protein P00750:

| Descriptor | Before | Now |
|---|---|---|
| `QSOgrant1` | **0.0** | **3.26518e-09** |
| `QSOSW1` | 0.000108 | 0.000108474 |

The new values agree with those of the R package
[protr](https://cran.r-project.org/web/packages/protr/vignettes/protr.html), apart
from a constant factor: protr uses the number of residues instead of their frequency.

## How large is the effect

For 500 reviewed human UniProt sequences with 101 to 799 residues, all values of
`QSOgrant1` to `QSOgrant20` were 0. In a sample of 100 of them, the old values of
`QSOSW1` to `QSOSW20` differ by 0.5 % from the new ones in the median, and by up to
24 % for rare amino acids.

## What to do

* Within one protein, these 20 descriptors are proportional to the amino acid
  composition. They add little information to `GetAAComp()`.
* Scale the descriptors before you train a model with them. Without scaling, values
  this small have no effect in many models.
* Models that ignored the constant `QSOgrant1` to `QSOgrant20` now get 20 additional
  features that vary. Train them again, or leave these descriptors out.
