# Data corrections

propy ships tables of amino acid properties that were transcribed from the
literature, and formulas that turn them into descriptors. When one of them turns
out to be wrong, the descriptors change, and results computed with an older version of propy
cannot be reproduced with a newer one.

Every correction of a value or formula is listed here, newest first, so that you
can tell whether your own results are affected.

| Date | Value | Wrong | Correct | Affected versions | Details |
|---|---|---|---|---|---|
| 2026-12-27 | Quasi-sequence-order, descriptor 1 to 20 | rounded to 6 decimals, 0 for the Grantham distances | 6 significant digits | 1.0.0a0 – 2.2.0 | [Quasi-sequence-order, composition part](data-corrections/quasi-sequence-order.md) |
| 2026-12-27 | Dipeptides and tripeptides that overlap with themselves | `AA` counted once in `AAA` | `AA` counted twice in `AAA` | 1.0.0a0 – 2.2.0 | [Overlapping dipeptides and tripeptides](data-corrections/overlapping-peptides.md) |
| 2026-12-26 | CTD distribution, 25 % position | last amino acid of the class if there are 2 or 3 | first amino acid of the class | 1.0.0a0 – 2.1.0 | [CTD distribution, 25 % position](data-corrections/ctd-distribution.md) |
| 2026-12-26 | Normalized Moreau-Broto, lag 2 to 30 | `P[j] * P[j + 1]` | `P[j] * P[j + lag]` | 1.0.0a0 – 2.0.1 | [Moreau-Broto and Geary autocorrelation](data-corrections/autocorrelation.md) |
| 2026-12-26 | Geary, all lags | too low by `(N - 1) / N` | sample variance as denominator | 1.0.0a0 – 2.0.1 | [Moreau-Broto and Geary autocorrelation](data-corrections/autocorrelation.md) |
| 2026-12-26 | `pK1["N"]` | 2.18 | 2.02 | 1.0.0a0 – 2.0.1 | [Asparagine in pK1, pK2 and pI](data-corrections/asparagine.md) |
| 2026-12-26 | `pK2["N"]` | 9.09 | 8.80 | 1.0.0a0 – 2.0.1 | [Asparagine in pK1, pK2 and pI](data-corrections/asparagine.md) |
| 2026-12-26 | `pI["N"]` | 10.76 | 5.41 | 1.0.0a0 – 2.0.1 | [Asparagine in pK1, pK2 and pI](data-corrections/asparagine.md) |

The date is when the correction was made, not when the error was introduced. The
affected versions are the released versions that contain the error; the
correction ships in the next release after that range.

```{toctree}
:hidden:

data-corrections/quasi-sequence-order
data-corrections/overlapping-peptides
data-corrections/ctd-distribution
data-corrections/autocorrelation
data-corrections/asparagine
```

## How we handle data errors

For maintainers and contributors, a data error is handled like this:

1. **Find the source.** A value is only wrong relative to the table it was taken
   from. Check whether propy transcribed it incorrectly or inherited it, and say
   which in the issue, because the two have different consequences: an inherited
   error means other projects are affected too.
2. **Corroborate the replacement with more than one independent source** and
   record them in `propy/data/README.md`, with the reason for the value that was
   chosen. Sources disagree in the last digit; what matters is that they agree
   on the magnitude.
3. **Add a test that encodes the chemistry, not the constant.** A test that
   asserts `_pI["N"] == 5.41` only restates the data. A test that asserts that
   the isoelectric point of a residue without an ionisable side chain is the
   mean of `pK1` and `pK2` would have caught this error before it was reported,
   and will catch the next one. See `tests/test_pseudo.py`.
4. **Describe the effect, do not just state the fix.** Users need to know
   whether to recompute. Measure the change on real sequences and write it up on
   a detail page.
5. **Tell the upstream project and the projects downstream of it.** A value
   propy inherited is usually published by other projects as well; a fix here
   does not help their users.
6. **Release it as a patch version with a `BUG:` changelog entry** that names
   the issue, and add a row to the table above, so that a reader who finds
   unreproducible numbers can see why.
