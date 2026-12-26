# Overlapping dipeptides and tripeptides

| | |
|---|---|
| Corrected | 2026-12-27 |
| Affected versions | 1.0.0a0 – 2.2.0 (every release until the correction) |
| Affected descriptors | the 20 dipeptides (`AA`, `RR`, ...) and the 400 tripeptides that can overlap with themselves (`AAA`, `ACA`, ...) |
| Affected proteins | those with a repeat such as `AAA` or `ACACA` |
| Not affected | all other dipeptides and tripeptides |

The dipeptides are default descriptors. **`GetALL()` and `GetDPComp()` return
different values than before for most proteins.** `GetTPComp()` and
`CalculateAADipeptideComposition()` are affected as well.

## What was wrong

A protein with N residues has N - 1 pairs of neighbours, and the dipeptide
composition is the percentage of each pair. propy divided by N - 1, but counted
the pairs with `str.count`, which skips occurrences that overlap with the previous
one. The tripeptides were counted with `re.findall`, which does the same.

| Protein | Descriptor | Before | Now |
|---|---|---|---|
| `AAAA` | `AA` | **66.67** | **100.0** |
| `AAAAA` | `AAA` | **1** | **3** |
| `ACACA` | `ACA` | **1** | **2** |

All pairs together now add up to 100 %, apart from rounding. This is also how the R
package [protr](https://github.com/nanxstats/protr) defines the descriptor.

## How large is the effect

The table shows 500 reviewed human UniProt sequences with 101 to 799 residues:

| Descriptors | Proteins with a changed value | Changed values per protein |
|---|---|---|
| dipeptides (400) | 87 % | 2.2 |
| tripeptides (8000) | 46 % | 0.9 |

If a dipeptide value changes, the old one was 25 % too low in the median, and up to
52 % for proteins with long repeats.

## What to do

* Do not mix descriptors from before and after the correction. A model that was
  trained on the old values needs the old version of propy, or has to be trained
  again.
* Old values cannot be converted, because they do not tell how many occurrences
  were skipped. Compute them again from the sequences.
