# Asparagine in pK1, pK2 and pI

| | |
|---|---|
| Corrected | 2026-12-26 |
| Reported in | [issue #37](https://github.com/MartinThoma/propy3/issues/37) |
| Affected versions | 1.0.0a0 – 2.0.1 (every release until the correction) |
| Affected files | `pK1.json`, `pK2.json`, `pI.json` |

Up to and including propy3 2.0.1, asparagine (`N`) had the values of arginine
(`R`) in all three files:

| Table | Wrong | Correct | Arginine, for comparison |
|---|---|---|---|
| `pK1` | 2.18 | 2.02 | 2.18 |
| `pK2` | 9.09 | 8.80 | 9.09 |
| `pI` | 10.76 | 5.41 | 10.76 |

Asparagine has no ionisable side chain, so an isoelectric point of 10.76 cannot
be right. The error comes from the table in the readme of the
[PseAAC server](http://www.csbio.sjtu.edu.cn/bioinf/PseAAC/PseAAReadme.htm),
from which all six property tables were taken; propy copied it unchanged. See
`propy/data/README.md` for the sources of the corrected values, which agree
across AAindex, PubChem, the IUPAC digitized pKa dataset and several textbook
tables.

The same values are published by other projects that copied the same table,
notably `PyBioMed` (`_pK1`, `_pK2`, `_pI`) and `graphein`
(`ISOELECTRIC_POINTS`), so a pipeline that uses one of those is affected in the
same way.

## What is affected

Nothing that propy computes by default. The three tables are not used by any
default descriptor: `propy.PseudoAAC.GetPseudoAAC` and
`propy.PyPro.GetProDes.GetPAAC` use hydrophobicity, hydrophilicity and
side-chain mass, and `GetALL()` never touches `pK1`, `pK2` or `pI`.

You are affected if you passed one of the tables explicitly, for example

```python
from propy.PseudoAAC import GetPseudoAAC, _pI, _pK1, _pK2

GetPseudoAAC(sequence, lamda=10, weight=0.05, AAP=[_pK1, _pK2, _pI])
```

or through `propy.PyPro.GetProDes.GetPAACp`, or if you used the six properties
of the PseAAC server, which many published pipelines do.

## How large is the effect

Two things change, and the second is the larger one.

**As a PseAAC property.** The properties are centred and standardized over all
20 residues before use, so correcting one residue shifts every residue a little.
Type I PseAAC was computed with `lamda=10` and `weight=0.05` for 400 reviewed
human and 400 reviewed *E. coli* UniProt sequences of 100 to 800 residues,
before and after the correction:

| Properties passed | median change, lambda features | Pearson *r*, old vs. new |
|---|---|---|
| `pI` alone | 5 to 6 % (p95: 15 %) | 0.88 |
| `pK1` alone | 1.2 % | 0.99 |
| `pK2` alone | 1.1 % | 0.99 |
| `pK1, pK2, pI` | 2.3 % | 0.95 |
| all six properties | 1.0 % | 0.98 |

The 20 composition components change by about 1 to 5 % in the same way, because
they are divided by the same normalization term. Changes of this size will
usually not reverse the conclusion of a classifier, but they do mean that
feature values, trained model weights and feature-importance rankings from
before the correction are not reproducible.

**As a per-residue feature.** If `pI` is used directly as a property of each
residue, rather than through a squared difference, the error is qualitative
rather than small: with 10.76, asparagine was the *most* basic of the 20
residues, tied with arginine; with 5.41 it ranks 17th, slightly below neutral.
Its standardized value moves from +2.26 to -0.38. Any model that read asparagine
as a strongly basic residue was using a chemically wrong input, although whether
that mattered depends on the model.

## How to check your own results

Recompute your features with the old values restored and compare. If the
difference is below the noise of your cross-validation, you can report it as
such instead of recomputing everything:

```python
from propy.PseudoAAC import GetPseudoAAC, _pI, _pK1, _pK2

old = [{**t, "N": v} for t, v in zip((_pK1, _pK2, _pI), (2.18, 9.09, 10.76))]
before = GetPseudoAAC(sequence, lamda=10, weight=0.05, AAP=old)
after = GetPseudoAAC(sequence, lamda=10, weight=0.05, AAP=[_pK1, _pK2, _pI])
```

Sequences without asparagine are unaffected only in the sense that their own
residues are unchanged; the standardization still shifts, so compare rather than
assume.

## If you published results computed with the old values

Report the propy version you used and, if you can, the comparison above. A
difference that leaves your conclusions intact is worth a note in a correction
or an erratum only if your paper reprints the property table itself, in which
case the printed table is wrong and should be corrected. If your results depend
on the ranking of asparagine by isoelectric point, the dependency is on a wrong
value and the affected analysis needs to be rerun.
