# CTD distribution, 25 % position

| | |
|---|---|
| Corrected | 2026-12-26 |
| Affected versions | 1.0.0a0 – 2.1.0 (every release until the correction) |
| Affected descriptors | the 21 CTD descriptors that end with `025`, for example `_ChargeD1025` |
| Affected proteins | those with exactly 2 or 3 amino acids of a class, mostly short ones |
| Not affected | all other CTD descriptors |

These are default descriptors. **`GetALL()` and `GetCTD()` can return different
values than before**, but for most proteins with 100 or more residues they do not.

Like the autocorrelation correction, this one concerns a formula and not a table of
values. The error was already in the original propy code. `PyBioMed` contains the
same line.

## What was wrong

For each property, the 20 amino acids are divided into three classes. The charge,
for example, has the classes positive (`K`, `R`), neutral and negative (`D`, `E`).
The distribution descriptors say where in the protein the first, 25 %, 50 %, 75 %
and 100 % of the amino acids of a class are found.

With 2 or 3 amino acids in a class, 25 % are less than one amino acid. The position
of the first one has to be used then. propy used the position of the **last** one
instead, because the index became -1, which is the last element of a list in Python.

For the class of `A` in the protein `AAAC`:

| Position of | Before | Now |
|---|---|---|
| first | 25.0 | 25.0 |
| 25 % | **75.0** | **25.0** |
| 50 % | 25.0 | 25.0 |
| 75 % | 50.0 | 50.0 |
| 100 % | 75.0 | 75.0 |

The corrected rule is the one of the R package
[protr](https://github.com/nanxstats/protr/blob/master/R/desc-09-CTDD.R) and of
[iFeature](https://github.com/Superzchen/iFeature/blob/master/codes/CTDD.py).

## How large is the effect

It depends on the length of the protein. The table shows 799 reviewed human and
*E. coli* UniProt sequences, and one random fragment of each of them:

| Sequences | Proteins with a changed value | Changed values per protein (of 147) |
|---|---|---|
| fragments of 10 residues | 99 % | 8.0 |
| fragments of 15 residues | 99 % | 4.6 |
| fragments of 30 residues | 72 % | 1.2 |
| fragments of 50 residues | 35 % | 0.4 |
| fragments of 100 residues | 5 % | 0.05 |
| complete, 100 to 795 residues | 0.1 % (1 protein) | 0.001 |

If a value changes, it changes a lot: by 38 to 50 percentage points in the
median for the fragments. The charge is affected most often, because it has two
small classes.

## What to do

* **Peptides and short proteins:** do not mix descriptors from before and after the
  correction. A model that was trained on the old values needs the old version of
  propy, or has to be trained again.
* **To check your own data**, look for proteins with a `...025` value that is larger
  than the `...050` value of the same class. This is only possible because of the
  error.
* **To convert old values**, replace such a `...025` value with the `...001` value of
  the same class.
