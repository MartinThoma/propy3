## Unreleased

Changed results of default descriptors:

* BUG: The dipeptide and tripeptide descriptors did not count occurrences that
  overlap, for example the second `AA` in `AAA`. This affects `GetDPComp()`,
  `GetTPComp()` and `GetALL()` for most proteins.
* BUG: The first 20 quasi-sequence-order descriptors were rounded to 6 decimals, so
  that `QSOgrant1` to `QSOgrant20` were 0. They now have 6 significant digits. This
  affects `GetQSO()`, `GetQSOp()` and `GetALL()`.

See [Data corrections](https://propy3.readthedocs.io/en/latest/DataCorrections.html)
for the effect on your results.

Other changes:

* ENH: propy ships its type annotations (`py.typed`), so that type checkers such as mypy
  check code that uses it. All functions are annotated.
* BUG: `GetProteinSequenceFromTxt` numbered the downloaded sequences by the line in
  the file, so that empty lines were counted as well.
* TST: Compare the descriptors with those of the R package protr and add tests for
  weaknesses that mutation testing found.

## 2.2.0

Changed results of default descriptors:

* BUG: The CTD distribution descriptors for 25 % (`...025`) used the last instead of
  the first amino acid of a class with 2 or 3 amino acids. This affects `GetCTD()`
  and `GetALL()`, mostly for proteins with less than 100 residues. See
  [Data corrections](https://propy3.readthedocs.io/en/latest/DataCorrections.html)
  for the effect on your results.

Changed errors and warnings, which can affect code that handles them:

* ENH: Report letters that are not one of the 20 standard amino acids, for example
  `X`, `U`, `*` or lowercase letters, with their position. Descriptors that
  failed with a `KeyError` now raise a `ValueError`. The composition and CTD
  descriptors still accept such letters, but issue a `UserWarning`.
* BUG: The Moran and Geary descriptors of a protein whose residues all have the
  same property value, for example a repeated amino acid, are not defined. Some of
  them were still calculated from rounding errors. They now always raise a
  `ValueError`.
* ROB: Explain why a protein sequence is too short for a descriptor with a
  `ValueError` instead of a `ZeroDivisionError`. For `GetPAAC()`, `GetAPAAC()` and
  `GetALL()`, this is the case if `lamda` (default: 10) is not smaller than the
  number of residues.
* ROB: `GetProDes("")` and `GetProDes()` raise a `ValueError`. Use
  `propy.AAIndex.GetAAIndex1` to look up a property without a protein.
  `ProteinCheck("")` returns 0.

Other changes:

* PI: Compute the pseudo amino acid composition descriptors much faster. The
  property tables are no longer normalized again for every pair of residues. The
  results do not change. `GetALL()` is about 40 times as fast.
* BUG: `median()` of an AAindex entry ignored values that are 0.
* DOC: State the license (GPL-2.0-only) in the README. Remove the sentence that
  commercial users must contact the author, because it contradicted the license.
* DOC: Add an example that turns a FASTA file into a table of descriptors.

## 2.1.0

Changed results of default descriptors:

* BUG: The normalized Moreau-Broto descriptors for lag 2 to 30 used the direct
  neighbour of each residue instead of the residue at the distance of the lag.
  This changes 232 of the 240 values of `GetMoreauBrotoAuto()` considerably.
* BUG: The Geary descriptors were too low by the factor (N - 1) / N for a protein
  with N residues.

Both affect `GetALL()`. Do not mix descriptors from before and after this release.
See [Data corrections](https://propy3.readthedocs.io/en/latest/DataCorrections.html)
for details.

Other changes:

* BUG: Fix the pK1, pK2 and pI values of asparagine, which were those of
  arginine (#37). The values came from the PseAAC server, which has the same
  error; `PyBioMed` and `graphein` publish it as well. The default descriptors
  are not affected, but pseudo amino acid compositions computed with `_pK1`,
  `_pK2` or `_pI` as `AAP` change and no longer match the PseAAC server. See
  [Data corrections](https://propy3.readthedocs.io/en/latest/DataCorrections.html)
  for the measured effect and how to check whether your results are affected.
* BUG: Descriptors for user-defined properties (`GetPAACp`, `GetSOCNp`, `GetQSOp`,
  `GetMoreauBrotoAutop`, `GetMoranAutop`, `GetGearyAutop` and the functions they
  use) raise a `ValueError` that explains what is missing if no property is
  given, instead of a `KeyError`, `ZeroDivisionError` or `UnboundLocalError`
  (#29).
* BUG: `GetAAIndex23` raises a `ValueError` for an aaindex1 entry instead of an
  `AssertionError` without a message.
* DOC: Fix the examples in the docstrings (#2, #3, #4, #29). They now run as
  part of the test suite.
* DOC: Add `CITATION.cff`, so that a specific version of propy3 can be cited.
* MAINT: Documentation pages can be written in Markdown (`myst-parser`).

## 2.0.1

* MAINT: Publish releases to PyPI from GitHub Actions via Trusted Publishing.

## 2.0.0

Breaking changes:

* Python 3.10 or newer is required (Python 3.6 - 3.9 are no longer supported).
* `AAIndex.init()` / `AAIndex.get()` without a path now read the aaindex files
  bundled with propy instead of trying to download them via FTP.

Other changes:

* BUG: propy no longer depends on `pkg_resources`, which is missing on Python 3.12+
  environments without setuptools and removed from recent setuptools releases.
  Package data is now loaded with `importlib.resources`.
* MAINT: Downloads from UniProt and AAindex now use HTTPS.
* MAINT: Support Python 3.10 - 3.14.
* MAINT: Move packaging metadata to `pyproject.toml`; use uv, ruff and mypy
  for development; replace Travis CI with GitHub Actions.

## 1.1.1

* BUG: Fix Grantham data (#22)
* DOC: Installation instructions for conda

## 1.1.0

* Feature: PyPro.GetALL now has parameters
* BUG: GetAPseudoAAC2 used PAAC and now uses APAAC

## 1.0.2

* BUG: The CTD._Polarity and CTD._NormalizedVDWV values were wrong (see [change](https://github.com/MartinThoma/propy3/commit/6788e96c4aed77dad52d7dafce447c522d15b012)). Kudos to [Caio Fontes](https://github.com/Caiofcas) for reporting the issue, [Qiaole He](https://github.com/KimHe) for providing a fix, and [Jonathan Chen](https://github.com/jowch) for confirming + adding a PR to fix it.

## 1.0.1

* BUG: Fix Mutability.json (K was -56, but needs to be 56)
