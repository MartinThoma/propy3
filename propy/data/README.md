## Sources

* `Mutability.json`: [genome.jp](https://www.genome.jp/entry/aaindex:DAYM780201)
* `hydrophobicity.json`, `hydrophilicity.json`, `residuemass.json`, `pK1.json`,
  `pK2.json`, `pI.json`: the table in the
  [readme of the PseAAC server](http://www.csbio.sjtu.edu.cn/bioinf/PseAAC/PseAAReadme.htm)
  by Shen and Chou, which cites the CRC Handbook of Chemistry and Physics (66th
  ed., 1985) and Dawson et al., Data for Biochemical Research (3rd ed., 1986).
  All values are taken from there, with one exception: asparagine in `pK1.json`,
  `pK2.json` and `pI.json`, see below.

### Asparagine in `pK1.json`, `pK2.json` and `pI.json`

The PseAAC table lists the values of arginine (`R`) for asparagine (`N`) in
these three columns, which is impossible for `pI`: asparagine has no ionisable
side chain, so its isoelectric point cannot be 10.76. propy inherited the error
and corrected it in response to
[issue #37](https://github.com/MartinThoma/propy3/issues/37); see
[Data corrections](https://propy3.readthedocs.io/en/latest/DataCorrections.html)
for the effect this has on descriptors.

propy uses 2.02, 8.80 and 5.41. These are the values of the AAindex entries
below, and they are consistent with each other, because the isoelectric point
of a residue without an ionisable side chain is the mean of `pK1` and `pK2`:
(2.02 + 8.80) / 2 = 5.41.

| Source | `pK1` | `pK2` | `pI` |
|---|---|---|---|
| **propy** | **2.02** | **8.80** | **5.41** |
| AAindex [FASG760105](https://www.genome.jp/entry/aaindex:FASG760105), [FASG760104](https://www.genome.jp/entry/aaindex:FASG760104), [ZIMJ680104](https://www.genome.jp/entry/aaindex:ZIMJ680104) | 2.02 | 8.80 | 5.41 |
| AAindex [JOND750102](https://www.genome.jp/entry/aaindex:JOND750102) (`pK1` only) | 2.02 | | |
| [PubChem CID 6267](https://pubchem.ncbi.nlm.nih.gov/compound/6267), from the Hazardous Substances Data Bank | 2.02 | 8.80 | |
| [IUPAC digitized pKa dataset](https://github.com/IUPAC/Dissociation-Constants), entry `perrin3084` (25 °C) | 1.98 | 8.84 | |
| [Table 1 of Nagarajan et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9523718/table/tbl1) | 2.02 | 8.80 | 5.41 |
| [Vanderbilt amino acid table](https://www.vanderbilt.edu/AnS/Chemistry/Rizzo/stuff/AA/AminoAcids.html) | 2.14 | 8.72 | 5.43 |
| [Wikipedia: Proteinogenic amino acid](https://en.wikipedia.org/wiki/Proteinogenic_amino_acid) | 2.14 | 8.72 | 5.41 |

The sources differ by up to about 0.12, because they were measured under
different conditions, so the exact choice matters less than the magnitude: every
independent source puts the isoelectric point of asparagine near 5.4 and none
near 10.76. The AAindex values were chosen because the other 19 residues in
these files come from the same era of reference tables, and because they keep
`pI` equal to the mean of `pK1` and `pK2`.

The same erroneous values are also published by other projects that copied the
PseAAC table, among them
[PyBioMed](https://github.com/gadsbyfly/PyBioMed/blob/master/PyBioMed/PyProtein/PseudoAAC.py)
(`_pK1`, `_pK2` and `_pI`) and
[graphein](https://github.com/a-r-j/graphein/blob/master/graphein/protein/resi_atoms.py)
(`ISOELECTRIC_POINTS`).
