# From a FASTA file to a table

This example calculates the descriptors of all proteins in a FASTA file and
stores them in a table with one row per protein and one column per descriptor.
Besides propy, it needs [Biopython](https://biopython.org/) to read the file and
[pandas](https://pandas.pydata.org/) for the table:

```bash
pip install propy3 biopython pandas
```

The input, `proteins.fasta`:

```text
>insulin_A
GIVEQCCTSICSLYQLENYCN
>insulin_B
FVNQHLCGSHLVEALYLVCGERGFFYTPKT
>glucagon
HSQGTFTSDYSKYLDSRRAQDFVQWLMNT
>with_unknown_residue
HSQGTFTSDYSKYLDSRRAXDFVQWLMNT
```

The script:

```python
import pandas as pd
from Bio import SeqIO

from propy.PyPro import GetProDes

rows = {}
for record in SeqIO.parse("proteins.fasta", "fasta"):
    protein = str(record.seq)
    try:
        rows[record.id] = GetProDes(protein).GetALL()
    except ValueError as error:
        print(f"Skipped {record.id}: {error}")

table = pd.DataFrame.from_dict(rows, orient="index")
table.to_csv("descriptors.csv", index_label="protein")

print(table.shape)
print(table[["A", "C", "_ChargeC1", "PAAC1"]])
```

The output, without the warning that propy issues for the unknown letter:

```text
Skipped with_unknown_residue: The protein sequence contains 'X' at position 20, which is not one of the 20 standard amino acids ARNDCEQGHILKMFPSTWYV.
(3, 1547)
               A       C  _ChargeC1  PAAC1
insulin_A  0.000  19.048      0.000  0.000
insulin_B  3.333   6.667      0.067  1.770
glucagon   3.448   0.000      0.103  1.632
```

## Adjusting the example

* `GetALL()` calculates 1547 descriptors. If you only need some of them, call for
  example `GetAAComp()` or `GetCTD()` instead. These two only warn about unknown
  letters, so the protein with the `X` would be part of the table.
* Proteins that propy cannot handle are skipped with the reason, for example
  because of an unknown letter or because they are too short. See the
  [user guide](UserGuide.rst) for the details.
* The names in the FASTA file have to be unique. Otherwise, a later protein
  replaces an earlier one with the same name.
