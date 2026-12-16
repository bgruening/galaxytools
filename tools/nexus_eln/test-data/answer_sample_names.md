Hand-written answer: a sample name from a folder or file name (raw_file.txt) is kept; a one-element
formula taken from a label ("O" of "O-hBN") is dropped.

```yaml
experiment_technique: STS
definition: NXsts
Sample:
  name: PTCDA
  Sample_component:
    chemical_formula: O
```

```yaml
evidence:
  Sample.name:
    file: 3_raw_file.txt
    quote: "Raw file: Set1/Raw/AALS-PTCDA-001.dat"
  Sample.Sample_component.chemical_formula:
    file: 4_notes.txt
    quote: "Spectra of DBDBT on partial O-hBN, taken at 5 K."
```
