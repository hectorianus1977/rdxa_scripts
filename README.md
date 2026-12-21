# rdxa_scripts

Analysis scripts, input data and output tables for the study of partial *rdxA* sequences from 16 *Helicobacter pylori* isolates from Guerrero, Mexico (isolates 10302--10317), compared with reference sequences retrieved from KEGG.

Associated manuscript: *[title, Microorganisms, DOI once available]*.
Archived version of this repository: *[Zenodo DOI]*.

## Contents

| File | Purpose |
|---|---|
| `ventana_guerrero_v2.py` | Complements the raw reverse reads, aligns them (Smith-Waterman, +2/-3/-4) to the hpl_HPB8_592 CDS and extracts the analysis window (codons 45--146, 306 nt) |
| `analisis_escenarios_v2.py` | Population genetic statistics (pi, Dxy, Da, Hudson Fst, dS, dN, omega), bootstrap and permutation tests for one scenario |
| `correr_escenarios_rdxA_v2.py` | Runs the window extraction and scenarios A, B and C, merges the tables and writes the appendix table |
| `data/HPL.fasta` | CDS of hpl_HPB8_592 (numbering template and reference) |
| `data/REFS_9.fasta` | KEGG reference CDSs: hpb, hpd, hpv, hhm, hsh, hail, hga, hgs (hpl is read from `HPL.fasta`) |
| `data/guerrero_16_crudo.fasta` | Raw reverse reads of the 16 Guerrero isolates |
| `results/` | Output of the full run: tables A, B, C, merged table, window FASTA, run log |

Scenarios: A (primary) four H. pylori references (hpb, hpd, hpl, hpv) and 13 quality-filtered isolates (10303, 10311 and 10317 excluded); B, same references and all 16 isolates; C, nine references (including non-pylori Helicobacter species) and all 16 isolates.

## Requirements

- Python 3.12, NumPy 1.26.4, pandas 2.2.3, SciPy 1.13.1, Matplotlib 3.10.3
- MAFFT 7.505 and IQ-TREE 2.0.7 for the alignment and tree steps below

```bash
pip install numpy==1.26.4 pandas==2.2.3 scipy==1.13.1 matplotlib==3.10.3
```

## Order of execution

### Step 1. Window extraction and scenarios A, B and C (one command)

```bash
python correr_escenarios_rdxA_v2.py data/REFS_9.fasta data/HPL.fasta data/guerrero_16_crudo.fasta --outdir results
```

This calls `ventana_guerrero_v2.py` (orientation, mapping, window) and then `analisis_escenarios_v2.py` for A, B and C (1000 bootstrap replicates, 5000 permutations, seed 1). Output in `results/`: `tabla_A.csv`, `tabla_B.csv`, `tabla_C.csv`, `matriz_pdist_*.csv`, `tabla_escenarios_final.csv` (merged table), `tabla_S1.tex` (appendix table), `guerrero_ventana.fasta` and `registro_escenarios.txt` (commands, versions, observed vs reported Fst, bootstrap replicates with undefined values).

Expected key values (scenario A / B / C): Hudson Fst 0.0732 / 0.0518 / 0.2846; permutation P 0.0882 / 0.1590 / 0.0006; 12 of 1000 bootstrap replicates undefined for dS and omega of the reference group in scenario C only.

### Step 2. Steps not included in this release yet

Figure 1, amino-acid variant map, recombination tests, maximum-likelihood tree and haplotype network use the 79 codons (237 nt) complete in all 17 sequences of scenario A. Tree:

```bash
iqtree2 -s window79_17seq.fasta -m MFP -B 10000 -bnni --prefix results/rdxA_tree
```

## Reproducibility

- Random seed 1 for all bootstrap and permutation procedures.
- Reference sequences were retrieved from KEGG (hpb HELPY_0940, hpd KHP_0892, hpl HPB8_592, hpv HPV225_0981, hhm BN341_18630, hsh NHP194022_05750, hail ASB7_09580, hga NHP190012_10650, hgs NHP190003_05130); no NCBI accession numbers are available for them.
- Running Step 1 with the files in `data/` reproduces the tables reported in the manuscript.

## License

*[Choose and add a LICENSE file, e.g. MIT for code and CC BY 4.0 for data]*
