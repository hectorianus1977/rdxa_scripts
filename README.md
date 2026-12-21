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
| `figura1_distancias_sitios_v2.py` | Figure 1: pairwise p-distances and segregating sites along the window (scenario A) |
| `heatmap_variantes_rdxA.py` | Figure 2: amino-acid variant map of the 20 variable codons with average-linkage clustering |
| `extraer_ventana79_rdxA_v2.py` | Writes the alignment of the 79 codons (237 nt) complete in all 17 sequences of scenario A |
| `red_haplotipos_rdxA.py` | Figure 5: minimum spanning network of haplotypes and haplotype diversity |
| `recombinacion_rdxA_v2.py` | PHI-like, four-gamete (Rm) and maximum chi-square tests |
| `phi_rdxA.py` | Helper functions of the recombination script (reconstructed; see Step 5) |
| `figura3_recombinacion_rdxA.py` | Figure 3 from the saved recombination results |
| `figura4_arbol_rdxA.py` | Figure 4: draws the IQ-TREE consensus tree (`results/arbol/rdxA_79cod_17seq.contree`) with R90K and Q50* annotations |
| `data/HPL.fasta` | CDS of hpl_HPB8_592 (numbering template and reference) |
| `data/REFS_9.fasta` | KEGG reference CDSs: hpb, hpd, hpv, hhm, hsh, hail, hga, hgs (hpl is read from `HPL.fasta`) |
| `data/guerrero_16_crudo.fasta` | Raw reverse reads of the 16 Guerrero isolates |
| `data/originales/rdxA_nucs_referencia_3011.fasta` | Original nine-reference file (hpv, hpb, hpd, hail, hgs, hsh, hga, hhm, hpl), used by the recombination script |
| `data/originales/Alin_nucleotide_fig3Multiple_alignment.fa` | Original alignment of the 16 Guerrero reverse reads (ids `<isolate>\|rev`), used by the recombination script |
| `data/originales/fragmentos_rdxA_sin_alinear_guerrero.fasta`, `seqs_guerrero031117.fasta` | Original raw reads: 13 isolates and isolates 10303, 10311 and 10317 (same sequences as `guerrero_16_crudo.fasta`) |
| `data/originales/KEGG_rdxA_40_candidatos.fasta` | The 40 KEGG rdxA sequences from which the references were chosen |
| `results/` | Output of the full run: tables A, B, C, merged table, window FASTA, run log |

Scenarios: A (primary) four H. pylori references (hpb, hpd, hpl, hpv) and 13 quality-filtered isolates (10303, 10311 and 10317 excluded); B, same references and all 16 isolates; C, nine references (including non-pylori Helicobacter species) and all 16 isolates.

## Requirements

- Python 3.12, NumPy 1.26.4, pandas 2.2.3, SciPy 1.13.1, Matplotlib 3.10.3, NetworkX (haplotype network)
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

### Step 2. Figure 1 and amino-acid variant map

```bash
cd results/figuras
python ../../figura1_distancias_sitios_v2.py ../../data/REFS_9.fasta ../../data/HPL.fasta ../../data/guerrero_16_crudo.fasta
python ../../heatmap_variantes_rdxA.py ../../data/REFS_9.fasta ../../data/HPL.fasta ../../data/guerrero_16_crudo.fasta
```

Isolates 10303, 10311 and 10317 are excluded by default (scenario A). Expected: 79 complete codons; 5 / 19 / 9 sites private to references / private to Guerrero / shared polymorphic; 20 variable codons.

### Step 3. Alignment of the 79 complete codons

```bash
python extraer_ventana79_rdxA_v2.py data/REFS_9.fasta data/HPL.fasta data/guerrero_16_crudo.fasta --out results/rdxA_window_79codons_17seq.fasta
```

Prints the 0-based index of codon 90 among the 79 codons (36) and the isolates with a stop codon at codon 50 (10306 and 10313).

### Step 4. Haplotype network

```bash
python red_haplotipos_rdxA.py --fasta results/rdxA_window_79codons_17seq.fasta --codon90-index 36 --q50 10306_exp,10313_exp --out results/red_haplotipos
```

Expected: 17 sequences, 16 haplotypes, Hd = 0.993, 2 components among the R90K haplotypes.

### Step 5. Recombination tests and Figure 3

```bash
python recombinacion_rdxA_v2.py --msa data/originales/Alin_nucleotide_fig3Multiple_alignment.fa --template data/HPL.fasta \
   --refs data/originales/rdxA_nucs_referencia_3011.fasta --ref-ids hpl,hpv,hpb,hpd --exclude 10303,10317,10311 \
   --save results/recombinacion/recomb_resultados.json
python figura3_recombinacion_rdxA.py results/recombinacion/recomb_resultados.json --prefix results/recombinacion/Figure3_recombination
```

`recombinacion_rdxA_v2.py` is `recombinacion_rdxA.py` plus an option to save the tables and permutation distributions. It requires `phi_rdxA.py` in the same folder. The original `phi_rdxA.py` was lost and was rewritten on 2026-12-21 from the method description; the recombination numbers in the manuscript come from this version. Expected: 237 sites, 33 segregating, 16 informative (15 biallelic); 46 of 120 pairs incompatible; four-gamete incompatible pairs 38 of 105, Rm = 5; PHI 0.385 (w=5, P=0.43) and 0.390 (w=10, P=0.38); maximum chi-square 8.57, 9.60 and 8.57 (P = 0.81, 0.54, 0.77).

### Step 6. Maximum-likelihood tree (IQ-TREE 2)

```bash
iqtree2 -s results/rdxA_window_79codons_17seq.fasta -m MFP -B 10000 -bnni --prefix results/rdxA_tree
```

Model selection with ModelFinder (BIC), 10,000 ultrafast bootstrap replicates with NNI optimisation. The tree is drawn without an outgroup. Figure 4 is drawn from the consensus tree file with:

```bash
python figura4_arbol_rdxA.py results/arbol/rdxA_79cod_17seq.contree results/arbol/Figure4_tree
```

## Reproducibility

- Random seed 1 for all bootstrap and permutation procedures.
- Reference sequences were retrieved from KEGG (hpb HELPY_0940, hpd KHP_0892, hpl HPB8_592, hpv HPV225_0981, hhm BN341_18630, hsh NHP194022_05750, hail ASB7_09580, hga NHP190012_10650, hgs NHP190003_05130); no NCBI accession numbers are available for them.
- Running Step 1 with the files in `data/` reproduces the tables reported in the manuscript.

## License

- Code (`*.py`): MIT License, see `LICENSE`.
- Data and results (`data/`, `results/`): CC BY 4.0, see `LICENSE-DATA.md`.
- How to cite: see `CITATION.cff` (GitHub shows a "Cite this repository" button) and the Zenodo DOI once available.
