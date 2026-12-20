# ITGA6 p.(Arg153Trp): structural analysis

Scripts, inputs and outputs behind the manuscript *A buried arginine–aspartate
pair next to the laminin-binding face of integrin α6: structural interpretation
of ITGA6 p.(Arg153Trp) in a mild, non-blistering phenotype* (ITMO Structural
Bioinformatics Reports, 2026).

Everything in `results/`, including the three figures of the manuscript, is
produced by the scripts in `scripts/` from the files in `data/`.

Author: Anna Chesnokova, ITMO University.

## What is measured

The variant NM_000210.4:c.457C>T (p.(Arg153Trp)), ClinVar VCV003600863.1, lies
in the β-propeller of integrin α6. The analysis asks where Arg153 sits, what it
does there, and whether a tryptophan can take its place:

* burial, polar contacts and distances to the laminin-binding loop and to the
  β subunit, in two experimental α6β1 structures and in five AlphaFold 3 models
  of the α6β4 headpiece;
* conservation of Arg153 and of its partner Asp171 across orthologues;
* AlphaMissense scores for all 19 substitutions at the position;
* a rigid-backbone rotamer scan of the tryptophan substitution.

## Numbering

Variants are written on the MANE Select transcript **NM_000210.4**
(ENST00000684293.1, Ensembl release 116, GRCh38), which encodes isoform
P23229-2 (α6X1A, 1073 aa). Structural positions are canonical **UniProt
P23229** numbers (α6X1X2B, 1130 aa).

The two numberings are identical up to residue 258; after the alternatively
spliced X2 segment (canonical 259–297) residues 259–1044 of P23229-2 correspond
to canonical number + 39. In every structure used here the α6 chain starts at
the mature N-terminus, so chain residue *i* is residue *i* + 23. Every residue
measured lies below 258, where the two numberings agree, and
`scripts/measure_arg153.py` checks the offset against the P23229 sequence
before measuring anything.

## Layout

```
data/      inputs (see below)
scripts/   analysis and figure scripts
results/   measurements, tables and the three manuscript figures
```

## Running it

```bash
pip install -r requirements.txt
bash scripts/download_inputs.sh        # fetches the two PDB entries and P23229
python scripts/measure_arg153.py       # results/measurements_arg153.{csv,json}
python scripts/conservation.py         # results/conservation_columns.csv
python scripts/rotamer_scan.py         # results/rotamer_scan.csv
python scripts/figure1_variant_map.py  # results/fig1_variant_map.png
python scripts/figure2_render_panels.py
python scripts/figure2_compose.py      # results/fig2_structure.png
python scripts/figure3_evidence.py     # results/fig3_evidence.png
```

`scripts/run_all.sh` runs the whole chain in that order.

## Inputs

| File | Source | Accessed |
|---|---|---|
| `7CEB.cif`, `7CEC.cif` | RCSB PDB, α6β1 headpiece alone (X-ray, 2.89 Å) and with laminin-511 (cryo-EM, 3.9 Å) | 20.12.2026 |
| `P23229.fasta` | UniProt, canonical integrin α6 | 20.12.2026 |
| `AF-P23229-F1-aa-substitutions.csv` | AlphaFold Protein Structure Database, AlphaMissense scores for P23229 | 20.12.2026 |
| `fold_itga6_itgb4_headpiece_model_0..4.cif` | my AlphaFold 3 job (AlphaFold Server, 17.10.2026): α6 24–659 with β4 28–456 (UniProt P16144); `*_job_request.json` holds the submitted sequences, `*_summary_confidences_0.json` the ranking scores | — |
| `alpha6_unpaired_msa.a3m.gz` | the unpaired alignment built for the α6 chain by that same job, 18 873 sequences | — |
| `variants.csv` | 12 ITGA6 variants with a residue-level position, from ClinVar and five case reports | 23.10.2026 |
| `transcript_geometry.txt` | exon geometry of ENST00000684293 from the Ensembl REST API, with the nonsense-mediated decay boundary computed from it | 10.10.2026 |

The PDB and UniProt files are fetched by `scripts/download_inputs.sh` and are
not stored here; everything else is in `data/`.

Domain blocks in Figure 1 come from clustering the predicted aligned error
matrix of AF-P23229-F1 (v6) at 10 Å, done earlier in the homework series; the
block boundaries are written out in `scripts/plotstyle.py`.

## Reproducing the numbers in the manuscript

| Claim | Where it comes from |
|---|---|
| Arg153 relative solvent accessibility 0.045 (7CEB), 0.064 (7CEC), 0.118–0.136 (models) | `results/measurements_arg153.csv` |
| Salt bridge Arg153–Asp171, 2.53 Å and 3.02 Å | same, column `shortest_contact` |
| 8.25 and 6.82 Å to Asp176; 11.36 and 10.78 Å to the β subunit | same |
| Arg in 86.7 % of 249 orthologues at 153; acidic in 88.3 % at 171; 193 of 219 pairs | `results/conservation_columns.csv` |
| AlphaMissense 0.846 for Arg153Trp | `data/AF-P23229-F1-aa-substitutions.csv` |
| No clash-free tryptophan rotamer; 17 pairs under 3.0 Å against 3 and 2 | `results/rotamer_scan.csv` |

## Software

Python 3.11 with Biopython 1.89, NumPy, pandas, Matplotlib and PyMOL 3.2
(`pymol-open-source`). Exact versions in `requirements.txt`.
