# Code and data for the *Acinetobacter baumannii* Asia genomes study

Analysis code, input tables and expected results for the manuscript on 549 *A. baumannii* genomes from 25 Asian countries
(selected from 2,607 public genomes in Pathogenwatch). The repository lets a reader re-run the statistical analyses of the
paper from the ABRicate tables and the trees. It does **not** contain the genome assemblies.

> Before depositing, complete the items under "To complete before deposit" at the end of this file.

## Contents

| Path | What it holds |
|---|---|
| `data/tables/selected_549_genomes.csv` | The 549 selected genomes with Pathogenwatch metadata (country, year, Oxford and Pasteur ST, K locus) |
| `data/tables/ST2_sampling_dates.csv` | Collection dates used for dating the ST2 tree |
| `data/abricate/*_raw_549.tsv.gz` | ABRicate output (CARD, ResFinder, VFDB) for the 549 genomes, all hits, file names reduced to the genome name |
| `data/trees/` | Gubbins and IQ-TREE trees for all 549 genomes; ST2 Gubbins tree; BactDating dated ST2 tree and node intervals |
| `scripts/prepare_inputs.py` | Step 1: gene calls, carbapenemase outcomes and the 12 virulence traits |
| `scripts/hmc.py` | The Hamiltonian Monte Carlo sampler and the hierarchical logistic model written for this study |
| `scripts/bayes_models.py` | Step 2: adjusted and crude models (Table 3, Figure 2, Table B1) |
| `scripts/bayes_mundlak.py` | Step 3: within-ST and between-ST effects |
| `scripts/ancestral_states.py`, `mk_stochmap.py`, `anc_tree.py` | Step 4: Mk ancestral states and stochastic mapping on the dated ST2 tree |
| `scripts/rf_compare.py` | Robinson-Foulds comparison of the Gubbins and IQ-TREE trees |
| `scripts/ST2_bactdating.R`, `ST2_bactdating_summary.R` | BactDating runs and their summary (need the Gubbins output files, not included; the dated tree is in `data/trees/`) |
| `scripts/check_reproduction.py` | Compares your re-run with the published results |
| `workflow/commands.md` | Command lines of the tools run outside these scripts (Snippy, Gubbins, IQ-TREE, BactDating) |
| `expected_results/` | The result tables reported in the manuscript, for comparison |

## How to run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python scripts/prepare_inputs.py          # seconds
python scripts/bayes_models.py            # about 15 to 25 minutes on one core
python scripts/bayes_mundlak.py           # a few minutes
python scripts/ancestral_states.py        # about 10 minutes
python scripts/check_reproduction.py      # compares with expected_results/
```

All outputs go to `derived/` and `results/`. Random seeds are fixed in the scripts, but the row order of the input table
affects the Bayesian chains, so re-runs agree with the published numbers within Monte Carlo error, not digit for digit
(see `scripts/check_reproduction.py` for the tolerances).

## Definitions used

* **Gene present**: at least one ABRicate hit with at least 90% identity and 80% coverage.
* **Carbapenemase-positive** (455 of 549): any of OXA-23-like (CARD/ResFinder OXA-23 and OXA-167), OXA-24/40-like (OXA-72),
  OXA-58, OXA-235-like, NDM-1, or IMP-14, GES-11 or GES-22. The intrinsic OXA-51-like gene is not counted.
* **Trait definitions** (Table 3). Cut-offs were set so that the genome counts equal those in Table 3:
  T6SS cluster = 12 or more of 13 T6SS genes (416); HemO cluster = 8 or more of 10 genes (419); Csu fimbriae = 5 or more of
  the 6 csu entries (471); pse pathway = all 6 pse genes (72); quorum sensing = both abaI and abaR (425);
  T6SS effectors = any of tse1 to tse4 (54); Bap, BauA, PilA, Ata, CpaA and tviB = the single gene. The cut-offs for the
  T6SS, HemO and Csu clusters were recovered from the counts, so state them in the paper's Methods if a reviewer asks.
* **Ancestral states**: the reference tip (ACICU) is treated as missing data; its branch is excluded from event counts.

## Software versions used for the manuscript

Snippy 4.6.0; MAFFT 7.526; FastTree 2.2.0 (as FastTreeMP, called by Gubbins 3.4.3); IQ-TREE 2.4.0; BactDating 1.1.4 (R);
ABRicate 1.4.0 (databases updated 3 April 2026); Linux Mint 22.2. The Python analyses were run with Python 3.13, NumPy 2.5,
SciPy 1.18, pandas 3.0 and matplotlib 3.11. `requirements.txt` gives a compatible minimum.

## To complete before deposit

1. In `CITATION.cff`, fill the GitHub account in the repository URL, the version and the release date (ORCID iDs can be added per author if wanted).
2. Add the exact Panaroo and Gubbins (549-genome) command lines to `workflow/commands.md`
   (`history | grep -E "panaroo|run_gubbins"` on the workstation).
3. After the Zenodo release, add the DOI to `CITATION.cff` and to the two `[repository DOI]` placeholders in the manuscript.
4. Decide whether the ABRicate tables may be shared as they are (they list hits for public genomes only).

## Licence

Code: MIT (see `LICENSE`). The metadata and ABRicate tables derive from public genomes and Pathogenwatch; cite the
original sources.
