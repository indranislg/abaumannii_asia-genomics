# Commands for the steps run outside the Python scripts

All tools were run on one workstation (Linux Mint 22.2, 16 cores, 31 GiB memory) in conda environments.

## ST2 mapping (Snippy 4.6.0)
Run once per ST2 genome (250 genomes), then combined and cleaned:
```bash
snippy --ctgs <assembly>.fasta --ref ref_ST2.fasta --outdir st2/snippy/<genome> --prefix <genome> --cpus 4
snippy-core --ref ref_ST2.fasta --prefix st2_core snippy/*
snippy-clean_full_aln st2_core.full.aln > st2_clean.full.aln
```
`ref_ST2.fasta` is the ST2 reference ACICU (CP000863.1).

## Gubbins 3.4.3
ST2 genomes: `st2_clean.full.aln`, `--min-snps 3`, up to 10 iterations, tree builder FastTreeMP (GTR, gamma).
All 549 genomes: same settings on the 549-genome core alignment.
Exact command lines: **[to be added from the shell history]**.

## Pangenome and core alignment (Panaroo 1.8.0, MAFFT 7.526)
Strict clean mode, core-gene threshold 0.95, MAFFT alignment, 16 threads, `--remove-invalid-genes`.
Exact command line: **[to be added from the shell history]**.

## IQ-TREE 2.4.0 (comparison tree on the masked polymorphic sites)
```bash
iqtree2 -s gubbins_549_ft.filtered_polymorphic_sites.fasta -m GTR+G+ASC -B 1000 -T 16 --seed 12345 --prefix iqtree_549_masked -nm 750
```
The run stopped at 751 iterations before the UFBoot stopping rule was met (see the manuscript).

## Tree comparison
```bash
python scripts/rf_compare.py data/trees/gubbins_549_ft.final_tree.tre data/trees/iqtree_549_masked.treefile
```
The script header lists the optional arguments (minimum UFBoot support for collapsing, minimum branch length); the values
used for each comparison in the paper (all branches; support of 95% or more; branches shorter than one SNP collapsed) are
given in Methods and Supplementary Figure S11.

## BactDating 1.1.4 (R)
Four chains: strict and relaxed ("arc") clock, two seeds each, 5,000,000 iterations per chain, sampled every 5,000th
iteration (the package default, `thin = ceiling(nbIts/1000)`):
```bash
Rscript scripts/ST2_bactdating.R ST2_gubbins_10it data/tables/ST2_sampling_dates.csv 5000000 bd_final
Rscript scripts/ST2_bactdating_summary.R bd_final
```
`ST2_gubbins_10it` is the Gubbins output prefix of the 10-iteration ST2 run; `loadGubbins()` reads several Gubbins output
files with that prefix (tree, branch reconstruction, per-branch statistics), which are not included here because of their size.
The resulting dated tree and node intervals are provided in `data/trees/`, so the later steps run without repeating this one. Effective sample sizes and DIC are written to
`bd_final/bactdating_summary.txt`.
