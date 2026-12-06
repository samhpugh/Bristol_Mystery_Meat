# Bristol Bacteria Meat Mystery

Coursework for Intro to Bioinformatics (MSc Bioinformatics, University of Bristol). We were given 100 DNA sequences from bacterial isolates collected at eight fictional food outlets during a simulated food poisoning outbreak. This repository holds the code I used to group the sequences, work out what protein they encode, identify the bacteria and see which outlets each group turns up in.

Author: Sam Pugh

## What the pipeline does

1. `copy_fasta_files.sh` pools the raw FASTA files and adds the outlet name to each header.
2. `align.slurm` aligns the 100 DNA sequences with Clustal Omega on BluePebble.
3. `R_Script_v1.0.Rmd` calculates distances, runs PCoA and k-means, picks k using silhouette widths, and writes out one representative sequence per group.
4. `find_orfs.py` finds the longest ORF in each representative and translates it.
5. I searched the five proteins with BLASTP on the NCBI website, picked reference sequences and an outgroup, and put them in `Phylogenetic_Tree_Sequences.fasta`. This step is manual.
6. `align_tree.slurm` aligns those 26 protein sequences.
7. `Phylogenetic_Tree.Rmd` builds neighbour-joining and maximum-likelihood trees, roots them, runs the bootstrap and draws the final tree.
8. The last chunk of `R_Script_v1.0.Rmd` tabulates the groups against outlets.

## Files

```
README.md
copy_fasta_files.sh
align.slurm
align_tree.slurm
R_Script_v1.0.Rmd
Phylogenetic_Tree.Rmd
Phylogenetic_Tree_Sequences.fasta   made by hand in step 5
tree_seqs_aligned.fasta             output of step 6
accessions.csv                      accession numbers for the 26 proteins
All_Seqs/
    all_seqs.fasta                  output of step 1
    all_seqs_aligned.fasta          output of step 2
Python/
    find_orfs.py
    representatives.fasta           output of step 3
    representative_proteins.fasta   output of step 4
figures/                            final figures
logs/                               SLURM output files
```


The scripts use relative paths, so run them from the top of the repository.

## Software

- Bash for step 1
- SLURM on BluePebble, the University of Bristol HPC, for steps 2 and 6
- Clustal Omega 1.2.4 (module `clustal-omega/1.2.4-skoy`)
- R [4.6.2] with `ape`, `ggplot2`, `cluster`, `phangorn` and `remotes`
- `treesurgeon`, installed from GitHub (`evo-palaeo/treesurgeon`), for rooting and bootstrap support
- Python and Biopython
- NCBI BLASTP through the web interface

## How to run it
**Before Starting**
Download the folder containing `outlet_01` to `outlet_08` from blackboard. I was unsure whether the University would allow me to publish the sequences online

**Step 1.** From the folder containing `outlet_01` to `outlet_08`:

```bash
bash copy_fasta_files.sh
```

This copies each file into `Working/` as `<sequence>_<outlet>.fasta`, adds the outlet name to every header and joins all 100 sequences into `All_Seqs/all_seqs.fasta`. `Working/` should end up with 100 files.

**Step 2.** Copy `all_seqs.fasta` to your BluePebble home directory (I used WinSCP), then on the HPC:

```bash
sbatch align.slurm
squeue -u <username>
```

When the job has finished, copy `all_seqs_aligned.fasta` back into `All_Seqs/`. The job loads the Clustal Omega module and runs `clustalo` with default settings. The account code and partition in the `#SBATCH` lines belong to the unit, so anyone else would need to change them.

**Step 3.** Knit or run `R_Script_v1.0.Rmd` from the top. It reads the unaligned and aligned sequences, calculates Jukes-Cantor (JC69) distances, does PCoA, and runs k-means for k = 2 to 10 on the first 10 PCoA axes. I chose k from the mean silhouette width, then plotted the PCoA coloured by outlet and by group and picked a representative for each group. The seed for the final k-means run is 162.

**Step 4.**

```bash
cd Python
python find_orfs.py
```

Each representative is translated in the three forward frames and the translation is split at stop codons. The longest stretch without a stop is taken as the ORF. The script prints the frame and length of each one and writes `representative_proteins.fasta`.

**Step 5 (manual).** 

1. Searched each protein in `representative_proteins.fasta` against the NCBI non-redundant protein database with BLASTP.
2. Recorded the top hit, percent identity, query coverage, E-value and annotation for each group 
3. Chose four RpoB reference sequences per group from the BLAST hits, with over 99% sequence coverage from a range of different taxonomic genera
4. Added Escherichia coli RpoB as the outgroup.
5. Downloaded the 20 references and the outgroup, gave each a short header with no spaces or special characters, and combined them with the five representative proteins in `Phylogenetic_Tree_Sequences.fasta`, 26 sequences in total. The representatives are named `Cluster_1_` to `Cluster_5_`. The file order is five sequences per group and then the outgroup last, and `Phylogenetic_Tree.Rmd` relies on that order to colour the tips.

**Step 6.** Copy `Phylogenetic_Tree_Sequences.fasta` to the HPC, run `sbatch align_tree.slurm` and copy `tree_seqs_aligned.fasta` back. `grep -c ">" tree_seqs_aligned.fasta` should return 26.

**Step 7.** Run `Phylogenetic_Tree.Rmd`. It reads the protein alignment, calculates protein distances and builds the neighbour-joining tree. It then fits a maximum-likelihood tree with the JTT model, roots both trees on E. coli, runs 100 bootstrap replicates and plots the rooted tree with tips coloured by group. The bootstrap takes a while, so I only ran that chunk once.

**Step 8.** The last chunk of `R_Script_v1.0.Rmd` runs `table(Clusters = pcoa_df$Clusters, Outlet = pcoa_df$Outlet)`. It needs `pcoa_df` from step 3, so it has to be run in the same R session.

## Parameters

- DNA alignment: Clustal Omega, default settings.
- DNA distance: JC69. 
- Ordination: PCoA with `cmdscale`, keeping 10 axes.
- Clustering: k-means for k = 2 to 10 on those 10 axes, 25 random starts. I picked k = [5], which had the highest mean silhouette width.
- Representative sequence: the sequence with the smallest mean JC69 distance to the rest of its group.
- ORF: longest stop-free stretch in the three forward frames, standard genetic code.
- Protein tree: JTT model, NNI search starting from the NJ tree, 100 bootstraps, seed 162.
- Root: E. coli RpoB.

## Reflection

I used the tool we were taught for each job. Bash handles the repetitive file copying, R does the numerical work and plotting, Python finds the ORFs, BLASTP identifies the protein and Clustal Omega does both alignments. I stuck to these because I wanted to be able to explain and check every step.

K-means needs the number of groups up front, so I used the silhouette analysis to choose k rather than guessing, and then checked that the groups matched the structure in the PCoA and the tree. In the tree the five groups ended up in different genera. 

For ORFs, using the longest uniterrupyed sequence gave proteins of 1,162 to 1,204 amino acids that BLASTP matched to RpoB. It doesn't look for a start codon, and all five proteins begin with valine or leucine instead of methionine. That fits the alternative bacterial start codons GTG and TTG, which the standard code reads as V and L. It also ignores the reverse strand. That was fine here because the forward frames already gave full-length matches, but it wouldn't be safe for sequences of unknown orientation.

I built the tree from protein sequences because the groups sit in two different phyla, where DNA substitutions are likely to be saturated. The NJ and ML trees gave the same topology, so the grouping doesn't seem to depend on the method. The E. coli outgroup is distant, which makes the position of the root the least certain part of the tree.

The main limitations are that the references came from BLAST hits, so the tree supports genus-level identification better than species-level, and that one marker gene can't show toxin production or link an isolate to a case. I also didn't compare JTT with other models.

## Where I went beyond the taught material

The worksheets only covered DNA, so a few things were new:

- `dist.aa()` with `pairwise.deletion = TRUE` and `scaled = TRUE`, and `as.matrix()` on the alignment first, because `dist.dna()` only works on DNA.
- `phyDat(..., type = "AA")` and `model = "JTT"` in `pml()`.
- `set.seed(162)` before the bootstrap so the support values can be repeated.
- The `tip.color` argument in `plot()` to colour tip labels by group. The practical put pie charts on the tips instead.
- The `cluster` package for `silhouette()`.
