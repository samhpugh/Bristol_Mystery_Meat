#!/bin/bash

#SBATCH --job-name=align
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2000M
#SBATCH --time=0:30:00
#SBATCH --account=BISC040764

# Load the necessary module
module load clustal-omega/1.2.4-skoy

# Align all 100 sequences and write the alignment in fasta format
clustalo -i Phylogenetic_Tree_Sequences.fasta -o tree_seqs_aligned.fasta --outfmt=fasta
