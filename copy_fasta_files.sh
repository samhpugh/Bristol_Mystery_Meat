#!/bin/bash

# Copy all fasta files into Working/, adding the outlet name
# to the file name and to the sequence header.
# Run from the folder that contains the outlet_* folders.

mkdir -p Working
rm -f Working/*

for dir in outlet_*
do
    for f in $dir/*.fasta
    do
        name=$(basename $f .fasta)
        cp $f Working/${name}_${dir}.fasta
        sed -i "s/^>.*/&_${dir}/" Working/${name}_${dir}.fasta
    done
done

cat Working/*.fasta > all_seqs.fasta

mkdir -p All_Seqs

mv all_seqs.fasta All_Seqs/
