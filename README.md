# Computational Analysis of COVID-19 Variants

This project performs a comparative bioinformatics analysis of multiple SARS-CoV-2 variants using R.
The goal is to evaluate genomic similarity, evolutionary relationships, and basic compositional
differences across major variants of concern.

## Variants Analyzed
Alpha, Beta, Delta, Gamma, Zeta, Eta, Omicron, and AY.122

Genomic sequences were retrieved directly from NCBI using accession numbers and analyzed using
standard computational biology libraries in R.

## Methods
- Whole-genome sequence retrieval from GenBank
- Multiple sequence alignment
- Similarity matrix computation
- Phylogenetic tree reconstruction (Neighbor-Joining)
- Nucleotide composition analysis (A / C / G / T)
- Genome length comparison across variants

## Key Visualizations

### Genome Alignment
Alignment of selected genome regions showing conserved and mutated positions.
![Genome Alignment](images/genome_alignment_positions_500_650.png)

### Variant Similarity Matrix
Grayscale similarity matrix derived from aligned genomes.
![Similarity Matrix](images/variant_similarity_matrix.png)

### Phylogenetic Tree
Neighbor-Joining tree illustrating evolutionary relationships between variants.
![Phylogenetic Tree](images/phylogenetic_tree_variants.png)

### Nucleotide Composition
Relative nucleotide content per variant.
![Nucleotide Composition](images/nucleotide_composition_variants.png)

### Genome Length Comparison
Genome length differences across variants.
![Genome Lengths](images/genome_lengths_by_variant.png)

## Technologies
- R
- Biostrings
- DECIPHER
- ape
- ggplot2
- seqinr

## Notes
This repository preserves the original analysis structure and results.
The focus is on comparative genomics and evolutionary interpretation rather than model fitting or prediction.
