# Accumulibacter Phage Competition

This repository contains bioinformatics pipelines for studying phage-host interactions in *Candidatus Accumulibacter*-enriched sequencing batch reactors (SBRs).

## Overview

The pipeline covers the full workflow from raw metagenomic assemblies to phage-host interaction analysis, including:

- Phage identification and quality filtering
- Metagenomic binning and taxonomy classification
- Viral and bacterial abundance quantification
- Host prediction via CRISPR spacer analysis

## Pipeline Steps

### 1. Phage Identification
- **geNomad** — identify viral contigs from metagenomic assemblies
- **CheckV** — assess viral contig quality and completeness
- **CRISPRone** — detect CRISPR spacers within viral contigs to remove false positives

### 2. Viral Contig Filtering & Clustering
- Filter contigs based on CheckV quality metrics and CRISPR contamination
- Cluster viral contigs at 95% identity / 85% coverage using `Cluster_genomes.pl`
- Annotate viral taxonomy with **PhaGCN**

### 3. Metagenomic Binning
- **MetaBAT2** — bin metagenomic assemblies
- **CheckM2** — assess bin completeness and contamination (completeness >90%, contamination <5%)
- **dRep** — dereplicate high-quality bins at 99% ANI
- **GTDB-Tk** — classify bacterial bins taxonomically

### 4. Abundance Quantification
- **Bowtie2** — map reads to merged viral contigs and bacterial bins
- **CoverM** — calculate TPM and mean coverage for viral contigs and bacterial genomes

### 5. Host Prediction
- CRISPR spacer extraction from dereplicated bins using **CRISPRone**
- BLASTn spacers against viral contig database
- Cross-reference with **IMGVR** database spacers
- Filtering: ≤1 mismatch, ≥97% identity, ≥90% query coverage

### 6. Phylogenetic Analysis
- **GToTree** — phylogenetic tree construction for *Accumulibacter* genomes
- **IQ-TREE** — 16S rRNA phylogenetic tree with GTR+I+G model

## Key Tools

| Tool | Purpose |
|------|---------|
| geNomad | Viral contig identification |
| CheckV | Viral quality assessment |
| CRISPRone | CRISPR spacer identification |
| MetaBAT2 | Metagenomic binning |
| CheckM2 | Bin quality assessment |
| dRep | Genome dereplication |
| GTDB-Tk | Bacterial taxonomy |
| Bowtie2 | Read alignment |
| CoverM | Abundance calculation |
| PhaGCN | Viral taxonomy |
| GToTree / IQ-TREE | Phylogenetics |

## Directory Structure

```
workdir/
├── 0_assembly_contig/        # Input metagenomic assemblies
├── 1_genomad/                # geNomad output
├── 2_genomad_result/         # Extracted viral sequences
├── 3_checkV/                 # CheckV quality results
├── 4_CRISPRidentify_virus/   # CRISPR spacers in viral contigs
├── 5_filtered_virus/         # Quality-filtered viral contigs
├── 6_viralcontig_cluster/    # Clustered vOTUs
├── 7_remove_vir_by_bin/      # BLASTn virus-to-bin comparison
├── 8_phaGCN/                 # Viral taxonomy annotation
├── 11_dreped_genome/         # Dereplicated bacterial genomes
├── 13_bowtie_viral_and_drepbin/ # Abundance quantification
├── 14_host_prediction/       # Host prediction results
├── 17_tree/                  # Phylogenetic trees
├── output_result/            # Final merged results
└── python_script/            # Custom Python scripts
```

## Reference

See [Pipeline.md](Pipeline.md) for the full detailed pipeline with all commands.
