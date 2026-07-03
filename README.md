# bact-wgs-amr

A simple Snakemake pipeline for bacterial whole-genome sequencing analysis. Starting from paired-end short reads, it performs assembly, quality assessment, contamination screening, and characterisation of antimicrobial resistance genes, virulence factors, and plasmids.

## Pipeline overview

| Step | Tool | Output |
|------|------|--------|
| Adapter trimming & QC | BBDuk | filtered reads |
| Contamination check | Kraken2 | taxonomic report per sample |
| De novo assembly | Shovill (SPAdes) | contigs |
| Assembly QC | QUAST | summary report (all samples) |
| MLST typing | mlst (Seemann) | sequence type per sample |
| AMR gene detection | AMRFinderPlus | resistance genes |
| AMR gene detection | abricate + ResFinder | resistance genes |
| Virulence factors | abricate + VFDB | virulence genes |
| Plasmid detection | abricate + PlasmidFinder | replicons |
| Plasmid reconstruction | MOB-suite mob_recon | plasmid contigs + typing |

## Requirements

- Snakemake
- BBMap, Kraken2, Shovill, QUAST, mlst, AMRFinderPlus, abricate, MOB-suite
- A Kraken2 database

The pipeline is configured for the [Computerome](https://www.computerome.dk) HPC cluster and uses environment modules. Module names and versions are specified in each rule and may need to be adjusted for other systems.

## Usage

1. Copy and fill in the configuration file:
   ```bash
   # edit sample_dir, output_dir,  kraken_db
   nano config.yaml
   ```

2. Copy and fill in the submit script:
   ```bash
   cp submit_pipeline.pbs.example submit_pipeline.pbs
   # replace YOUR_PROJECT_ID with your computerome project/group account
   nano submit_pipeline.pbs
   ```

3. Submit:
   ```bash
   qsub submit_pipeline.pbs
   ```

   Or run locally:
   ```bash
   snakemake --cores 40 --configfile config.yaml
   ```

## Configuration

Key parameters in `config.yaml`:

| Parameter | Description |
|-----------|-------------|
| `sample_dir` | Directory containing paired FASTQ files (`*_R1*` / `*_R2*`) |
| `output_dir` | Output directory |
| `exclude_samples` | List of sample IDs to skip |
| `species` | AMRFinderPlus organism name (e.g. `Enterococcus_faecalis`); leave blank for species-agnostic mode. Run `amrfinder -l` for valid names. |
| `kraken_db` | Path to Kraken2 database |
