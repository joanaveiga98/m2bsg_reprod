# RNA-seq Pipeline

M2 BSG - Automatic and reproducible analyses (SBGCU26L)

## Create conda environment
```
conda create -n m2bsg_reprod -c conda-forge python=3.13 bioconda::snakemake=9.13.3 conda-forge::apptainer=1.4.2 -y
```

## Fastq files

Fastq files are downloaded automatically from E-MTAB-8560 study.

## Run the pipeline
```
snakemake -p --cores all --use-conda
```

or
```
snakemake -p --cores all --use-apptainer
```