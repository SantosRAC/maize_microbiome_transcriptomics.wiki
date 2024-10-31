# Poster presentation ‐ Plant Center 2024 retreat

Brief sentence summarizing the page

PNG with the poster

## Computational resources


## Description of datasets for the study case


## Pre-processing data used to populate CoNekT Grasses Microbiome

### Maize functional annotation

We used InterProScan 5 to annotate the maize genome version 5. `Zma.aa.nonStop.fasta` are proteins exported from CoNekT Grasses Microbiome, after excluding asterisks that mark stop codon positions (InterProScan does not like it).

```bash
#!/bin/bash
#SBATCH --job-name=interproscan_Zma
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=2-00:00:00
#SBATCH --output=interproscan_Zma.out
#SBATCH --error=interproscan_Zma.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

ml InterProScan/5.63-95.0-foss-2022a

interproscan.sh -cpu 8 -b Zma_interproscan -f TSV,GFF3 -goterms -i /scratch/rc61809/CoNekT_Data/Zmays/Zma.aa.nonStop.fasta -T tmp_interproscan
```

InterPro domains are loaded in CoNekT using the exported TSV file. To obtain GOs associated with each maize gene, I (RACS) used the following command-line code:

```bash
perl -e 'while(<>){chomp; @fields=split(/\t/,$_); if($fields[13] =~ /^GO:/){ @fields2=split(/\|/, $fields[13]); for $go (@fields2) { print "$fields[0]\t$go\tISM\n"; }}}' Zma_interproscan.tsv > Zma_gos.tsv
```

### OTU Classification (GTDB)

# Classification of 16S representative sequences

## Training a classifier with GTDB release 214

Following [this tutorial](https://forum.qiime2.org/t/how-to-train-a-gtdb-ssu-classifier-using-rescript/25725) ([How_to_train_a_GTDB_SSU_classifier_using_RESCRIPt_-_Community_Contributions_-_QIIME_2_Forum.pdf](uploads/45c5b540abc3f9d429a515fa148cb885/How_to_train_a_GTDB_SSU_classifier_using_RESCRIPt_-_Community_Contributions_-_QIIME_2_Forum.pdf)) to train a classifier with the GTDB SSU sequences.

I (RACS) am using `qiime2-amplicon-2024.5` for this (which comes with rescript).

```bash
wget https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.5-py38-linux-conda.yml
conda env create -n qiime2-amplicon-2024.5 --file qiime2-amplicon-2024.5-py38-linux-conda.yml
```

Since the most recent GTDB version is not available on rescript from qiime2-amplicon-2024.5 (GTDB 220), I (RACS) will start working with 214 (previous release):

```bash
qiime rescript get-gtdb-data --p-version '214.1' --p-db-type 'SpeciesReps' --p-domain 'Both' --o-gtdb-taxonomy gtdb-214-both-tax.qza --o-gtdb-sequences gtdb-214-both-seqs.qza --verbose
```

```bash
qiime feature-classifier fit-classifier-naive-bayes --i-reference-reads gtdb-214-both-seqs.qza --i-reference-taxonomy gtdb-214-both-tax.qza --o-classifier gtdb-214-both-classifier.qza
```

## Classification of OTU representative sequences from Wallace et al 2018

OTU representative sequences were shared by Prof. Wallace and used in classification with the GTDB classifier created above. First, sequences were imported to qiime2 artifact:

```bash
qiime tools import --input-path /media/rsantos/4TB_drive/Projects/UGA_RACS/16S/Wallace_et_al_2018_1/Workflow/2_QiimeOtus/rep_set.fna --output-path rep_set.qza --type 'FeatureData[Sequence]'
```

Running the classifier:

```bash
qiime feature-classifier classify-sklearn --i-reads rep_set.qza --i-classifier /media/rsantos/4TB_drive/Projects/UGA_RACS/16S/GTDB/gtdb-214-both-classifier.qza --o-classification gtdb-214_rep_set_taxonomy.qza
```


## CoNekT Grasses Microbiome current development stage





