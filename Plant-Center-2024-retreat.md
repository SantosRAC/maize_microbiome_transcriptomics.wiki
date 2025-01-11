# Poster presentation ‐ Plant Center 2024 retreat

Corresponding author:

* Renato Augusto Correa dos Santos ([renatoacsantos@gmail.com](mailto:renatoacsantos@gmail.com))

## The poster

![Plant Center retreat 2024 - v3](https://github.com/user-attachments/assets/35ffa224-2f5a-4d9e-890f-0d5abebb6d09)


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

Classification of 16S representative sequences

#### Training a classifier with GTDB release 214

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

#### Classification of OTU representative sequences from Wallace et al 2018

OTU representative sequences were shared by Prof. Wallace and used in classification with the GTDB classifier created above. First, sequences were imported to qiime2 artifact:

```bash
qiime tools import --input-path /media/rsantos/4TB_drive/Projects/UGA_RACS/16S/Wallace_et_al_2018_1/Workflow/2_QiimeOtus/rep_set.fna --output-path rep_set.qza --type 'FeatureData[Sequence]'
```

Running the classifier:

```bash
qiime feature-classifier classify-sklearn --i-reads rep_set.qza --i-classifier /media/rsantos/4TB_drive/Projects/UGA_RACS/16S/GTDB/gtdb-214-both-classifier.qza --o-classification gtdb-214_rep_set_taxonomy.qza
```

### Using SparXCC to reconstruct bi-partite (multi-omics) network

#### SparXCC on Sapelo2

SparXCC is a software that was recently described in a PLOS paper by [Jensen et al](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0305032). It is compositionally aware and is able to compute cross-correlations between microbiome data and others, such as phenotypic and transcriptomic data.

At a first trial to run the software, I (RACS) noticed it consumed a lot of RAM (using the whole transcriptome - 39K maize genes). Talking with the author (see [github issue](https://github.com/IbTJensen/CompoCor/issues/1)), he suggested to apply filters that could reduce the number of genes to around 5K genes.

#### SparXCC with filtered datasets, OTUs and genes (whole study, and day/night samples)

The following code was used to compute cross-kingdom correlations between gene expression and OTU abundance (count data after filtering), for the whole dataset, and per group for day and night samples:

```bash
#!/bin/bash
#SBATCH --job-name=SparXCC_plant_center
#SBATCH --partition=highmem_p
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=1-00:00:00
#SBATCH --output=SparXCC_plant_center.out
#SBATCH --error=SparXCC_plant_center.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

module load R/4.3.1-foss-2022a

Rscript SparXCC_wallace_kremling_poster_plant_center.R
```

```R
library(devtools)
library(CompoCor)

# OTU counts after filtering out low abundance OTUs (based on relative abundance) and variance
wallace_otu_counts_filtered <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/summed_otu_counts_separate_day_night_filtered_cv_filtered.tsv", sep="\t", header=TRUE, row.names=1)
wallace_otu_counts_filtered_day <- wallace_otu_counts_filtered[, 1:176]
wallace_otu_counts_filtered_night <- wallace_otu_counts_filtered[, 177:404]

# Gene expression counts from Salmon after filtering out low expressed transcripts (based on FPKM) and variance
kremling_expression_counts_filtered <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/expression_counts_day_night_filtered_cv_filtered.tsv", sep="\t", header=TRUE, row.names=1)
kremling_expression_counts_filtered_day <- kremling_expression_counts_filtered[, 1:176]
kremling_expression_counts_filtered_night <- kremling_expression_counts_filtered[, 177:404]

# Transposing matrices
kremling_expression_counts_filtered_transposed <- t(kremling_expression_counts_filtered)
wallace_otu_counts_filtered_transposed <- t(wallace_otu_counts_filtered)
wallace_otu_counts_filtered_day_transposed <- t(wallace_otu_counts_filtered_day)
wallace_otu_counts_filtered_night_transposed <- t(wallace_otu_counts_filtered_night)
kremling_expression_counts_filtered_day_transposed <- t(kremling_expression_counts_filtered_day)
kremling_expression_counts_filtered_night_transposed <- t(kremling_expression_counts_filtered_night)

# Computing correlations
if(identical(row.names(kremling_expression_counts_filtered_transposed), row.names(wallace_otu_counts_filtered_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_transposed,
                        kremling_expression_counts_filtered_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_output_plant_center_retreat.txt", sep = "\t")

}

# Computing correlations
if(identical(row.names(kremling_expression_counts_filtered_day_transposed), row.names(wallace_otu_counts_filtered_day_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_day_transposed,
                        kremling_expression_counts_filtered_day_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_day_output_plant_center_retreat.txt", sep = "\t")

}

# Computing correlations
if(identical(row.names(kremling_expression_counts_filtered_night_transposed), row.names(wallace_otu_counts_filtered_night_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_night_transposed,
                        kremling_expression_counts_filtered_night_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_night_output_plant_center_retreat.txt", sep = "\t")

}
```

#### SparXCC with filtered datasets, OTUs and genes (maize subpopulations)

The following code was used to compute cross-kingdom correlations between gene expression and OTU abundance (count data after filtering), for the four different maize subpopulations:

```bash
#!/bin/bash
#SBATCH --job-name=SparXCC_plant_center_subpops
#SBATCH --partition=highmem_p
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=1-00:00:00
#SBATCH --output=SparXCC_plant_center_subpops.out
#SBATCH --error=SparXCC_plant_center_subpops.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

module load R/4.3.1-foss-2022a

Rscript SparXCC_wallace_kremling_poster_plant_center_maize_subpops.R
```

```bash
#!/bin/bash
#SBATCH --job-name=SparXCC_plant_center_subpops
#SBATCH --partition=highmem_p
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=100G
#SBATCH --time=1-00:00:00
#SBATCH --output=SparXCC_plant_center_subpops.out
#SBATCH --error=SparXCC_plant_center_subpops.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

module load R/4.3.1-foss-2022a

Rscript SparXCC_wallace_kremling_poster_plant_center_maize_subpops.R
rc61809@ss-sub1 CorrelationsRNAseq16S$ cat SparXCC_wallace_kremling_poster_plant_center_maize_subpops.R
library(devtools)
library(CompoCor)

# OTU counts after filtering out low abundance OTUs (based on relative abundance) and variance, for each group
wallace_otu_counts_filtered_mixed <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/summed_otu_counts_separate_day_night_filtered_cv_filtered_mixed.tsv", sep="\t", header=TRUE, row.names=1)
wallace_otu_counts_filtered_nss <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/summed_otu_counts_separate_day_night_filtered_cv_filtered_nss.tsv", sep="\t", header=TRUE, row.names=1)
wallace_otu_counts_filtered_ss <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/summed_otu_counts_separate_day_night_filtered_cv_filtered_ss.tsv", sep="\t", header=TRUE, row.names=1)
wallace_otu_counts_filtered_ts <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/summed_otu_counts_separate_day_night_filtered_cv_filtered_ts.tsv", sep="\t", header=TRUE, row.names=1)
kremling_counts_filtered_mixed <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/expression_counts_day_night_filtered_cv_filtered_mixed.tsv", sep="\t", header=TRUE, row.names=1)
kremling_counts_filtered_nss <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/expression_counts_day_night_filtered_cv_filtered_nss.tsv", sep="\t", header=TRUE, row.names=1)
kremling_counts_filtered_ss <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/expression_counts_day_night_filtered_cv_filtered_ss.tsv", sep="\t", header=TRUE, row.names=1)
kremling_counts_filtered_ts <- read.csv("/scratch/rc61809/CorrelationsRNAseq16S/expression_counts_day_night_filtered_cv_filtered_ts.tsv", sep="\t", header=TRUE, row.names=1)

# Sorting columns so that dataframes of both data types for each group match
wallace_otu_counts_filtered_mixed_sorted <- wallace_otu_counts_filtered_mixed[ , colnames(kremling_counts_filtered_mixed)]
wallace_otu_counts_filtered_nss_sorted <- wallace_otu_counts_filtered_nss[ , colnames(kremling_counts_filtered_nss)]
wallace_otu_counts_filtered_ss_sorted <- wallace_otu_counts_filtered_ss[ , colnames(kremling_counts_filtered_ss)]
wallace_otu_counts_filtered_ts_sorted <- wallace_otu_counts_filtered_ts[ , colnames(kremling_counts_filtered_ts)]

# Transposing matrices
wallace_otu_counts_filtered_mixed_sorted_transposed <- t(wallace_otu_counts_filtered_mixed_sorted)
wallace_otu_counts_filtered_nss_sorted_transposed <- t(wallace_otu_counts_filtered_nss_sorted)
wallace_otu_counts_filtered_ss_sorted_transposed <- t(wallace_otu_counts_filtered_ss_sorted)
wallace_otu_counts_filtered_ts_sorted_transposed <- t(wallace_otu_counts_filtered_ts_sorted)
kremling_counts_filtered_mixed_transposed <- t(kremling_counts_filtered_mixed)
kremling_counts_filtered_nss_transposed <- t(kremling_counts_filtered_nss)
kremling_counts_filtered_ss_transposed <- t(kremling_counts_filtered_ss)
kremling_counts_filtered_ts_transposed <- t(kremling_counts_filtered_ts)

# Computing correlations
if(identical(row.names(kremling_counts_filtered_mixed_transposed), row.names(wallace_otu_counts_filtered_mixed_sorted_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_mixed_sorted_transposed,
                        kremling_counts_filtered_mixed_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_output_plant_center_retreat_mixed.txt", sep = "\t")

}
if(identical(row.names(kremling_counts_filtered_nss_transposed), row.names(wallace_otu_counts_filtered_nss_sorted_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_nss_sorted_transposed,
                        kremling_counts_filtered_nss_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_output_plant_center_retreat_nss.txt", sep = "\t")

}
if(identical(row.names(kremling_counts_filtered_ss_transposed), row.names(wallace_otu_counts_filtered_ss_sorted_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_ss_sorted_transposed,
                        kremling_counts_filtered_ss_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_output_plant_center_retreat_ss.txt", sep = "\t")

}
if(identical(row.names(kremling_counts_filtered_ts_transposed), row.names(wallace_otu_counts_filtered_ts_sorted_transposed))) {

 SparXCC_output <- SparXCC_base(wallace_otu_counts_filtered_ts_sorted_transposed,
                        kremling_counts_filtered_ts_transposed,
                        pseudo_count = 1,
                        var_min = 1e-05,
                        Find_m = TRUE,
                        B_m = 100,
			cores = 8)
 write.table(SparXCC_output, file = "SparXCC_output_plant_center_retreat_ts.txt", sep = "\t")

}
```


## CoNekT Grasses Microbiome current development stage





