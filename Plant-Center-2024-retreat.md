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



## CoNekT Grasses Microbiome current development stage





