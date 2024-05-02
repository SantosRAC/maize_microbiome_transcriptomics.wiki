# Poster presentation - Institute of Plant Breeding, Genetics & Genomics (IPBGG) 2024 retreat

## Description of datasets

### 16S dataset

Paired-end reads, 2x 200bp, were obtained on a Illumina HiSeq 2500.

Chloroplast-discriminating primers:

* 799F (59-TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGACCMGGATTAGATACCCKG-39)
* 1115R (59-GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGAGGGTTGCGCTCGTTG-39)

(they target the V5/V6 region of the gene)

They are mentioned in [Wallace et al (2018)](https://apsjournals.apsnet.org/doi/full/10.1094/PBIOMES-02-18-0008-R) and comes from Shade et al. (2013).

Additional information can be found on [ebi (biosample)](https://www.ebi.ac.uk/biosamples/samples/SAMN15569640).

Results data associated with Wallace et al (2018) were downloaded from [FigShare](https://doi.org/10.6084/m9.figshare.5886769.v2). Codes are also available in a [Github repository](https://github.com/wallacelab/paper-maize-phyllosphere-2014).

### RNAseq dataset

3′ mRNA sequencing method (QuantSeq, Lexogen GmBH) 90 nucleotide single-end reads using Illumina TruSeq primers on an Illumina NextSeq 500 with v2 chemistry.

Metadata for SRA associated with PRJNA383416 ([Kremling et al. 2018](https://www.nature.com/articles/nature25966)) were first filtered to recover only samples from leaf - day and night (LMAD and LMAN).

## Quality check

### 16S dataset

Running `FastQC v0.11.9`:

```bash
#!/bin/bash
#SBATCH --job-name=fastqc_wallace2018
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=1:00:00
#SBATCH --output=fastqc_%A-%a.out
#SBATCH --error=fastqc_%A-%a.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --array=1-592
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

FASTQ1=`ls -1 /home/rc61809/16S_Wallace2018/RawReads/*_1.fastq.gz| head -n $SLURM_ARRAY_TASK_ID| tail -n1`
FASTQ2=`echo $FASTQ1 | sed 's/_1.fastq.gz/_2.fastq.gz/g'`
OUTDIR=`echo $FASTQ1 | cut -f6 -d'/' | sed 's/_1.fastq.gz//g' | sed 's/$/_fastqc/g'`

if [ ! -d $OUTDIR ]; then
  mkdir $OUTDIR
fi

mkdir $OUTDIR/{1,2}

ml FastQC/0.11.9-Java-11 # Load software module

fastqc --outdir "$OUTDIR"/1 $FASTQ1
fastqc --outdir "$OUTDIR"/2 $FASTQ2
```

### RNAseq dataset

Running `FastQC v0.11.9`:

```bash
for FASTQ in $(ls *.fastq.gz);
 do
 echo $FASTQ;
 OUTDIR=`echo $FASTQ | sed 's/.fastq.gz/_fastqc/g'`;
 if [ ! -d $OUTDIR ];
  then
  mkdir $OUTDIR;
  fastqc -o $OUTDIR $FASTQ;
 fi;
done;
```

## Quality trimming

### 16S dataset - Cutadapt

Given that we observed low quality in general for in FastQC results, we decided to proceed to downstream analyses with the Forward reads only. `Cutadapt v4.5` was used to trim using minimum quality threshold of 20 in both read sides and a minimum length of 150bp for forward reads.

```bash
#!/bin/bash
#SBATCH --job-name=cutadapt_wallace2018_q20_150bp
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --output=cutadapt_q20_150bp_%A-%a.out
#SBATCH --error=cutadapt_q20_150bp_%A-%a.err
#SBATCH --mail-user=renatoacsantos@uga.edu
#SBATCH --array=1-592
#SBATCH --mail-type=ALL

cd $SLURM_SUBMIT_DIR

FASTQ1=`ls -1 /home/rc61809/16S_Wallace2018/RawReads/*_1.fastq.gz| head -n $SLURM_ARRAY_TASK_ID| tail -n1`
FASTQ2=`echo $FASTQ1 | sed 's/_1.fastq.gz/_2.fastq.gz/g'`
OUTDIR=`echo $FASTQ1 | cut -f6 -d'/' | sed 's/_1.fastq.gz//g' | sed 's/$/_cutadapt/g'`
OUTFASTQ1=`echo $FASTQ1 | cut -f6 -d'/'| sed 's/_1.fastq.gz/.out_1.fastq.gz/g'`
OUTFASTQ2=`echo $FASTQ2 | cut -f6 -d'/'| sed 's/_2.fastq.gz/.out_2.fastq.gz/g'`

if [ ! -d $OUTDIR ]; then
  mkdir $OUTDIR
fi

ml cutadapt/4.5-GCCcore-11.3.0  # Load software module

cutadapt -q 20,20 -m 150:0 --cores=8 -g TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG -G GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG -a CTGTCTCTTATA -A CTGTCTCTTATA -o $OUTDIR/$OUTFASTQ1 -p $OUTDIR/$OUTFASTQ2 $FASTQ1 $FASTQ2
```


### RNAseq dataset - TrimGalore

RNAseq was cleaned with `TrimGalore v0.6.10`:

```bash
for FASTQ in $(ls *.fastq.gz);
 do echo $FASTQ;
 PREFIX=`echo $FASTQ | sed 's/.fastq.gz//g'` ;
 OUTDIR=`echo $FASTQ | sed 's/.fastq.gz/_trim_galore/g'`;
 if [ ! -d $OUTDIR ]; then
  trim_galore --output_dir $OUTDIR --basename $PREFIX --cores 1 $FASTQ;
 fi;
done;
```

## Quantifying transcript expression

Expression was quantified against the transcriptome derived from representative transcripts of [Maize v5 from Phytozome](https://phytozome-next.jgi.doe.gov/info/Zmays_Zm_B73_REFERENCE_NAM_5_0_55). The original file (Zmays_833_Zm-B73-REFERENCE-NAM-5.0.55.transcript_primaryTranscriptOnly.fa.gz) was modified to leave only the transcript identifiers on FASTA headers (without descriptions).

### Indexing the transcriptome

```bash
salmon index --transcripts Zma2_rnas.fa --index index # maize v5
```

### Quantifying transcript expression

Using the trimmed reads from TrimGalore to quantify expression in `salmon v1.9`:

```bash
for SAMPLE in $(ls *trim_galore/*_trimmed.fq.gz);
 do
 OUTDIR=`echo $SAMPLE | cut -f1 -d'/' | sed 's/_trim_galore/_Zma2_quant/g'`;
 salmon quant --threads 6 -i /media/renato/SSD1TB/Projects/UGA_BEPE_RenatoSantos/RNAseq/maize_transcriptomes/Zmays_Zm_B73_REFERENCE_NAM_5_0_55/index -l A -r "$SAMPLE" -o "$OUTDIR"
done;
```


