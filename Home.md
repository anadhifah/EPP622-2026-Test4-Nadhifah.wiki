Name: Ainun Nadhifah 

Server: Isaac

Repository URL: https://github.com/anadhifah/EPP622-2026-Test4-Nadhifah/wiki

## Setup

Log in to isaac 
```bash
ssh anadhif1@login1.isaac.utk.edu
```
Navigate to project directory
```bash
cd /lustre/isaac24/proj/UTK0505/anadhif1
```
Create a folder to hold test 4 (rnaseq) and work on this directory
```bash
mkdir rnaseq
cd rnaseq
```
Start with installing the software we will need
```bash
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq
```

## Quality Control
Make a new directory for quality control
```bash
mkdir 01_fastqc
cd 01_fastqc 
```
Create the script 'fastqc.qsh' to work in slurm 
```bash
nano fastqc.qsh #then write the script below

#!/bin/bash
#SBATCH --job-name fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=anadhif1@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Make output directory if it doesn't already exist
mkdir -p fastqc_output

# Run fastqc on all files
fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

# summarize with multiqc
multiqc ./fastqc_output
```
Run fastqc.qsh in slurm
```
sbatch fastqc.qsh
```
Rename the file so it is not confused with other multiqc report
```bash
mv multiqc_report.html multiqc_raw.html
```
### Full path to multiqc report for raw dataset
```
/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/01_fastqc/multiqc_raw.html
```
Copy the multiqc report to local directory in my computer
```bash
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/01_fastqc/multiqc_raw.html .
```

## Mapping with STAR
Make a new directory for STAR
```bash
cd ..
mkdir 02_star
cd 02_star
```
First, make an index for the reference genome using slurm. Create the script 'index.qsh' to work in slurm 
```bash
nano index.qsh #then write the script below

#!/bin/bash
#SBATCH --job-name star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=anadhif1@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# make output directory if it doesn't already exist
mkdir -p Star_index

# Run STAR
STAR \
--runMode genomeGenerate \
--genomeDir ./Star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
--runThreadN 8 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
--sjdbGTFtagExonParentTranscript Parent \
--sjdbGTFtagExonParentGene gene \
--sjdbGTFtagExonParentGeneName locus_tag \
--sjdbOverhang 149

```
### Full path of star index output
```
/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/Star_index
.
├── Genome
├── Log.out
├── SA
├── SAindex
├── chrLength.txt
├── chrName.txt
├── chrNameLength.txt
├── chrStart.txt
├── exonGeTrInfo.tab
├── exonInfo.tab
├── geneInfo.tab
├── genomeParameters.txt
├── sjdbInfo.txt
├── sjdbList.fromGTF.out.tab
├── sjdbList.out.tab
└── transcriptInfo.tab
```

Second, map reads using STAR. Create the script 'starmap.qsh' to work in slurm 
```bash
nano starmap.qsh #then write the script below

#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=anadhif1@vols.utk.edu
#SBATCH --mem=64G

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fastq.gz
do
    # Get R2 name by switching the _1 with _2, retaining the full path
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"

    STAR \
     --genomeDir ./Star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 8 \
     --outTmpDir ./tmp_${SAMPLE}

done
```
Run starmap.qsh in slurm
```bash
sbatch starmap.qsh
```
Run multiqc for STAR results
```bash
multiqc .

#Rename the file so it is not confused with other multiqc report
mv multiqc_report.html multiqc_star.html 
```
### Full path to multiqc report for raw dataset
```
/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/multiqc_star.html
```
Copy multiqc report to local directory in my computer
```
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/multiqc_star.html .
```
## featureCounts: Counting how many reads belong to each gene
Install the software we will need
```
conda install subread
```

Make a new directory for Feature Counts
```bash
cd ..
mkdir 03_featureCounts
cd 03_featureCounts
```
Create the script 'featureCounts.qsh' to work in slurm 
```bash
nano featureCounts.qsh #then write the script below

#!/bin/bash
#SBATCH --job-name ftrCnts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=anadhif1@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for BAM in /lustre/isaac24/proj/UTK0505/YOURUSERID/rnaseq/2_star/*bam
do

    # Build a short sample name. ../02_star/Col_0h_rep1Aligned.sortedByCoord.out.bam
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    echo "$BAM $SAMPLE"

    featureCounts \
    -p \
    -s 2 \
    -T 8 \
    -t gene \
    -g ID \
    -F GTF \
    -a /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
    -o ${SAMPLE}.counts.txt \
    $BAM
done
```
run slurm
```
sbatch featureCounts.qsh
```
run multiqc for featureCounts results
```bash
multiqc .

#Rename the file so it is not confused with other multiqc report
mv multiqc_report.html multiqc_count.html
```
copy to laptop
```
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/03_featureCounts/multiqc_count.html .
```


