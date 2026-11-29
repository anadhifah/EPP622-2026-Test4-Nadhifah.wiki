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
Create a folder to hold test 4 and work on this directory
```bash
mkdir test4
cd test4
```
Start with installing the software we will need
```bash
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq
```

Make a new directory for RNA QC
```bash
mkdir 01_fastqc
cd 01_fastqc 
```
Create the script 'fastqc.qsh' to work in slurm 
```bash
nano fastqc.qsh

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

# make output dir if it doesn't already exist
mkdir -p fastqc_output

# run fastqc on all files
fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

# summarize with multiqc
multiqc ./fastqc_output
```
run fastqc.qsh 
```
sbatch fastqc.qsh
```

copy to laptop
```
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/01_fastqc/multiqc_report.html .
```

Make a new directory for STAR
```bash
cd ..
mkdir 02_star
cd 02_star
```
making an index for the reference genome using slurm. Create the script 'index.qsh' to work in slurm 
```bash
nano index.qsh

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

mkdir -p Star_index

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
mapping reads using STAR. Create the script 'starmap.qsh' to work in slurm 
```bash
nano starmap.qsh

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
run starmap.qsh
```
sbatch starmap.qsh
```
run multiqc
```
multiqc .
mv multiqc_report.html multiqc_star.html
```
copy to laptop
```
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/02_star/multiqc_star.html .
```
Feature Counts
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
nano featureCounts.qsh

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
run multiqc
```bash
multiqc .
mv multiqc_report.html multiqc_count.html
```
copy to laptop
```
scp anadhif1@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/anadhif1/rnaseq/03_featureCounts/multiqc_count.html .
```

### Path to the stats file from the resulting VCF
```
/lustre/isaac24/proj/UTK0505/anadhif1/test3/03_cutesv/CherBrave3.vcf.stats.txt
```

Get the stats from SURVIVOR
```bash
SURVIVOR stats CherBrave3.vcf -1 -1 -1 CherBrave3.vcf.stats.txt
```

### Reflection 1
Compare your minimap2 mapping stats from the lab (chromosome 9 only) against the whole-genome run. Which stats are red flags now that you have something to compare them to? Cite the actual numbers.
Table 1. Statistics comparison
| Parameter | Chromosome 9 only | Whole genome |
| --- | --- | --- |  
| Reads unmapped | 225603 | 2030 |
| Reads MQ0 | 10973 | 2101 |
| Non-primary alignments | 6204293 | 1255712 |
| Supplementary alignments | 4331364 | 734111 |
| Bases mapped | 29656007719 | 32277981506 |
| Bases mapped (cigar) | 17978443922 | 32277981506 |
| Mismatches | 2221073767   | 1577390090 |
| Error rate | 1.235409e-01 | 4.921524e-02 |

Based on the table above, mapping against the whole genome gives overall better results compare to against the chromosome 9-only. In general, it reduces unmapped reads, non-primary alignments, supplementary alignments, mismatches, and error rates. Meanwhile, the number of mapped bases increases from 29656007719 to 32277981506. Additionally, the number of mismatches decreased from 2221073767 to 1577390090. These results suggest that the whole-genome reference provides more reliable results, making it a more suitable reference for downstream analyses.

### Reflection 2
How many SV calls on chromosome 9 did we get in lab, and how many do you get on chromosome 9 when you map to the whole genome? Break the comparison down by SV type. How do you interpret the change?

Table 2. Summary of SV 
| Sequence | Tot | DEL | DUP | INS | INV | TRA |
| --- | --- | --- | --- | --- | --- | --- | 
| Chr 9 | 30095 | 15608 | 529 | 13754 | 204 | 0 |
| Whole genome | 77886 | 41156 | 174 | 33394 | 334 | 2828 |

Table 3. General stats VCF stats against Chromosome 9
| Len | Del | Dup | Inv | INS | TRA | UNK |
| --- | --- | --- | --- | --- | --- | --- | 
| 0-50bp | 3892    | 0 | 3 | 3836 | 0 | 0 |
| 50-100bp | 3110 | 0 | 4 | 3030 | 0 | 0 |
| 100-1000bp | 5529 | 104 | 57 | 4115 | 0 | 0 |
| 1000-10000bp | 2411 | 338 | 73 | 2712 | 0 | 0 |
| 10000+bp | 666 | 87 | 67 | 61 | 0 | 0 |

Table 4. General stats VCF stats against whole genome
| Len | Del | Dup | Inv | INS | TRA | UNK
| --- | --- | --- | --- | --- | --- | --- | 
| 0-50bp | 14986 | 0 | 0 | 12933 | 2828 | 0 |
| 50-100bp | 9232 | 0 | 0 | 8181 | 0 | 0 |
| 100-1000bp | 9570 | 8 | 103 | 8405 | 0 | 0 |
| 1000-10000bp | 5589 | 79 | 97 | 3731 | 0 | 0 |
| 10000+bp | 1779 | 87 | 134 | 144 | 0 | 0 |

Table 5. Comparison between SV of Chromosome 9 from different mapping reference

| Chr   |  DEL   |  DUP    | INV   |  INS  |   TRA |
| --- | --- | --- | --- | --- | --- | 
| Only AppSpring_1.0.0_Hap1_Chr09 | 15608 | 529 | 204 | 13754 | 0 |
| Whole AppSpring_1.0.0_Hap1_Chr09 | 3349 | 13 | 19 | 2573 | 84 |

Based on the table 5, there are significant differences of SV called from Chromosome 9 only and from the whole genome. This suggests that mapping against chromosome 9 only can generate the false-positive SV calls. When reads are mapped against the whole genome, sequences from other chromosomes have alternative alignment locations. This can reduce the incorrect SV identification on chromosome 9. 

### Reflection 3
This result is surprising. We normally map long reads to a complete reference, but can you think of a situation where you would only have a partial reference? Would this level of mismapping lead you to an incorrect conclusion in that situation? There is no single right answer — give a well-reasoned perspective.

When there is only partial reference available, it does not always lead to the incorrect conclusion. In my opinion, partial reference is better than nothing available especially when we do not have any prior knowledge. At least, we still can get the results even though potentially contain bias. In this case, the most important thing is that we need to be careful to interpret the results so it does not lead to the overclaiming conclusion. It is better to always mention that further study is needed to improve the better results.





