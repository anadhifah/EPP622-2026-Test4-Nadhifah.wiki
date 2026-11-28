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

Make a new directory for minimap2
```bash
cd ..
mkdir 02_minimap2
cd 02_minimap2
```
Create the script 'minimap.sqh' to work in slurm 
```bash
nano minimap.qsh

#!/bin/bash
#SBATCH --job-name minimap2
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=08:00:00
#SBATCH --mem=60G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=anadhif1@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate svs

# Run minimap2 on two sequence sets
for FASTQ in /lustre/isaac24/proj/UTK0505/anadhif1/test3/01_fastplong/*trimmed.fq.gz
do

  # The */ matches any text ending with a forward slash.
  SAMPLE="${FASTQ##*/}"
  # second, remove trimmed.fq.gz from the file name
  SAMPLE="${SAMPLE%.trimmed.fq.gz}"

  # minimap2 memory is based on index size; samtools is memory per thread

  minimap2 \
  -a -x map-hifi \
  -t 7 \
  /lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta \
  $FASTQ \
  | samtools sort -@ 7 -m 6G -O BAM \
  -o $SAMPLE.bam

  samtools index $SAMPLE.bam
  samtools stats $SAMPLE.bam > $SAMPLE.stats.txt
  samtools coverage $SAMPLE.bam > $SAMPLE.coverage.txt
done
```

Run slurm minimap2.qsh
```bash
sbatch minimap2.qsh
```
### Path to the stats file from the resulting BAM
```
/lustre/isaac24/proj/UTK0505/anadhif1/test3/02_minimap2/CherBrave3.stats.txt
```

After finishing stem in minimap2, Make a new directory for CuteSV
```bash
cd ..
mkdir 03_cutesv
cd 03_cutesv
```

Create the script 'cutesv.qsh' to work in slurm 
```bash
nano cutesv.qsh

#!/bin/bash
#SBATCH --job-name cutesv
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=12:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=youruserid@vols.utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate svs

# Run cutesv on two sequence sets
for BAM in /lustre/isaac24/proj/UTK0505/username/test3/02_minimap2/*bam
do
 # The */ matches any text ending with a forward slash.
  SAMPLE="${BAM##*/}"
  # second, remove .bam from the file name
  SAMPLE="${SAMPLE%.bam}"

  # We need a working directory, separate for each sample, for cutesv
  mkdir -p ${SAMPLE}_workdir

  cuteSV \
  $BAM \
  /lustre/isaac24/proj/UTK0505/module3_data/reference_genome/AppSpring_1.0.0_Hap1.Chr.fasta \
  $SAMPLE.vcf \
  ${SAMPLE}_workdir \
  --max_cluster_bias_INS 1000 \
  --diff_ratio_merging_INS 0.9 \
  --max_cluster_bias_DEL 1000 \
  --diff_ratio_merging_DEL 0.5 \
  --genotype \
  --threads 8

done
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





