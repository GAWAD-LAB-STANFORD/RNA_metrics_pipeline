#!/bin/bash
#
#SBATCH --job-name=make_seed
#SBATCH --output=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm_%A_make_seed_%a.err

results_dir=$1

cd $results_dir

>seed.csv
>barcodes.tsv

for i in $(find $results_dir -name "RNA*L001_R1_001.fastq.gz" -o -name "*cDNA*L001_R1_001.fastq.gz" -exec basename {} \;); do
  w=${i#./}
  echo "${w},${w%L001_R1_001.fastq.gz}L001_R2_001.fastq.gz,${w%*L001_R1_001.fastq.gz}" >> seed.csv
  echo ${w%*_L001_R1_001.fastq.gz} >> barcodes.tsv
done
