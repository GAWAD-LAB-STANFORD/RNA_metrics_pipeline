#!/bin/bash
#
#SBATCH --job-name=submit_star 
#SBATCH --cpus-per-task=1 
#SBATCH --nodes=1 
#SBATCH --time=5:00:00 
#SBATCH --partition=cgawad
#SBATCH --error=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_star_submit_%a.err
#SBATCH --output=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_star_submit_%a.out

#Requires a comma seperated csv file as a seed file, first column is R1 fastq full name with file extension, second column is R2, 3rd is prefix unique
#to that file (not important to cut off suffix but makes it more readable

#make sure to have HTseq installed before running (ml python/3.9.0 \ pip install --user HTseq)

#also make sure refFlat.txt is in your data directory


export data_directory=`pwd`
seed=$1
result_directory=$2
data_directory=$3

echo seed is $seed

mkdir -p /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn 
mkdir -p $result_directory
cd $result_directory

rsync -a /oak/stanford/groups/cgawad/Wet_Lab_Tech_Development/DNA_RNA/220815_DNARNA/refFlat.txt $data_directory
rsync -a /oak/stanford/groups/cgawad/Wet_Lab_Tech_Development/DNA_RNA/220815_DNARNA/ribosomal.interval_list $data_directory
num_samples=$(cat $seed | wc -l)

arr_start=1
arr_end=$num_samples

#echo $data_directory
#echo $filename
#echo $result_directory

sbatch -J "cgawad_array[$arr_start-$arr_end]" --job-name=RNA_Count --array=$arr_start-$arr_end /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/STAR_HTSeq.sh $data_directory $seed $result_directory
