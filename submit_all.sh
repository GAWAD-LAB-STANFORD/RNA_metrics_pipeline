#!/bin/bash
#
#SBATCH --job-name=DNA_RNA_submit_all
#SBATCH --cpus-per-task=2
#SBATCH --nodes=1
#SBATCH --time=6-23:00:00
#SBATCH --partition=cgawad
#SBATCH --mem=30G
#SBATCH --error=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_rna_submit_all_%a.err
#SBATCH --output=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_rna_submit_all_%a.out

while [ "$1" != "" ]; do
    case $1 in
        -p | --project )   shift
                           PROJECT=$1
                           ;;
	-r | --results_dir )   shift
				           RESULTS_DIR=$1
				           ;;
    -d | --data_dir )      shift
                           DATA_DIR=$1
                           ;;
    esac
    shift
done

#idea is to submit RNA and DNA prefix files ---> WGS pipeline seperately via SBATCH, get the job IDs and then make the submit_star dependent on the RNA one finishing

echo Data dir is : $DATA_DIR
echo Project is: $PROJECT
echo Resutls dir is: $RESULTS_DIR

sh /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/make_seed.sh $DATA_DIR
 
sbatch /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/submit_star.sh $DATA_DIR/seed.csv $RESULTS_DIR $DATA_DIR
