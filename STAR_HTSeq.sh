#!/bin/bash
#SBATCH --error=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_HTstar_%a.err
#SBATCH --output=/oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/logs/slurm-%A_HTstar_%a.out
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --partition=cgawad
#SBATCH --nodes=1
#SBATCH --time=4-00:00:00
#SBATCH --job-name=star_align

VERSION=0.1
echo Version $VERSION
START_TIME=$(date +%s)
echo -e "START: $(date)"

#input arguments from submit_star.sh
DATA_DIRECTORY=$1
SEEDFILE=$2
RESULT_DIRECTORY=$3

#variable checks
echo "DATA_DIRECTORY ----> "$DATA_DIRECTORY
echo "RESULT_DIRECTORY --> "$RESULT_DIRECTORY
echo "SEEDFILE ----------> "$SEEDFILE
echo "JOBINDEX ----------> "$SLURM_ARRAY_TASK_ID

#assigning environmental variables
export STAR_INDEX=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/hg38_STAR_index/
export PYTHONPATH=/home/users/cgawad/.local/lib/python3.9/site-packages/
export GTF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/gencode.v39.annotation.gtf
export GFF=/oak/stanford/groups/cgawad/Reference_Files/GATK_Resource_Bundle_hg38/gencode.v39.annotation.gff3
export picard=/oak/stanford/groups/cgawad/Sequencing_Analysis_Tools/picard

#extracting read name and file prefix from seed file
#This version of the file is slightly different and uses csv's as a seed file instead of tsv's
READ1_FASTQ=$(cat ${SEEDFILE} | head -n $SLURM_ARRAY_TASK_ID | tail -n 1 | cut -d "," -f 1)
READ2_FASTQ=$(cat ${SEEDFILE} | head -n $SLURM_ARRAY_TASK_ID | tail -n 1 | cut -d "," -f 2)
PREFIX=$(cat ${SEEDFILE} | head -n $SLURM_ARRAY_TASK_ID | tail -n 1 | cut -d "," -f 3)

READ1_FASTQ=${READ1_FASTQ%.fastq.gz}
READ2_FASTQ=${READ2_FASTQ%.fastq.gz}
echo READ1 = ${READ1_FASTQ}
echo Prefix = ${PREFIX}

date

#loading modules
ml python/3.9.0 java
ml biology samtools star/2.5.4b

##making directory on scratch, copying data over, and changing to that directory
#mkdir -p $SCRATCH/$SLURM_JOB_ID.$PREFIX
#date
#echo copying data over to Scratch
#cp ${PREFIX}*.fastq.gz $SCRATCH/$SLURM_JOB_ID.$PREFIX
#date
#echo copying complete
#cd $SCRATCH/$SLURM_JOB_ID.$PREFIX

mkdir -p $RESULTS_DIRECTORY
cd $DATA_DIRECTORY

pwd

head -n300000 ${READ1_FASTQ}.fastq.gz > ${READ1_FASTQ}.sub.fastq.gz
head -n300000 ${READ2_FASTQ}.fastq.gz > ${READ2_FASTQ}.sub.fastq.gz 

# star alignment of fastq to bam
echo "### Aligning fastqs - RNA data specified ###"
STAR --genomeDir $STAR_INDEX \
    --readFilesIn ${READ1_FASTQ}.sub.fastq.gz ${READ2_FASTQ}.sub.fastq.gz \
    --readFilesCommand zcat \
    --runThreadN 2 \
    --outFileNamePrefix $PREFIX. \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --outSAMattributes Standard
date
echo STAR finished aligning

#indexing bam with samtools
date
echo indexing bam
samtools index $PREFIX.Aligned.sortedByCoord.out.bam
echo indexing done
date

#creating count matrix from bam with HTSeq
date
echo starting HTSeq
htseq-count -m union \
        -r pos \
        -i gene_name \
        -a 10 \
        --stranded=no \
        $PREFIX.Aligned.sortedByCoord.out.bam \
        $GTF > $PREFIX.counts
echo STAR Finished HTSeq
date

## make the features.tsv now for use in Seurat/Scanpy

echo STARTING FEATURE.TSV GENERATION NOW

cat $GTF | awk 'BEGIN{FS="\t"}{split($9,a,";"); if($3~"gene") print a[1]"\t"a[3]"\t"$1":"$4"-"$5"\t"a[5]"\t"$7}' | sed 's/gene_id "//' | sed 's/gene_id "//' | sed 's/gene_biotype "//'| sed 's/gene_name "//' | sed 's/gene_biotype "//' | sed 's/"//g' | sed 's/ //g' | sed '1igene_id\tGeneSymbol\tChromosome\tClass\tStrand' > gene_annotation_table.txt

cat gene_annotation_table.txt | awk '{ print $2 }' > features.tsv

echo cleaning up
date

java -jar $picard/picard.jar CollectRnaSeqMetrics \
      I=$PREFIX.Aligned.sortedByCoord.out.bam \
      O=$PREFIX.RNA_Metrics \
      REF_FLAT=$DATA_DIRECTORY/refFlat.txt \
      STRAND_SPECIFICITY=NONE \
      RIBOSOMAL_INTERVALS=$DATA_DIRECTORY/ribosomal.interval_list


awk '$2>0' $PREFIX.counts | wc -l > $PREFIX.genes

head -n -5 $PREFIX.counts | awk -F'\t' '{sum+=$2;} END{print sum;}' > $PREFIX.total_counts

FILES=$(ls -t -v *.counts | tr '\n' ' ');
awk 'NF > 1{ a[$1] = a[$1]"\t"$2} END {for( I in a ) print I a[i]}' $FILES > merged.tmp

#move everything over to the results directory
mv $DATA_DIRECTORY/*.bam $RESULTS_DIRECTORY/
mv $DATA_DIRECTORY/*genes $RESULTS_DIRECTORY/
mv $DATA_DIRECTORY/*counts $RESULTS_DIRECTORY/
mv $DATA_DIRECTORY/*tsv $RESULTS_DIRECTORY/
mv $DATA_DIRECTORY/*.txt $RESULTS_DIRECTORY/
mv $DATA_DIRECTORY/*list $RESULT_DIRECTORY/
rm $DATA_DIRECTORY/newfile.tsv
mv $DATA_DIRECTORY/*mtx $RESULTS_DIRECTORY/


cd $RESULTS_DIRECTORY

mkdir -p feature_matrix
mv features.tsv feature_matrix/
mv barcodes.tsv feature_matrix/
mv matrix.tsv feature_matrix/
mv matrix.mtx feature_matrix/

#combine everything into one file by using python script
ml python/3.9
ml py-numpy/1.20.3_py39
ml py-pandas/1.3.1_py39
ml py-scipy/1.6.3_py39

python3 /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/counts2matrix.py $RESULTS_DIR $RESULTS_DIR

python3 /oak/stanford/groups/cgawad/Scripts/RNA_Metrics_Pipeline_Shawn/rna_metrics_merger.py --output_dir $RESULT_DIRECTORY --star_dir $RESULT_DIRECTORY --results_dir $RESULT_DIRECTORY

#cleaning up and copying bam and count matrix back to oak result directory
#cp *bam $RESULT_DIRECTORY
#cp *counts $RESULT_DIRECTORY
#cp *genes $RESULT_DIRECTORY
#cp *Metrics $RESULT_DIRECTORY
#rm -rf $SCRATCH/$SLURM_JOBID.$PREFIX

echo done
date
