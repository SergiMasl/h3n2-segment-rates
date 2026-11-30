#!/bin/bash 
#SBATCH --job-name=k2_binf63501
#SBATCH --partition=Centaurus 
#SBATCH --cpus-per-task=8 
#SBATCH --mem=96G 
#SBATCH --time=01:00:00 
#SBATCH --output=k2_%j.out 
#SBATCH --error=k2_%j.err 

module load fastplong/0.4.1

fastplong --help | head -40    
S=VNC003 fastplong -i $READS/${S}_barcode01.fastq.gz -o ${S}.trim.fastq.gz \
  --adapter_sequence AAGAAAGTTGTCGGTGTCTTTGTG \
  --thread 4 -h ${S}_fastplong.html -j ${S}_fastplong.json
    
seqkit stats $READS/${S}_barcode01.fastq.gz ${S}.trim.fastq.gz seqkit locate -p AAGAAAGTTGTCGGTGTCTTTGTG ${S}.trim.fastq.gz | wc -l