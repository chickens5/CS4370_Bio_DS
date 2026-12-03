#! /bin/bash

# EDIT THIS TO SHOW A DIFFERENT JOBNAME IF YOU LIKE
#SBATCH --job-name MY_JOB

#SBATCH -t 08:00:00
#SBATCH -n 1
#SBATCH --mem 4G
#SBATCH -o duo_screen.txt
#SBATCH --partition rss-class


input_file=/home/gajn9r/Desktop/CS4370/P4/P5/GSE120584_normalized_rev
executable=/home/gajn9r/Desktop/CS4370/P4/P5/duo_v.2.1/duo

num_samples=1601
num_analytes=2562
num_header_cols=1
num_header_rows=7
thresh=0.7

srun ${executable} ${input_file} ${input_file}_${thresh}.gml $num_samples $num_analytes $num_header_cols $num_header_rows ${thresh}
