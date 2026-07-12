#!/bin/bash

mkdir -p outsss

for n in $(seq 1000 1000 5000)
do
    JOB_NAME="Lin${n}"
    
    sbatch --export=arg_n=$n \
           --job-name=$JOB_NAME \
           -o outsss/${JOB_NAME}.out \
           -e outsss/${JOB_NAME}.err \
           ./submit.cmd
done
