#!/bin/bash

# Create the outsss directory if it doesn't exist
mkdir -p outsss

for dp in {1..3}
do
    for n in $(seq 2000 1000 8000)
    do
        # Set a unique job name based on the parameters
        JOB_NAME="L${dp}N${n}"
        
        # Submit the job with parameters and log output/error to files in the outsss directory
        sbatch --export arg1=$dp,arg2=$n \
               --job-name=$JOB_NAME \
               -o outsss/${JOB_NAME}.out \
               -e outsss/${JOB_NAME}.err \
               ./submit.cmd
    done
done