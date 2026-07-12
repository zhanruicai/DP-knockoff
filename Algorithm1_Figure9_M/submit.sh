#!/bin/bash

# Create the outsss directory if it doesn't exist
mkdir -p outsss

for m in $(seq 20 20 200)
do
    for budget in $(seq 1 1 3)
    do
        # Set a unique job name based on the parameters
        JOB_NAME="m${m}_dp${budget}"
        
        # Submit the job with parameters and log output/error to files in the outsss directory
        sbatch --export arg1=$m,arg2=$budget \
               --job-name=$JOB_NAME \
               -o outsss/${JOB_NAME}.out \
               -e outsss/${JOB_NAME}.err \
               ./submit.cmd
    done
done