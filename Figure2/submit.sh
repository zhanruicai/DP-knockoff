#!/bin/bash

# Create the outsss directory if it doesn't exist
mkdir -p outsss

# Check if the outsss directory is not empty
if [ "$(ls -A outsss)" ]; then
    # Remove all files in the outsss directory
    rm -f outsss/*
fi

for p in $(seq 400 200 2000)
do
    for budget in $(seq 1 1 3)
    do
        # Set a unique job name based on the parameters
        JOB_NAME="case_${p}_${budget}"
        
        # Submit the job with parameters and log output/error to files in the outsss directory
        sbatch --export arg1=$p,arg2=$budget \
               --job-name=$JOB_NAME \
               -o outsss/${JOB_NAME}.out \
               -e outsss/${JOB_NAME}.err \
               ./submit.cmd
    done
done