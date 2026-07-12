#!/bin/bash

# Create the outsss directory if it doesn't exist
mkdir -p outsss

# Check if the outsss directory is not empty
if [ "$(ls -A outsss)" ]; then
    # Remove all files in the outsss directory
    rm -f outsss/*
fi

for bud in $(seq 1 1 3)
do
    for n in $(seq 1000 500 3000)
    do
        # Set a unique job name based on the parameters
        JOB_NAME="B${bud}N${n}"
        
        # Submit the job with parameters and log output/error to files in the outsss directory
        sbatch --export arg1=$bud,arg2=$n \
               --job-name=$JOB_NAME \
               -o outsss/${JOB_NAME}.out \
               -e outsss/${JOB_NAME}.err \
               ./submit.cmd
    done
done