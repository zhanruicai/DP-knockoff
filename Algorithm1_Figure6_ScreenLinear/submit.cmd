#!/bin/bash -l

#SBATCH --job-name=linear # Job name
##SBATCH --mail-user=zhanruic@hku.hk # Update your email address
##SBATCH --partition=intel # Specific Partition (intel/amd)
##SBATCH --qos=normal # Specific QOS (debug/normal/long)
#SBATCH --time=48:00:00 # Wall time limit (days-hrs:min:sec)
#SBATCH --nodes=1        # Still 1 node
#SBATCH --ntasks=1       # Only 1 R session
#SBATCH --cpus-per-task=8   # <<< Allocate 8 cores for parallel foreach
#SBATCH --mem-per-cpu=4G        # 4 GB RAM per core
#SBATCH --output=%x.out.%j
#SBATCH --error=%x.err.%j

#####################################################################################
echo "SLURM_NTASKS : $SLURM_NTASKS"
echo "SLURM_JOB_NUM_NODES : $SLURM_JOB_NUM_NODES"
echo "SLURM_CPUS_PER_TASK : $SLURM_CPUS_PER_TASK"
echo "SLURM_CPUS_ON_NODE : $SLURM_CPUS_ON_NODE"
###################################################################################

cd ${SLURM_SUBMIT_DIR}
OUTFILE=${SLURM_JOB_NAME}.${SLURM_JOBID}
echo ===========================================================
echo "Job Start Time is `date "+%Y/%m/%d -- %H:%M:%S"`"

module load gsl/gcc/2.7.1
module load R/4.2.1

# Pass only one argument (sample size n)
R CMD BATCH "--args $arg_n" ./main0.R

echo "Job Finish Time is `date "+%Y/%m/%d -- %H:%M:%S"`"

exit 0
