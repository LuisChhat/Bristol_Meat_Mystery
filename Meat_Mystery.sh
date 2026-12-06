#!/bin/bash
#SBATCH --job-name=meat_mystery_alignment_job
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=1:00:00
#SBATCH --mem=1000M
#SBATCH --account=bisc040764
echo "Mystery Meat Job!"
clustalo -i ~/Mystery_Meat_Data/all_sequences.fasta -o ~/Mystery_Meat_Data/aligned_sequences.fasta
echo "Running on host $(hostname)"
echo "Started on $(date)"
echo "Directory is $(pwd)"
echo "Slurm job ID is ${SLURM_JOBID}"
echo "This job runs on the following machines:"
echo "${SLURM_JOB_NODELIST}"
echo "Ended on: $(date)"

