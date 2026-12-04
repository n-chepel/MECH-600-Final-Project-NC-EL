#!/bin/bash
#SBATCH --account=def-sponsor00     # your course allocation
#SBATCH --job-name=foam      # a name you will recognise in the queue
#SBATCH --time=08:00:00         # walltime HH:MM:SS
#SBATCH --ntasks=16              # 4 MPI ranks  ==  4 subdomains
#SBATCH --mem-per-cpu=6G        # memory per rank
#SBATCH --output=%x-%j.out      # log file named <job-name>-<jobid>.out

unset SLURM_MEM_PER_NODE
module load openfoam/v2412      # make the OpenFOAM commands available

srun --export=ALL simpleFoam -parallel    # run the solver across the 8 ranks
#reconstructPar -latestTime      # merge the final result back into one case