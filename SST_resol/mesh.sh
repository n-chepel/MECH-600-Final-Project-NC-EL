#!/bin/bash
#SBATCH --account=def-sponsor00     # your course allocation
#SBATCH --job-name=mesh      # a name you will recognise in the queue
#SBATCH --time=00:30:00         # walltime HH:MM:SS
#SBATCH --ntasks=16              # 4 MPI ranks  ==  4 subdomains
#SBATCH --mem-per-cpu=6G        # memory per rank
#SBATCH --output=%x-%j.out      # log file named <job-name>-<jobid>.out

unset SLURM_MEM_PER_NODE
python3 generate_ahmed_body.py

module load openfoam/v2412      # make the OpenFOAM commands available
. $WM_PROJECT_DIR/bin/tools/RunFunctions

# create 0.orig from 0 once (adds the processor-boundary include)
if [ ! -d 0.orig ]; then
    cp -r 0 0.orig
    sed -i '/^boundaryField/{n;s/^{/{\n    #includeEtc "caseDicts\/setConstraintTypes"/}' 0.orig/*
fi

blockMesh
surfaceFeatureExtract
decomposePar -force             # split the case into processor0/ ... processor7/

srun --export=ALL snappyHexMesh -overwrite -parallel > log.snappy 2>&1      
#reconstructParMesh -constant    
#rm -rf processor*
#checkMesh
restore0Dir -processor             # divide into precessors

#mpirun -np $SLURM_NTASKS simpleFoam -parallel    # run the solver across the 8 ranks