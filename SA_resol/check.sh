#!/bin/bash
#SBATCH --account=def-sponsor00
#SBATCH --job-name=check
#SBATCH --time=00:30:00
#SBATCH --ntasks=16
#SBATCH --mem-per-cpu=6G
#SBATCH --output=%x-%j.out

unset SLURM_MEM_PER_NODE
module load openfoam/v2412
srun --export=ALL checkMesh -parallel -constant > log.checkMesh 2>&1 || true

grep -q ahmed_body processor0/constant/polyMesh/boundary && echo "ahmed_body: OK"
grep -E "FATAL|cells:|hexahedra:|prisms:|Max aspect|non-orthogonality Max|Max skewness|\*\*\*|Mesh OK|Failed" log.checkMesh