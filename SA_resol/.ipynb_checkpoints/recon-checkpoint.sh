#!/bin/bash
#SBATCH --account=def-sponsor00
#SBATCH --job-name=recon
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --mem=50G
#SBATCH --output=%x-%j.out

module purge
module load openfoam/v2412

reconstructParMesh -constant   > log.reconstructParMesh 2>&1
reconstructPar -latestTime     > log.reconstructPar 2>&1
grep -A2 ahmed_body constant/polyMesh/boundary