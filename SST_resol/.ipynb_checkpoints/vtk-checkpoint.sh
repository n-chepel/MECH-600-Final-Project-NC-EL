#!/bin/bash
#SBATCH --account=def-sponsor00
#SBATCH --job-name=vtk
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --mem=50G
#SBATCH --output=%x-%j.out

module purge; module load openfoam/v2412

foamToVTK -ascii -latestTime > log.foamToVTK 2>&1
ls VTK/*/