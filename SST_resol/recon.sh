#!/bin/bash
#SBATCH --account=def-sponsor00
#SBATCH --job-name=vtk
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --mem=50G
#SBATCH --output=%x-%j.out

module purge; module load openfoam/v2412

reconstructParMesh -constant > log.reconstructParMesh 2>&1
reconstructPar -latestTime   > log.reconstructPar 2>&1
foamToVTK -latestTime -no-internal -patches '(ahmed_body)' -fields '(p U yPlus)' > log.foamToVTK 2>&1
du -sh VTK; diskusage_report | head -3