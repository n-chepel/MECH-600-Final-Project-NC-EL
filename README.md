# MECH-600 Final Project: RANS Modelling of Flow Around an Ahmed Body

**Authors:** Natasha Chepel, Edmund Lu  
**Course:** MECH-600, McGill University

## Overview
This repository contains OpenFOAM simulation cases for RANS modelling of turbulent flow around a 25° Ahmed body. Several turbulence models and mesh resolutions are compared.

## Case Structure

| Folder | Turbulence Model | Mesh |
|--------|-----------------|------|
| `Lien_func/` | Lien cubic k-ε | Wall Function |
| `SA_func/` | Spalart-Allmaras | Wall Function |
| `SST_func/` | k-ω SST | Wall Function |
| `SST_func_Coarse/` | k-ω SST | Coarse Wall Function |
| `SST_func_Fine/` | k-ω SST | Fine Wall Function |
| `SA_resol/` | Spalart-Allmaras | Resolved |
| `SST_resol/` | k-ω SST | Resolved |
| `post_processing/` | n/a | Post-processing scripts |

## How to Run

```bash
# For wall function case
sbatch job.sh

# For wall resolved case, execute once the previous step finishes
sbatch mesh.sh
sbatch check.sh
sbatch foam.sh
sbatch recon.sh
sbatch vtk.sh
```

See `post_processing/merged_codes/` for post-processing scripts, which generate:

1. **Pressure coefficient distribution over the slant** — `plot_cp_complete.py`
2. **Streamwise velocity profiles along the slant** — `plot_ux_complete.py`
3. **RMS velocity fluctuations and turbulent kinetic energy** — `plot_rmsk_complete.py`

All `_complete` scripts plot wall-function results directly from the `VTK/` folder in each case directory, along with:
- Experimental results from Lienhart et al. (ERCOFTAC database), stored in `ahmed25_cp_slant.csv` and `ahmed_25_ida.csv` in `merged_codes/`
- Wall-resolved results in CSV format, stored in `sa_res/` and `sst_res/` in `post_processing/`

The `run_logs/` folder contains `convergence_plots.py`, which reads residual and drag coefficient data from each simulation's run log and generates convergence plots.

### Requirements

Python 3 with the following libraries:
- NumPy
- Matplotlib
- Pandas (for scripts that read CSV files)
- Python standard library modules where required

## Notes
- Large mesh files (`constant/polyMesh/`), decomposed processor folders, and time-step results are excluded from this repository via `.gitignore`.
- Initial conditions are in `0/` (or `0.orig/` where applicable).
EOF
