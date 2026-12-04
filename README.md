# Post processing scripts

See the merged_codes folder in post_processing for the post-processing scripts, which generate:

### 1. Pressure coefficient distribution over the slant -- plot_cp_complete.py

### 2. Streamwise velocity profiles along the slant -- plot_ux_complete.py

### 3. Root-mean-square velocity fluctuations and turbulent kinetic energy -- plot_rmsk_complete.py

All "complete" scripts plot wall-function results directly from the simulation files in the respective case folders
(from a folder in each case file called "VTK", which contains the output of the simulation in ascii format),
along with experimental results from Lienhart et al. (from the ERCOFTAC database), which are stored in the ahmed25_cp_slant.csv
and ahmed_25_ida.csv folders in the merged_codes folder, and the wall-resolved results in csv format, which are stored in the 
sa_res and sst_res folders in post_processing.

The run logs folder contains the convergence_plots.py script, which takes the residual and drag coefficient data from the
run log of each simulation (stored within the same folder) and generates a plot of residual and drag coefficient convergence.

## Requirements

The scripts use Python 3 and the following libraries:

- NumPy
- Matplotlib
- Pandas (for scripts that read CSV files)
- Python standard library modules where required
