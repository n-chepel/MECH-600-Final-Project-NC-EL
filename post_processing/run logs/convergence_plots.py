import re
import matplotlib.pyplot as plt
import numpy as np
import os

# Load custom style
try:
    plt.style.use('myStyleNC.mplstyle')
except FileNotFoundError:
    print("Warning: myStyleNC.mplstyle not found. Using default style.")

# List of files and their corresponding titles
mesh_cases = [
    # ("log_sst_fine.out", "Fine Mesh"),
    ("log_sst_baseline.out", "Medium Mesh"),
    # ("log_sst_coarse.out", "Coarse Mesh"),
    # ("log_sa_func.out", "SA Wall Functions"),
    # ("log_liencubic_func.out", "Lien Cubic Functions"),
    # ("log_sst_res.out", "SST Wall Resolved"),
    # ("log_sa_res.out", "SA Wall Resolved"),
]

for log_file, mesh_name in mesh_cases:
    if not os.path.exists(log_file):
        print(f"Skipping {log_file} (file not found).")
        continue

    print(f"\nProcessing {mesh_name} ({log_file})...")

    iterations = []
    res_Ux = []
    res_p = []
    continuity = []
    cd_values = []

    time_pattern = re.compile(r"^Time = (\d+)")
    ux_pattern = re.compile(r"Solving for Ux, Initial residual = ([\d\.eE+-]+)")
    p_pattern = re.compile(r"Solving for p, Initial residual = ([\d\.eE+-]+)")
    cont_pattern = re.compile(r"time step continuity errors : sum local = ([\d\.eE+-]+)")
    cd_pattern = re.compile(r"Cd:\s+([\d\.eE+-]+)")

    current_iter = None
    p_found_this_iter = False 

    with open(log_file, 'r') as f:
        for line in f:
            time_match = time_pattern.search(line)
            if time_match:
                current_iter = int(time_match.group(1))
                p_found_this_iter = False 
                continue
                
            ux_match = ux_pattern.search(line)
            if ux_match and current_iter is not None:
                res_Ux.append(float(ux_match.group(1)))
                continue
                
            p_match = p_pattern.search(line)
            if p_match and current_iter is not None and not p_found_this_iter:
                res_p.append(float(p_match.group(1)))
                p_found_this_iter = True 
                continue
                
            cont_match = cont_pattern.search(line)
            if cont_match and current_iter is not None:
                continuity.append(float(cont_match.group(1)))
                continue
                
            cd_match = cd_pattern.search(line)
            if cd_match and current_iter is not None:
                cd_values.append(float(cd_match.group(1)))
                iterations.append(current_iter)

    # --- STATISTICS FOR LAST 500 ITERATIONS ---
    last_500_cd = cd_values[-500:]
    final_cd_mean = np.mean(last_500_cd)
    final_cd_max = np.max(last_500_cd)
    final_cd_min = np.min(last_500_cd)

    spread = final_cd_max - final_cd_min
    pct_err_upper = ((final_cd_max - final_cd_mean) / final_cd_mean) * 100
    pct_err_lower = ((final_cd_mean - final_cd_min) / final_cd_mean) * 100

    # --- TERMINAL OUTPUT ---
    print("="*50)
    print(f"{mesh_name} - $C_D$ Convergence Statistics (Last 500 Iterations)")
    print("="*50)
    print(f"Nominal $C_D$ (Mean) : {final_cd_mean:.5f}")
    print(f"Maximum $C_D$        : {final_cd_max:.5f}  (+{pct_err_upper:.3f}% from mean)")
    print(f"Minimum $C_D$        : {final_cd_min:.5f}  (-{pct_err_lower:.3f}% from mean)")
    print(f"Total Spread         : {spread:.5f}")
    print("="*50)

    # --- PLOTTING ---
    fig, ax1 = plt.subplots(figsize=(10, 6))

    # Left Axis: Residuals (Colors handled by myStyleNC.mplstyle)
    ax1.set_xlabel('Iteration', fontsize=20)
    ax1.set_ylabel('Residuals / Continuity Error', fontsize=20)
    ax1.semilogy(iterations, res_Ux, label='$U_x$ Residual', linewidth=1.5, alpha=0.8)
    ax1.semilogy(iterations, res_p, label='$p$ Residual', linewidth=1.5, alpha=0.8)
    ax1.semilogy(iterations, continuity, label='Continuity Error', linewidth=1.5, linestyle='--', alpha=0.8)
    ax1.tick_params(axis='y')
    ax1.grid(True, which="both", ls="--", alpha=0.5)
    
    # Y-limits for Left Axis (Adjust these if your residuals go lower than 1e-5)
    # ax1.set_ylim(1e-6, 1e-2) 

    # Right Axis: Drag Coefficient (Forced Red)
    ax2 = ax1.twinx() 
    color_cd = 'tab:red'
    ax2.set_ylabel('Drag Coefficient ($C_D$)', color=color_cd, fontsize=20)
    ax2.plot(iterations, cd_values, label='$C_D$', color=color_cd, linewidth=2.0)
    ax2.tick_params(axis='y', labelcolor=color_cd)

    ax1.tick_params(axis='both', which='major', labelsize=16)
    ax2.tick_params(axis='y', which='major', labelsize=16)
    
    # Plot the mean line
    ax2.axhline(y=final_cd_mean, color='black', linestyle=':', alpha=0.7, 
                label=f'Mean $C_D$: {final_cd_mean:.4f}')

    # Y-limits for Right Axis (Adjust these based on your coarse/fine mesh results)
    # This will center the view on the converged value while still showing some of the drop
    ax2.set_ylim(0.0, 0.5) 

    # Combine legends
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(
    lines1 + lines2,
    labels1 + labels2,
    loc='upper right',
    fontsize=18
)
    # plt.title(f'Solver Convergence History ({mesh_name})', fontsize=14)
    plt.tight_layout()

    # Save plot
    output_plot = f'convergence_plot_{mesh_name.lower().replace(" ", "_")}.png'
    plt.savefig(output_plot, dpi=300)
    plt.close(fig) # Close the figure to free memory before the next loop
    print(f"Plot saved as {output_plot}\n")