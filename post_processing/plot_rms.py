import os
import xml.etree.ElementTree as ET
import csv
import numpy as np
import matplotlib.pyplot as plt

# --- Load your custom style ---
style_path = os.path.expanduser("~/scratch/myStyleNC.mplstyle")
if os.path.exists(style_path):
    plt.style.use(style_path)
else:
    print(f"WARNING: Could not find {style_path}. Using default style.")

# --- Parameters ---
U_b = 40.0
H_body = 0.288
x1, y1, z1 = 0.8436, 0.0, 0.3377   # top of slant
x2, y2, z2 = 1.0456, 0.0, 0.2425   # bottom of slant = rear edge
n_points = 50
max_height = 0.14                  # [m] vertical height above the surface

EXP_CSV = "ahmed_25_lda.csv"       
EXP_STATIONS = [-212, -112, -12, 88, 188]   # Requested stations

cases = {
    "SST":  "../SST_func/VTK/SST_func_3000/internal.vtu",
    "SA":   "../SA_func/VTK/SA_func_3000/internal.vtu",
    "EASM": "../EASM_func/VTK/EASM_func_3000/internal.vtu",
}

# --- Read VTK function ---
def read_vtu(filepath):
    tree = ET.parse(filepath)
    root = tree.getroot()
    points, U, k = None, None, None
    for piece in root.iter():
        if not piece.tag.endswith('Piece'): continue
        for child in piece:
            tag = child.tag.split('}')[-1]
            if tag == 'Points':
                for da in child:
                    if da.tag.endswith('DataArray'):
                        points = np.fromstring(da.text.strip(), sep=' ').reshape(-1, 3)
            elif tag in ('PointData', 'CellData'):
                for da in child:
                    if da.tag.endswith('DataArray'):
                        if da.get('Name') == 'U':
                            U = np.fromstring(da.text.strip(), sep=' ').reshape(-1, 3)
                        elif da.get('Name') == 'k':
                            k = np.fromstring(da.text.strip(), sep=' ')
    return points, U, k

def sample_data(query_xyz, data_xyz, U, k):
    out_u, out_v, out_w = [], [], []
    for t in query_xyz:
        d2 = np.sum((data_xyz - t)**2, axis=1)
        idx = np.argpartition(d2, 4)[:4]
        d = np.sqrt(d2[idx])
        w = 1.0 / (d + 1e-12)
        w /= w.sum()
        
        if k is not None:
            k_val = np.sum(k[idx] * w)
        else:
            k_val = 0.0
            
        # RANS models don't output urms directly. We use the isotropic assumption:
        # u_rms = v_rms = w_rms = sqrt(2/3 * k)
        rms_val = np.sqrt(2.0 * max(0.0, k_val) / 3.0)
        
        out_u.append(rms_val)
        out_v.append(rms_val)
        out_w.append(rms_val)
    return np.array(out_u), np.array(out_v), np.array(out_w)

# --- Read the "symmetry plane y=0" section of the CSV ---
def load_bl_profiles(path):
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        lines = fh.readlines()
    
    # 1. Find where the symmetry plane section starts and ends
    start_idx = -1
    end_idx = len(lines)
    for i, line in enumerate(lines):
        if "symmetry plane y=0" in line.lower():
            start_idx = i + 1  # Start reading on the next line
        if "boundary layer" in line.lower():
            end_idx = i
            break
            
    if start_idx == -1:
        raise ValueError("Could not find 'symmetry plane y=0' section in CSV.")

    # 2. Parse the specific block of lines
    block_lines = lines[start_idx:end_idx]
    
    # Determine delimiter
    head = next((l for l in lines if "x[mm]" in l), "")
    delim = max([",", ";", "\t"], key=head.count)

    def num(cell):
        cell = cell.strip()
        if delim != ",":  # Handle decimal commas
            cell = cell.replace(",", ".")
        try: return float(cell)
        except ValueError: return None

    prof = {}
    for line in block_lines:
        row = line.strip().split(delim)
        if len(row) < 9: continue
        
        x_val = num(row[0])
        y_val = num(row[1])
        z_val = num(row[2])
        
        # We only want the y=0 plane (which it is) and valid data
        if x_val is not None and z_val is not None:
            urms = num(row[6])
            vrms = num(row[7])
            wrms = num(row[8])
            
            if urms is not None:
                if x_val not in prof:
                    prof[x_val] = []
                
                # Fallbacks in case some columns are blank
                if vrms is None: vrms = 0.0
                if wrms is None: wrms = 0.0
                
                prof[x_val].append((z_val, urms, vrms, wrms))

    # Sort the lists by z-coordinate to ensure clean plotting
    for k in prof:
        prof[k].sort(key=lambda x: x[0])
        
    return {k: np.array(v) for k, v in prof.items()}

def z_surface(x):
    if x <= x1: return z1
    return z1 + (x - x1) * (z2 - z1) / (x2 - x1)

exp = load_bl_profiles(EXP_CSV)
print("Stations found in CSV:", sorted(exp.keys()))

# --- Load data ---
data = {}
for name, path in cases.items():
    print(f"Loading {name}...")
    try:
        pts, U, k = read_vtu(path)
        data[name] = (pts, U, k)
    except Exception as e:
        print(f"  Failed to load {name}: {e}")

# --- Create a composite plot with a 3x5 grid ---
fig, axes = plt.subplots(nrows=3, ncols=5, figsize=(20, 12), sharex=True)
axes = axes.flatten() 

master_handles = []
master_labels = []
var_names = ["urms", "vrms", "wrms"]

for col_idx, st in enumerate(EXP_STATIONS):
    x_line = x2 + st / 1000.0
    zs = z_surface(x_line)

    h = np.linspace(0.0, max_height, n_points)
    line_points = np.column_stack([np.full(n_points, x_line),
                                   np.zeros(n_points),
                                   zs + h])

    # Get Experimental Data for this station
    if float(st) not in exp:
        print(f"Warning: Station {st} not found in extracted CSV data.")
        continue
        
    e = exp[float(st)]
    h_exp = e[:, 0] / 1000.0 - zs
    keep = h_exp <= max_height

    for row_idx, var in enumerate(var_names):
        ax = axes[row_idx * 5 + col_idx]
        
        # RANS Models
        for name in cases.keys():
            if name not in data: continue
            pts, U, k = data[name]
            U_rms, V_rms, W_rms = sample_data(line_points, pts, U, k)
            
            if var == "urms": plot_val = U_rms
            elif var == "vrms": plot_val = V_rms
            else: plot_val = W_rms

            line, = ax.plot(plot_val / U_b, h / H_body, label=name, linewidth=2)
            if col_idx == 0 and row_idx == 0:
                master_handles.append(line)
                master_labels.append(name)

        # Experiment
        if var == "urms": exp_val = e[:, 1]
        elif var == "vrms": exp_val = e[:, 2]
        else: exp_val = e[:, 3]
        
        scat = ax.scatter(exp_val[keep] / U_b, h_exp[keep] / H_body,
                   marker='s', facecolors='none', edgecolors='black',
                   s=30, label='Experiment', zorder=5)
        if col_idx == 0 and row_idx == 0:
            master_handles.append(scat)
            master_labels.append('Experiment')

        # Formatting
        if row_idx == 2:
            ax.set_xlabel(r"$RMS / U_b$", fontsize=14)
        if col_idx == 0:
            ax.set_ylabel(r"$h / H$", fontsize=14)
        
        if row_idx == 0:
            percent = int((st - (-222)) / 222 * 100)
            ax.set_title(f"x = {st} mm ({percent}%)")
        ax.grid(False)

# Add master legend in the last subplot
ax_last = axes[-1]
ax_last.axis('off')
ax_last.legend(master_handles, master_labels, loc='center', fontsize='large')

plt.tight_layout()
plt.savefig("composite_rms_grid.png", dpi=300)
plt.close()
print("Saved: composite_rms_grid.png")