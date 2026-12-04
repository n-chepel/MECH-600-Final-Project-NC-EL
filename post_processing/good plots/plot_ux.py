# plot_ux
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
x1, y1, z1 = 0.8436, 0.0, 0.3377   # top of slant (from your mesh)
x2, y2, z2 = 1.0456, 0.0, 0.2425   # bottom of slant = rear edge of body (from your mesh)
n_points = 50
max_height = 0.14                  # [m] vertical height above the surface

EXP_CSV = "ahmed_25_lda.csv"       # <-- path to the CSV export of the ERCOFTAC Excel file
EXP_STATIONS = [-203, -143, -103, -43, -3]   # Lienhart x [mm], 0 = rear edge of body

cases = {
    "SST":  "../SST_func/VTK/SST_func_3000/internal.vtu",
    "SA":   "../SA_func/VTK/SA_func_3000/internal.vtu",
    r"Lien cubic $k$-$\varepsilon$": "../EASM_func/VTK/EASM_func_3000/internal.vtu",
}

# --- Read VTK function ---
def read_vtu(filepath):
    tree = ET.parse(filepath)
    root = tree.getroot()
    points, U = None, None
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
                    if da.tag.endswith('DataArray') and da.get('Name') == 'U':
                        U = np.fromstring(da.text.strip(), sep=' ').reshape(-1, 3)
    return points, U

def sample_Ux(query_xyz, data_xyz, U, k=4):
    out = []
    for t in query_xyz:
        d2 = np.sum((data_xyz - t)**2, axis=1)
        idx = np.argpartition(d2, k)[:k]
        d = np.sqrt(d2[idx])
        w = 1.0 / (d + 1e-12)
        w /= w.sum()
        out.append(np.sum(U[idx, 0] * w))
    return np.array(out)

# --- Read the "boundary layer profiles" section of the ERCOFTAC data (CSV export) ---
def load_bl_profiles(path):
    """Returns {station_x_mm: array([[z_mm, U_ms], ...])} sorted by z.
    The section starts at the row 'symmetry plane- boundary layer profiles ...'
    and contains one block per station, each headed by a row like 'x=-103'."""
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        text = fh.read()
    # Excel may export with ',' or ';' (or tabs), depending on the locale
    head = next((l for l in text.splitlines() if "x[mm]" in l), "")
    delim = max([",", ";", "\t"], key=head.count)
    rows = csv.reader(text.splitlines(), delimiter=delim)

    def num(cell):
        cell = cell.strip()
        if delim != ",":                 # decimal comma, e.g. "36,41116"
            cell = cell.replace(",", ".")
        try:
            return float(cell)
        except ValueError:
            return None

    prof, cur, in_section = {}, None, False
    for row in rows:
        first = row[0].strip() if row else ""
        if not in_section:
            in_section = "boundary layer" in first.lower()
            continue
        if first == "":
            continue
        if first.lower().startswith("x="):            # new station block
            cur = float(first[2:].replace(",", "."))
            prof[cur] = []
            continue
        if num(first) is None:                         # next section ("plane yz, ...") -> stop
            break
        if cur is None or len(row) < 4:
            continue
        z, U = num(row[2]), num(row[3])                # columns: x, y, z, U, V, W, ...
        if z is not None and U is not None:
            prof[cur].append((z, U))
    if not prof:
        raise ValueError("Could not find the 'boundary layer profiles' section in " + path)
    return {k: np.array(sorted(a)) for k, a in prof.items()}

# --- Surface height of the body at a given x (uses YOUR mesh's slant line) ---
def z_surface(x):
    """Height of the body surface [m] at streamwise position x [m] (front of body = 0)."""
    if x <= x1:                      # upstream of the slant: roof
        return z1
    return z1 + (x - x1) * (z2 - z1) / (x2 - x1)

exp = load_bl_profiles(EXP_CSV)
print("Stations found in boundary-layer section:", sorted(exp.keys()))

# --- Load data ---
data = {}
for name, path in cases.items():
    print(f"Loading {name}...")
    try:
        pts, U = read_vtu(path)
        data[name] = (pts, U)
    except Exception as e:
        print(f"  Failed to load {name}: {e}")
        
# --- Create a composite plot with a 2x3 grid ---
fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(15, 9))
axes = axes.flatten() # Flatten the 2D array of axes to 1D for easy looping

# We'll store the handles and labels from the first plot to use in the empty subplot
master_handles = []
master_labels = []

for i, st in enumerate(EXP_STATIONS):
    ax = axes[i]
    
    x_line = x2 + st / 1000.0
    zs = z_surface(x_line)

    # RANS
    h = np.linspace(0.0, max_height, n_points)
    line_points = np.column_stack([np.full(n_points, x_line),
                                   np.zeros(n_points),
                                   zs + h])
    for name in cases.keys():
        if name not in data: continue
        pts, U = data[name]
        Ux = sample_Ux(line_points, pts, U)
        line, = ax.plot(Ux / U_b, h / H_body, label=name, linewidth=2)
        if i == 0: # Save handles for the master legend
            master_handles.append(line)
            master_labels.append(name)

    # Experiment
    e = exp[float(st)]
    h_exp = e[:, 0] / 1000.0 - zs
    keep = h_exp <= max_height
    scat = ax.scatter(e[keep, 1] / U_b, h_exp[keep] / H_body,
               marker='s', facecolors='none', edgecolors='black',
               s=30, label='Experiment', zorder=5)
    if i == 0: # Save handle for the master legend
        master_handles.append(scat)
        master_labels.append('Experiment')

    # Formatting
    ax.set_xlabel(r"$U_x / U_b$", fontsize=14)
    ax.set_ylabel(r"$h / H$")
    
    # Calculate percent along slant for the title (assuming slant starts at -222mm)
    percent = int((st - (-222)) / 222 * 100)
    ax.set_title(f"x = {st} mm ({percent}%)")
    ax.grid(False)

# Hide the empty 6th subplot axes but put the legend in it
ax_empty = axes[5]
ax_empty.axis('off')  # Turn off the axes lines and ticks
ax_empty.legend(master_handles, master_labels, loc='center', fontsize='large')

plt.tight_layout()
plt.savefig("composite_profiles_grid.png", dpi=300)
plt.close()
print("Saved: composite_profiles_grid.png")