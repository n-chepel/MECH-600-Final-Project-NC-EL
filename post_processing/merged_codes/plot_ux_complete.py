# plot_ux
import os
import csv
import xml.etree.ElementTree as ET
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

# Wall-resolved profiles already extracted to CSV, two levels up from merged_codes/ (project root).
# Columns: station_x_mm, source, h_over_H, Ux_over_Ub. 'Experiment' rows are ignored.
# Inside each file the source is renamed to the key below (SST2/SA2) so it matches LABELS/style.
# Set a value to None to skip it.
RESOLVED_CSVS = {
    "SST2": "../sst_res/composite_profiles_data_sst_res.csv",
    "SA2":  "../sa_res/composite_profiles_data_sa_res.csv",
}
# The CSV profiles are checked for noise before they are plotted (see suspect_profile). With True, profiles
# that fail the check are left out and reported in the log; set False to plot them anyway.
SKIP_SUSPECT_PROFILES = True

# Wall-function cases, read from the VTK files. To (re)extract a wall-resolved case straight from its VTK file
# instead of the CSV, add it here with a name ending in "2", e.g.  "SST2": "../SST_res/VTK/.../internal.vtu"
cases = {
    "SST":  "../../SST_func/VTK/SST_func_3000/internal.vtu",
    "SA":   "../../SA_func/VTK/SA_func_3000/internal.vtu",
    "Lien": "../../Lien_func/VTK/Lien_func_3000/internal.vtu",
}

LABELS = {"SST": "SST (wall functions)", "SA": "SA (wall functions)",
          "Lien": r"Lien cubic $k$-$\varepsilon$ (wall functions)",
          "SST2": "SST (wall-resolved)", "SA2": "SA (wall-resolved)"}
BASE_COLOURS = {"SST": "C0", "SA": "C1", "Lien": "C2"}


def style(name):
    """Same colour for a model; dashed line for its wall-resolved version (name ending in '2')."""
    resolved = name.endswith("2")
    return dict(color=BASE_COLOURS.get(name.rstrip("2"), "C3"), linestyle="--" if resolved else "-")


# --- Parse one ASCII DataArray; say exactly which array is the problem if it cannot be read ---
def parse_array(da, name):
    fmt = da.get('format', 'ascii')
    if fmt != 'ascii':
        raise RuntimeError(f"array '{name}' is stored as format='{fmt}', not ascii - "
                           f"re-export the case with foamToVTK -ascii")
    text = da.text or ''
    try:
        return np.fromstring(text, sep=' ')
    except ValueError:
        bad = []
        for tok in text.split():
            try:
                float(tok)
            except ValueError:
                bad.append(tok[:20])
                if len(bad) == 3:
                    break
        raise RuntimeError(f"array '{name}' contains entries that are not numbers, e.g. {bad}")


# --- Read VTK function: returns the mesh points and the U array, using POINT data only ---
def read_vtu(filepath):
    points, point_U, cell_U = None, None, None
    for el in ET.parse(filepath).getroot().iter():
        tag = el.tag.split('}')[-1]
        if tag == 'Points':
            points = parse_array(next(iter(el)), 'Points').reshape(-1, 3)
        elif tag in ('PointData', 'CellData'):
            for da in el:
                if da.get('Name') == 'U':
                    arr = parse_array(da, 'U').reshape(-1, 3)
                    if tag == 'PointData':
                        point_U = arr
                    else:
                        cell_U = arr
    if point_U is None:
        raise RuntimeError("no point-data array 'U'" + (" (U exists only as CellData - its length does not match "
                           "the mesh points, so it cannot be sampled; export with point values)" if cell_U is not None else ""))
    return points, point_U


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


# --- Wall-resolved profiles from the CSV: {source: {station: array([[h/H, Ux/Ub], ...])}} ---
def load_resolved(path, skip=(), label=None):
    """{source: {station: array([[h/H, Ux/Ub], ...])}}. The single source in the file is renamed to `label`
    (e.g. 'SST2') so it matches LABELS/style."""
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            src = r["source"]
            if src == "Experiment" or src in skip:
                continue
            key = label or src
            out.setdefault(key, {}).setdefault(int(float(r["station_x_mm"])), []).append(
                (float(r["h_over_H"]), float(r["Ux_over_Ub"])))
    return {s: {st: np.array(v) for st, v in d.items()} for s, d in out.items()}


def suspect_profile(u, tol=0.02, max_turns=8):
    """A boundary-layer / shear-layer profile is smooth: only a few changes of direction. Count the direction
    changes of U/Ub that are larger than `tol`; noise gives dozens. Returns (is_suspect, n_turns)."""
    d = np.diff(u)
    d = d[np.abs(d) > tol]
    turns = int(np.count_nonzero(np.sign(d[1:]) != np.sign(d[:-1])))
    return turns > max_turns, turns


# --- Surface height of the body at a given x (uses YOUR mesh's slant line) ---
def z_surface(x):
    """Height of the body surface [m] at streamwise position x [m] (front of body = 0)."""
    if x <= x1:                      # upstream of the slant: roof
        return z1
    return z1 + (x - x1) * (z2 - z1) / (x2 - x1)


X_START = (x1 - x2) * 1000.0         # slant start in Lienhart coordinates [mm] (about -202)


def describe(st):
    frac = (st - X_START) / (-X_START) * 100.0
    if st > 0:
        return "wake"
    return "upstream of slant" if frac < -3 else f"{max(frac, 0):.0f}% along slant"


exp = load_bl_profiles(EXP_CSV)
print("Stations found in boundary-layer section:", sorted(exp.keys()))

# --- Load data ---
data = {}
for name, path in cases.items():
    print(f"Loading {name}...")
    try:
        data[name] = read_vtu(path)
    except Exception as e:
        print(f"  Failed to load {name}: {e}")

resolved = {}
for name, path in RESOLVED_CSVS.items():
    if not path:
        continue
    try:
        r = load_resolved(path, skip=cases.keys(), label=name)
        resolved.update(r)
        print(f"Wall-resolved {name} from {path} ->", {s: sorted(d) for s, d in r.items()})
    except Exception as e:
        print(f"  Failed to load {name} ({path}): {e}")


# --- Create a composite plot with five profiles in one row ---
fig, axes = plt.subplots(
    nrows=1,
    ncols=5,
    figsize=(16, 4.5),
    sharey=True
)
handles = {}  # Legend entries collected on first use

for i, st in enumerate(EXP_STATIONS):
    ax = axes[i]

    x_line = x2 + st / 1000.0
    zs = z_surface(x_line)

    # RANS from the VTK files
    h = np.linspace(0.0, max_height, n_points)
    line_points = np.column_stack([
        np.full(n_points, x_line),
        np.zeros(n_points),
        zs + h
    ])

    for name in cases.keys():
        if name not in data:
            continue
        pts, U = data[name]
        Ux = sample_Ux(line_points, pts, U)
        line, = ax.plot(
            Ux / U_b, h / H_body,
            label=LABELS.get(name, name),
            linewidth=2,
            **style(name)
        )
        handles.setdefault(name, line)

    # RANS wall-resolved profiles from the CSVs
    for name, stations in resolved.items():
        if st not in stations:
            continue
        hh, uu = stations[st][:, 0], stations[st][:, 1]
        bad, turns = suspect_profile(uu)

        if bad and SKIP_SUSPECT_PROFILES:
            print(
                f"  NOT PLOTTED: {name} at x = {st} mm "
                f"has {turns} direction changes - it looks like noise."
            )
            continue

        line, = ax.plot(
            uu, hh,
            label=LABELS.get(name, name),
            linewidth=2,
            **style(name)
        )
        handles.setdefault(name, line)

    # Experiment
    e = exp[float(st)]
    h_exp = e[:, 0] / 1000.0 - zs
    keep = h_exp <= max_height

    scat = ax.scatter(
        e[keep, 1] / U_b,
        h_exp[keep] / H_body,
        marker='s',
        facecolors='none',
        edgecolors='black',
        s=25,
        label='Experiment',
        zorder=5
    )
    handles.setdefault("Experiment", scat)

    # Formatting
    ax.set_xlabel(r"$U_x / U_b$", fontsize=22)
    ax.set_title(f"x = {st} mm\n({describe(st)})", fontsize=16)
    ax.grid(False)
    ax.tick_params(axis='both', labelsize=16)
    ax.set_ylim(0, 0.4)
    
    if i == 0:
        ax.set_ylabel(r"$h / H$", fontsize=22)

# Shared legend above all five plots
order = [
    n for n in list(cases) + list(resolved) + ["Experiment"]
    if n in handles
]

fig.legend(
    [handles[n] for n in order],
    [LABELS.get(n, n) for n in order],
    loc='upper center',
    bbox_to_anchor=(0.5, 1.015),
    ncol=len(order),
    fontsize=16,
    frameon=False,
    handlelength=2,
    columnspacing=1.2
)

# Spacing and export
fig.tight_layout(rect=[0, 0, 1, 0.94], w_pad=0.8)

fig.savefig(
    "composite_profiles_row.png",
    dpi=300,
    bbox_inches='tight'
)
plt.close(fig)

print("Saved: composite_profiles_row.png")