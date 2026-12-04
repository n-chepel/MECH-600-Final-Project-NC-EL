"""Colour maps of the surface pressure coefficient Cp over the 25-degree slant:
Lienhart experiment (ERCOFTAC Case 082) + the wall-function RANS cases (read from the VTK files)
+ the SA and SST wall-resolved cases (read from RESOLVED_CSVS).

Needs ASCII XML VTK files that contain `p` (foamToVTK -ascii ... -fields '(U p ...)').
Wall pressure is taken from the body-surface patch (.vtp) if one is found next to
internal.vtu; otherwise from the wall vertices of internal.vtu.
"""
import os
import glob
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

# --- Load your custom style ---
style_path = os.path.expanduser("~/scratch/myStyleNC.mplstyle")
if os.path.exists(style_path):
    plt.style.use(style_path)
else:
    print(f"WARNING: Could not find {style_path}. Using default style.")

# --- Parameters ---
U_b = 40.0
P_IS_KINEMATIC = True     # OpenFOAM p is p/rho [m^2/s^2]. Set False if your p is in Pa.
RHO = 1.2                 # [kg/m^3], only used when P_IS_KINEMATIC = False
P_REF = None              # None = estimate from the upstream free stream; or give a number (units of p)
x1, z1 = 0.8436, 0.3377   # top of slant (from your mesh)
x2, z2 = 1.0456, 0.2425   # bottom of slant = rear edge of body (from your mesh)
HALF_W = 0.1945           # half the body width [m]
SLANT_ANGLE = 25.0        # [deg] slant angle of the body (used to pick the slant faces by their normal)
CP_LIMITS = (-2.2, 0)          # None = common limits from all four panels, or e.g. (-1.4, 0.0)
EXP_CSV = "ahmed25_cp_slant.csv"
OUT_FILE = "cp_slant_composite.png"

# Wall-resolved Cp, each one level up from this script.
# Columns x_mm, y_mm, Cp_<anything>; only one half of the slant is covered -> mirrored across y = 0.
# Set a value to None to skip that case. `column` pins the Cp_* column; None = first usable one.
RESOLVED_CSVS = {
    "SST2": dict(path="../sst_res/cp_slant_grid_sst_res.csv", column=None),
    "SA2":  dict(path="../sa_res/cp_slant_grid_sa_res.csv",   column=None),
}

LABELS = {"Experiment": "Experiment (Lienhart)",
          "SST": "SST (wall functions)", "SA": "SA (wall func.)",
          "Lien": r"Lien cubic $k$-$\varepsilon$ (wall func.)",
          "SST2": "SST (wall-resolved)", "SA2": "SA (wall-res.)"}

# folder that holds internal.vtu (and, usually, a boundary/ subfolder with the .vtp patches)
cases = {
    "SST":  "../../SST_func/VTK/SST_func_3000",
    "SA":   "../../SA_func/VTK/SA_func_3000",
    "Lien": "../../Lien_func/VTK/Lien_func_3000",
}

X_START = (x1 - x2) * 1000.0      # slant start in Lienhart coordinates [mm] (x = 0 is the rear edge)
Y_HALF = HALF_W * 1000.0


# --- Reading ASCII XML VTK files (.vtu / .vtp) ---
def read_vtk_xml(path):
    def data(el):
        n = int(el.get("NumberOfComponents", "1"))
        a = np.fromstring(el.text, sep=" ") if el.text else np.array([])
        return a.reshape(-1, n) if n > 1 else a

    out = {"PointData": {}, "CellData": {}}
    for el in ET.parse(path).getroot().iter():
        tag = el.tag.split("}")[-1]
        if tag == "Points":
            out["points"] = data(next(iter(el)))
        elif tag == "Polys":
            for da in el:
                out[da.get("Name")] = data(da)          # 'connectivity', 'offsets'
        elif tag in ("PointData", "CellData"):
            for da in el:
                out[tag][da.get("Name")] = data(da)
    return out


def face_centres_normals(patch):
    pts = patch["points"]
    conn = patch["connectivity"].astype(int)
    offs = patch["offsets"].astype(int)
    start = np.concatenate(([0], offs[:-1]))
    count = offs - start
    cen = np.zeros((len(offs), 3))
    np.add.at(cen, np.repeat(np.arange(len(offs)), count), pts[conn])
    cen /= count[:, None]
    n = np.cross(pts[conn[start + 1]] - pts[conn[start]], pts[conn[start + 2]] - pts[conn[start]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
    return cen, n


def is_slant_face(cen, n, tol_deg=8.0):
    """Slant faces are picked by their ORIENTATION, not by a fixed plane. Their normal is tilted by
    SLANT_ANGLE from the vertical, toward the flow direction (the sign of n depends on how the patch is
    written, so n and -n are both accepted). The roof, side walls, rear face, underbody and the rounded
    nose all have different normals. The x/y limits only guard against stray faces."""
    t = np.radians(SLANT_ANGLE)
    lo, hi = np.cos(np.radians(SLANT_ANGLE + tol_deg)), np.cos(np.radians(SLANT_ANGLE - tol_deg))
    nz, nx = np.abs(n[:, 2]), np.abs(n[:, 0])
    return ((nz > lo) & (nz < hi) & (nx > 0.5 * np.sin(t)) & (n[:, 0] * n[:, 2] > 0)
            & (cen[:, 0] > x1 - 5e-3) & (cen[:, 0] < x2 + 5e-3) & (np.abs(cen[:, 1]) <= HALF_W + 1e-3))


def slant_vertex_mask(pts, tol=3e-4):
    """Wall vertices of the slant when no boundary patch is available. The slant plane is FITTED to the mesh
    (lowest vertices in each 2 mm slice along x: nothing exists below the wall) instead of being assumed."""
    x, y, z = pts.T
    zs = z1 + (x - x1) * (z2 - z1) / (x2 - x1)
    band = (x > x1) & (x < x2) & (np.abs(y) < 0.15) & (np.abs(z - zs) < 5e-3)       # rough band only
    xb, zb = x[band], z[band]
    if len(xb) < 50:
        raise RuntimeError("Too few vertices near the slant - check x1, z1, x2, z2.")
    slices = np.floor((xb - x1) / 2e-3).astype(int)
    xm, zm = [], []
    for k in np.unique(slices):
        i = np.where(slices == k)[0]
        j = i[np.argmin(zb[i])]
        xm.append(xb[j]); zm.append(zb[j])
    slope, icpt = np.polyfit(xm, zm, 1)
    print(f"    fitted slant plane: angle = {np.degrees(np.arctan(-slope)):.2f} deg")
    return ((x >= x1 - 1e-3) & (x <= x2 + 1e-3) & (np.abs(y) <= HALF_W + 1e-3)
            & (np.abs(z - (icpt + slope * x)) < tol))


def upstream_pressure(internal):
    """Static pressure of the undisturbed flow: median p well upstream of the body, above the floor boundary layer."""
    pts, p = internal["points"], internal["PointData"]["p"]
    m = ((pts[:, 0] > -1.5) & (pts[:, 0] < -0.3) & (pts[:, 2] > 0.5) & (pts[:, 2] < 1.0)
         & (np.abs(pts[:, 1]) < 0.3))
    if m.sum() < 10:
        raise RuntimeError("Could not find upstream points to estimate p_ref - set P_REF by hand.")
    return float(np.median(p[m]))


def slant_cp(folder):
    """Return (x_exp [mm], y [mm], Cp) for the wall points on the slant."""
    internal = read_vtk_xml(os.path.join(folder, "internal.vtu"))
    if "p" not in internal["PointData"]:
        raise RuntimeError(f"No 'p' array in {folder}/internal.vtu - re-export with foamToVTK -fields '(U p ...)'")
    p_ref = P_REF if P_REF is not None else upstream_pressure(internal)

    xs, ys, ps = [], [], []
    for f in glob.glob(os.path.join(folder, "**", "*.vtp"), recursive=True):
        patch = read_vtk_xml(f)
        if "p" not in patch["CellData"] or "connectivity" not in patch:
            continue
        cen, n = face_centres_normals(patch)
        m = is_slant_face(cen, n)                              # slant faces only (by orientation)
        if m.any():
            print(f"    {m.sum()} slant faces from {os.path.relpath(f, folder)}")
            xs.append(cen[m, 0]); ys.append(cen[m, 1]); ps.append(patch["CellData"]["p"][m])
    if not xs:
        print("    no boundary patch with p found -> using wall vertices of internal.vtu")
        pts = internal["points"]
        m = slant_vertex_mask(pts)
        xs, ys, ps = [pts[m, 0]], [pts[m, 1]], [internal["PointData"]["p"][m]]
    x, y, p = np.concatenate(xs), np.concatenate(ys), np.concatenate(ps)
    if len(x) < 50:
        raise RuntimeError(f"Only {len(x)} slant points found - check x1, x2 and SLANT_ANGLE.")

    xe = (x - x2) * 1000.0
    print(f"    {len(x)} slant points, x from {xe.min():.1f} to {xe.max():.1f} mm, |y| up to {np.abs(y).max()*1000:.1f} mm")
    if xe.min() > X_START + 10 or xe.max() < -10:
        print("    WARNING: the selected points do not cover the whole slant - check x1, x2 and SLANT_ANGLE")
    cp = 2.0 * (p - p_ref) / U_b**2 if P_IS_KINEMATIC else (p - p_ref) / (0.5 * RHO * U_b**2)
    print(f"    p_ref = {p_ref:.4g}, Cp range on slant: {cp.min():.2f} to {cp.max():.2f}")
    return (x - x2) * 1000.0, y * 1000.0, cp


def to_grid(x, y, c, Xg, Yg):
    """Linear interpolation of scattered points onto the plotting grid (NaN outside the data)."""
    key = np.round(np.column_stack([x, y]), 3)
    _, idx = np.unique(key, axis=0, return_index=True)
    tri = mtri.Triangulation(y[idx], x[idx])
    return mtri.LinearTriInterpolator(tri, c[idx])(Yg, Xg)


def load_resolved_cp(path, name="Resolved", column=None, skip=()):
    """(name, (x_mm, y_mm, Cp)) from a Cp_* column (not Cp_Experiment); NaN rows dropped and the
    points mirrored across y = 0 (the body is symmetric; the wall-resolved runs only cover one half).
    `column` = exact column name (e.g. 'Cp_SA2'); None = first usable Cp_* column."""
    d = np.genfromtxt(path, delimiter=",", names=True)
    if column is None:
        cols = [c for c in d.dtype.names
                if c.startswith("Cp_") and c != "Cp_Experiment" and c[3:] not in skip]
        if not cols:
            raise RuntimeError(f"No usable Cp_<name> column in {path}")
        column = cols[0]
    elif column not in d.dtype.names:
        raise RuntimeError(f"Column '{column}' not found in {path}")
    ok = np.isfinite(d[column])
    x, y, c = d["x_mm"][ok], d["y_mm"][ok], d[column][ok]
    share = np.mean(y > 0)
    print(f"  {name}: {ok.sum()} valid grid points ({column}), {100 * share:.0f}% of them at y > 0 -> mirrored")
    
    print(f"  {name} CSV: {path}  ->  Cp range: "
          f"{c.min():.4f} to {c.max():.4f}  (column '{column}')")
    print(f"  {name} CSV: x range {x.min():.2f} to {x.max():.2f} mm, "
          f"y range {y.min():.2f} to {y.max():.2f} mm")
    
    return name, (np.concatenate([x, x]), np.concatenate([y, -y]), np.concatenate([c, c]))


# --- Data ---
Xg, Yg = np.meshgrid(np.linspace(X_START, 0.0, 160), np.linspace(-Y_HALF, Y_HALF, 300), indexing="ij")
panels = {}

e = np.genfromtxt(EXP_CSV, delimiter=",", names=True)
ex, ey, ec = e["x_mm"], e["y_mm"], e["Cp"]
mirror = ey != 0.0                                    # the body is symmetric: reflect y -> -y
exp_x, exp_y, exp_c = (np.concatenate([ex, ex[mirror]]), np.concatenate([ey, -ey[mirror]]),
                       np.concatenate([ec, ec[mirror]]))
panels["Experiment"] = to_grid(exp_x, exp_y, exp_c, Xg, Yg)

for name, folder in cases.items():
    print(f"Loading {name}...")
    try:
        x, y, c = slant_cp(folder)
        panels[name] = to_grid(x, y, c, Xg, Yg)
    except Exception as err:
        print(f"  Failed for {name}: {err}")

for name, spec in RESOLVED_CSVS.items():
    if not spec or not spec.get("path"):
        continue
    print(f"Loading wall-resolved {name} from {spec['path']}...")
    try:
        nm, (rx, ry, rc) = load_resolved_cp(spec["path"], name=name,
                                            column=spec.get("column"), skip=cases.keys())
        panels[nm] = to_grid(rx, ry, rc, Xg, Yg)
    except Exception as err:
        print(f"  Failed to load {name}: {err}")

# Plot Cp range from experiment:

e = np.genfromtxt(EXP_CSV, delimiter=",", names=True)
ex, ey, ec = e["x_mm"], e["y_mm"], e["Cp"]

# --- report the Cp range of the experiment CSV ---
_finite = np.isfinite(ec)
print(f"  Experiment CSV: {EXP_CSV}  ->  Cp range on slant: "
      f"{ec[_finite].min():.4f} to {ec[_finite].max():.4f}  "
      f"({_finite.sum()} valid of {len(ec)} rows)")

mirror = ey != 0.0
exp_x, exp_y, exp_c = (np.concatenate([ex, ex[mirror]]), np.concatenate([ey, -ey[mirror]]),
                       np.concatenate([ec, ec[mirror]]))
panels["Experiment"] = to_grid(exp_x, exp_y, exp_c, Xg, Yg)


# --- Plot ---
allv = np.concatenate([
    np.ma.filled(v, np.nan).ravel() for v in panels.values()
])
vmin, vmax = CP_LIMITS if CP_LIMITS else (
    np.nanmin(allv), np.nanmax(allv)
)

layout = [
    ("Lien",       0, 0), ("Experiment", 1, 0),
    ("SST",        0, 1), ("SST2",       1, 1),
    ("SA",         0, 2), ("SA2",        1, 2),
]

nrows, ncols = 2, 3

fig, axs = plt.subplots(
    nrows,
    ncols,
    figsize=(9.5, 3.4),
    sharex=True,
    sharey=True,
    constrained_layout=False,
    squeeze=False,
)

# --- Plot spacing ---
# Small wspace brings the three columns close together.
fig.subplots_adjust(
    left=0.12,
    right=0.91,
    bottom=0.17,
    top=0.88,
    wspace=0.025,
    hspace=0.20,
)

for ax in axs.flat:
    ax.set_axis_off()

for name, r, c in layout:
    if name not in panels:
        continue

    ax = axs[r, c]
    ax.set_axis_on()

    im = ax.pcolormesh(
        Yg,
        Xg,
        panels[name],
        cmap="viridis",
        vmin=vmin,
        vmax=vmax,
        shading="auto",
    )

    # RANS model / experiment subtitles
    ax.set_title(
        LABELS.get(name, name),
        fontsize=11,
        pad=3,
    )

    ax.set_xlim(-Y_HALF, Y_HALF)
    ax.set_ylim(0.0, X_START)
    ax.set_aspect("equal")

    # Smaller axis tick numbers
    ax.tick_params(
        axis="both",
        which="major",
        labelsize=9,
        pad=2,
    )

    if name == "Experiment":
        ax.plot(
            exp_y[exp_y <= 0],
            exp_x[exp_y <= 0],
            "k.",
            ms=1.5,
            alpha=0.7,
        )

        ax.annotate(
            "",
            xy=(165, -150),
            xytext=(165, -190),
            arrowprops=dict(
                arrowstyle="->",
                color="w",
                lw=1,
            ),
        )

        ax.text(
            150,
            -170,
            "flow",
            color="w",
            fontsize=9,
            va="center",
            ha="right",
        )

    else:
        # Outline of the region covered by the experimental taps
        ax.plot(
            [-187.5, 187.5, 187.5, -187.5, -187.5],
            [
                exp_x.min(),
                exp_x.min(),
                exp_x.max(),
                exp_x.max(),
                exp_x.min(),
            ],
            "w--",
            lw=0.6,
        )


# --- Shared axis labels ---
fig.supxlabel(
    r"$y$ [mm]",
    fontsize=11,
    y=0.065,
)

fig.supylabel(
    r"$x$ [mm]  (0 = rear edge)",
    fontsize=11,
    x=0.065,
)


# --- Shared colorbar ---
cbar = fig.colorbar(
    im,
    ax=axs,
    shrink=0.85,
    pad=0.015,
)

cbar.set_label(
    r"$C_p$",
    fontsize=14,
    labelpad=6,
)

# Use fewer, evenly spaced colorbar ticks
cbar.set_ticks(np.linspace(vmin, vmax, 5))

cbar.ax.tick_params(
    labelsize=10,
    pad=2,
)


# --- Save figure ---
fig.savefig(
    OUT_FILE,
    dpi=300,
    bbox_inches="tight",
)

print(
    f"Saved: {OUT_FILE}  "
    f"(colour limits {vmin:.2f} to {vmax:.2f})"
)