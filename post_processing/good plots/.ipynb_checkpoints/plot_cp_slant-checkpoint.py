# plot_cp_slant
"""2x2 colour map of the surface pressure coefficient Cp over the 25-degree slant:
Lienhart experiment (ERCOFTAC Case 082) + the three RANS cases.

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
CP_LIMITS = (-1.6, 0.0)          # None = common limits from all four panels, or e.g. (-1.4, 0.0)
EXP_CSV = "ahmed25_cp_slant.csv"
OUT_FILE = "cp_slant_composite.png"

# folder that holds internal.vtu (and, usually, a boundary/ subfolder with the .vtp patches)
cases = {
    "SST":  "../SST_func/VTK/SST_func_3000",
    "SA":   "../SA_func/VTK/SA_func_3000",
    r"Lien cubic $k$-$\varepsilon$": "../EASM_func/VTK/EASM_func_3000",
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

# --- Plot ---
allv = np.concatenate([np.ma.filled(v, np.nan).ravel() for v in panels.values()])
vmin, vmax = CP_LIMITS if CP_LIMITS else (np.nanmin(allv), np.nanmax(allv))
fig, axs = plt.subplots(2, 2, figsize=(6.5, 3.5), sharex=True, sharey=True, constrained_layout=True)
order = ["Experiment", "SST", "SA", r"Lien cubic $k$-$\varepsilon$"]
for ax, name in zip(axs.flat, order):
    if name not in panels:
        ax.set_axis_off()
        continue
    im = ax.pcolormesh(Yg, Xg, panels[name], cmap="viridis", vmin=vmin, vmax=vmax, shading="auto")
    ax.set_title(name + (" (Lienhart)" if name == "Experiment" else ""), fontsize=9)
    ax.set_xlim(-Y_HALF, Y_HALF)
    ax.set_ylim(0.0, X_START)                           # slant start at the top, rear edge at the bottom
    ax.set_aspect("equal")
    if name == "Experiment":
        ax.plot(exp_y[exp_y <= 0], exp_x[exp_y <= 0], "k.", ms=1.5, alpha=0.7)       # actual pressure taps (y <= 0)
        ax.annotate("", xy=(165, -150), xytext=(165, -190),
                    arrowprops=dict(arrowstyle="->", color="w", lw=1))
        ax.text(150, -170, "flow", color="w", fontsize=7, va="center", ha="right")
    else:                                               # outline of the region covered by the taps
        ax.plot([-187.5, 187.5, 187.5, -187.5, -187.5],
                [exp_x.min(), exp_x.min(), exp_x.max(), exp_x.max(), exp_x.min()], "w--", lw=0.6)
fig.supxlabel(r"$y$ [mm]", fontsize=9)
fig.supylabel(r"$x$ [mm]  (0 = rear edge)", fontsize=9)
fig.colorbar(im, ax=axs, shrink=0.85, label=r"$C_p$")
fig.savefig(OUT_FILE, dpi=300)
print(f"Saved: {OUT_FILE}  (colour limits {vmin:.2f} to {vmax:.2f})")