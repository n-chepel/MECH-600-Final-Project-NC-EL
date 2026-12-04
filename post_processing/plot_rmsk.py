
"""
u', v', w' rms profiles and k profiles:
Lienhart LDA data vs RANS.

SST  : isotropic assumption, u' = v' = w' = sqrt(2k/3)
EASM : Reynolds-stress components Rxx, Ryy, Rzz

Fourth row: turbulent kinetic energy k.
"""

import os
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt


# --- Load custom style ---
style_path = os.path.expanduser("~/scratch/myStyleNC.mplstyle")
if os.path.exists(style_path):
    plt.style.use(style_path)
else:
    print(f"WARNING: Could not find {style_path}. Using default style.")


# --- Parameters ---
U_b = 40.0
H_body = 0.288

x1, y1, z1 = 0.8436, 0.0, 0.3377
x2, y2, z2 = 1.0456, 0.0, 0.2425

n_points = 50

max_height = 0.14
wake_height = 0.40

# Independent horizontal-axis limits
RMS_XLIM = (0.0, 0.35)
K_XLIM = (0.0, 0.06)

EXP_CSV = "ahmed_25_lda.csv"
EXP_STATIONS = [-12, 138, 238]

cases = {
    "SST":  "../SST_func/VTK/SST_func_3000/internal.vtu",
    "EASM": "../EASM_func/VTK/EASM_func_3000/internal.vtu",
}

NAMES = {
    "SST": "SST",
    "EASM": "EASM (Lien cubic)"
}

SUFFIX = {
    "R": r" - $R_{ij}$",
    "k": r" - isotropic, $\sqrt{2k/3}$"
}

row_labels = [
    r"$u'_{rms}/U_b$",
    r"$v'_{rms}/U_b$",
    r"$w'_{rms}/U_b$",
    r"$k/U_b^2$"
]

WANTED = {
    "U": "U",
    "k": "k",
    "turbulenceProperties:k": "k",
    "Rxx": "Rxx",
    "turbulenceProperties:Rxx": "Rxx",
    "Ryy": "Ryy",
    "turbulenceProperties:Ryy": "Ryy",
    "Rzz": "Rzz",
    "turbulenceProperties:Rzz": "Rzz"
}


# --- Parse ASCII VTK arrays ---
def parse_array(da, name):

    fmt = da.get("format", "ascii")

    if fmt != "ascii":
        raise RuntimeError(
            f"Array '{name}' has format='{fmt}', not ascii."
        )

    text = da.text or ""

    try:
        return np.fromstring(text, sep=" ")

    except ValueError:
        raise RuntimeError(
            f"Could not parse array '{name}'."
        )


# --- Read VTK ---
def read_vtu(filepath):

    points = None
    point = {}
    cell = {}

    for el in ET.parse(filepath).getroot().iter():

        tag = el.tag.split("}")[-1]

        if tag == "Points":

            points = parse_array(
                next(iter(el)), "Points"
            ).reshape(-1, 3)

        elif tag in ("PointData", "CellData"):

            store = point if tag == "PointData" else cell

            for da in el:

                key = WANTED.get(da.get("Name"))

                if key is None:
                    continue

                nc = int(da.get("NumberOfComponents", "1"))

                a = parse_array(da, da.get("Name"))

                store[key] = (
                    a.reshape(-1, nc) if nc > 1 else a
                )

    for key in cell:

        if key not in point:
            print(
                f"WARNING: '{key}' exists only as CellData "
                "- ignored."
            )

    return points, point


# --- IDW interpolation ---
def idw_weights(query_xyz, data_xyz, k=4):

    idx = np.empty((len(query_xyz), k), dtype=int)
    w = np.empty((len(query_xyz), k))

    for i, t in enumerate(query_xyz):

        d2 = np.sum((data_xyz - t)**2, axis=1)

        j = np.argpartition(d2, k)[:k]

        idx[i] = j
        w[i] = 1.0 / (np.sqrt(d2[j]) + 1e-12)

    return idx, w / w.sum(axis=1, keepdims=True)


def interp(field, idx, w):

    vals = field[idx]

    ok = np.isfinite(vals)

    ww = w * ok

    tot = ww.sum(axis=1)

    out = (
        np.sum(np.where(ok, vals, 0.0) * ww, axis=1)
        / np.maximum(tot, 1e-30)
    )

    out[tot == 0] = np.nan

    return out


# --- Calculate RMS components ---
def rms_components(fields, idx, w):

    if all(c in fields for c in ("Rxx", "Ryy", "Rzz")):

        u, v, ww = (
            np.sqrt(np.maximum(interp(fields[c], idx, w), 0.0))
            for c in ("Rxx", "Ryy", "Rzz")
        )

        return u, v, ww, "R"

    if "k" in fields:

        r = np.sqrt(
            2.0 / 3.0 * np.maximum(
                interp(fields["k"], idx, w), 0.0
            )
        )

        return r, r, r, "k"

    raise RuntimeError(
        "Neither Rxx/Ryy/Rzz nor k found."
    )


# --- Load experimental profiles ---
def load_profiles(path):

    with open(
        path,
        newline="",
        encoding="utf-8-sig",
        errors="replace"
    ) as fh:

        lines = fh.readlines()

    start_idx = -1
    end_idx = len(lines)

    for i, line in enumerate(lines):

        if "symmetry plane y=0" in line.lower():
            start_idx = i + 1

        if "boundary layer" in line.lower():
            end_idx = i
            break

    if start_idx < 0:
        raise ValueError(
            "Could not find symmetry plane y=0 section."
        )

    head = next(
        (l for l in lines if "x[mm]" in l),
        ""
    )

    delim = max([",", ";", "\t"], key=head.count)

    def num(cell):

        cell = cell.strip()

        if delim != ",":
            cell = cell.replace(",", ".")

        try:
            return float(cell)
        except ValueError:
            return None

    prof = {}

    for line in lines[start_idx:end_idx]:

        row = line.strip().split(delim)

        if len(row) < 9:
            continue

        x_val = num(row[0])
        z_val = num(row[2])

        urms = num(row[6])
        vrms = num(row[7])
        wrms = num(row[8])

        if None in (x_val, z_val, urms, vrms, wrms):
            continue

        prof.setdefault(x_val, []).append(
            (z_val, urms, vrms, wrms)
        )

    return {
        k: np.array(sorted(v))
        for k, v in prof.items()
    }


# --- Geometry ---
X_START = (x1 - x2) * 1000.0


def z_surface(x):

    if x <= x1:
        return z1

    return (
        z1 + (x - x1) * (z2 - z1) / (x2 - x1)
    )


def describe(st):

    if st > 0:
        return "wake"

    frac = (st - X_START) / (-X_START) * 100.0

    return (
        "upstream of slant"
        if frac < 0
        else f"{frac:.0f}% along slant"
    )


# --- Load experiment ---
exp = load_profiles(EXP_CSV)


# --- Load RANS data ---
data = {}

for name, path in cases.items():

    print(f"Loading {name}...")

    try:

        data[name] = read_vtu(path)

        print(
            "  arrays used:",
            sorted(data[name][1].keys())
        )

    except Exception as e:

        print(f"  Failed to load {name}: {e}")


# --- Composite figure: 4 rows x 3 stations ---
ncol = len(EXP_STATIONS)

fig, axes = plt.subplots(
    nrows=4,
    ncols=ncol,
    figsize=(4 * ncol, 14),
    sharex=False,
    squeeze=False
)

row_labels_plot = [
    r"$u'_{rms}/U_b$",
    r"$v'_{rms}/U_b$",
    r"$w'_{rms}/U_b$",
    r"$k/U_b^2$"
]

handles = {}
legend_labels = {}


# --- Loop over stations ---
for col, st in enumerate(EXP_STATIONS):

    if float(st) not in exp:

        print(
            f"Station {st} mm not found in CSV - skipped."
        )

        continue

    x_line = x2 + st / 1000.0

    wake = st > 0

    z0 = 0.0 if wake else z_surface(x_line)

    hmax = wake_height if wake else max_height

    h = np.linspace(0.0, hmax, n_points)

    line_points = np.column_stack([
        np.full(n_points, x_line),
        np.zeros(n_points),
        z0 + h
    ])

    e = exp[float(st)]

    h_exp = e[:, 0] / 1000.0 - z0

    keep = (
        (h_exp <= hmax)
        & (h_exp >= 0.0)
    )

    rans_rms = {}
    rans_k = {}

    for name, (pts, fields) in data.items():

        idx, w = idw_weights(line_points, pts)

        # RMS profiles
        *comp, src = rms_components(fields, idx, w)

        rans_rms[name] = comp

        legend_labels[name] = (
            NAMES.get(name, name) + SUFFIX[src]
        )

        # Turbulent kinetic energy
        if "k" in fields:

            k_val = interp(fields["k"], idx, w)

        else:

            # Reconstruct k from normal Reynolds stresses.
            # This is only a fallback if no k field is available.
            k_val = 0.5 * (
                comp[0]**2
                + comp[1]**2
                + comp[2]**2
            )

        rans_k[name] = k_val

        print(
            f"  x = {st} mm, {name}: "
            f"RMS from {'Reynolds stresses' if src == 'R' else 'k'}"
        )

    # --- Plot each row ---
    for row in range(4):

        ax = axes[row, col]

        if row < 3:

            # RMS components
            for name, comp in rans_rms.items():

                line, = ax.plot(
                    comp[row] / U_b,
                    h / H_body,
                    linewidth=2
                )

                handles.setdefault(name, line)

            scat = ax.scatter(
                e[keep, 1 + row] / U_b,
                h_exp[keep] / H_body,
                marker="s",
                facecolors="none",
                edgecolors="black",
                s=30,
                zorder=5
            )

            handles.setdefault("Experiment", scat)

        else:

            # Turbulent kinetic energy
            for name, k_val in rans_k.items():

                line, = ax.plot(
                    k_val / U_b**2,
                    h / H_body,
                    linewidth=2
                )

                handles.setdefault(name, line)

            k_exp = 0.5 * (
                e[:, 1]**2
                + e[:, 2]**2
                + e[:, 3]**2
            )

            scat_k = ax.scatter(
                k_exp[keep] / U_b**2,
                h_exp[keep] / H_body,
                marker="s",
                facecolors="none",
                edgecolors="black",
                s=30,
                zorder=5
            )

            handles.setdefault("Experiment", scat_k)

        ax.set_xlabel(row_labels_plot[row], fontsize=13)

        ax.set_ylabel(
            r"$z/H$ (above ground)"
            if wake
            else r"$h/H$ (above surface)",
            fontsize=12
        )

        ax.grid(False)

        if row == 0:

            ax.set_title(
                f"x = {st} mm ({describe(st)})"
            )

        # Independent limits for RMS and k
        if row < 3:
            ax.set_xlim(*RMS_XLIM)
        else:
            ax.set_xlim(*K_XLIM)


# --- Original-style master legend ---
order = [
    n for n in list(cases) + ["Experiment"]
    if n in handles
]

fig.legend(
    [handles[n] for n in order],
    [legend_labels.get(n, n) for n in order],
    loc="upper center",
    ncol=len(order),
    fontsize="large"
)

# --- Layout and save ---
fig.tight_layout(rect=[0, 0, 1, 0.96])

fig.savefig(
    "composite_rms_and_k_grid.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Saved: composite_rms_and_k_grid.png")
