#!/usr/bin/env python3
"""Full-wave 3D openEMS verification of an EasyEDA butterfly-stub LPF JSON file.

Parses the EasyEDA Standard PCB JSON produced by butterfly_lpf.py, builds the 3D
microstrip geometry (substrate, conditional solder mask, Layer 1 RF copper polygons
and tracks, Layer 2 ground plane with SMA launch cutouts, Layer 1 coplanar launch
ground pours and edge rails, and GND stitching vias), excites the two 50-ohm ports
with MSL ports, computes S11/S21, and plots S-parameters alongside the |Ez| field
distribution at Fc.

Usage:
    python openems_easyeda_lpf.py --json filter.json --fc 2300 --dry-run
    python openems_easyeda_lpf.py --json filter.json --fc 2300
"""

import argparse
import json
import math
import os
import re
import tempfile
from typing import Dict, List, Tuple

import numpy as np

UNIT = 1e-3             # simulation drawing unit: mm
EASYEDA_U_MM = 0.254    # 1 EasyEDA unit = 10 mil = 0.254 mm
H_SUB = 0.2104          # JLC04161H-7628 prepreg thickness L1 -> L2 (mm)
ER_SUB = 4.40
TAND_SUB = 0.018
MASK_T = 0.025          # LPI solder mask thickness (mm)
ER_MASK = 3.80
TAND_MASK = 0.020


def _parse_svg_path_mm(path_d: str) -> List[Tuple[float, float]]:
    """Extract (x, y) vertices in mm from an EasyEDA 'M x y L x y ... Z' string."""
    tokens = re.findall(r"[MLZmlz]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", path_d)
    pts: List[Tuple[float, float]] = []
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if tok in ("M", "L", "m", "l"):
            i += 1
            continue
        if tok in ("Z", "z"):
            break
        x_u = float(tokens[i])
        y_u = float(tokens[i + 1])
        pts.append((x_u * EASYEDA_U_MM, y_u * EASYEDA_U_MM))
        i += 2
    return pts


def _track_boxes_mm(pts: List[Tuple[float, float]], w_mm: float) -> List[Tuple[float, float, float, float]]:
    """Convert an axis-aligned polyline of width w_mm into overlapping rectangles (x0, y0, x1, y1)."""
    boxes = []
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        if abs(ya - yb) < 1e-6:
            boxes.append((min(xa, xb) - w_mm / 2.0, ya - w_mm / 2.0, max(xa, xb) + w_mm / 2.0, ya + w_mm / 2.0))
        elif abs(xa - xb) < 1e-6:
            boxes.append((xa - w_mm / 2.0, min(ya, yb) - w_mm / 2.0, xa + w_mm / 2.0, max(ya, yb) + w_mm / 2.0))
        else:
            boxes.append((min(xa, xb) - w_mm / 2.0, min(ya, yb) - w_mm / 2.0,
                          max(xa, xb) + w_mm / 2.0, max(ya, yb) + w_mm / 2.0))
    return boxes


def parse_easyeda_json(json_path: str) -> Dict:
    """Extract RF copper, ground planes, cutouts, solder mask state, vias, and SMA ports."""
    with open(json_path, "r") as f:
        doc = json.load(f)

    shapes = doc.get("shape", [])

    rf_polygons: List[List[Tuple[float, float]]] = []
    rf_tracks: List[Tuple[List[Tuple[float, float]], float]] = []
    l1_gnd_polygons: List[List[Tuple[float, float]]] = []
    l2_cutouts: List[List[Tuple[float, float]]] = []
    vias: List[Tuple[float, float, float]] = []
    sma_centers_x: List[float] = []
    outline_xs: List[float] = []
    outline_ys: List[float] = []
    has_rf_mask_opening = False
    w_50_mm = None

    for item in shapes:
        if item.startswith("LIB~"):
            sub_shapes = item.split("#@$")
            lib_hdr = sub_shapes[0].split("~")
            sma_centers_x.append(float(lib_hdr[1]) * EASYEDA_U_MM)
            continue

        parts = item.split("~")
        kind = parts[0]

        if kind == "SOLIDREGION":
            layer = parts[1]
            net = parts[2]
            path_d = parts[3]
            fill_type = parts[4]
            pts = _parse_svg_path_mm(path_d)
            if not pts:
                continue
            if layer == "1" and net == "RF_IN":
                rf_polygons.append(pts)
            elif layer == "21" and fill_type == "cutout":
                l2_cutouts.append(pts)
            elif layer == "7":
                ys = [p[1] for p in pts]
                if min(ys) < 0.0 and max(ys) > 0.0:
                    has_rf_mask_opening = True

        elif kind == "COPPERAREA":
            layer = parts[2]
            net = parts[3]
            path_d = parts[4]
            pts = _parse_svg_path_mm(path_d)
            if layer == "1" and net == "GND" and pts:
                l1_gnd_polygons.append(pts)

        elif kind == "TRACK":
            w_mm = float(parts[1]) * EASYEDA_U_MM
            layer = parts[2]
            net = parts[3]
            coords = [float(v) * EASYEDA_U_MM for v in parts[4].split()]
            pts = [(coords[i], coords[i + 1]) for i in range(0, len(coords), 2)]
            if layer == "1" and net == "RF_IN":
                rf_tracks.append((pts, w_mm))
                if len(pts) == 2 and abs(pts[0][1]) < 1e-6 and abs(pts[1][1]) < 1e-6:
                    if w_50_mm is None or w_mm > w_50_mm:
                        w_50_mm = w_mm
            elif layer == "10":
                for px, py in pts:
                    outline_xs.append(px)
                    outline_ys.append(py)

        elif kind == "VIA":
            vx = float(parts[1]) * EASYEDA_U_MM
            vy = float(parts[2]) * EASYEDA_U_MM
            vdia = float(parts[3]) * EASYEDA_U_MM
            vias.append((vx, vy, vdia))

    if len(sma_centers_x) != 2:
        raise ValueError(f"Expected 2 SMA footprints in JSON, found {len(sma_centers_x)}.")
    if w_50_mm is None:
        raise ValueError("Could not determine 50-ohm feeder trace width from RF_IN tracks.")

    sma_centers_x.sort()
    rf_polygons = [
        p for p in rf_polygons
        if sma_centers_x[0] + 4.35 < (min(pt[0] for pt in p) + max(pt[0] for pt in p)) / 2.0 < sma_centers_x[1] - 4.35
    ]
    l1_gnd_polygons = [
        p for p in l1_gnd_polygons if max(abs(pt[1]) for pt in p) > 9.0
    ]
    board_xmin = min(outline_xs) if outline_xs else sma_centers_x[0] - 4.17
    board_xmax = max(outline_xs) if outline_xs else sma_centers_x[1] + 4.17
    board_ymin = min(outline_ys) if outline_ys else -11.43
    board_ymax = max(outline_ys) if outline_ys else 11.43

    return {
        "sma_left_x": sma_centers_x[0],
        "sma_right_x": sma_centers_x[1],
        "board_bounds": (board_xmin, board_xmax, board_ymin, board_ymax),
        "w_50_mm": w_50_mm,
        "solder_mask_on": not has_rf_mask_opening,
        "rf_polygons": rf_polygons,
        "rf_tracks": rf_tracks,
        "l1_gnd_polygons": l1_gnd_polygons,
        "l2_cutouts": l2_cutouts,
        "vias": vias,
    }


def build_simulation(geom: Dict, fc_mhz: float, opts: Dict, sim_root: str) -> Dict:
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    from openEMS.physical_constants import C0

    fc_hz = fc_mhz * 1e6
    fmax = opts["fmax"]
    res = min(C0 / (fmax * math.sqrt(ER_SUB)) / UNIT / 20.0, opts["res_max"])

    bx0, bx1, by0, by1 = geom["board_bounds"]
    sma_l = geom["sma_left_x"]
    sma_r = geom["sma_right_x"]
    w50 = geom["w_50_mm"]

    xmin = sma_l - 10.0
    xmax = sma_r + 10.0
    port_x_l = xmin
    port_x_r = xmax
    ymin = by0 - 2.0
    ymax = by1 + 2.0
    ztop = H_SUB + (MASK_T if geom["solder_mask_on"] else 0.0) + 5.0

    os.makedirs(sim_root, exist_ok=True)
    fdtd = openEMS(NrTS=int(1.5e6), EndCriteria=opts["end_criteria"])
    fdtd.SetGaussExcite(fmax / 2.0, fmax / 2.0)
    fdtd.SetBoundaryCond(["PML_8", "PML_8", "MUR", "MUR", "PEC", "MUR"])

    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(UNIT)

    xl = [xmin, xmax, bx0, bx1, sma_l, sma_r, port_x_l, port_x_r]
    yl = [ymin, ymax, by0, by1, -w50 / 2.0, 0.0, w50 / 2.0]

    for pts, w_tr in geom["rf_tracks"]:
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            if abs(ya - yb) < 1e-6:
                yl += [ya - w_tr / 2.0, ya, ya + w_tr / 2.0]
                xl += [min(xa, xb) - w_tr / 2.0, max(xa, xb) + w_tr / 2.0]
            else:
                xl += [xa - w_tr / 2.0, xa, xa + w_tr / 2.0]
                yl += [min(ya, yb) - w_tr / 2.0, max(ya, yb) + w_tr / 2.0]

    for poly in geom["rf_polygons"]:
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        xl += [min(xs), max(xs)]
        yl += [min(ys), max(ys)]

    def clean_lines(lines: List[float], min_sep: float) -> np.ndarray:
        arr = np.unique(np.round(np.asarray(lines, dtype=float), 5))
        out = [arr[0]]
        for v in arr[1:]:
            if v - out[-1] >= min_sep:
                out.append(v)
        return np.array(out)

    min_w = min(w for _, w in geom["rf_tracks"])
    min_sep = max(min_w / 4.0, 0.025)
    mesh.AddLine("x", clean_lines(xl, min_sep))
    mesh.AddLine("y", clean_lines(yl, min_sep))

    zl = list(np.linspace(0.0, H_SUB, 5))
    if geom["solder_mask_on"]:
        zl.append(H_SUB + MASK_T)
    zl.append(ztop)
    mesh.AddLine("z", np.array(zl))

    kappa_sub = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_SUB * TAND_SUB
    sub = csx.AddMaterial("substrate", epsilon=ER_SUB, kappa=kappa_sub)
    sub.AddBox([xmin, by0, 0.0], [xmax, by1, H_SUB], priority=1)

    if geom["solder_mask_on"]:
        kappa_mk = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_MASK * TAND_MASK
        mk = csx.AddMaterial("soldermask", epsilon=ER_MASK, kappa=kappa_mk)
        mk.AddBox([xmin, by0, H_SUB], [xmax, by1, H_SUB + MASK_T], priority=1)

    gnd = csx.AddMetal("GND")
    gnd.AddBox([xmin, by0, 0.0], [xmax, by1, 0.0], priority=5)

    for poly in geom["l1_gnd_polygons"]:
        coords = [[p[0] for p in poly], [p[1] for p in poly]]
        gnd.AddPolygon(coords, "z", H_SUB, priority=10)

    for vx, vy, vdia in geom["vias"]:
        gnd.AddCylinder([vx, vy, 0.0], [vx, vy, H_SUB], vdia / 2.0, priority=10)

    rf_metal = csx.AddMetal("RF_IN")
    for poly in geom["rf_polygons"]:
        coords = [[p[0] for p in poly], [p[1] for p in poly]]
        rf_metal.AddPolygon(coords, "z", H_SUB, priority=20)

    for pts, w_tr in geom["rf_tracks"]:
        for x0, y0, x1, y1 in _track_boxes_mm(pts, w_tr):
            rf_metal.AddBox([x0, y0, H_SUB], [x1, y1, H_SUB], priority=20)

    rf_metal.AddBox([xmin, -w50 / 2.0, H_SUB], [sma_l, w50 / 2.0, H_SUB], priority=20)
    rf_metal.AddBox([sma_r, -w50 / 2.0, H_SUB], [xmax, w50 / 2.0, H_SUB], priority=20)

    feed_shift = 9.0 * res
    meas_shift = 12.5
    port1 = fdtd.AddMSLPort(
        1, rf_metal,
        [xmin, -w50 / 2.0, H_SUB],
        [sma_l + 3.5, w50 / 2.0, 0.0],
        "x", "z",
        excite=-1,
        FeedShift=feed_shift,
        MeasPlaneShift=meas_shift,
        priority=25,
    )
    port2 = fdtd.AddMSLPort(
        2, rf_metal,
        [xmax, -w50 / 2.0, H_SUB],
        [sma_r - 3.5, w50 / 2.0, 0.0],
        "x", "z",
        FeedShift=feed_shift,
        MeasPlaneShift=meas_shift,
        priority=25,
    )

    efield_dump = csx.AddDump("Ef_Fc", dump_type=10, file_type=1)
    efield_dump.SetFrequency([fc_hz])
    efield_dump.AddBox([bx0, by0, H_SUB * 0.5], [bx1, by1, H_SUB * 0.5])

    mesh.SmoothMeshLines("all", res, 1.35)
    geom_file = os.path.join(sim_root, "filter_geometry.xml")
    csx.Write2XML(geom_file)

    n_cells = len(mesh.GetLines("x")) * len(mesh.GetLines("y")) * len(mesh.GetLines("z"))
    return {
        "fdtd": fdtd,
        "ports": (port1, port2),
        "sim_root": sim_root,
        "geom_file": geom_file,
        "n_cells": n_cells,
        "res": res,
        "fc_hz": fc_hz,
    }


# ----------------------------------------------------------------------------
# Plotting S11, S21, and |Ez| Field Distribution at Fc
# ----------------------------------------------------------------------------
def plot_results(freqs: np.ndarray, s11: np.ndarray, s21: np.ndarray,
                 geom: Dict, sim_root: str, fc_mhz: float, no_show: bool) -> None:
    import h5py
    import matplotlib
    if no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MplPolygon

    s11_db = 20.0 * np.log10(np.maximum(np.abs(s11), 1e-12))
    s21_db = 20.0 * np.log10(np.maximum(np.abs(s21), 1e-12))

    idx_fc = int(np.argmin(np.abs(freqs - fc_mhz * 1e6)))
    s21_fc = s21_db[idx_fc]
    s11_fc = s11_db[idx_fc]

    fig = plt.figure(figsize=(12, 8.5))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.2, 1.0], hspace=0.32)

    ax_s = fig.add_subplot(gs[0])
    ax_s.plot(freqs / 1e9, s21_db, lw=2.0, color="#1f77b4", label="|S21| Insertion Loss (dB)")
    ax_s.plot(freqs / 1e9, s11_db, lw=1.6, color="#d62728", linestyle="--", label="|S11| Return Loss (dB)")
    ax_s.axvline(fc_mhz / 1000.0, color="#2ca02c", linestyle=":", lw=1.5,
                 label=f"Design Fc = {fc_mhz:g} MHz (S21={s21_fc:.2f} dB, S11={s11_fc:.2f} dB)")
    ax_s.axhline(-3.0, color="gray", linestyle="-.", lw=0.9, alpha=0.7)
    ax_s.set_xlim(freqs[0] / 1e9, freqs[-1] / 1e9)
    ax_s.set_ylim(-50, 2)
    ax_s.set_xlabel("Frequency (GHz)")
    ax_s.set_ylabel("Magnitude (dB)")
    ax_s.set_title(f"Butterfly-Stub LPF Full-Wave openEMS Response (Fc = {fc_mhz:g} MHz, Mask {'ON' if geom['solder_mask_on'] else 'OFF'})")
    ax_s.grid(True, which="both", alpha=0.35)
    ax_s.legend(loc="lower left")

    ax_f = fig.add_subplot(gs[1])
    h5_path = os.path.join(sim_root, "Ef_Fc.h5")
    if os.path.exists(h5_path):
        with h5py.File(h5_path, "r") as hf:
            x_mm = np.asarray(hf["Mesh"]["x"]) / UNIT
            y_mm = np.asarray(hf["Mesh"]["y"]) / UNIT
            ef_grp = hf["FieldData"]["FD"]
            f_key = list(ef_grp.keys())[0]
            ds = np.asarray(ef_grp[f_key])
            if np.iscomplexobj(ds):
                e_complex = ds
            elif ds.dtype.names and "real" in ds.dtype.names:
                e_complex = ds["real"] + 1j * ds["imag"]
            elif ds.shape[-1] == 2:
                e_complex = ds[..., 0] + 1j * ds[..., 1]
            else:
                e_complex = ds

            ez = np.squeeze(e_complex[2])
            if ez.shape == (len(x_mm), len(y_mm)):
                ez = ez.T

            ez_mag = np.abs(ez)
            vmax = float(np.percentile(ez_mag, 99.2)) or 1.0
            pcm = ax_f.pcolormesh(x_mm, y_mm, ez_mag, shading="auto", cmap="inferno", vmin=0.0, vmax=vmax)
            cbar = fig.colorbar(pcm, ax=ax_f, pad=0.015)
            cbar.set_label("|Ez| (V/m)")
    else:
        ax_f.text(0.5, 0.5, "Ef_Fc.h5 field dump not found", ha="center", va="center", transform=ax_f.transAxes)

    for poly in geom["rf_polygons"]:
        ax_f.add_patch(MplPolygon(poly, closed=True, fill=False, edgecolor="cyan", lw=0.8, alpha=0.85))
    for pts, _ in geom["rf_tracks"]:
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        ax_f.plot(xs, ys, color="cyan", lw=1.0, alpha=0.85)

    bx0, bx1, by0, by1 = geom["board_bounds"]
    ax_f.set_xlim(bx0, bx1)
    ax_f.set_ylim(by0, by1)
    ax_f.set_aspect("equal", adjustable="box")
    ax_f.set_xlabel("X (mm)")
    ax_f.set_ylabel("Y (mm)")
    ax_f.set_title(f"|Ez| Substrate Field Distribution at Fc = {fc_mhz:g} MHz (Copper Overlay in Cyan)", pad=12)

    out_png = os.path.join(sim_root, f"lpf_openems_{fc_mhz:g}MHz.png")
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    print(f"Saved plot to: {out_png}")
    if not no_show:
        plt.show()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--json", required=True, help="Path to EasyEDA PCB JSON file from butterfly_lpf.py")
    parser.add_argument("--fc", type=float, required=True, help="Filter cutoff frequency Fc (MHz)")
    parser.add_argument("--fmax", type=float, default=None, help="Max simulation frequency in MHz (default: 2.2 * Fc)")
    parser.add_argument("--res-max", type=float, default=0.35, help="Maximum mesh cell size in mm (default: 0.35)")
    parser.add_argument("--end-criteria", type=float, default=1e-4, help="FDTD energy decay threshold (default: 1e-4)")
    parser.add_argument("--sim-dir", default=None, help="Directory for openEMS files and output plot")
    parser.add_argument("--dry-run", action="store_true", help="Build geometry/mesh and print stats without running FDTD")
    parser.add_argument("--post-only", action="store_true", help="Re-plot existing simulation data without re-running")
    parser.add_argument("--no-show", action="store_true", help="Save PNG without opening an interactive window")
    args = parser.parse_args()

    geom = parse_easyeda_json(args.json)
    fmax_hz = (args.fmax if args.fmax is not None else 2.2 * args.fc) * 1e6
    sim_root = args.sim_dir or os.path.join(
        tempfile.gettempdir(), f"openems_lpf_{os.path.splitext(os.path.basename(args.json))[0]}"
    )

    print(f"Loaded EasyEDA PCB: {args.json}")
    print(f"  Board size : {geom['board_bounds'][1] - geom['board_bounds'][0]:.2f} mm x "
          f"{geom['board_bounds'][3] - geom['board_bounds'][2]:.2f} mm")
    print(f"  50-ohm W   : {geom['w_50_mm']:.3f} mm | Solder Mask: {'ON' if geom['solder_mask_on'] else 'OFF'}")
    print(f"  Elements   : {len(geom['rf_polygons'])} RF polygons, {len(geom['rf_tracks'])} RF tracks, {len(geom['vias'])} vias")

    opts = {
        "fmax": fmax_hz,
        "res_max": args.res_max,
        "end_criteria": args.end_criteria,
    }

    try:
        sim = build_simulation(geom, args.fc, opts, sim_root)
    except ImportError as exc:
        print(f"openEMS/CSXCAD import failed ({exc}). Activate your openEMS environment first.")
        return 1

    print(f"  Mesh       : {sim['n_cells']:,} cells (max step {sim['res']:.3f} mm)")
    print(f"  Geometry   : {sim['geom_file']}")

    if args.dry_run:
        print("Dry run complete. Inspect geometry with: AppCSXCAD " + sim["geom_file"])
        return 0

    if not args.post_only:
        print("Running 3D openEMS FDTD simulation...")
        sim["fdtd"].Run(sim_root, cleanup=False)

    freqs = np.linspace(0.01e9, fmax_hz, 801)
    p1, p2 = sim["ports"]
    p1.CalcPort(sim_root, freqs)
    p2.CalcPort(sim_root, freqs)

    s11 = np.asarray(p1.uf_ref) / np.asarray(p1.uf_inc)
    s21 = np.asarray(p2.uf_ref) / np.asarray(p1.uf_inc)

    np.savez(os.path.join(sim_root, "sparam_results.npz"), freqs=freqs, s11=s11, s21=s21)
    plot_results(freqs, s11, s21, geom, sim_root, args.fc, args.no_show)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
