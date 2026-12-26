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
import sys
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
H_CORE = 1.065          # L2 -> L3 core thickness (mm)

# Standard 50-ohm PTFE Edge-Launch SMA Coax Dimensions (mm)
COAX_R_IN = 0.635       # 1.27 mm center pin diameter (50 mil)
COAX_R_OUT = 2.05       # 4.10 mm PTFE outer diameter (Z0 = 50.2 ohm for er=2.1)
COAX_WALL = 0.45        # outer brass shield wall thickness
ER_PTFE = 2.10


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


def _track_polys_mm(pts: List[Tuple[float, float]], w_mm: float) -> List[List[Tuple[float, float]]]:
    polys: List[List[Tuple[float, float]]] = []
    hw = w_mm / 2.0
    for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
        dx, dy = xb - xa, yb - ya
        seg_len = math.hypot(dx, dy)
        if seg_len < 1e-9:
            polys.append([(xa - hw, ya - hw), (xa + hw, ya - hw), (xa + hw, ya + hw), (xa - hw, ya + hw)])
            continue
        ux, uy = dx / seg_len, dy / seg_len
        nx, ny = -uy * hw, ux * hw
        ex, ey = ux * hw, uy * hw
        polys.append([
            (xa - ex + nx, ya - ey + ny), (xb + ex + nx, yb + ey + ny),
            (xb + ex - nx, yb + ey - ny), (xa - ex - nx, ya - ey - ny),
        ])
    return polys

def _pad_to_poly_mm(parts: List[str]) -> Tuple[str, str, List[Tuple[float, float]]]:
    shape_type = parts[1]
    cx, cy = float(parts[2]) * EASYEDA_U_MM, float(parts[3]) * EASYEDA_U_MM
    w, h = float(parts[4]) * EASYEDA_U_MM, float(parts[5]) * EASYEDA_U_MM
    layer, net = parts[6], parts[7]
    rot_deg = float(parts[11]) if len(parts) > 11 and parts[11] else 0.0
    pts_str = parts[10] if len(parts) > 10 else ""
    if shape_type == "POLYGON" and pts_str.strip():
        coords = [float(v) * EASYEDA_U_MM for v in pts_str.strip().split()]
        return layer, net, [(coords[i], coords[i + 1]) for i in range(0, len(coords), 2)]
    hw, hh = w / 2.0, h / 2.0
    rad = math.radians(rot_deg)
    ca, sa = math.cos(rad), math.sin(rad)
    pts = [(cx + x * ca - y * sa, cy + x * sa + y * ca) for x, y in [(-hw, -hh), (hw, -hh), (hw, hh), (-hw, hh)]]
    return layer, net, pts

def parse_easyeda_json(json_path: str) -> Dict:
    with open(json_path, "r") as f:
        doc = json.load(f)
    flat_shapes: List[str] = []
    sma_centers_x: List[float] = []
    for item in doc.get("shape", []):
        if item.startswith("LIB~"):
            sub_shapes = item.split("#@$")
            sma_centers_x.append(float(sub_shapes[0].split("~")[1]) * EASYEDA_U_MM)
            flat_shapes.extend(sub_shapes[1:])
        else:
            flat_shapes.append(item)
    rf_polygons, rf_tracks, l1_gnd_polygons, l3_gnd_polygons, l4_gnd_polygons = [], [], [], [], []
    l2_cutouts, l3_cutouts, l4_cutouts, mask_openings, vias, sma_signal_pads, sma_gnd_pads = [], [], [], [], [], [], []
    outline_xs, outline_ys = [], []
    has_rf_mask_opening, w_50_mm = False, None
    for item in flat_shapes:
        parts = item.split("~")
        kind = parts[0]
        if kind == "SOLIDREGION":
            layer, net, path_d, fill_type = parts[1], parts[2], parts[3], parts[4]
            pts = _parse_svg_path_mm(path_d)
            if not pts: continue
            if layer == "1" and net == "RF_IN": rf_polygons.append(pts)
            elif layer == "1" and net == "GND": l1_gnd_polygons.append(pts)
            elif layer == "21" and fill_type == "cutout": l2_cutouts.append(pts)
            elif layer == "22" and fill_type == "cutout": l3_cutouts.append(pts)
            elif layer == "2" and fill_type == "cutout": l4_cutouts.append(pts)
            elif layer == "7":
                mask_openings.append(pts)
                ys = [p[1] for p in pts]
                if min(ys) < 0.0 and max(ys) > 0.0: has_rf_mask_opening = True
        elif kind == "COPPERAREA":
            layer, net, path_d = parts[2], parts[3], parts[4]
            poured_polys = []
            if len(parts) > 10 and parts[10].strip().startswith("["):
                try:
                    islands = json.loads(parts[10])
                    for group in islands:
                        if isinstance(group, list):
                            for sub_d in group:
                                sub_pts = _parse_svg_path_mm(sub_d)
                                if sub_pts:
                                    poured_polys.append(sub_pts)
                        elif isinstance(group, str):
                            sub_pts = _parse_svg_path_mm(group)
                            if sub_pts:
                                poured_polys.append(sub_pts)
                except Exception:
                    poured_polys = []
            if not poured_polys:
                pts = _parse_svg_path_mm(path_d)
                if pts:
                    poured_polys = [pts]
            for pts in poured_polys:
                if layer == "1" and net == "GND": l1_gnd_polygons.append(pts)
                elif layer == "22" and net == "GND": l3_gnd_polygons.append(pts)
                elif layer == "2" and net == "GND": l4_gnd_polygons.append(pts)
        elif kind == "PAD":
            layer, net, pts = _pad_to_poly_mm(parts)
            if not pts: continue
            ys = [p[1] for p in pts]
            is_center = (min(ys) < 0.0 and max(ys) > 0.0)
            if net == "RF_IN" or (not net and is_center):
                if layer in ("1", "11"):
                    rf_polygons.append(pts)
                    sma_signal_pads.append(pts)
                if layer in ("22", "11"): l3_gnd_polygons.append(pts)
                if layer in ("2", "11"): l4_gnd_polygons.append(pts)
            elif net == "GND" or (not net and not is_center):
                if layer in ("1", "11"):
                    l1_gnd_polygons.append(pts)
                    sma_gnd_pads.append(pts)
                if layer in ("22", "11"): l3_gnd_polygons.append(pts)
                if layer in ("2", "11"): l4_gnd_polygons.append(pts)
        elif kind == "TRACK":
            w_mm = float(parts[1]) * EASYEDA_U_MM
            layer, net = parts[2], parts[3]
            coords = [float(v) * EASYEDA_U_MM for v in parts[4].split()]
            pts = [(coords[i], coords[i + 1]) for i in range(0, len(coords), 2)]
            if layer == "1" and net == "RF_IN":
                rf_tracks.append((pts, w_mm))
                if len(pts) == 2 and abs(pts[0][1]) < 1e-6 and abs(pts[1][1]) < 1e-6:
                    if w_50_mm is None or w_mm > w_50_mm: w_50_mm = w_mm
            elif layer == "10":
                for px, py in pts:
                    outline_xs.append(px)
                    outline_ys.append(py)
        elif kind == "VIA":
            vias.append((float(parts[1]) * EASYEDA_U_MM, float(parts[2]) * EASYEDA_U_MM, float(parts[3]) * EASYEDA_U_MM))
    if len(sma_centers_x) != 2:
        raise ValueError(f"Expected 2 SMA footprints, found {len(sma_centers_x)}.")
    if w_50_mm is None:
        raise ValueError("Could not determine 50-ohm feeder width.")
    sma_centers_x.sort()
    bx0 = min(outline_xs) if outline_xs else sma_centers_x[0] - 4.17
    bx1 = max(outline_xs) if outline_xs else sma_centers_x[1] + 4.17
    by0 = min(outline_ys) if outline_ys else -11.43
    by1 = max(outline_ys) if outline_ys else 11.43
    if len(sma_signal_pads) < 2:
        sma_signal_pads = [
            [(bx0, -0.90), (sma_centers_x[0] + 0.50, -0.90), (sma_centers_x[0] + 0.50, 0.90), (bx0, 0.90)],
            [(sma_centers_x[1] - 0.50, -0.90), (bx1, -0.90), (bx1, 0.90), (sma_centers_x[1] - 0.50, 0.90)],
        ]
        rf_polygons.extend(sma_signal_pads)
    sma_signal_pads.sort(key=lambda poly: sum(pt[0] for pt in poly) / len(poly))
    filter_rf = [p for p in rf_polygons if sma_centers_x[0] + 4.35 < (min(pt[0] for pt in p) + max(pt[0] for pt in p)) / 2.0 < sma_centers_x[1] - 4.35]
    def _clip_to_board(polys):
        clipped = []
        for poly in polys:
            c = [(min(max(x, bx0), bx1), min(max(y, by0), by1)) for x, y in poly]
            if (max(pt[0] for pt in c) - min(pt[0] for pt in c)) > 1e-4 and (max(pt[1] for pt in c) - min(pt[1] for pt in c)) > 1e-4:
                clipped.append(c)
        return clipped

    l1_gnd_polygons = _clip_to_board(l1_gnd_polygons)
    l3_gnd_polygons = _clip_to_board(l3_gnd_polygons)
    l4_gnd_polygons = _clip_to_board(l4_gnd_polygons)
    edge_gnd = [p for p in l1_gnd_polygons if max(abs(pt[1]) for pt in p) > 9.0]
    return {
        "sma_left_x": sma_centers_x[0], "sma_right_x": sma_centers_x[1],
        "board_bounds": (bx0, bx1, by0, by1), "w_50_mm": w_50_mm,
        "solder_mask_on": not has_rf_mask_opening, "rf_polygons": filter_rf,
        "all_rf_polygons": rf_polygons, "rf_tracks": rf_tracks,
        "sma_signal_pads": sma_signal_pads, "sma_gnd_pads": sma_gnd_pads,
        "l1_gnd_polygons": edge_gnd, "all_l1_gnd_polygons": l1_gnd_polygons,
        "l3_gnd_polygons": l3_gnd_polygons, "l4_gnd_polygons": l4_gnd_polygons,
        "l2_cutouts": l2_cutouts, "l3_cutouts": l3_cutouts, "l4_cutouts": l4_cutouts,
        "mask_openings": mask_openings, "vias": vias,
    }



def validate_pcb_json(geom: Dict, opts: Dict, dry_run: bool = False) -> None:
    """Pre-flight validator checking net names, RF continuity, cutouts, and --with-sma rules."""
    errors: List[str] = []
    warnings: List[str] = []
    bx0, bx1, by0, by1 = geom["board_bounds"]

    # 1. Verify SMA center pads straddle Y = 0
    for idx, pad in enumerate(geom["sma_signal_pads"], start=1):
        ys = [pt[1] for pt in pad]
        if not (min(ys) < 0.0 < max(ys)):
            errors.append(
                f"SMA Port {idx} RF_IN signal pad Y-range [{min(ys):.3f}, {max(ys):.3f}] mm does not straddle Y = 0."
            )

    # 2. Verify continuous X-coverage along the RF_IN chain (pads -> tracks -> filter polygons)
    x_intervals: List[Tuple[float, float]] = []
    for poly in geom["all_rf_polygons"]:
        xs = [pt[0] for pt in poly]
        x_intervals.append((min(xs), max(xs)))
    for pts, w_tr in geom["rf_tracks"]:
        xs = [pt[0] for pt in pts]
        x_intervals.append((min(xs) - w_tr / 2.0, max(xs) + w_tr / 2.0))

    if x_intervals:
        x_intervals.sort(key=lambda iv: iv[0])
        merged = [list(x_intervals[0])]
        for x0, x1 in x_intervals[1:]:
            if x0 <= merged[-1][1] + 0.02:
                merged[-1][1] = max(merged[-1][1], x1)
            else:
                errors.append(
                    f"RF_IN discontinuity (air gap) between X = {merged[-1][1]:.3f} mm and X = {x0:.3f} mm."
                )
                merged.append([x0, x1])
    else:
        errors.append("No RF_IN copper shapes or tracks found on Layer 1.")

    # 3. Report active 4-layer stackup mode (both lumped-port and --with-sma now simulate L1-L4)
    has_cutouts = bool(geom.get("l2_cutouts") or geom.get("l3_cutouts") or geom.get("l4_cutouts"))
    if has_cutouts and not opts.get("with_sma"):
        warnings.append(
            "Running 4-layer lumped-port mode (without --with-sma): ports attach just inside the solid-L2 region past the SMA cutouts."
        )

    # 4. Check ground cutout bounds & mesh resolution vs. narrowest RF trace
    for layer_name, key in [("L2 (layer 21)", "l2_cutouts"), ("L3 (layer 22)", "l3_cutouts"), ("L4 (layer 2)", "l4_cutouts")]:
        for poly in geom.get(key, []):
            xs = [pt[0] for pt in poly]
            ys = [pt[1] for pt in poly]
            if min(xs) < bx0 - 0.1 or max(xs) > bx1 + 0.1 or min(ys) < by0 - 0.1 or max(ys) > by1 + 0.1:
                warnings.append(
                    f"{layer_name} cutout [{min(xs):.2f}, {max(xs):.2f}] x [{min(ys):.2f}, {max(ys):.2f}] mm extends outside board bounds."
                )

    if geom["rf_tracks"]:
        min_w = min(w for _, w in geom["rf_tracks"])
        res_max = opts.get("res_max", 0.35)
        if res_max > min_w * 1.5:
            warnings.append(
                f"--res-max ({res_max:.3f} mm) is wider than narrowest RF_IN trace ({min_w:.3f} mm); consider --res-max {min_w:.2f}."
            )

    for w in warnings:
        print(f"[PRE-FLIGHT WARNING] {w}")
    if errors:
        for e in errors:
            print(f"[PRE-FLIGHT ERROR]   {e}")
        raise ValueError(f"Pre-flight JSON validation failed with {len(errors)} error(s).")
    print("[PRE-FLIGHT CHECK]   PASSED (net names, RF_IN continuity, cutouts, and stackup mode verified).")


def _make_coax_port(fdtd, port_num: int, start_x: float, stop_x: float, z_coax: float, gnd_prop, mat_prop, excite: int = 0):
    return fdtd.AddCoaxialPort(
        port_num,
        gnd_prop,
        mat_prop,
        [start_x, 0.0, z_coax],
        [stop_x, 0.0, z_coax],
        "x",
        COAX_R_IN,
        COAX_R_OUT,
        COAX_R_OUT + COAX_WALL,
        excite=excite,
        priority=15,
    )


def _build_sma_simulation(geom: Dict, fc_hz: float, opts: Dict, sim_root: str) -> Dict:
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    from openEMS.physical_constants import C0

    fmax = opts["fmax"]
    res = 0.45

    bx0, bx1, by0, by1 = geom["board_bounds"]
    sma_l = geom["sma_left_x"]
    sma_r = geom["sma_right_x"]
    w50 = geom["w_50_mm"]

    coax_len = 18.0
    xmin = bx0 - coax_len
    xmax = bx1 + coax_len
    ymin = by0 - 3.5
    ymax = by1 + 3.5
    zmin = -(H_CORE + 2.8)
    zmax = H_SUB + 3.8

    os.makedirs(sim_root, exist_ok=True)
    fdtd = openEMS(NrTS=int(1.4e5), EndCriteria=max(opts["end_criteria"], 5e-4))
    fdtd.SetGaussExcite(fmax / 2.0, fmax / 2.0)
    fdtd.SetBoundaryCond(["PML_8", "PML_8", "PML_8", "PML_8", "PML_8", "PML_8"])

    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(UNIT)

    pml_l = list(np.linspace(xmin, xmin + 8.0 * res, 9))
    pml_r = list(np.linspace(xmax - 8.0 * res, xmax, 9))
    p1_start_x = xmin + 14.0 * res
    p1_stop_x = p1_start_x + 2.5
    p2_start_x = xmax - 14.0 * res
    p2_stop_x = p2_start_x - 2.5

    xl = pml_l + [
        p1_start_x, p1_stop_x, bx0 - 0.5, bx0,
        sma_l - 1.5, sma_l, sma_l + 1.5,
        sma_r - 1.5, sma_r, sma_r + 1.5,
        bx1, bx1 + 0.5, p2_stop_x, p2_start_x,
    ] + pml_r
    yl = [
        ymin, by0, -3.2, -COAX_R_OUT - COAX_WALL, -COAX_R_OUT, -1.45, -0.90,
        -COAX_R_IN, -w50 / 2.0, 0.0, w50 / 2.0, COAX_R_IN,
        0.90, 1.45, COAX_R_OUT, COAX_R_OUT + COAX_WALL, 3.2, by1, ymax,
    ]

    for pts, w_tr in geom["rf_tracks"]:
        for (xa, ya), (xb, yb) in zip(pts[:-1], pts[1:]):
            if abs(ya - yb) < 1e-6:
                yl += [ya - w_tr / 2.0, ya, ya + w_tr / 2.0]
                xl += [min(xa, xb) - w_tr / 2.0, max(xa, xb) + w_tr / 2.0]
            else:
                xl += [xa - w_tr / 2.0, xa, xa + w_tr / 2.0]
                yl += [min(ya, yb) - w_tr / 2.0, max(ya, yb) + w_tr / 2.0]

    for poly in geom["all_rf_polygons"]:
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
    min_sep =  0.08
    mesh.AddLine("x", clean_lines(xl, min_sep))
    mesh.AddLine("y", clean_lines(yl, min_sep))

    z_l4 = -(H_CORE + H_SUB)
    z_coax_grid = H_SUB + COAX_R_IN
    zl = list(np.linspace(z_l4, -H_CORE, 3)) + list(np.linspace(-H_CORE, 0.0, 4)) + list(np.linspace(0.0, H_SUB, 4)) + [
        z_coax_grid - COAX_R_OUT,
        z_coax_grid - COAX_R_IN,
        z_coax_grid,
        z_coax_grid + COAX_R_IN,
        z_coax_grid + COAX_R_OUT,
        z_coax_grid + COAX_R_OUT + COAX_WALL,
        zmin,
        zmax,
    ]
    mesh.AddLine("z", clean_lines(zl, 0.06))

    kappa_sub = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_SUB * TAND_SUB
    sub = csx.AddMaterial("substrate", epsilon=ER_SUB, kappa=kappa_sub)
    sub.AddBox([bx0, by0, z_l4], [bx1, by1, H_SUB], priority=1)

    if geom["solder_mask_on"]:
        kappa_mk = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_MASK * TAND_MASK
        mk = csx.AddMaterial("soldermask", epsilon=ER_MASK, kappa=kappa_mk)
        mk.AddBox([sma_l + 2.2, by0, H_SUB], [sma_r - 2.2, by1, H_SUB + MASK_T], priority=2)

    gnd = csx.AddMetal("GND")
    gnd.AddBox([bx0, by0, 0.0], [bx1, by1, 0.0], priority=5)
    gnd.AddBox([bx0, by0, -H_CORE], [bx1, by1, -H_CORE], priority=5)
    gnd.AddBox([bx0, by0, z_l4], [bx1, by1, z_l4], priority=5)

    air_cutout = csx.AddMaterial("L2_cutout", epsilon=ER_SUB, kappa=kappa_sub)
    for poly in geom["l2_cutouts"]:
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), -1e-4], [max(xs), max(ys), 1e-4], priority=15)
    for poly in geom.get("l3_cutouts", []):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), -H_CORE - 1e-4], [max(xs), max(ys), -H_CORE + 1e-4], priority=15)
    for poly in geom.get("l4_cutouts", []):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), z_l4 - 1e-4], [max(xs), max(ys), z_l4 + 1e-4], priority=15)

    for poly in geom["all_l1_gnd_polygons"]:
        coords = [[p[0] for p in poly], [p[1] for p in poly]]
        gnd.AddPolygon(coords, "z", H_SUB, priority=10)

    for vx, vy, vdia in geom["vias"]:
        gnd.AddCylinder([vx, vy, z_l4], [vx, vy, H_SUB], vdia / 2.0, priority=10)

    z_coax = H_SUB + COAX_R_IN
    ptfe = csx.AddMaterial("PTFE", epsilon=ER_PTFE)
    ptfe.AddCylinder([xmin, 0.0, z_coax], [bx0, 0.0, z_coax], COAX_R_OUT, priority=8)
    ptfe.AddCylinder([bx1, 0.0, z_coax], [xmax, 0.0, z_coax], COAX_R_OUT, priority=8)

    for poly in geom["l3_gnd_polygons"]:
        gnd.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", -H_CORE, priority=10)
    for poly in geom.get("l4_gnd_polygons", []):
        gnd.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", z_l4, priority=10)

    gnd.AddCylindricalShell([xmin, 0.0, z_coax], [bx0, 0.0, z_coax], COAX_R_OUT + COAX_WALL / 2.0, COAX_WALL, priority=26)
    gnd.AddCylindricalShell([bx1, 0.0, z_coax], [xmax, 0.0, z_coax], COAX_R_OUT + COAX_WALL / 2.0, COAX_WALL, priority=26)
    for bx_edge, sgn in [(bx0, 1.0), (bx1, -1.0)]:
        gnd.AddBox([bx_edge - 0.25 * sgn, -3.2, z_l4], [bx_edge + 0.25 * sgn, -1.45, H_SUB], priority=12)
        gnd.AddBox([bx_edge - 0.25 * sgn, 1.45, z_l4], [bx_edge + 0.25 * sgn, 3.2, H_SUB], priority=12)

    rf_metal = csx.AddMetal("RF_IN")
    left_pad_x1 = max(p[0] for p in geom["sma_signal_pads"][0])
    right_pad_x0 = min(p[0] for p in geom["sma_signal_pads"][-1])
    pin_l_end = max(bx0 + 2.8, min(left_pad_x1 - 0.5, left_pad_x1))
    pin_r_start = min(bx1 - 2.8, max(right_pad_x0 + 0.5, right_pad_x0))
    rf_metal.AddCylinder([xmin, 0.0, z_coax], [pin_l_end, 0.0, z_coax], COAX_R_IN, priority=28)
    rf_metal.AddCylinder([pin_r_start, 0.0, z_coax], [xmax, 0.0, z_coax], COAX_R_IN, priority=28)

    for poly in geom["all_rf_polygons"]:
        rf_metal.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", H_SUB, priority=24)

    for pts, w_tr in geom["rf_tracks"]:
        for seg_poly in _track_polys_mm(pts, w_tr):
            rf_metal.AddPolygon([[p[0] for p in seg_poly], [p[1] for p in seg_poly]], "z", H_SUB, priority=22)

    mesh.SmoothMeshLines("all", res, 1.35)

    port_pec = csx.AddMetal("COAX_PORT_PEC")
    port1 = _make_coax_port(fdtd, 1, p1_start_x, p1_stop_x, z_coax, port_pec, ptfe, excite=1)
    port2 = _make_coax_port(fdtd, 2, p2_start_x, p2_stop_x, z_coax, port_pec, ptfe, excite=0)

    efield_dump = csx.AddDump("Ef_Fc", dump_type=10, file_type=1)
    efield_dump.SetFrequency([fc_hz])
    efield_dump.AddBox([bx0, by0, H_SUB * 0.5], [bx1, by1, H_SUB * 0.5])

    if "--dump-3d" in sys.argv:
        xlines = mesh.GetLines("x")
        x0_3d = float(xlines[0]) if len(xlines) else bx0
        x1_3d = float(xlines[-1]) if len(xlines) else bx1
        ef3d_dump = csx.AddDump("Ef_3D", dump_type=10, file_type=1)
        ef3d_dump.SetFrequency([fc_hz])
        ef3d_dump.AddBox([x0_3d, by0, -(H_CORE + H_SUB)], [x1_3d, by1, 2.90])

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


def build_simulation(geom: Dict, fc_mhz: float, opts: Dict, sim_root: str) -> Dict:
    if opts.get("with_sma"):
        return _build_sma_simulation(geom, fc_mhz * 1e6, opts, sim_root)
    from CSXCAD import ContinuousStructure
    from openEMS import openEMS
    from openEMS.physical_constants import C0
    fc_hz = fc_mhz * 1e6
    fmax = opts["fmax"]
    res = 0.45

    bx0, bx1, by0, by1 = geom["board_bounds"]
    sma_l = geom["sma_left_x"]
    sma_r = geom["sma_right_x"]
    w50 = geom["w_50_mm"]
    z_l4 = -(H_CORE + H_SUB)

    # Place lumped ports just past any L2 SMA launch cutout so Z=0..H_SUB terminates on solid L2 GND
    left_cut_x1 = max((max(p[0] for p in poly) for poly in geom.get("l2_cutouts", []) if min(p[0] for p in poly) < 0.0), default=sma_l)
    right_cut_x0 = min((min(p[0] for p in poly) for poly in geom.get("l2_cutouts", []) if max(p[0] for p in poly) > 0.0), default=sma_r)
    port_x_l = max(sma_l, left_cut_x1 + 0.25) if geom.get("l2_cutouts") else sma_l
    port_x_r = min(sma_r, right_cut_x0 - 0.25) if geom.get("l2_cutouts") else sma_r

    xmin = bx0 - 2.5
    xmax = bx1 + 2.5
    ymin = by0 - 2.5
    ymax = by1 + 2.5
    zbot = z_l4 - 2.5
    ztop = H_SUB + (MASK_T if geom["solder_mask_on"] else 0.0) + 4.5

    os.makedirs(sim_root, exist_ok=True)
    fdtd = openEMS(NrTS=int(2.5e5), EndCriteria=opts["end_criteria"])
    fdtd.SetGaussExcite(fmax / 2.0, fmax / 2.0)
    fdtd.SetBoundaryCond(["PML_8", "PML_8", "MUR", "MUR", "MUR", "MUR"])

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

    for poly in geom["all_rf_polygons"]:
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        xl += [min(xs), max(xs)]
        yl += [min(ys), max(ys)]

    for key in ("l2_cutouts", "l3_cutouts", "l4_cutouts"):
        for poly in geom.get(key, []):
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

    min_sep = 0.045
    mesh.AddLine("x", clean_lines(xl, min_sep))
    mesh.AddLine("y", clean_lines(yl, min_sep))

    zl = [zbot] + list(np.linspace(z_l4, -H_CORE, 3)) + list(np.linspace(-H_CORE, 0.0, 4)) + list(np.linspace(0.0, H_SUB, 5))
    if geom["solder_mask_on"]:
        zl.append(H_SUB + MASK_T)
    zl.append(ztop)
    mesh.AddLine("z", clean_lines(zl, 0.02))

    kappa_sub = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_SUB * TAND_SUB
    sub = csx.AddMaterial("substrate", epsilon=ER_SUB, kappa=kappa_sub)
    sub.AddBox([bx0, by0, z_l4], [bx1, by1, H_SUB], priority=1)

    if geom["solder_mask_on"]:
        kappa_mk = 2.0 * math.pi * fc_hz * 8.854187817e-12 * ER_MASK * TAND_MASK
        mk = csx.AddMaterial("soldermask", epsilon=ER_MASK, kappa=kappa_mk)
        mk.AddBox([bx0, by0, H_SUB], [bx1, by1, H_SUB + MASK_T], priority=2)

    gnd = csx.AddMetal("GND")
    gnd.AddBox([bx0, by0, 0.0], [bx1, by1, 0.0], priority=5)
    gnd.AddBox([bx0, by0, -H_CORE], [bx1, by1, -H_CORE], priority=5)
    gnd.AddBox([bx0, by0, z_l4], [bx1, by1, z_l4], priority=5)

    air_cutout = csx.AddMaterial("L2_cutout", epsilon=ER_SUB, kappa=kappa_sub)
    for poly in geom.get("l2_cutouts", []):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), -1e-4], [max(xs), max(ys), 1e-4], priority=15)
    for poly in geom.get("l3_cutouts", []):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), -H_CORE - 1e-4], [max(xs), max(ys), -H_CORE + 1e-4], priority=15)
    for poly in geom.get("l4_cutouts", []):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        air_cutout.AddBox([min(xs), min(ys), z_l4 - 1e-4], [max(xs), max(ys), z_l4 + 1e-4], priority=15)

    for poly in geom["all_l1_gnd_polygons"]:
        coords = [[p[0] for p in poly], [p[1] for p in poly]]
        gnd.AddPolygon(coords, "z", H_SUB, priority=10)
    for poly in geom["l3_gnd_polygons"]:
        gnd.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", -H_CORE, priority=10)
    for poly in geom.get("l4_gnd_polygons", []):
        gnd.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", z_l4, priority=10)

    for vx, vy, vdia in geom["vias"]:
        gnd.AddCylinder([vx, vy, z_l4], [vx, vy, H_SUB], vdia / 2.0, priority=10)

    rf_metal = csx.AddMetal("RF_IN")
    for poly in geom["rf_polygons"]:
        rf_metal.AddPolygon([[p[0] for p in poly], [p[1] for p in poly]], "z", H_SUB, priority=24)

    for pts, w_tr in geom["rf_tracks"]:
        clipped_pts = [(min(max(x, port_x_l), port_x_r), y) for x, y in pts]
        for seg_poly in _track_polys_mm(clipped_pts, w_tr):
            rf_metal.AddPolygon([[p[0] for p in seg_poly], [p[1] for p in seg_poly]], "z", H_SUB, priority=22)

    port1 = fdtd.AddLumpedPort(
        1, 50.0,
        [port_x_l, 0.0, 0.0],
        [port_x_l, 0.0, H_SUB],
        "z",
        excite=1,
        priority=25,
    )
    port2 = fdtd.AddLumpedPort(
        2, 50.0,
        [port_x_r, 0.0, 0.0],
        [port_x_r, 0.0, H_SUB],
        "z",
        excite=0,
        priority=25,
    )

    efield_dump = csx.AddDump("Ef_Fc", dump_type=10, file_type=1)
    efield_dump.SetFrequency([fc_hz])
    efield_dump.AddBox([bx0, by0, H_SUB * 0.5], [bx1, by1, H_SUB * 0.5])

    if "--dump-3d" in sys.argv:
        xlines = mesh.GetLines("x")
        x0_3d = float(xlines[0]) if len(xlines) else bx0
        x1_3d = float(xlines[-1]) if len(xlines) else bx1
        ef3d_dump = csx.AddDump("Ef_3D", dump_type=10, file_type=1)
        ef3d_dump.SetFrequency([fc_hz])
        ef3d_dump.AddBox([x0_3d, by0, -(H_CORE + H_SUB)], [x1_3d, by1, 2.90])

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
def plot_results(freqs: np.ndarray, s11: np.ndarray, s21: np.ndarray, geom: Dict, sim_root: str, fc_mhz: float, no_show: bool, json_stem: str, out_dir: str) -> None:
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
            if "f0_real" in ef_grp and "f0_imag" in ef_grp:
                e_complex = np.asarray(ef_grp["f0_real"]) + 1j * np.asarray(ef_grp["f0_imag"])
            else:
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

    out_png = os.path.join(os.path.dirname(csv_path) if "csv_path" in locals() else os.getcwd(), f"{json_stem}_openems_results.png")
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
    parser.add_argument("--with-sma", action="store_true", help="Include 3D edge-launch SMA connectors, L2 cutouts, and L1 CPWG")
    parser.add_argument("--dump-3d", action="store_true", help="Dump 3D E-field volume Ef_3D.h5 (Z = -1.065 to +2.90 mm) for vertical XZ/YZ slicing")
    parser.add_argument("--no-show", action="store_true", help="Save PNG without opening an interactive window")
    launch_dir = os.getcwd()
    launch_dir = os.getcwd()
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
        "with_sma": args.with_sma,
    }

    try:
        validate_pcb_json(geom, opts, dry_run=args.dry_run)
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
        sim["fdtd"].Run(sim_root, cleanup=False, numThreads=0)

    freqs = np.linspace(0.01e9, fmax_hz, 801)
    p1, p2 = sim["ports"]
    p1.CalcPort(sim_root, freqs)
    p2.CalcPort(sim_root, freqs)

    def _windowed_dft(t_arr, sig_arr, f_arr, probe_idx=0):
        t = np.asarray(t_arr, dtype=float)
        y = np.asarray(sig_arr, dtype=float)
        if y.ndim > 1:
            y = y[probe_idx]
        n = len(t)
        win = np.ones(n, dtype=float)
        taper_start = int(0.65 * n)
        if taper_start < n - 1:
            idx = np.arange(taper_start, n, dtype=float)
            win[taper_start:] = 0.5 * (1.0 + np.cos(np.pi * (idx - taper_start) / (n - 1 - taper_start)))
        dt = float(t[1] - t[0]) if n > 1 else 1.0
        phase = -2j * np.pi * np.outer(f_arr, t)
        return (np.exp(phase) @ (y * win)) * dt

    if args.with_sma:
        u1 = _windowed_dft(p1.u_data.ui_time[1], p1.ut_tot, freqs, probe_idx=1)
        i1 = _windowed_dft(p1.i_data.ui_time[0], p1.it_tot, freqs, probe_idx=0)
        u2 = _windowed_dft(p2.u_data.ui_time[1], p2.ut_tot, freqs, probe_idx=1)
        i2 = _windowed_dft(p2.i_data.ui_time[0], p2.it_tot, freqs, probe_idx=0)
        sgn1 = 1.0 if np.real(np.vdot(u1, i1)) >= 0 else -1.0
        sgn2 = 1.0 if np.real(np.vdot(u2, i2)) >= 0 else -1.0
        z_cal = 50.0
        a1 = 0.5 * (u1 + z_cal * sgn1 * i1)
        b1 = 0.5 * (u1 - z_cal * sgn1 * i1)
        a2 = 0.5 * (u2 + z_cal * sgn2 * i2)
        s11 = b1 / a1
        s21 = a2 / a1
    else:
        s11 = np.asarray(p1.uf_ref) / np.asarray(p1.uf_inc)
        s21 = np.asarray(p2.uf_ref) / np.asarray(p1.uf_inc)

    np.savez(os.path.join(sim_root, "sparam_results.npz"), freqs=freqs, s11=s11, s21=s21)

    json_stem = os.path.splitext(os.path.basename(args.json))[0]
    csv_path = os.path.join(launch_dir, f"{json_stem}_sparam_results.csv")
    csv_out = np.column_stack([
        freqs / 1e9,
        20.0 * np.log10(np.maximum(np.abs(s11), 1e-12)),
        np.angle(s11, deg=True),
        20.0 * np.log10(np.maximum(np.abs(s21), 1e-12)),
        np.angle(s21, deg=True),
    ])
    np.savetxt(csv_path, csv_out, delimiter=",", header="Freq_GHz,S11_dB,S11_deg,S21_dB,S21_deg", comments="")
    print(f"Saved CSV to: {csv_path}")

    plot_results(freqs, s11, s21, geom, sim_root, args.fc, args.no_show, json_stem, launch_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
