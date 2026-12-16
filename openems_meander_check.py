#!/usr/bin/env python3
"""openEMS check: is a meandered inductor line electrically equal to a straight one?

Simulates ONE series-inductor line of a butterfly-stub filter twice, with identical
microstrip ports and reference planes:
  * straight: a line of the design's apex-to-apex length (the electrical target)
  * meander : the line exactly as drawn by plan_board_layout() for a chosen board width
and compares S21 phase. Because the reference planes sit at the same distance from the
two apexes in both runs, the phase difference converts directly into

    extra electrical length of the meander (mm) = (phase_meander / phase_straight - 1) * L_straight

where 0 mm is the design intent. The stub wings are not included; this isolates the
bends and the coupling between the runs.

Geometry: zero-thickness PEC sheet on a substrate over a PEC ground plane at L2
(h = 0.2104 mm, er = 4.4). Optional 25 um solder mask (er = 3.8) over everything.
The same simplifications apply to both runs, so the comparison is differential.

Usage (with the openEMS virtual environment active, next to butterfly_lpf.py):
    python openems_meander_check.py --fc 900 --order 3 --width 30.25 --dry-run
    python openems_meander_check.py --fc 900 --order 3 --width 30.25
    python openems_meander_check.py --fc 2300 --order 5 --width 33
"""

import argparse
import math
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import butterfly_lpf as b  # noqa: E402

UNIT = 1e-3                 # drawing unit: mm
H_SUB = 0.2104              # prepreg thickness L1 to L2 (mm)
ER_SUB = 4.40
MASK_T = 0.025              # solder mask thickness (mm)
ER_MASK = 3.80


# ---------------------------------------------------------------------------
# Geometry (pure Python, no openEMS needed)
# ---------------------------------------------------------------------------
def inductor_geometry(fc_mhz, order, mask, width_mm, idx=0):
  """Straight and meandered center-line paths (mm) for inductor `idx`, left apex at x = 0."""
  design = b.design_butterfly_lowpass(fc_mhz, order, mask)
  plan = b.plan_board_layout(design, width_mm)
  ind = plan["inductors"][idx]
  ax = plan["stub_apex_x_mm"][idx]
  path_m = [(x - ax, y) for x, y in ind["path_mm"]]
  ell = ind["ell_mm"]
  rules = b._meander_rules(design, plan["board_height_mm"])
  return {
      "design": design,
      "plan": plan,
      "ind": ind,
      "w": ind["width_mm"],
      "ell": ell,
      "d": ind["d_mm"],
      "type": ind["type"],
      "K": ind["K"],
      "A": ind["A_mm"],
      "rules": rules,
      "path_straight": [(0.0, 0.0), (ell, 0.0)],
      "path_meander": path_m,
  }


def strip_boxes(path, w):
  """Axis-aligned rectangles (x0, y0, x1, y1) covering a polyline strip of width w.
  Each segment is extended by w/2 at both ends so 90-degree corners are filled."""
  boxes = []
  for (xa, ya), (xb, yb) in zip(path[:-1], path[1:]):
    if abs(ya - yb) < 1e-9:      # horizontal
      boxes.append((min(xa, xb) - w / 2, ya - w / 2, max(xa, xb) + w / 2, ya + w / 2))
    elif abs(xa - xb) < 1e-9:    # vertical
      boxes.append((xa - w / 2, min(ya, yb) - w / 2, xa + w / 2, max(ya, yb) + w / 2))
    else:
      raise ValueError("Only axis-aligned segments are supported.")
  return boxes


def strip_mesh_lines(path, w):
  """Mesh lines (x_lines, y_lines) that resolve every strip edge with 3 cells across."""
  xl, yl = [], []
  for (xa, ya), (xb, yb) in zip(path[:-1], path[1:]):
    if abs(ya - yb) < 1e-9:      # horizontal strip: resolve in y, end caps in x
      yl += [ya - w / 2, ya - w / 6, ya + w / 6, ya + w / 2]
      xl += [min(xa, xb) - w / 2, max(xa, xb) + w / 2]
    else:                        # vertical strip
      xl += [xa - w / 2, xa - w / 6, xa + w / 6, xa + w / 2]
      yl += [min(ya, yb) - w / 2, max(ya, yb) + w / 2]
  return xl, yl


def clean_lines(lines, min_sep):
  """Sort, round, and drop lines closer than min_sep (avoids tiny cells)."""
  arr = np.unique(np.round(np.asarray(lines, dtype=float), 5))
  out = [arr[0]]
  for v in arr[1:]:
    if v - out[-1] >= min_sep:
      out.append(v)
  return np.array(out)


# ---------------------------------------------------------------------------
# Simulation setup
# ---------------------------------------------------------------------------
def build_simulation(name, path, w, opts, sim_root):
  from CSXCAD import ContinuousStructure
  from openEMS import openEMS
  from openEMS.physical_constants import C0

  fmax = opts["fmax"]
  lp = opts["port_len"]
  res = min(C0 / (fmax * math.sqrt(ER_SUB)) / UNIT / 20.0, opts["res_max"])
  feed_shift = 10.0 * res
  plane_back = opts["plane_back"]
  x_right = path[-1][0]
  xmin, xmax = -lp, x_right + lp
  ymax_struct = max(abs(y) for _, y in path) + w / 2
  ylim = ymax_struct + opts["y_margin"]
  ztop = H_SUB + (MASK_T if opts["mask"] else 0.0) + 5.0

  if feed_shift >= lp - plane_back - 0.5:
    raise ValueError("Port length too short for the chosen mesh size; raise --port-len.")

  sim_path = os.path.join(sim_root, name)
  os.makedirs(sim_path, exist_ok=True)

  fdtd = openEMS(NrTS=int(1e6), EndCriteria=opts["end_criteria"])
  fdtd.SetGaussExcite(fmax / 2.0, fmax / 2.0)
  fdtd.SetBoundaryCond(["PML_8", "PML_8", "MUR", "MUR", "PEC", "PML_8"])

  csx = ContinuousStructure()
  fdtd.SetCSX(csx)
  mesh = csx.GetGrid()
  mesh.SetDeltaUnit(UNIT)

  xl, yl = strip_mesh_lines(path, w)
  xl += [xmin, xmax, 0.0, x_right, -plane_back, x_right + plane_back,
         xmin + feed_shift, xmax - feed_shift]
  yl += [-ylim, ylim, -w / 2, -w / 6, w / 6, w / 2]
  min_sep = w / 12.0
  mesh.AddLine("x", clean_lines(xl, min_sep))
  mesh.AddLine("y", clean_lines(yl, min_sep))
  zl = list(np.linspace(0.0, H_SUB, 5))
  if opts["mask"]:
    zl.append(H_SUB + MASK_T)
  zl.append(ztop)
  mesh.AddLine("z", np.array(zl))

  sub = csx.AddMaterial("substrate", epsilon=ER_SUB)
  sub.AddBox([xmin, -ylim, 0.0], [xmax, ylim, H_SUB], priority=1)
  if opts["mask"]:
    mk = csx.AddMaterial("mask", epsilon=ER_MASK)
    mk.AddBox([xmin, -ylim, H_SUB], [xmax, ylim, H_SUB + MASK_T], priority=1)

  pec = csx.AddMetal("PEC")
  for x0, y0, x1, y1 in strip_boxes(path, w):
    pec.AddBox([x0, y0, H_SUB], [x1, y1, H_SUB], priority=10)

  meas_shift = lp - plane_back
  port = [None, None]
  port[0] = fdtd.AddMSLPort(
      1, pec, [xmin, -w / 2, H_SUB], [0.0, w / 2, 0.0], "x", "z",
      excite=-1, FeedShift=feed_shift, MeasPlaneShift=meas_shift, priority=10)
  port[1] = fdtd.AddMSLPort(
      2, pec, [xmax, -w / 2, H_SUB], [x_right, w / 2, 0.0], "x", "z",
      MeasPlaneShift=meas_shift, priority=10)

  mesh.SmoothMeshLines("all", res, 1.4)
  geom_file = os.path.join(sim_path, "geometry.xml")
  csx.Write2XML(geom_file)

  try:
    n_cells = 1
    for d in "xyz":
      n_cells *= len(mesh.GetLines(d))
  except Exception:            # noqa: BLE001  (API differences between versions)
    n_cells = None

  return {"fdtd": fdtd, "ports": port, "sim_path": sim_path, "geom_file": geom_file,
          "n_cells": n_cells, "res": res}


def run_and_extract(sim, freqs, post_only):
  if not post_only:
    sim["fdtd"].Run(sim["sim_path"], cleanup=True)
  for p in sim["ports"]:
    p.CalcPort(sim["sim_path"], freqs)
  s11 = np.asarray(sim["ports"][0].uf_ref) / np.asarray(sim["ports"][0].uf_inc)
  s21 = np.asarray(sim["ports"][1].uf_ref) / np.asarray(sim["ports"][0].uf_inc)
  return s11, s21


# ---------------------------------------------------------------------------
# Analysis (pure numpy)
# ---------------------------------------------------------------------------
def equivalent_extra_length(freqs, s21_straight, s21_meander, l_straight_mm):
  """Extra electrical length (mm) of the meander vs the straight line, from S21 phase.

  Phases are unwrapped from the lowest frequency, where they are small, so the 2*pi
  branch is unambiguous. A second estimate from group delay avoids phase offsets.
  """
  ph_s = np.unwrap(np.angle(s21_straight))
  ph_m = np.unwrap(np.angle(s21_meander))
  with np.errstate(divide="ignore", invalid="ignore"):
    by_phase = (ph_m / ph_s - 1.0) * l_straight_mm
  w = 2 * np.pi * freqs
  tau_s = -np.gradient(ph_s, w)
  tau_m = -np.gradient(ph_m, w)
  with np.errstate(divide="ignore", invalid="ignore"):
    by_delay = (tau_m / tau_s - 1.0) * l_straight_mm
  return by_phase, by_delay


def summarize(freqs, s11_s, s21_s, s11_m, s21_m, l_straight, f_lo, f_hi, f_marks):
  by_phase, by_delay = equivalent_extra_length(freqs, s21_s, s21_m, l_straight)
  band = (freqs >= f_lo) & (freqs <= f_hi)
  lines = []
  hdr = ("f (GHz) | |S21| straight | |S21| meander | |S11| meander | "
         "extra length, phase (mm) | extra length, group delay (mm)")
  lines.append(hdr)
  for fm in f_marks:
    i = int(np.argmin(np.abs(freqs - fm)))
    lines.append(
        f"{freqs[i] / 1e9:6.2f}  | {20 * np.log10(abs(s21_s[i])):8.3f} dB   | "
        f"{20 * np.log10(abs(s21_m[i])):8.3f} dB   | {20 * np.log10(abs(s11_m[i])):8.2f} dB   | "
        f"{by_phase[i]:+8.3f}                 | {by_delay[i]:+8.3f}")
  mean_phase = float(np.nanmean(by_phase[band]))
  mean_delay = float(np.nanmean(by_delay[band]))
  return lines, mean_phase, mean_delay, by_phase, by_delay


# ---------------------------------------------------------------------------
def main():
  ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
  ap.add_argument("--fc", type=float, required=True, help="design cutoff Fc (MHz)")
  ap.add_argument("--order", type=int, required=True, choices=(3, 5))
  ap.add_argument("--mask", choices=("on", "off"), default="off",
                  help="solder mask over the line (adds a 25 um er=3.8 layer; slower)")
  ap.add_argument("--width", type=float, required=True,
                  help="board width (mm) that defines the meander (min..max for the design)")
  ap.add_argument("--inductor", type=int, default=0, help="inductor index (0 = first)")
  ap.add_argument("--fmax", type=float, default=None, help="excitation max frequency (Hz)")
  ap.add_argument("--port-len", type=float, default=8.0, help="straight port extension (mm)")
  ap.add_argument("--plane-back", type=float, default=1.0,
                  help="reference plane distance outside each apex (mm)")
  ap.add_argument("--res-max", type=float, default=0.5, help="largest mesh cell (mm)")
  ap.add_argument("--y-margin", type=float, default=3.0, help="air margin beside the structure (mm)")
  ap.add_argument("--end-criteria", type=float, default=1e-5)
  ap.add_argument("--sim-dir", default=os.path.join(tempfile.gettempdir(), "openems_meander_check"))
  ap.add_argument("--dry-run", action="store_true", help="build geometry and mesh, print sizes, do not run")
  ap.add_argument("--post-only", action="store_true", help="re-run S-parameter processing on saved results")
  ap.add_argument("--no-show", action="store_true", help="save the plot but do not open a window")
  args = ap.parse_args()

  mask_on = args.mask == "on"
  fmax = args.fmax or max(3.0e9, 1.6 * args.fc * 1e6)
  opts = {"fmax": fmax, "port_len": args.port_len, "plane_back": args.plane_back,
          "res_max": args.res_max, "y_margin": args.y_margin, "mask": mask_on,
          "end_criteria": args.end_criteria}

  geo = inductor_geometry(args.fc, args.order, mask_on, args.width, args.inductor)
  r = geo["rules"]
  print(f"Design: Fc {args.fc:g} MHz, order {args.order}, mask {args.mask}, board width {args.width} mm")
  print(f"Inductor {args.inductor}: width {geo['w']:.3f} mm, straight length (apex to apex) {geo['ell']:.3f} mm")
  if geo["type"] == "meander":
    n_bends = 2 * geo["K"] + 2
    path_len = geo["d"] + 2 * geo["K"] * geo["A"]
    print(f"Meander: K = {geo['K']}, run amplitude A = {geo['A']:.3f} mm, apex distance {geo['d']:.3f} mm, "
          f"drawn path {path_len:.3f} mm ({path_len - geo['ell']:+.3f} mm vs straight), {n_bends} bends")
    print(f"  design allowances: bends -{n_bends * r.bend_mm:.3f} mm, coupling +{2 * r.k_l * (geo['A'] if geo['K'] == 1 else 2 * geo['A'] * (geo['K'] - 1)):.3f} mm "
          f"(target: meander electrically equal to straight, i.e. 0 mm difference)")
  else:
    print("This board width keeps the inductor straight, so there is nothing to compare. "
          "Choose a smaller width (see the design's minimum).")
    return 1

  try:
    sims = {
        "straight": build_simulation("straight", geo["path_straight"], geo["w"], opts, args.sim_dir),
        "meander": build_simulation("meander", geo["path_meander"], geo["w"], opts, args.sim_dir),
    }
  except ImportError as exc:
    print(f"Could not import CSXCAD/openEMS ({exc}). Activate the openEMS virtual environment:\n"
          "  source ~/opt/openEMS/venv/bin/activate")
    return 2

  for k, s in sims.items():
    cells = f"{s['n_cells']:,}" if s["n_cells"] else "n/a"
    print(f"  {k:9s}: {cells} cells, max cell {s['res']:.3f} mm, geometry saved to {s['geom_file']}")
  if args.dry_run:
    print("Dry run only. Inspect a geometry with:  AppCSXCAD " + sims["meander"]["geom_file"])
    return 0

  f_lo_calc = 0.05e9
  freqs = np.linspace(f_lo_calc, fmax, 951)
  results = {}
  for k in ("straight", "meander"):
    print(f"Running {k} ...")
    results[k] = run_and_extract(sims[k], freqs, args.post_only)
  np.savez(os.path.join(args.sim_dir, "results.npz"), freqs=freqs,
           s11_s=results["straight"][0], s21_s=results["straight"][1],
           s11_m=results["meander"][0], s21_m=results["meander"][1])

  l_straight_total = geo["ell"] + 2 * args.plane_back
  f_hi = min(0.9 * fmax, 1.3 * args.fc * 1e6)
  f_marks = [f for f in (0.5e9, 1.0e9, 1.5e9, 2.0e9, 2.5e9, 3.0e9) if f <= f_hi]
  lines, mean_p, mean_d, by_phase, by_delay = summarize(
      freqs, results["straight"][0], results["straight"][1],
      results["meander"][0], results["meander"][1], l_straight_total, 0.3e9, f_hi, f_marks)
  print()
  print("\n".join(lines))
  print()
  print(f"Mean extra electrical length of the meander over 0.3 - {f_hi / 1e9:.2f} GHz: "
        f"{mean_p:+.3f} mm (phase), {mean_d:+.3f} mm (group delay)   [design target: 0]")
  print(f"That is {100 * mean_p / geo['ell']:+.2f}% of the straight inductor length.")

  import matplotlib
  if args.no_show:
    matplotlib.use("Agg")
  import matplotlib.pyplot as plt
  fig, ax = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
  ax[0].plot(freqs / 1e9, 20 * np.log10(np.abs(results["straight"][1])), label="straight S21")
  ax[0].plot(freqs / 1e9, 20 * np.log10(np.abs(results["meander"][1])), label="meander S21")
  ax[0].plot(freqs / 1e9, 20 * np.log10(np.abs(results["meander"][0])), label="meander S11")
  ax[0].set_ylabel("dB"); ax[0].set_ylim(-60, 1); ax[0].legend(); ax[0].grid(True)
  ax[1].plot(freqs / 1e9, by_phase, label="from phase")
  ax[1].plot(freqs / 1e9, by_delay, label="from group delay")
  ax[1].axhline(0.0, color="k", lw=0.8)
  ax[1].set_ylabel("meander extra length (mm)"); ax[1].set_ylim(-2, 2); ax[1].legend(); ax[1].grid(True)
  ax[2].plot(freqs / 1e9, np.degrees(np.unwrap(np.angle(results["meander"][1])) - np.unwrap(np.angle(results["straight"][1]))))
  ax[2].set_ylabel("S21 phase difference (deg)"); ax[2].set_xlabel("frequency (GHz)"); ax[2].grid(True)
  ax[0].set_xlim(0.0, f_hi / 1e9 * 1.1)
  fig.suptitle(f"{args.fc:g} MHz order {args.order}: meander (K={geo['K']}) vs straight inductor")
  png = os.path.join(args.sim_dir, "meander_check.png")
  fig.savefig(png, dpi=150)
  print(f"Plot saved to {png}")
  if not args.no_show:
    plt.show()
  return 0


if __name__ == "__main__":
  sys.exit(main())
