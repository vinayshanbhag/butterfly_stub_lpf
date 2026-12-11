#!/usr/bin/env python3
"""Butterfly-stub Chebyshev low-pass filter designer (JLC04161H-7628, microstrip).

Geometry conventions used throughout
  * The filter runs along the x axis. Each shunt capacitor is a pair of radial
    sectors ("wings"), one on each side of the line.
  * Every sector has its apex on the line axis. r_in is the radius where the
    sector starts (the edge of the widest line it attaches to) and r_out is the
    physical outer radius measured from the apex.
  * Series-inductor lengths are measured apex to apex between adjacent stubs.
  * Fc is the equiripple band edge (the -ripple_db point), not the -3 dB point.

This is an analytical first pass. Verify in an EM solver and tune before fab.
"""

import math
import json
from dataclasses import dataclass
from typing import Any, Dict, List, Tuple
from scipy.special import j0, j1, y0, y1

C0_MM_S = 2.99792458e11
ETA0 = 376.730313668

# Design limits (fixes A2, A8)
ARG_WARN = 0.85         # wL/Z_hi (= sin(theta)) above this: warn, lumped-L model degrades
ARG_HARD = 0.98         # wL/Z_hi above this: raise, inductor not realisable as a line
W_IND_FLOOR_MM = 0.09   # narrowest inductor trace the solver may use (~JLC 3.5 mil limit)
W_IND_STEP_MM = 0.005
MIN_GAP_MM = 0.15       # minimum copper-to-copper gap between neighbouring wings
R_OUT_MAX_MM = 25.0

# Qucs calibration (fitted to tuned Qucs results, Fc = 1, 2, 4 GHz, order 3)
# Stub capacitance factor replaces the old fixed 0.72. Qucs-implied value
# falls ~0.031 per octave of frequency: 0.946 @1 GHz, 0.918 @2 GHz, 0.885 @4 GHz.
STUB_C_FACTOR_1GHZ = 0.946
STUB_C_FACTOR_SLOPE_PER_OCTAVE = -0.031
CAL_FREQ_RANGE_MHZ = (1000.0, 4000.0)  # range covered by the calibration data
# Qucs models mask by raising substrate er only, which barely changes its radial
# stub capacitance, so no extra mask factor is applied to the stub er_rad.
MASK_STUB_ER_FACTOR = 1.0


@dataclass
class StackupParams:
  name: str = "JLC04161H-7628"
  h_mm: float = 0.2104  # Prepreg 7628x1 thickness (L1 to L2) in mm
  t_mm: float = 0.0350  # 1 oz outer copper thickness in mm
  er: float = 4.40  # Dielectric constant of 7628 prepreg (JLC published value)
  w_min_mm: float = 0.150  # Preferred (starting) inductor trace width in mm
  sm_er: float = 3.80  # LPI solder mask dielectric constant
  sm_thick_mm: float = 0.025  # Effective LPI mask thickness including sidewalls


def microstrip_zeff(
    w_mm: float,
    stackup: StackupParams,
    solder_mask: bool,
    is_narrow_inductor: bool = False,
) -> Tuple[float, float]:
  """Hammerstad-Jensen microstrip with empirical mask / narrow-trace corrections."""
  h = stackup.h_mm
  t = stackup.t_mm
  er = stackup.er

  u = w_mm / h
  du = (
      (t / (math.pi * h))
      * math.log(
          1.0
          + (4.0 * math.e)
          / ((t / h) * (1.0 / math.tanh(math.sqrt(6.517 * u))) ** 2)
      )
      * 0.5
      * (1.0 + 1.0 / math.cosh(math.sqrt(er - 1.0)))
  )
  u_eff = u + du

  a = 1.0 + (1.0 / 49.0) * math.log(
      (u_eff**4 + (u_eff / 52.0) ** 2) / (u_eff**4 + 0.432)
  ) + (1.0 / 18.7) * math.log(1.0 + (u_eff / 18.1) ** 3)
  b = 0.564 * ((er - 0.9) / (er + 3.0)) ** 0.053
  er_eff = (er + 1.0) / 2.0 + ((er - 1.0) / 2.0) * (1.0 + 10.0 / u_eff) ** (
      -a * b
  )

  f_u = 6.0 + (2.0 * math.pi - 6.0) * math.exp(-((30.666 / u_eff) ** 0.7528))
  z0 = (60.0 / math.sqrt(er_eff)) * math.log(
      f_u / u_eff + math.sqrt(1.0 + (2.0 / u_eff) ** 2)
  )

  # The old 0.961 / 1.004 "narrow trace" factors were removed: Qucs (plain
  # Hammerstad-Jensen) gives Z = 76.4 ohm for 0.15 mm, the factors gave 73.5.
  # `is_narrow_inductor` is kept only for call compatibility.

  # NOTE (review item B): empirical mask loading kept as-is.
  if solder_mask:
    q_sm = (stackup.sm_thick_mm / h) * (0.48 + 0.35 * math.exp(-u))
    er_eff_masked = er_eff + q_sm * (stackup.sm_er - 1.0)
    z0 = z0 * math.sqrt(er_eff / er_eff_masked)
    er_eff = er_eff_masked

  return z0, er_eff


def solve_trace_width(
    target_z0: float, stackup: StackupParams, solder_mask: bool
) -> float:
  low, high = 0.05, 5.0
  for _ in range(60):
    mid = 0.5 * (low + high)
    z_mid, _ = microstrip_zeff(mid, stackup, solder_mask)
    if z_mid > target_z0:
      low = mid
    else:
      high = mid
  return 0.5 * (low + high)


def chebyshev_g_values(order: int, ripple_db: float) -> List[float]:
  """Chebyshev prototype g1..gN for the given passband ripple (A6)."""
  if ripple_db <= 0.0:
    raise ValueError("Ripple must be > 0 dB.")
  beta = math.log(1.0 / math.tanh(ripple_db / 17.37))
  gamma = math.sinh(beta / (2.0 * order))

  a = [math.sin(((2 * k - 1) * math.pi) / (2.0 * order)) for k in range(1, order + 1)]
  b = [gamma**2 + (math.sin((k * math.pi) / order)) ** 2 for k in range(1, order + 1)]

  g = [0.0] * order
  g[0] = 2.0 * a[0] / gamma
  for k in range(1, order):
    g[k] = (4.0 * a[k - 1] * a[k]) / (b[k - 1] * g[k - 1])
  return g


@dataclass
class RadialParams:
  k: float        # propagation constant in the sector (rad/mm)
  er_rad: float   # effective radial dielectric constant
  delta_r: float  # open-end fringing extension (mm)


def radial_params(
    fc_hz: float, stackup: StackupParams, solder_mask: bool
) -> RadialParams:
  h = stackup.h_mm
  wc = 2.0 * math.pi * fc_hz
  # NOTE (review item B): constants below are empirical and kept as-is.
  er_rad = (stackup.er + 1.0) / 2.0 + ((stackup.er - 1.0) / 2.0) * (
      1.0 + 12.0 * h / 2.0
  ) ** (-0.5)
  if solder_mask:
    er_rad *= MASK_STUB_ER_FACTOR
  k = (wc / C0_MM_S) * math.sqrt(er_rad)
  delta_r = 0.412 * h * ((er_rad + 0.3) / (er_rad - 0.258)) * 0.58
  return RadialParams(k=k, er_rad=er_rad, delta_r=delta_r)


def stub_c_factor(fc_hz: float) -> float:
  """Empirical radial-stub capacitance calibration vs frequency (see constants)."""
  octaves = math.log2(fc_hz / 1e9)
  return STUB_C_FACTOR_1GHZ + STUB_C_FACTOR_SLOPE_PER_OCTAVE * octaves


def wing_effective_cap_pf(
    r_out: float,
    alpha_rad: float,
    r_in_mm: float,
    fc_hz: float,
    stackup: StackupParams,
    rp: RadialParams,
) -> float:
  """Equivalent capacitance (pF) of one wing at Fc from the radial-line model."""
  wc = 2.0 * math.pi * fc_hz
  r_eff = r_out + rp.delta_r
  if r_eff <= r_in_mm:
    return 0.0
  x_in = rp.k * r_in_mm
  x_out = rp.k * r_eff

  num = j1(x_in) * y1(x_out) - y1(x_in) * j1(x_out)
  den = j0(x_in) * y1(x_out) - y0(x_in) * j1(x_out)
  if abs(den) < 1e-12:
    return 1e9  # at the radial resonance (pole)
  z0_in = (ETA0 * stackup.h_mm) / (alpha_rad * r_in_mm * math.sqrt(rp.er_rad))
  b_in = -(1.0 / z0_in) * (num / den)
  return (b_in / wc) * 1e12 * stub_c_factor(fc_hz)


def solve_wing_outer_radius(
    target_cap_pf: float,
    angle_deg: float,
    r_in_mm: float,
    fc_hz: float,
    stackup: StackupParams,
    solder_mask: bool,
    r_max: float = R_OUT_MAX_MM,
    step: float = 0.02,
) -> float:
  """Smallest r_out giving the target wing capacitance (A1).

  The radial-line susceptance only rises monotonically up to the first pole
  (radial resonance). We scan outward from r_in, stop at the first radius that
  reaches the target (or passes the pole), and bisect only inside that bracket.
  """
  alpha_rad = math.radians(angle_deg)
  rp = radial_params(fc_hz, stackup, solder_mask)

  def cap(r: float) -> float:
    return wing_effective_cap_pf(r, alpha_rad, r_in_mm, fc_hz, stackup, rp)

  r_prev = r_in_mm + 0.01
  c_prev = cap(r_prev)
  if c_prev >= target_cap_pf:
    raise ValueError(
        f"Target wing C = {target_cap_pf:.4f} pF is below the capacitance of the "
        f"smallest possible stub ({c_prev:.4f} pF)."
    )

  r = r_prev
  while r < r_max:
    r = min(r + step, r_max)
    c = cap(r)
    if c >= target_cap_pf or c < c_prev:  # reached target, or crossed the pole
      lo, hi = r_prev, r
      for _ in range(60):
        mid = 0.5 * (lo + hi)
        cm = cap(mid)
        reached = cm >= target_cap_pf or cm < c_prev
        if reached:
          hi = mid
        else:
          lo = mid
      return 0.5 * (lo + hi)
    r_prev, c_prev = r, c

  raise ValueError(
      f"Target wing C = {target_cap_pf:.4f} pF not reachable below r_out = {r_max} mm."
  )


def design_butterfly_lowpass(
    fc_mhz: float,
    order: int,
    solder_mask: bool,
    z0: float = 50.0,
    ripple_db: float = 0.1,
) -> Dict:
  if not (900.0 <= fc_mhz <= 4000.0):
    raise ValueError("Cutoff frequency Fc must be between 900 MHz and 4000 MHz.")
  if order not in (3, 5):
    raise ValueError("Filter order must be 3 or 5")

  stackup = StackupParams()
  fc_hz = fc_mhz * 1e6
  wc = 2.0 * math.pi * fc_hz
  warnings: List[str] = []
  if not (CAL_FREQ_RANGE_MHZ[0] <= fc_mhz <= CAL_FREQ_RANGE_MHZ[1]):
    warnings.append(
        f"Fc = {fc_mhz:g} MHz is outside the Qucs-calibrated range "
        f"({CAL_FREQ_RANGE_MHZ[0]:g}-{CAL_FREQ_RANGE_MHZ[1]:g} MHz); stub "
        f"calibration is extrapolated. Calibration used order 3, mask off "
        f"(plus one 2 GHz mask-on point)."
    )

  w50_mm = solve_trace_width(z0, stackup, solder_mask)
  _, er_eff_50 = microstrip_zeff(w50_mm, stackup, solder_mask)

  g_vals = chebyshev_g_values(order, ripple_db)

  # --- Series inductors: choose a trace width that can realise every L (A2) ---
  x_l = {  # required series reactance wL (ohm) per inductor index
      idx: g * z0 for idx, g in enumerate(g_vals, start=1) if idx % 2 == 0
  }
  x_max = max(x_l.values())
  n_steps = int(round((stackup.w_min_mm - W_IND_FLOOR_MM) / W_IND_STEP_MM))
  candidates = [stackup.w_min_mm - i * W_IND_STEP_MM for i in range(n_steps + 1)]
  w_ind_mm = candidates[-1]  # fall back to the narrowest allowed trace
  for w in candidates:
    z_try, _ = microstrip_zeff(w, stackup, solder_mask, is_narrow_inductor=True)
    if x_max / z_try <= ARG_WARN:
      w_ind_mm = w
      break
  z_sel, _ = microstrip_zeff(w_ind_mm, stackup, solder_mask, is_narrow_inductor=True)
  arg_sel = x_max / z_sel
  if arg_sel > ARG_HARD:
    raise ValueError(
        f"Cannot realise the series inductors: needs wL = {x_max:.1f} ohm but "
        f"Z_hi = {z_sel:.1f} ohm at the {W_IND_FLOOR_MM} mm width floor "
        f"(wL/Z_hi = {arg_sel:.2f} > {ARG_HARD}). Use a lower order or a thinner "
        f"dielectric."
    )
  if arg_sel > ARG_WARN:
    warnings.append(
        f"Inductors need wL/Z_hi = {arg_sel:.2f} (line length "
        f"{math.degrees(math.asin(arg_sel)):.0f} deg at Fc) even at "
        f"{w_ind_mm:.3f} mm width; the lumped-inductor equivalence is poor. "
        f"Expect response shift and plan EM tuning."
    )
  if w_ind_mm < stackup.w_min_mm - 1e-9:
    warnings.append(
        f"Inductor trace narrowed to {w_ind_mm:.3f} mm (preferred "
        f"{stackup.w_min_mm:.3f} mm) to reach the required impedance; check the "
        f"fab's minimum trace width."
    )

  z_hi, er_eff_hi = microstrip_zeff(
      w_ind_mm, stackup, solder_mask, is_narrow_inductor=True
  )
  vp_hi = C0_MM_S / math.sqrt(er_eff_hi)

  # --- Inductor lines and their parasitic end shunt capacitance (A3) ---
  inductors: Dict[int, Dict] = {}
  for idx, x in x_l.items():
    l_nh = x / wc * 1e9
    theta = math.asin(x / z_hi)
    inductors[idx] = {
        "element": f"L{idx} (Series Inductor)",
        "g_value": g_vals[idx - 1],
        "l_nh": l_nh,
        "theta_deg": math.degrees(theta),
        "trace_width_mm": w_ind_mm,
        "z_hi_ohm": z_hi,
        "length_mm": theta * vp_hi / wc,
        "c_par_end_pf": math.tan(theta / 2.0) / (z_hi * wc) * 1e12,
    }

  # --- Shunt stubs ---
  stubs: Dict[int, Dict] = {}
  for idx, g in enumerate(g_vals, start=1):
    if idx % 2 == 0:
      continue
    is_end = idx in (1, order)
    alpha_deg = 90.0 if not is_end else 75.0

    c_ideal_pf = (g / (z0 * wc)) * 1e12
    # Each adjacent inductor line contributes one end's shunt C (A3).
    c_par_pf = sum(
        inductors[j]["c_par_end_pf"] for j in (idx - 1, idx + 1) if j in inductors
    )
    c_total_pf = c_ideal_pf - c_par_pf
    if c_total_pf <= 0.0:
      raise ValueError(
          f"C{idx}: parasitic capacitance of the adjacent inductor lines "
          f"({c_par_pf:.3f} pF) exceeds the required {c_ideal_pf:.3f} pF."
      )
    c_wing_pf = c_total_pf / 2.0

    # Sector starts at the edge of the widest line it attaches to (A4).
    r_in_mm = (w50_mm if is_end else w_ind_mm) / 2.0
    r_out_mm = solve_wing_outer_radius(
        c_wing_pf, alpha_deg, r_in_mm, fc_hz, stackup, solder_mask
    )
    half_chord = r_out_mm * math.sin(math.radians(alpha_deg / 2.0))

    rp = radial_params(fc_hz, stackup, solder_mask)
    lambda_g = C0_MM_S / (fc_hz * math.sqrt(rp.er_rad))
    if r_out_mm > lambda_g / 8.0:
      warnings.append(
          f"C{idx}: r_out = {r_out_mm:.2f} mm exceeds lambda_g/8 = "
          f"{lambda_g / 8.0:.2f} mm; the lumped-C approximation is poor."
      )

    stubs[idx] = {
        "element": f"C{idx} (Butterfly Stub)",
        "g_value": g,
        "c_ideal_pf": c_ideal_pf,
        "c_par_removed_pf": c_par_pf,
        "c_total_pf": c_total_pf,
        "c_wing_pf": c_wing_pf,
        "sector_angle_deg": alpha_deg,
        "r_in_mm": r_in_mm,
        "r_out_mm": r_out_mm,
        "half_chord_mm": half_chord,
        "tip_to_tip_span_mm": 2.0 * r_out_mm,  # radii measured from line axis (A5)
    }

  # --- Overlap checks (A8) ---
  for idx, ind in inductors.items():
    left, right = stubs[idx - 1], stubs[idx + 1]
    needed = left["half_chord_mm"] + right["half_chord_mm"] + MIN_GAP_MM
    if ind["length_mm"] < needed:
      raise ValueError(
          f"Layout overlap: {ind['element']} is {ind['length_mm']:.2f} mm long "
          f"(apex to apex) but the neighbouring wings need {needed:.2f} mm "
          f"(half-chords {left['half_chord_mm']:.2f} + {right['half_chord_mm']:.2f} "
          f"+ {MIN_GAP_MM} mm gap)."
      )

  elements = [
      stubs[i] if i in stubs else inductors[i] for i in range(1, order + 1)
  ]

  core_length_mm = (
      sum(e["length_mm"] for e in inductors.values())
      + stubs[1]["half_chord_mm"]
      + stubs[order]["half_chord_mm"]
  )

  return {
      "inputs": {
          "Fc_MHz": fc_mhz,
          "Order": order,
          "Ripple_dB": ripple_db,
          "Z0_Ohm": z0,
          "Stackup": stackup.name,
          "Solder_Mask": "ON" if solder_mask else "OFF",
          "Coplanar_Ground": "None",
      },
      "microstrip": {
          "50_Ohm_Trace_Width_mm": w50_mm,
          "50_Ohm_Er_eff": er_eff_50,
          "Inductor_Trace_Width_mm": w_ind_mm,
          "Inductor_Z_hi_Ohm": z_hi,
          "Inductor_Er_eff": er_eff_hi,
      },
      "elements": elements,
      "estimated_core_length_mm": core_length_mm,
      "warnings": warnings,
  }


def print_report(result: Dict) -> None:
  inp = result["inputs"]
  ms = result["microstrip"]
  print("=" * 78)
  print(f"BUTTERFLY STUB LOW-PASS FILTER DESIGN ({inp['Stackup']})")
  print("=" * 78)
  print(
      f"Fc: {inp['Fc_MHz']} MHz (equiripple edge) | Order: {inp['Order']} | "
      f"Ripple: {inp['Ripple_dB']} dB | Z0: {inp['Z0_Ohm']} Ohm | "
      f"Mask: {inp['Solder_Mask']}"
  )
  print("-" * 78)
  print(
      f"50 Ohm Feed Trace Width   : {ms['50_Ohm_Trace_Width_mm']:.3f} mm "
      f"(Er_eff = {ms['50_Ohm_Er_eff']:.2f})"
  )
  print(
      f"Series Inductor Width     : {ms['Inductor_Trace_Width_mm']:.3f} mm "
      f"(Z_hi = {ms['Inductor_Z_hi_Ohm']:.1f} Ohm, Er_eff = {ms['Inductor_Er_eff']:.2f})"
  )
  print(
      f"Estimated Filter Length   : {result['estimated_core_length_mm']:.2f} mm "
      f"(outer stub edge to edge, along the line)"
  )
  print("-" * 78)

  for el in result["elements"]:
    if "r_out_mm" in el:
      print(
          f"{el['element']}  g={el['g_value']:.4f}\n"
          f"    Ideal C = {el['c_ideal_pf']:.3f} pF, minus line parasitics "
          f"{el['c_par_removed_pf']:.3f} pF -> {el['c_total_pf']:.3f} pF "
          f"({el['c_wing_pf']:.3f} pF/wing)\n"
          f"    Angle = {el['sector_angle_deg']:.0f} deg, r_in = {el['r_in_mm']:.3f} mm, "
          f"r_out = {el['r_out_mm']:.3f} mm, "
          f"tip-to-tip span = {el['tip_to_tip_span_mm']:.2f} mm"
      )
    else:
      print(
          f"{el['element']}  g={el['g_value']:.4f}\n"
          f"    L = {el['l_nh']:.3f} nH, W = {el['trace_width_mm']:.3f} mm, "
          f"Length (apex to apex) = {el['length_mm']:.3f} mm "
          f"(theta = {el['theta_deg']:.1f} deg at Fc)"
      )
  print("-" * 78)
  print("Place TWO identical radial stubs (one each side of the line) at every C node.")
  for w in result["warnings"]:
    print(f"WARNING: {w}")
  print(
      "NOTE: analytical first pass. Verify in an EM solver and tune before fabrication."
  )
  print("=" * 78)


def generate_easyeda_butterfly_lpf(payload: Dict[str, Any]) -> str:
    """
    Converts a butterfly stub low-pass filter JSON payload (order 3, 5, or 7)
    into an EasyEDA Standard PCB JSON string complete with edge-launch SMA
    connectors, impedance tapers, Layer 2 launch cutouts, Layer 4 ground plane,
    conditional solder mask openings over filter/feeder traces, dynamic board
    length sizing, stitching vias, and centered bottom silkscreen parameter text.

    Stackup is fixed (JLC04161H-7628); the only user option is solder mask on/off.

    Board sizing: the board is 50 mm long (SMA edge to SMA edge) whenever the
    filter fits. The filter fits if the outer edge of each end stub wing stays at
    least STUB_KEEPOUT_MM clear of the end of the L2 launch cutout (which is also
    where the coplanar ground fingers end). Otherwise the board is lengthened,
    symmetrically, by just enough to meet that clearance. The board height is
    fixed; a ValueError is raised if a stub is too large for it.
    """
    MM_TO_UNIT = 1.0 / 0.254  # EasyEDA internal unit = 10 mil = 0.254 mm

    inputs = payload["inputs"]
    microstrip = payload["microstrip"]
    elements = payload["elements"]

    fc_mhz = inputs["Fc_MHz"]
    order = inputs["Order"]
    z0_ohm = inputs["Z0_Ohm"]
    solder_mask_on = str(inputs.get("Solder_Mask", "ON")).strip().upper() == "ON"

    w_50 = microstrip["50_Ohm_Trace_Width_mm"] * MM_TO_UNIT

    # 1. Calculate stub center X-coordinates along Y = 0
    stub_positions_x: List[float] = []
    inductor_segments: List[tuple] = []

    curr_x = 0.0
    for el in elements:
        el_name = el["element"]
        if "Butterfly Stub" in el_name:
            stub_positions_x.append(curr_x)
        elif "Series Inductor" in el_name:
            length_u = el["length_mm"] * MM_TO_UNIT
            start_x = curr_x
            end_x = curr_x + length_u
            trace_w_mm = el.get("trace_width_mm", microstrip["Inductor_Trace_Width_mm"])
            inductor_segments.append((start_x, end_x, trace_w_mm * MM_TO_UNIT))
            curr_x = end_x

    # Center the entire filter core around X = 0
    core_span_u = curr_x
    core_span_mm = core_span_u * 0.254
    x_offset = -core_span_u / 2.0
    stub_positions_x = [x + x_offset for x in stub_positions_x]
    inductor_segments = [
        (x1 + x_offset, x2 + x_offset, w) for x1, x2, w in inductor_segments
    ]

    x_first_stub = stub_positions_x[0]
    x_last_stub = stub_positions_x[-1]

    # 2. Board Length Sizing (50 mm if the filter fits, otherwise extended)
    # -------------------------------------------------------------------------
    SMA_TO_EDGE_U = 16.425              # SMA centre -> board end
    SMA_CUTOUT_END_U = 13.4647          # SMA centre -> end of L2 cutout / ground fingers
    STUB_KEEPOUT_MM = 1.0               # wing edge must stay this far past the cutout end
    DEFAULT_BOARD_LEN_MM = 50.0

    first_stub = next(e for e in elements if "Butterfly Stub" in e["element"])
    last_stub = [e for e in elements if "Butterfly Stub" in e["element"]][-1]
    half_chord_mm = max(
        e.get(
            "half_chord_mm",
            e["r_out_mm"] * math.sin(math.radians(e["sector_angle_deg"] / 2.0)),
        )
        for e in (first_stub, last_stub)
    )
    # Distance needed from SMA centre to the first apex so the wing clears the cutout.
    min_sma_to_apex_u = (
        SMA_CUTOUT_END_U + (STUB_KEEPOUT_MM + half_chord_mm) * MM_TO_UNIT
    )

    default_sma_x = -(DEFAULT_BOARD_LEN_MM * MM_TO_UNIT) / 2.0 + SMA_TO_EDGE_U
    sma_x_left = min(default_sma_x, x_first_stub - min_sma_to_apex_u)
    sma_x_right = -sma_x_left            # filter is centred on X = 0
    board_x_left = sma_x_left - SMA_TO_EDGE_U
    board_x_right = -board_x_left

    board_y_half = 45.0  # 11.43 mm half-height (22.86 mm total height)

    shapes: List[str] = []
    gid_counter = 100

    def next_gid() -> str:
        nonlocal gid_counter
        gid_counter += 1
        return f"gge{gid_counter}"

    def fmt(val: float) -> str:
        formatted = f"{val:.4f}".rstrip("0").rstrip(".")
        return formatted if formatted != "-0" else "0"

    # 3. Build Butterfly Stubs & Series Inductors on Layer 1 (TopLayer)
    # -------------------------------------------------------------------------
    max_r_out_u = 0.0
    for sx in stub_positions_x:
        half_pad = 0.866
        shapes.append(
            f"SOLIDREGION~1~RF_IN~M {fmt(sx - half_pad)} {-half_pad} "
            f"L {fmt(sx + half_pad)} {-half_pad} "
            f"L {fmt(sx + half_pad)} {half_pad} "
            f"L {fmt(sx - half_pad)} {half_pad} Z~solid~{next_gid()}~~~~0"
        )

    stub_idx = 0
    for el in elements:
        if "Butterfly Stub" in el["element"]:
            sx = stub_positions_x[stub_idx]
            stub_idx += 1

            r_in = el["r_in_mm"] * MM_TO_UNIT
            r_out = el["r_out_mm"] * MM_TO_UNIT
            if r_out > max_r_out_u:
                max_r_out_u = r_out
            angle_rad = math.radians(el["sector_angle_deg"])
            half_ang = angle_rad / 2.0
            n_arc_pts = 16

            for center_ang in (-math.pi / 2.0, math.pi / 2.0):
                pts: List[str] = []
                for i in range(5):
                    theta = center_ang - half_ang + (angle_rad * i / 4.0)
                    px = sx + r_in * math.cos(theta)
                    py = r_in * math.sin(theta)
                    pts.append(f"{fmt(px)} {fmt(py)}")
                for i in range(n_arc_pts + 1):
                    theta = center_ang + half_ang - (angle_rad * i / n_arc_pts)
                    px = sx + r_out * math.cos(theta)
                    py = r_out * math.sin(theta)
                    pts.append(f"{fmt(px)} {fmt(py)}")

                path_d = "M " + " L ".join(pts) + " Z"
                shapes.append(f"SOLIDREGION~1~RF_IN~{path_d}~solid~{next_gid()}~~~~0")

    # Edge ground rails start at |Y| = 37 units; keep wings >= 1 mm (about 4 units) clear.
    if max_r_out_u > 37.0 - 4.0:
        raise ValueError(
            f"Stub outer radius {max_r_out_u * 0.254:.2f} mm is too large for the "
            f"fixed board height / edge ground rails."
        )

    for x1, x2, w in inductor_segments:
        shapes.append(
            f"TRACK~{fmt(w)}~1~RF_IN~{fmt(x1)} 0 {fmt(x2)} 0~{next_gid()}~0"
        )

    # 4. 50-Ohm Launch Tracks & Impedance-Matching Tapers (Layer 1)
    # -------------------------------------------------------------------------
    t_l_x1 = sma_x_left + 9.4332
    t_l_x2 = min(t_l_x1 + 7.5591, x_first_stub - 0.866)
    t_r_x1 = sma_x_right - 9.4332
    t_r_x2 = max(t_r_x1 - 7.5591, x_last_stub + 0.866)

    shapes.append(
        f"TRACK~{fmt(w_50)}~1~RF_IN~{fmt(sma_x_left)} 0 {fmt(x_first_stub)} 0~{next_gid()}~0"
    )
    shapes.append(
        f"TRACK~{fmt(w_50)}~1~RF_IN~{fmt(x_last_stub)} 0 {fmt(sma_x_right)} 0~{next_gid()}~0"
    )

    if t_l_x2 > t_l_x1 + 0.5:
        shapes.append(
            f"SOLIDREGION~1~RF_IN~M {fmt(t_l_x1)} 3.5276 L {fmt(t_l_x2)} 0.5039 "
            f"L {fmt(t_l_x2)} -0.5039 L {fmt(t_l_x1)} -3.5276 Z~solid~{next_gid()}~~~~0"
        )

    if t_r_x2 < t_r_x1 - 0.5:
        shapes.append(
            f"SOLIDREGION~1~RF_IN~M {fmt(t_r_x1)} -3.5276 L {fmt(t_r_x2)} -0.5039 "
            f"L {fmt(t_r_x2)} 0.5039 L {fmt(t_r_x1)} 3.5276 Z~solid~{next_gid()}~~~~0"
        )

    # 5. Conditional Top Solder Mask Opening Over Filter Elements & Feeder Traces
    # -------------------------------------------------------------------------
    if not solder_mask_on:
        sm_rf_x1 = sma_x_left + 9.4488
        sm_rf_x2 = sma_x_right - 9.4488
        sm_rf_y = max(max_r_out_u + 1.5, 6.0)
        shapes.append(
            f"SOLIDREGION~7~~M {fmt(sm_rf_x1)} {fmt(-sm_rf_y)} "
            f"L {fmt(sm_rf_x2)} {fmt(-sm_rf_y)} "
            f"L {fmt(sm_rf_x2)} {fmt(sm_rf_y)} "
            f"L {fmt(sm_rf_x1)} {fmt(sm_rf_y)} Z~solid~{next_gid()}~~~~0"
        )

    # 6. Copper Planes: Layer 2 (Inner1, ID 21), Layer 3 (Inner2, ID 22), & Layer 4 (BottomLayer, ID 2)
    # -------------------------------------------------------------------------
    cut_l_x1 = sma_x_left - 9.4644
    cut_l_x2 = sma_x_left + 13.4647
    shapes.append(
        f"SOLIDREGION~21~~M {fmt(cut_l_x1)} 7.559 L {fmt(cut_l_x2)} 7.559 "
        f"L {fmt(cut_l_x2)} -7.559 L {fmt(cut_l_x1)} -7.559 Z~cutout~{next_gid()}~~~~0"
    )

    cut_r_x1 = sma_x_right - 13.4647
    cut_r_x2 = sma_x_right + 9.4644
    shapes.append(
        f"SOLIDREGION~21~~M {fmt(cut_r_x1)} 7.559 L {fmt(cut_r_x2)} 7.559 "
        f"L {fmt(cut_r_x2)} -7.559 L {fmt(cut_r_x1)} -7.559 Z~cutout~{next_gid()}~~~~0"
    )

    gx1, gx2 = board_x_left - 1.575, board_x_right + 1.575
    gy = board_y_half + 1.5
    shapes.append(
        f"COPPERAREA~1~21~GND~M {fmt(gx1)} {fmt(-gy)} L {fmt(gx1)} {fmt(gy)} "
        f"L {fmt(gx2)} {fmt(gy)} L {fmt(gx2)} {fmt(-gy)} Z~0.5~solid~{next_gid()}~spoke~none~~0~{next_gid()}~6~1~2~1~yes~0"
    )

    shapes.append(
        f"COPPERAREA~1~22~GND~M {fmt(gx1 - 1.5)} {fmt(-gy - 1.5)} L {fmt(gx1 - 1.5)} {fmt(gy + 1.5)} "
        f"L {fmt(gx2 + 1.5)} {fmt(gy + 1.5)} L {fmt(gx2 + 1.5)} {fmt(-gy - 1.5)} Z~1~solid~{next_gid()}~spoke~none~~0~{next_gid()}~7~1~2~1~yes~0"
    )

    bx1 = board_x_left - 11.575
    bx2 = board_x_right + 11.575
    by = board_y_half + 15.5
    shapes.append(
        f"COPPERAREA~1~2~GND~M {fmt(bx1)} {fmt(-by)} L {fmt(bx1)} {fmt(by)} "
        f"L {fmt(bx2)} {fmt(by)} L {fmt(bx2)} {fmt(-by)} Z~1~solid~{next_gid()}~spoke~none~~0~{next_gid()}~8~1~2~1~yes~0"
    )

    # 7. Local Coplanar Ground Pours on Layer 1 (Around SMA Launch Only) & Edge Rails
    # -------------------------------------------------------------------------
    cpw_inner_l = sma_x_left + 9.5
    cpw_outer_l = board_x_left
    cpw_pad_l = sma_x_left + 13.4647

    cpw_inner_r = sma_x_right - 9.5
    cpw_outer_r = board_x_right
    cpw_pad_r = sma_x_right - 13.4647

    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_outer_l)} 37 L {fmt(cpw_outer_l)} 45 "
        f"L {fmt(cpw_outer_r)} 45 L {fmt(cpw_outer_r)} 37 Z~1~solid~{next_gid()}~spoke~none~~0~{next_gid()}~1~1~2~1~yes~0"
    )
    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_outer_l)} -45 L {fmt(cpw_outer_l)} -37 "
        f"L {fmt(cpw_outer_r)} -37 L {fmt(cpw_outer_r)} -45 Z~1~solid~{next_gid()}~spoke~none~~0~{next_gid()}~9~1~2~1~yes~0"
    )

    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_inner_l)} -5.5433 L {fmt(cpw_outer_l)} -5.5433 "
        f"L {fmt(cpw_outer_l)} -45 L {fmt(cpw_inner_l)} -45 L {fmt(cpw_inner_l)} -9.3228 "
        f"L {fmt(cpw_pad_l)} -9.3228 L {fmt(cpw_pad_l)} -3.7795 Z~0.5~solid~{next_gid()}~spoke~none~~0~{next_gid()}~2~1~2~1~yes~0"
    )
    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_outer_l)} 45 L {fmt(cpw_outer_l)} 5.5433 "
        f"L {fmt(cpw_inner_l)} 5.5433 L {fmt(cpw_pad_l)} 3.7795 L {fmt(cpw_pad_l)} 9.3228 "
        f"L {fmt(cpw_inner_l)} 9.3228 L {fmt(cpw_inner_l)} 45 Z~0.5~solid~{next_gid()}~spoke~none~~0~{next_gid()}~3~1~2~1~yes~0"
    )

    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_inner_r)} 45 L {fmt(cpw_inner_r)} 9.3228 "
        f"L {fmt(cpw_pad_r)} 9.3228 L {fmt(cpw_pad_r)} 3.7795 L {fmt(cpw_inner_r)} 5.5433 "
        f"L {fmt(cpw_outer_r)} 5.5433 L {fmt(cpw_outer_r)} 45 Z~0.5~solid~{next_gid()}~spoke~none~~0~{next_gid()}~4~1~2~1~yes~0"
    )
    shapes.append(
        f"COPPERAREA~1~1~GND~M {fmt(cpw_outer_r)} -45 L {fmt(cpw_outer_r)} -5.5433 "
        f"L {fmt(cpw_inner_r)} -5.5433 L {fmt(cpw_pad_r)} -3.7795 L {fmt(cpw_pad_r)} -9.3228 "
        f"L {fmt(cpw_inner_r)} -9.3228 L {fmt(cpw_inner_r)} -45 Z~0.5~solid~{next_gid()}~spoke~none~~0~{next_gid()}~5~1~2~1~yes~0"
    )

    # 8. Solder Mask Pullback Windows Over Edge Ground Rails (Top Layer 7 & Bottom Layer 8)
    # -------------------------------------------------------------------------
    sm_l_outer = board_x_left - 0.075
    sm_l_inner = board_x_left + 5.925
    sm_r_inner = board_x_right - 5.925
    sm_r_outer = board_x_right + 0.075

    for sm_layer in (7, 8):
        shapes.append(
            f"SOLIDREGION~{sm_layer}~~M {fmt(sm_l_outer)} -15 L {fmt(sm_l_inner)} -15 "
            f"L {fmt(sm_l_inner)} -37 L {fmt(sm_r_inner)} -37 L {fmt(sm_r_inner)} -14.5 "
            f"L {fmt(sm_r_outer)} -14.5 L {fmt(sm_r_outer)} -45 L {fmt(sm_l_outer)} -45 "
            f"L {fmt(sm_l_outer)} -15 Z~solid~{next_gid()}~~~~0"
        )
        shapes.append(
            f"SOLIDREGION~{sm_layer}~~M {fmt(sm_r_outer)} 15 L {fmt(sm_r_inner)} 15 "
            f"L {fmt(sm_r_inner)} 37 L {fmt(sm_l_inner)} 37 L {fmt(sm_l_inner)} 14.5 "
            f"L {fmt(sm_l_outer)} 14.5 L {fmt(sm_l_outer)} 45 L {fmt(sm_r_outer)} 45 "
            f"L {fmt(sm_r_outer)} 15 Z~solid~{next_gid()}~~~~0"
        )

    # 9. Centered Bottom Silkscreen Label on Layer 4 (BottomSilkLayer, ID 4)
    # -------------------------------------------------------------------------
    fc_ghz = fc_mhz / 1000.0
    fc_str = f"{fc_ghz:g}GHz" if fc_mhz >= 1000 else f"{fc_mhz:g}MHz"
    z0_int = int(round(float(z0_ohm)))
    z0_str = f"{z0_int}ohm" if math.isclose(float(z0_ohm), z0_int) else f"{float(z0_ohm):g}ohm"
    label_text = f"LPF{int(order)} {fc_str} {z0_str}"

    font_h = 8.0
    approx_text_w = len(label_text) * 6.2
    text_x = approx_text_w / 2.0
    text_y = font_h / 2.0
    shapes.append(
        f"TEXT~L~{fmt(text_x)}~{fmt(text_y)}~1~0~1~4~~{fmt(font_h)}~{label_text}~~~{next_gid()}~~0~pinpart"
    )

    # 10. Board Outline (Layer 10) with Edge-Launch SMA Notches
    # -------------------------------------------------------------------------
    notch_inner_l = board_x_left + 5.925
    notch_inner_r = board_x_right - 5.925

    outline_segments = [
        (board_x_left, -45.0, board_x_right, -45.0),
        (board_x_right, 45.0, board_x_left, 45.0),
        (board_x_left, -45.0, board_x_left, -16.5354),
        (board_x_left, 16.5354, board_x_left, 45.0),
        (notch_inner_l, -13.7795, notch_inner_l, 13.7795),
        (board_x_left + 1.1654, -15.1181, notch_inner_l - 1.2321, -15.1181),
        (board_x_left + 1.1654, 15.1181, notch_inner_l - 1.2321, 15.1181),
        (board_x_right, -45.0, board_x_right, -16.5354),
        (board_x_right, 16.5354, board_x_right, 45.0),
        (notch_inner_r, -13.7795, notch_inner_r, 13.7795),
        (notch_inner_r + 1.2321, -15.1181, board_x_right - 1.1654, -15.1181),
        (notch_inner_r + 1.2321, 15.1181, board_x_right - 1.1654, 15.1181),
    ]
    for x1, y1, x2, y2 in outline_segments:
        shapes.append(
            f"TRACK~1~10~~{fmt(x1)} {fmt(y1)} {fmt(x2)} {fmt(y2)}~{next_gid()}~0"
        )

    shapes.extend([
        f"ARC~1~10~~M{fmt(board_x_left)},-16.5354 A1.2619,1.2619 0 0 0 {fmt(board_x_left + 1.165)},-15.12~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(board_x_left + 1.1654)},15.1181 A1.3295,1.3295 0 0 0 {fmt(board_x_left + 0.005)},16.54~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(notch_inner_l - 1.2321)},15.1181 A1.4335,1.4335 0 0 0 {fmt(notch_inner_l)},13.78~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(notch_inner_l)},-13.7795 A1.3125,1.3125 0 0 0 {fmt(notch_inner_l - 1.23)},-15.12~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(board_x_right - 1.1654)},-15.1181 A1.2821,1.2821 0 0 0 {fmt(board_x_right + 0.005)},-16.54~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(notch_inner_r + 1.2321)},-15.1181 A1.2084,1.2084 0 0 0 {fmt(notch_inner_r)},-13.78~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(notch_inner_r)},13.7795 A1.2119,1.2119 0 0 0 {fmt(notch_inner_r + 1.23)},15.12~~{next_gid()}~0",
        f"ARC~1~10~~M{fmt(board_x_right)},16.5354 A1.2308,1.2308 0 0 0 {fmt(board_x_right - 1.165)},15.12~~{next_gid()}~0",
    ])

    # 11. GND Stitching Vias (Diameter 2.441, Drill 0.6102 units)
    # -------------------------------------------------------------------------
    via_coords: List[tuple] = []
    via_x_first = board_x_left + 3.425
    via_x_last = board_x_right - 3.425
    n_gaps = max(1, math.ceil((via_x_last - via_x_first) / 10.0 - 1e-3))
    via_pitch = (via_x_last - via_x_first) / n_gaps      # <= 10 units, symmetric
    for i in range(n_gaps + 1):
        vx = via_x_first + i * via_pitch
        via_coords.append((vx, -41.0))
        via_coords.append((vx, 41.0))

    for base_x, sign in ((sma_x_left, 1.0), (sma_x_right, -1.0)):
        for dx in (-13.0, -8.0, -3.0, 2.0, 7.0):
            x_pos = base_x + sign * dx
            for y_pos in (-21.0, 21.0):
                via_coords.append((x_pos, y_pos))
        for dx in (-8.0, -3.0, 2.0, 7.0):
            x_pos = base_x + sign * dx
            for y_pos in (-16.0, 16.0):
                via_coords.append((x_pos, y_pos))
        for dx in (-13.0, -3.0, 7.0):
            x_pos = base_x + sign * dx
            for y_pos in (-31.0, 31.0):
                via_coords.append((x_pos, y_pos))

    for vx, vy in via_coords:
        shapes.append(f"VIA~{fmt(vx)}~{fmt(vy)}~2.441~GND~0.6102~{next_gid()}~0")

    # 12. Edge-Mount SMA Footprints (No Top Silkscreen Labels)
    # -------------------------------------------------------------------------
    def build_sma_lib(center_x: float, is_left: bool) -> str:
        rot = "180" if is_left else "0"
        s = -1.0 if is_left else 1.0

        p_x1 = center_x - s * 9.4488
        p_x2 = center_x + s * 9.4488
        g_x1 = center_x - s * 9.4486
        g_x2 = center_x + s * 9.4490

        sub_parts = [
            f"LIB~{fmt(center_x)}~0~package`SMA_EDGE_NO_VIA`Contributor`LCSC`link``"
            f"3DModel`SMA-TH_5P-L6.5-W6.5-H9.5_BWSMA-KE-P001`Supplier`LCSC`Supplier Part`C9900004802`"
            f"Manufacturer`null`Manufacturer Part`SMA-KE`JLCPCB Part Class`Extended Part`spicePre`U`"
            f"spiceSymbolName`SMA-KE`~{rot}~~{next_gid()}~1~c6bee1eebd7e426e9b4e32fbfc9a3984~1793559087~0~~yes~~",
            f"CIRCLE~{fmt(center_x + s * 17.394)}~{fmt(s * 12.796)}~0.118~0.2362~101~{next_gid()}~0~~",
            f"PAD~RECT~{fmt(center_x)}~-10.039~18.8976~4.7244~2~GND~4~0~"
            f"{fmt(g_x1)} -12.4017 {fmt(g_x2)} -12.4017 {fmt(g_x2)} -7.6773 {fmt(g_x1)} -7.6773~{rot}~{next_gid()}~0~~Y~0~0~0.2~{fmt(center_x)},-10.04",
            f"PAD~RECT~{fmt(center_x)}~10.04~18.8976~4.7244~2~GND~5~0~"
            f"{fmt(g_x1)} 7.6773 {fmt(g_x2)} 7.6773 {fmt(g_x2)} 12.4017 {fmt(g_x1)} 12.4017~{rot}~{next_gid()}~0~~Y~0~0~0.2~{fmt(center_x)},10.04",
            f"PAD~RECT~{fmt(center_x)}~10.039~18.8976~4.7244~1~GND~3~0~"
            f"{fmt(g_x1)} 7.6763 {fmt(g_x2)} 7.6763 {fmt(g_x2)} 12.4007 {fmt(g_x1)} 12.4007~{rot}~{next_gid()}~0~~Y~0~0~0.2~{fmt(center_x)},10.04",
            f"PAD~RECT~{fmt(center_x)}~-10.039~18.8976~4.7244~1~GND~2~0~"
            f"{fmt(g_x1)} -12.4017 {fmt(g_x2)} -12.4017 {fmt(g_x2)} -7.6773 {fmt(g_x1)} -7.6773~{rot}~{next_gid()}~0~~Y~0~0~0.2~{fmt(center_x)},-10.04",
            f"PAD~RECT~{fmt(center_x)}~0~18.8976~7.0866~1~RF_IN~1~0~"
            f"{fmt(p_x1)} -3.5433 {fmt(p_x2)} -3.5433 {fmt(p_x2)} 3.5433 {fmt(p_x1)} 3.5433~{rot}~{next_gid()}~0~~Y~0~0~0.2~{fmt(center_x)},0",
            f"TRACK~1~12~~{fmt(center_x + s * 16.5354)} {-s * 12.5984} {fmt(center_x + s * 10.5354)} {-s * 12.5984} "
            f"{fmt(center_x + s * 10.5354)} {s * 12.6965}~{next_gid()}~0",
            f"TRACK~1~12~~{fmt(center_x + s * 16.5354)} {-s * 12.5984} {fmt(center_x + s * 16.5354)} {s * 12.9921}~{next_gid()}~0",
            f"TRACK~1~12~~{fmt(center_x + s * 16.5354)} {s * 12.9921} {fmt(center_x + s * 10.5354)} {s * 12.9921}~{next_gid()}~0",
            f"SOLIDREGION~12~~M {fmt(center_x + s * 18.9448)} {-s * 10.8663} L {fmt(center_x + s * 18.9448)} {-s * 9.9214} "
            f"L {fmt(center_x + s * 46.307)} {-s * 9.9214} L {fmt(center_x + s * 46.307)} {s * 10.2361} "
            f"L {fmt(center_x + s * 18.9448)} {s * 10.2361} L {fmt(center_x + s * 18.9448)} {s * 11.1809} "
            f"L {fmt(center_x + s * 46.7794)} {s * 11.1809} L {fmt(center_x + s * 47.2518)} {s * 10.7085} "
            f"L {fmt(center_x + s * 47.2518)} {-s * 10.512} L {fmt(center_x + s * 46.8975)} {-s * 10.8663} Z~solid~{next_gid()}~~~~0",
        ]
        return "#@$".join(sub_parts)

    shapes.append(build_sma_lib(sma_x_left, is_left=True))
    shapes.append(build_sma_lib(sma_x_right, is_left=False))

    # 13. Assemble Full EasyEDA PCB JSON Document
    # -------------------------------------------------------------------------
    total_w = abs(board_x_right - board_x_left) + 62.0
    easyeda_doc = {
        "head": {
            "docType": "3",
            "editorVersion": "6.5.51",
            "newgId": True,
            "c_para": {},
            "x": "0",
            "y": "0",
            "importFlag": 0,
            "transformList": "",
            "hasIdFlag": True,
        },
        "canvas": "CA~1000~1000~#000000~yes~#FFFFFF~10~1000~1000~line~0.251968~mm~0.5906~90~visible~0.5~0~0~0~yes",
        "shape": shapes,
        "layers": [
            "1~TopLayer~#FF0000~true~false~true~",
            "2~BottomLayer~#0000FF~true~false~true~",
            "3~TopSilkLayer~#FFFF00~true~false~true~",
            "4~BottomSilkLayer~#808000~true~false~true~",
            "5~TopPasteMaskLayer~#808080~true~false~true~",
            "6~BottomPasteMaskLayer~#800000~true~false~true~",
            "7~TopSolderMaskLayer~#800080~true~false~true~",
            "8~BottomSolderMaskLayer~#AA00FF~true~false~true~",
            "9~Ratlines~#6464FF~true~false~true~",
            "10~BoardOutLine~#FF00FF~true~true~true~",
            "11~Multi-Layer~#C0C0C0~true~false~true~",
            "12~Document~#FFFFFF~true~false~true~",
            "13~TopAssembly~#33CC99~false~false~false~",
            "14~BottomAssembly~#5555FF~false~false~false~",
            "15~Mechanical~#F022F0~false~false~false~",
            "19~3DModel~#66CCFF~false~false~false~",
            "21~Inner1~#999966~true~false~true~Plane~",
            "22~Inner2~#008000~true~false~true~Plane~",
            "23~Inner3~#00FF00~false~false~false~~",
            "24~Inner4~#BC8E00~false~false~false~~",
        ],
        "objects": [
            "All~true~false",
            "Component~true~true",
            "Prefix~true~true",
            "Name~true~false",
            "Track~true~true",
            "Pad~true~true",
            "Via~true~true",
            "Hole~true~true",
            "CopperArea~true~true",
            "Circle~true~true",
            "Arc~true~true",
            "SolidRegion~true~true",
            "Text~true~true",
            "Image~true~true",
            "Rect~true~true",
            "Dimension~true~true",
            "Protractor~true~true",
            "Copper_Area~true~true",
            "Solid_Region~true~true",
        ],
        "BBox": {
            "x": round(board_x_left - 31.0, 2),
            "y": -60.5,
            "width": round(total_w, 2),
            "height": 121.0,
        },
        "preference": {"hideFootprints": "", "hideNets": ""},
        "DRCRULE": {
            "Default": {
                "trackWidth": 0.5906,
                "clearance": 0.5906,
                "viaHoleDiameter": 2.3622,
                "viaHoleD": 1.1811,
            },
            "isRealtime": False,
            "isDrcOnRoutingOrPlaceVia": False,
            "checkObjectToCopperarea": True,
            "showDRCRangeLine": True,
        },
        "netColors": {},
    }

    return json.dumps(easyeda_doc, indent=2)



if __name__ == "__main__":
  try:
    fc_input = float(input("Enter cutoff frequency Fc in MHz (900 - 4000): ").strip())
    order_input = int(input("Enter filter order (3 or 5): ").strip())
    mask_str = input("Solder mask over filter? (on / off): ").strip().lower()
    if mask_str not in ("on", "off"):
      raise ValueError("Solder mask must be 'on' or 'off'.")
    design = design_butterfly_lowpass(
        fc_mhz=fc_input,
        order=order_input,
        solder_mask=(mask_str == "on"),
    )
    print_report(design)
    pcb = generate_easyeda_butterfly_lpf(design)
    # BBox width = board length + 62 units of margin (see generator).
    board_len_mm = (json.loads(pcb)["BBox"]["width"] - 62.0) * 0.254
    note = "" if abs(board_len_mm - 50.0) < 0.05 else " (extended from 50 mm to fit the filter)"
    print(f"Board length: {board_len_mm:.1f} mm{note}")
    out_name = f"PCB_butterfly_stub_lpf_{fc_input:g}MHz_Order{order_input}_mask_{mask_str}_jlc7628.json"
    with open(out_name, "w") as f:
      f.write(pcb)
    print(f"pcb file for JLC04161H-7628: {out_name}")
  except ValueError as err:
    print(f"Input Error: {err}")
  except OSError as err:
    print(f"File Error: {err}")
