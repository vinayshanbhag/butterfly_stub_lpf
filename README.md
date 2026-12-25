# Butterfly-Stub Low-Pass Filter Designer

A Python utility that designs a **Chebyshev butterfly-stub microstrip low-pass filter** for **JLCPCB JLC04161H-7628** 4-layer stackup and generates a ready-to-import **EasyEDA Standard PCB** (`.json`) with edge-launch SMA connectors. The inductor lines can be **meandered** to shorten the board without changing the filter response.

Takes four inputs: cutoff frequency, filter order, solder mask on/off, and board width. The tool returns the filter dimensions and a PCB file.


---

## Contents

- [Features](#features)
- [Fixed design assumptions](#fixed-design-assumptions)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Using it as a library](#using-it-as-a-library)

---

## Features

- Chebyshev prototype with selectable order **3, or 5**, (order 7 is disabled) (0.1 dB passband ripple by default).
- Shunt capacitors realised as **butterfly stubs** (two radial sectors per node); series inductors realised as short high-impedance lines.
- Parasitic shunt capacitance of the inductor lines is removed from the adjacent stubs.
- Stub radius solved with a radial-line (Bessel) model, initially calibrated to Qucs results and later adjusted based on Open EMS FDTD simulation.
- Automatic inductor-trace narrowing (0.150 mm down to 0.115 mm) (order 7 disabled) when the stackup can't give enough line impedance.
- **Board width control:** the tool reports the minimum and maximum board width for a design, and you choose any width from the minimum upward.
  - Below the straight-line width, the inductor lines are **meandered** just enough to fit.
  - Above it, the inductor lines stay straight and the **feeder lines are lengthened** symmetrically.
- Layout checks: stub wing overlap, stub size limits, unrealisable inductors, meander clearances.
- PCB generator: SMA edge-launch footprints, 1.8 mm launch pad with coplanar ground, L2 launch cutout, tapers, stitching vias, edge ground rails, solder-mask openings (mask off), and a silkscreen label.

## Fixed design assumptions

| Item | Value |
|---|---|
| Stackup | JLC04161H-7628 (4-layer, 1.6 mm) |
| Outer-layer dielectric (L1 to L2) | 7628 prepreg, h = 0.2104 mm, er = 4.40 |
| Outer copper | 1 oz, 35 µm |
| Source / load impedance | 50 Ω |
| Passband ripple | 0.1 dB (calibration was done at this value) |
| **Supported cutoff range** | **900 to 4000 MHz** (calibrated for 1000 to 4000 MHz) |
| **Supported orders** | **3 or 5** |
| Board height | 22.86 mm (fixed; also the minimum the generator accepts) |
| Layout | Top-layer filter over a continuous L2 ground; edge-launch SMA at each end |
| User options | Cutoff frequency, filter order, solder mask on/off, board width |

Changing the stackup, impedance, or ripple requires re-calibration. The launch geometry in the PCB generator is hard-coded for this stackup.

## Requirements

- Python 3.8+
- `scipy` (Bessel functions)

```bash
pip install scipy
```

The rest uses the standard library (`math`, `json`, `dataclasses`, `typing`).

## Quick start

```bash
python3 butterfly_lpf.py
```

The script prompts for the inputs, prints a design report, asks for a board width, and writes the PCB file:

```
Enter cutoff frequency Fc in MHz (900 - 4000): 2300
Enter filter order (3 or 5): 5
Solder mask over filter? (on / off): on
...
Board height is 22.86 mm. Allowed board width:
  32.83 to 40.98 mm  (inductor lines meandered to fit)
  42.88 mm              (inductor lines straight)
  above 42.88 mm        (inductor lines straight, feeder lines extended)
  (widths between 40.98 and 42.88 mm would need a meander too small to draw)
Enter board width in mm [Enter = 42.88]: 33
Board: 33.00 mm x 22.86 mm
pcb file: 2300MHz_Ord5_mask_on_33.0mm_butterfly_stub_lpf.json
```

- **Enter** accepts the straight-line width shown in the prompt.
- A **smaller** width meanders the inductor lines.
- A **larger** width extends the feeder lines equally on both sides.
- Invalid entries (not a number, below the minimum, or inside the unrealisable range) are rejected and the prompt repeats.

Output file name pattern (the width is rounded to 0.1 mm in the name only):

```
<Fc>MHz_Ord<N>_mask_<on|off>_<width>mm_butterfly_stub_lpf.json
```

### Example design (Fc = 2300 MHz, order 5, mask on)

| Element | Value |
|---|---|
| 50 Ω feed width | 0.355 mm |
| Inductor trace width | 0.115 mm (narrowed from 0.150 mm; the report warns) |
| L2, L4 length (apex to apex, straight) | 11.445 mm each |
| C1, C5 | r_in 0.178 mm, r_out 2.307 mm, 75° sectors |
| C3 | r_in 0.057 mm, r_out 2.597 mm, 90° sectors |
| Estimated filter length (straight lines, outer stub edge to edge) | 25.70 mm |
| Board width range | 32.83 mm (meandered) to 42.88 mm (straight) |

Each C node needs **two identical stubs, one on each side of the line**. The report reminds you of this.

### Board width range for other designs (mask on)

| Fc / order | Min width | Max width (straight) | Unrealisable just below max |
|---|---|---|---|
| 900 MHz / 3 | 30.2 mm | 47.1 mm | 46.0 to 47.1 mm |
| 900 MHz / 5 | 41.2 mm | 80.2 mm | 78.3 to 80.2 mm |
| 1500 MHz / 3 | 27.0 mm | 35.9 mm | 34.8 to 35.9 mm |
| 1500 MHz / 5 | 35.1 mm | 55.8 mm | 53.9 to 55.8 mm |
| 2300 MHz / 3 | 25.7 mm | 29.9 mm | 28.8 to 29.9 mm |
| 2300 MHz / 5 | 32.8 mm | 42.9 mm | 41.0 to 42.9 mm |
| 3000 MHz / 5 | 31.6 mm | 37.2 mm | 35.3 to 37.2 mm |
| 4000 MHz / 3 | 25.0 mm | 25.0 mm | none (too short to meander) |
| 4000 MHz / 5 | 30.5 mm | 32.5 mm | 30.6 to 32.5 mm |

## Using it as a library

```python
import json
from butterfly_lpf import (
    design_butterfly_lowpass, print_report,
    compute_board_width_limits, plan_board_layout,
    generate_easyeda_butterfly_lpf,
)

design = design_butterfly_lowpass(
    fc_mhz=2300,
    order=5,
    solder_mask=True,      # True = mask over the filter, False = mask opened
    z0=50.0,               # keep at 50 (calibration is for 50 ohm)
    ripple_db=0.1,         # keep at 0.1 (calibration is for 0.1 dB)
)
print_report(design)
print(design["min_board_width_mm"], design["max_board_width_mm"])

# Any width >= min is accepted; None means the straight-line (maximum) width.
pcb_json = generate_easyeda_butterfly_lpf(design, board_width_mm=33.0)
with open("my_filter.json", "w") as f:
    f.write(pcb_json)
```

### API summary

| Function | Purpose |
|---|---|
| `design_butterfly_lowpass(fc_mhz, order, solder_mask, z0=50.0, ripple_db=0.1)` | Returns the design dict (see below). |
| `compute_board_width_limits(design, board_height_mm=22.86)` | Returns `min_width_mm`, `max_width_mm`, `unrealisable_width_range_mm` (or `None`), `board_height_mm`. |
| `plan_board_layout(design, board_width_mm=None, board_height_mm=22.86)` | Stub positions, feeder lengths, and inductor geometry (straight or meandered path vertices) for a width. |
| `generate_easyeda_butterfly_lpf(payload, board_width_mm=None, board_height_mm=22.86)` | Returns the EasyEDA JSON string. `payload` is the design dict. |

The design dict from `design_butterfly_lowpass` contains:

| Key | Content |
|---|---|
| `inputs` | Fc, order, ripple, Z0, stackup name, mask state |
| `microstrip` | 50 Ω width and er_eff, inductor width, Z_hi and er_eff |
| `elements` | Ordered stubs (`C1`, `C3`, ...) and inductors (`L2`, `L4`, ...) at full precision |
| `estimated_core_length_mm` | Outer stub edge to edge, with straight inductor lines |
| `min_board_width_mm` | Smallest board width, with the inductor lines meandered as tightly as the rules allow |
| `max_board_width_mm` | Board width with straight inductor lines and the minimum essential feeders |
| `board_height_mm` | 22.86 |
| `warnings` | List of warning strings |

Values are stored at full precision and rounded only when printed.

`generate_easyeda_butterfly_lpf` accepts a width of at least `min_board_width_mm`. A larger `board_height_mm` is also accepted (smaller is rejected): the edge ground rails and via rows move outward and meanders gain room.

## QUCS sim 

2GHz 3rd order low pass filter

<img src="2GHz_LPF_sim.png" width="800px" />

## openEMS FDTD simulation on a sample board
```
usage: openems_easyeda_lpf.py [-h] --json JSON --fc FC [--fmax FMAX] [--res-max RES_MAX]
                              [--end-criteria END_CRITERIA] [--sim-dir SIM_DIR] [--dry-run]
                              [--post-only] [--no-show] [--with-sma]
```
### Features

- **EasyEDA JSON Geometry Parser (`parse_easyeda_json`):** Reads Layer 1 RF polygons (butterfly radial stubs) and tracks (straight/meandered inductors and 50 Ω feed lines), Layer 1 edge ground rails, stitching vias, SMA center coordinates, and Layer 7 solder mask openings to automatically detect solder mask state.
- **3D FDTD Model Builder (`build_simulation`):** Constructs the 3D microstrip stackup (`h = 0.2104 mm`, ε<sub>r</sub> = 4.4, tan δ = 0.018), conditional solder mask layer (`25 µm`, ε<sub>r</sub> = 3.8), continuous Layer 2 ground plane, edge ground rails, and stitching vias inside a graded mesh (`min_w / 4.0` across traces, `0.35 mm` max step) with `PML_8` boundaries on port axes.
- **MSL Port Excitation & De-embedding:** Extends 50 Ω feed lines into the `PML_8` boundaries and places two `MSLPort` excitations with `FeedShift` and `MeasPlaneShift` calibrated outside the PML zone to extract S<sub>11</sub> and S<sub>21</sub> from `10 MHz` to 2.2 × F<sub>c</sub>.
- **Field Dump & Visualization (`plot_results`):** Records a frequency-domain electric field slice (`Ef_Fc.h5`) at mid-substrate (`z = h/2`) at F<sub>c</sub>, saves S-parameter archives (`sparam_results.npz`), and plots |S<sub>21</sub>|, |S<sub>11</sub>|, and the |E<sub>z</sub>| field distribution overlaid with the cyan PCB copper outline.
- **CLI Controls (`main`):** Supports `--dry-run` (geometry/mesh inspection via `AppCSXCAD`), `--post-only` (re-plotting saved results), `--no-show` (headless PNG export), and overrides for `--fmax`, `--res-max`, `--end-criteria`, and `--sim-dir`.
- Simulate the SMA inputs by using parameter `--with-sma`. Without this parameter, only the filter section is simulated.

Sample output from a 3D openEMS FDTD simulation on 2.3GHz 5th order low pass filter PCB (json) generated using butterfly_lpf.py

| With SMA | Filter only |
| :---: | :---: |
| <img src="2300MHz_Ord5_mask_off_35.0mm_butterfly_stub_lpf_openems_results.png" width="400" alt="With SMA" /> | <img src="2300MHz_Ord5_mask_off_35.0mm_butterfly_stub_lpf_openems_results_filter_only.png" width="400" alt="Filter Only" /> |


## Interactive 3D PyVista overlay of openEMS model.xml CAD geometry and Ef_Fc.h5 |Ez| fields
```
usage: view_3d_overlay.py [path/to/model.xml] [path/to/Ef_Fc.h5]
automatically finds newest openems_lpf_* temp folder
```

### 3d field overlay with and without the sma

| With SMA | Filter only |
| :---: | :---: |
| <img src="3d_field_overlay.png" width="400" alt="With SMA" /> | <img src="3d_field_overlay_filter_only.png" width="400" alt="Filter Only" /> |


## 3d rendered pcb sample

2.3GHz 5th order low pass filter

<img src="2.3GHz_lpf_pcb_render.png" width="400px" />

> **Status:** analytical first pass, calibrated against Open EMS simulation. Yet to be verified after fabrication.
