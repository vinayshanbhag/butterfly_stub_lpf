# Butterfly-Stub Low-Pass Filter Designer

A Python utility that designs a **Chebyshev butterfly-stub microstrip low-pass filter** for **JLCPCB JLC04161H-7628** 4-layer stackup and generates a ready-to-import **EasyEDA Standard PCB** (`.json`) with edge-launch SMA connectors.

Takes three inputs: cutoff frequency, filter order, and solder mask on/off. The tool returns the filter dimensions and a PCB file.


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
- Stub radius solved with a radial-line (Bessel) model, calibrated to Qucs results.
- Automatic inductor-trace narrowing (0.150 mm down to 0.115 mm) (order 7 disabled) when the stackup can't give enough line impedance.
- Layout feasibility checks: wing overlap, stub size limits, unrealisable inductors.
- PCB generator: SMA edge-launch footprints, 1.8 mm launch pad with coplanar ground, L2 launch cutout, tapers, stitching vias, ground rails, solder-mask openings (mask-off), and silkscreen label.
- **Board is 50 mm long when the filter fits; it is lengthened automatically only when needed.**

## Fixed design assumptions

| Item | Value |
|---|---|
| Stackup | JLC04161H-7628 (4-layer, 1.6 mm) |
| Outer-layer dielectric (L1 to L2) | 7628 prepreg, h = 0.2104 mm, er = 4.40 |
| Outer copper | 1 oz, 35 µm |
| Source / load impedance | 50 Ω |
| Passband ripple | 0.1 dB (calibration was done at this value) |
| Frequency range accepted | 900 to 4000 MHz (calibrated for 1000 to 4000 MHz) |
| Layout | Top-layer filter over a continuous L2 ground; edge-launch SMA at each end |
| Only user options | Cutoff frequency, filter order, solder mask on/off |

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

The script prompts for the three inputs, prints a design report, and writes the PCB file:

```
Enter cutoff frequency Fc in MHz (100 - 6000): 2300
Enter filter order (3, 5, or 7): 5
Solder mask over filter? (on / off): on
...
Board length: 50.0 mm
pcb file: PCB_butterfly_stub_lpf_2300MHz_Order3_mask_on_jlc7628.json
```

Output file name pattern:

```
PCB_butterfly_stub_lpf_<Fc>MHz_Order<N>_mask_<on|off>_jlc7628.json
```

If the board had to be lengthened, the script says so, for example:

```
Board length: 55.8 mm (extended from 50 mm to fit the filter)
```

### Example design (Fc = 2300 MHz, order 5, mask on)

| Element | Value |
|---|---|
| 50 Ω feed width | 0.355 mm |
| Inductor trace width | 0.115 mm (narrowed from 0.150 mm; the report warns) |
| L2, L4 length (apex to apex) | 11.445 mm each |
| C1, C5 | r_in 0.178 mm, r_out 2.307 mm, 75° sectors |
| C3 | r_in 0.057 mm, r_out 2.597 mm, 90° sectors |
| Estimated filter length (outer stub edge to edge) | 25.70 mm |
| Board | 50 mm |

Each C node needs **two identical stubs, one on each side of the line**. The report reminds you of this.

## Using it as a library

```python
import json
from butterfly_lpf import design_butterfly_lowpass, print_report, generate_easyeda_butterfly_lpf

design = design_butterfly_lowpass(
    fc_mhz=2300,
    order=5,
    solder_mask=True,      # True = mask over the filter, False = mask opened
    z0=50.0,               # keep at 50 (calibration is for 50 ohm)
    ripple_db=0.1,         # keep at 0.1 (calibration is for 0.1 dB)
)
print_report(design)

pcb_json = generate_easyeda_butterfly_lpf(design)   # returns a JSON string
with open("my_filter.json", "w") as f:
    f.write(pcb_json)
```

`design_butterfly_lowpass` returns a dict with:

| Key | Content |
|---|---|
| `inputs` | Fc, order, ripple, Z0, stackup name, mask state |
| `microstrip` | 50 Ω width and er_eff, inductor width, Z_hi and er_eff |
| `elements` | Ordered list of stubs (`C1`, `C3`, ...) and inductors (`L2`, `L4`, ...) with full-precision dimensions |
| `estimated_core_length_mm` | Outer stub edge to edge along the line |
| `warnings` | List of warning strings |

Values are stored at full precision and rounded only when printed.
## QUCS sim 
<img src="2GHz_LPF_sim.png" width="800px" />

## 3d rendered pcb sample

<img src="2GHz_lpf_pcb_render.png" width="400px" />

> **Status:** analytical first pass, calibrated against Qucs simulations. Yet to be verified in an EM solver and verified after fabrication.
