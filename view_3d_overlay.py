#!/usr/bin/env python3
"""Interactive 3D PyVista overlay of openEMS model.xml CAD geometry and Ef_Fc.h5 |Ez| fields."""

import glob
import os
import sys
import tempfile
import xml.etree.ElementTree as ET
import h5py
import numpy as np
import pyvista as pv

UNIT = 0.001  # model.xml coordinates are in mm; HDF5 Mesh is in meters


def _extrude_polygon(pts_xy, z0, thickness=0.035):
    """Build a closed 3D prism mesh from a 2D XY polygon."""
    pts = np.asarray(pts_xy, dtype=float)
    if len(pts) > 2 and np.allclose(pts[0], pts[-1]):
        pts = pts[:-1]
    n = len(pts)
    if n < 3:
        return None
    bot = np.column_stack([pts, np.full(n, z0)])
    top = np.column_stack([pts, np.full(n, z0 + thickness)])
    verts = np.vstack([bot, top])

    faces = []
    # Bottom and top caps
    faces.append(np.hstack([[n], np.arange(n)[::-1]]))
    faces.append(np.hstack([[n], np.arange(n, 2 * n)]))
    # Side quads
    for i in range(n):
        j = (i + 1) % n
        faces.append([4, i, j, n + j, n + i])
    face_arr = np.hstack(faces).astype(np.int64)
    return pv.PolyData(verts, face_arr).triangulate()


def _cylinder_between(p1, p2, radius, resolution=32):
    """Create a cylinder mesh between two 3D endpoints."""
    p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
    vec = p2 - p1
    height = float(np.linalg.norm(vec))
    if height <= 1e-9 or radius <= 0:
        return None
    center = 0.5 * (p1 + p2)
    direction = vec / height
    return pv.Cylinder(center=center, direction=direction, radius=radius, height=height, resolution=resolution)


def _tube_shell(p1, p2, radius, shell_width, resolution=36):
    """Create a hollow coaxial outer shell between p1 and p2."""
    p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
    vec = p2 - p1
    height = float(np.linalg.norm(vec))
    if height <= 1e-9:
        return None
    r_out = radius + 0.5 * shell_width
    r_in = max(1e-4, radius - 0.5 * shell_width)
    disc = pv.Disc(center=(0.0, 0.0, 0.0), inner=r_in, outer=r_out, normal=(0.0, 0.0, 1.0), r_res=1, c_res=resolution)
    tube = disc.extrude((0.0, 0.0, height), capping=True)

    # Align +Z to (p2 - p1) and translate to p1
    direction = vec / height
    z_axis = np.array([0.0, 0.0, 1.0])
    axis = np.cross(z_axis, direction)
    sin_a = np.linalg.norm(axis)
    cos_a = np.dot(z_axis, direction)
    if sin_a > 1e-8:
        angle_deg = np.degrees(np.arctan2(sin_a, cos_a))
        tube.rotate_vector(axis / sin_a, angle_deg, inplace=True)
    elif cos_a < 0:
        tube.rotate_x(180.0, inplace=True)
    tube.translate(p1, inplace=True)
    return tube


def load_cad_meshes(xml_path):
    """Parse CSXCAD model.xml primitives grouped by material/metal name."""
    tree = ET.parse(xml_path)
    root = tree.getroot()
    groups = {}

    for prop in root.find("Properties"):
        name = prop.attrib.get("Name", prop.tag)
        if prop.tag not in ("Material", "Metal"):
            continue
        prims = prop.find("Primitives")
        if prims is None:
            continue
        meshes = []
        for elem in prims:
            if elem.tag == "Box":
                p1 = [float(elem.find("P1").attrib[k]) for k in ("X", "Y", "Z")]
                p2 = [float(elem.find("P2").attrib[k]) for k in ("X", "Y", "Z")]
                bounds = [
                    min(p1[0], p2[0]), max(p1[0], p2[0]),
                    min(p1[1], p2[1]), max(p1[1], p2[1]),
                    min(p1[2], p2[2]), max(p1[2], p2[2]),
                ]
                # Give zero-thickness ground sheets a tiny visual thickness (0.015 mm)
                if abs(bounds[5] - bounds[4]) < 1e-6:
                    bounds[4] -= 0.0075
                    bounds[5] += 0.0075
                meshes.append(pv.Box(bounds=bounds))

            elif elem.tag == "Polygon":
                z0 = float(elem.attrib.get("Elevation", 0.0))
                pts = [[float(v.attrib["X1"]), float(v.attrib["X2"])] for v in elem.findall("Vertex")]
                poly_mesh = _extrude_polygon(pts, z0, thickness=0.035)
                if poly_mesh is not None:
                    meshes.append(poly_mesh)

            elif elem.tag == "Cylinder":
                r = float(elem.attrib["Radius"])
                p1 = [float(elem.find("P1").attrib[k]) for k in ("X", "Y", "Z")]
                p2 = [float(elem.find("P2").attrib[k]) for k in ("X", "Y", "Z")]
                cyl = _cylinder_between(p1, p2, r)
                if cyl is not None:
                    meshes.append(cyl)

            elif elem.tag == "CylindricalShell":
                r = float(elem.attrib["Radius"])
                sw = float(elem.attrib["ShellWidth"])
                p1 = [float(elem.find("P1").attrib[k]) for k in ("X", "Y", "Z")]
                p2 = [float(elem.find("P2").attrib[k]) for k in ("X", "Y", "Z")]
                sh = _tube_shell(p1, p2, r, sw)
                if sh is not None:
                    meshes.append(sh)

        if meshes:
            groups[name] = pv.merge(meshes)
    return groups


def load_efield_grid(h5_path):
    """Build a PyVista RectilinearGrid with true complex |Ez| from Ef_Fc.h5."""
    with h5py.File(h5_path, "r") as hf:
        x_mm = np.asarray(hf["Mesh"]["x"], dtype=float) / UNIT
        y_mm = np.asarray(hf["Mesh"]["y"], dtype=float) / UNIT
        z_mm = np.asarray(hf["Mesh"]["z"], dtype=float) / UNIT
        fd = hf.get("FieldData", {}).get("FD", {})
        td = hf.get("FieldData", {}).get("TD", {})
        if "f0_real" in fd and "f0_imag" in fd:
            ec = np.asarray(fd["f0_real"]) + 1j * np.asarray(fd["f0_imag"])
        elif len(fd.keys()) > 0:
            ec = np.asarray(fd[list(fd.keys())[0]])
        elif len(td.keys()) > 0:
            last_td = sorted(td.keys())[-1]
            print(f"Note: FD empty; falling back to TD snapshot '{last_td}'")
            ec = np.asarray(td[last_td])
        else:
            raise ValueError(f"No field datasets found in {h5_path} (both FD and TD are empty—re-run FDTD without --post-only).")

        is_3d = len(z_mm) > 1
        e_mag = np.sqrt(np.abs(ec[0])**2 + np.abs(ec[1])**2 + np.abs(ec[2])**2) if is_3d else np.abs(ec[2])
        if e_mag.shape == (len(z_mm), len(y_mm), len(x_mm)):
            e_mag = np.transpose(e_mag, (2, 1, 0))
        elif e_mag.shape == (len(y_mm), len(x_mm), len(z_mm)):
            e_mag = np.transpose(e_mag, (1, 0, 2))

    grid = pv.RectilinearGrid(x_mm, y_mm, z_mm)
    label = "|E| (V/m)" if is_3d else "|Ez| (V/m)"
    grid.point_data[label] = e_mag.ravel(order="F")
    return grid, label


def find_latest_sim_files():
    """Locate the most recent openems_lpf_* temp directory with a populated Ef_Fc.h5."""
    sim_dirs = sorted(
        glob.glob(os.path.join(tempfile.gettempdir(), "openems_lpf_*")),
        key=os.path.getmtime,
    )
    for d in reversed(sim_dirs):
        xml_p = os.path.join(d, "filter_geometry.xml")
        if not os.path.exists(xml_p):
            xml_p = os.path.join(d, "model.xml")
        h5_p = os.path.join(d, "Ef_3D.h5")
        if not os.path.exists(h5_p):
            h5_p = os.path.join(d, "Ef_Fc.h5")
        if os.path.exists(xml_p) and os.path.exists(h5_p) and os.path.getsize(h5_p) > 0:
            try:
                with h5py.File(h5_p, "r") as hf:
                    fd = hf.get("FieldData", {}).get("FD", {})
                    if len(fd.keys()) > 0:
                        return xml_p, h5_p
            except OSError:
                continue
    raise FileNotFoundError("Could not find a temp openems_lpf_* directory with populated FieldData/FD in Ef_Fc.h5.")


def main():
    if len(sys.argv) >= 3:
        xml_path, h5_path = sys.argv[1], sys.argv[2]
    else:
        xml_path, h5_path = find_latest_sim_files()

    print(f"Loading CAD   : {xml_path}")
    print(f"Loading Field : {h5_path}")

    cad = load_cad_meshes(xml_path)
    ef_grid, field_label = load_efield_grid(h5_path)
    is_3d = ef_grid.dimensions[2] > 1

    plotter = pv.Plotter(window_size=(1400, 900))
    plotter.set_background("#111318")

    styles = {
        "substrate":      dict(color="#2e6f5e", opacity=0.12 if is_3d else 0.18, smooth_shading=False),
        "GND":            dict(color="#4a7c9b", opacity=0.18 if is_3d else 0.22, smooth_shading=True),
        "L2_cutout":      dict(color="#d4e157", opacity=0.25, smooth_shading=False),
        "PTFE":           dict(color="#cfd8dc", opacity=0.20, smooth_shading=True),
        "COAX_PORT_PEC":  dict(color="#90a4ae", opacity=0.28, smooth_shading=True),
        "RF_IN":          dict(color="#ffb300", opacity=0.45, metallic=0.6, roughness=0.3, smooth_shading=True),
    }

    for name, mesh in cad.items():
        kw = styles.get(name, dict(color="#aaaaaa", opacity=0.3))
        plotter.add_mesh(mesh, label=name, **kw)

    vals = ef_grid.point_data[field_label]
    pos_vals = vals[vals > 0]
    vmax = float(np.percentile(pos_vals, 98.5)) if len(pos_vals) else 1.0
    vmin = max(vmax * 1e-3, float(np.percentile(pos_vals, 5.0)) if len(pos_vals) else 1e-15)
    clim = [vmin, vmax]
    sbar = dict(title=f"{field_label} [Log]", color="white", fmt="%.1e")

    if is_3d:
        slice_xz = ef_grid.slice(normal="y", origin=(0.0, 0.0, 0.5))
        plotter.add_mesh(
            slice_xz, scalars=field_label, cmap="inferno", clim=clim, log_scale=True,
            opacity=0.94, scalar_bar_args=sbar,
        )
        slice_xy = ef_grid.slice(normal="z", origin=(0.0, 0.0, 0.1052))
        plotter.add_mesh(
            slice_xy, scalars=field_label, cmap="inferno", clim=clim, log_scale=True,
            opacity=0.82, show_scalar_bar=False,
        )
        plotter.add_mesh_slice(
            ef_grid, normal="x", origin=(-12.5, 0.0, 0.5),
            scalars=field_label, cmap="inferno", clim=clim, log_scale=True,
            opacity=0.94, show_scalar_bar=False, widget_color="cyan",
        )
    else:
        ef_shifted = ef_grid.translate((0.0, 0.0, 0.02), inplace=False)
        plotter.add_mesh(
            ef_shifted, scalars=field_label, cmap="inferno", clim=clim, log_scale=True,
            opacity=0.94, scalar_bar_args=sbar,
        )

    plotter.add_axes(color="white")
    plotter.add_text("3D Butterfly-Stub LPF CAD + Log |E| Field Overlay (Fc)", position="upper_left", font_size=12, color="white")
    plotter.camera_position = [(0.0, -25.0, 21.0), (0.0, 0.0, 0.2), (0.0, 0.0, 1.0)]

    out_png = os.path.join(os.path.dirname(h5_path), "3d_field_overlay.png")
    local_png = "3d_field_overlay.png"
    plotter.show(auto_close=False)
    plotter.screenshot(out_png, window_size=(2800, 1800))
    plotter.screenshot(local_png, window_size=(2800, 1800))
    print(f"Saved high-res 3D render (2800x1800) to: {local_png} (and {out_png})")
    plotter.close()


if __name__ == "__main__":
    main()
