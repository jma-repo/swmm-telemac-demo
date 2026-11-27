"""3D animation with PyVista: terrain + semi-transparent water surface + camera orbit."""
import numpy as np
import pyvista as pv

from chi_demo.telemac_plots import frame_indices


def _surface(x, y, z, triangles):
    """Build a PyVista triangle mesh. VTK faces are [3, i, j, k, 3, i, j, k, ...]."""
    faces = np.hstack([np.full((len(triangles), 1), 3), triangles]).ravel()
    return pv.PolyData(np.column_stack([x, y, z]), faces)


def render_3d(res, cfg, path):
    r = cfg["render"]
    vz = r["vertical_exaggeration"]
    thr = r["dry_threshold"]
    x = res.x - res.x.mean()                # centre coordinates (better GPU precision)
    y = res.y - res.y.mean()

    terrain = _surface(x, y, res.bottom * vz, res.triangles)
    water = _surface(x, y, res.bottom * vz, res.triangles)
    water["depth"] = np.zeros(len(x))

    pl = pv.Plotter(off_screen=True, window_size=(r["width_px"], r["height_px"]))
    pl.set_background("#f4f6f8", top="#c9d6e3")
    pl.add_mesh(terrain, color="#d9cdb8", smooth_shading=True, specular=0.1)
    pl.add_mesh(water, scalars="depth", cmap="YlGnBu", clim=(0, r["depth_vmax_3d"]),
                opacity=0.85, smooth_shading=True, specular=0.4,
                scalar_bar_args=dict(title="Water depth (m)", vertical=True,
                                     position_x=0.88, position_y=0.25, height=0.5, width=0.05,
                                     color="#191919"))
    pl.add_text("Malpasset dam-break, openTELEMAC-2D (vertical exaggeration x%g)" % vz,
                position="upper_left", font_size=12, color="#191919")
    clock = pl.add_text("", position="lower_left", font_size=14, color="#191919")

    # Camera: look at the valley from the south-west, then orbit slowly.
    centre = np.array([7500 - res.x.mean(), 3300 - res.y.mean(), 0.0])   # mid valley
    radius = 11000.0
    elev = np.radians(32)
    frames = frame_indices(len(res.times_s), r["max_frames"])
    az0 = np.radians(-110)
    az1 = az0 + np.radians(r["orbit_degrees"])

    pl.open_movie(str(path), framerate=r["fps"], quality=7)
    for i, k in enumerate(frames):
        h = res.depth[k]
        # Dry nodes are pushed 2 m under the (opaque) terrain so they disappear.
        z_water = np.where(h > thr, res.bottom + h, res.bottom - 2.0) * vz
        water.points[:, 2] = z_water
        water["depth"] = h
        az = az0 + (az1 - az0) * i / max(len(frames) - 1, 1)
        eye = centre + radius * np.array([np.cos(elev) * np.cos(az), np.cos(elev) * np.sin(az), np.sin(elev)])
        pl.camera_position = [tuple(eye), tuple(centre), (0, 0, 1)]
        t = res.times_s[k]
        clock.set_text("lower_left", f"t = {int(t // 60):02d} min {int(t % 60):02d} s")
        pl.write_frame()
    pl.close()
    print(f"  wrote {path} ({path.stat().st_size / 1e6:.1f} MB)")
