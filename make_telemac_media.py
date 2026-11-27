"""Turn the TELEMAC-2D Selafin results into the demo media.

Usage:
    python make_telemac_media.py                # everything
    python make_telemac_media.py --only 2d 3d   # pick: validation 2d dashboard 3d html sensitivity
"""
import argparse
import time
from pathlib import Path

import yaml

from chi_demo.telemac_io import load_results

ALL = ["validation", "2d", "dashboard", "3d", "html", "sensitivity"]


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", choices=ALL, default=ALL)
    args = ap.parse_args()

    media = Path(cfg["paths"]["media_dir"])
    media.mkdir(exist_ok=True)
    res = load_results(cfg["paths"]["telemac_results"])
    print(f"Loaded {len(res.x)} nodes, {len(res.triangles)} triangles, {len(res.times_s)} time steps")

    for job in args.only:
        t0 = time.perf_counter()
        print(f"[{job}]")
        if job == "validation":
            from chi_demo.telemac_plots import validation_chart, validation_table
            df = validation_table(res)
            df.to_csv(media / "telemac_validation.csv", index=False)
            print(df.to_string(index=False))
            validation_chart(df, media / "telemac_validation.png")
        elif job == "2d":
            from chi_demo.telemac_plots import flood_map_animation
            flood_map_animation(res, cfg, [media / "telemac_flood_2d.mp4", media / "telemac_flood_2d.gif"])
        elif job == "dashboard":
            from chi_demo.telemac_plots import dashboard_animation
            dashboard_animation(res, cfg, [media / "telemac_dashboard.mp4"])
        elif job == "3d":
            from chi_demo.telemac_3d import render_3d
            render_3d(res, cfg, media / "telemac_flood_3d.mp4")
        elif job == "html":
            from chi_demo.viewer_html import write_viewer
            write_viewer(res, cfg, media / "telemac_viewer.html")
        elif job == "sensitivity":                  # needs run_telemac.py --friction-scale 0.8 / 1.2
            from chi_demo.telemac_plots import sensitivity_chart, sensitivity_table
            base = Path(cfg["paths"]["telemac_results"])
            runs = {30.0: res}
            for k in (24, 36):
                f = base.with_name(f"{base.stem}_K{k}.slf")
                if f.exists():
                    runs[float(k)] = load_results(f)
            df = sensitivity_table(runs)
            df.to_csv(media / "telemac_sensitivity.csv", index=False)
            print(df.pivot(index="gauge", columns="K", values="max_wse_m").to_string())
            print(df.pivot(index="gauge", columns="K", values="arrival_s").to_string())
            sensitivity_chart(df, media / "telemac_sensitivity.png")
        print(f"  ({time.perf_counter() - t0:.0f} s)")


if __name__ == "__main__":
    main()
