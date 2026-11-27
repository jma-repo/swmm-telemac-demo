# -*- coding: utf-8 -*-
"""
Export maximum junction depths to CSV
=====================================

PCSWMM script example (IronPython 2.7 compatible: standard library only,
no f-strings, no pathlib, no pandas).

WHAT IT DOES
    After you run a SWMM model, this script reads the "Node Depth Summary"
    table from the SWMM report (.rpt) file and writes one CSV row per
    junction:  Name, Max depth, Max HGL, Time of max, Rim headroom.
    Junctions with a headroom below a threshold are flagged so you can
    find surcharge "hot spots" quickly.

HOW TO USE IT IN PCSWMM
    1. Open your project and run the simulation.
    2. Open the scripting panel and load this file.
    3. Run it. The CSV is written next to the .inp file.

HOW TO USE IT OUTSIDE PCSWMM (for testing)
    python export_max_depths.py path/to/model.rpt [path/to/model.inp]

API CALLS TO VERIFY AGAINST CHI's PCSWMM SCRIPTING DOCUMENTATION
    The only PCSWMM-specific part is get_project_paths() below. I could
    not test it without a PCSWMM licence. Check with CHI's docs:
      [ ] the module name that exposes the open project (e.g. "pcpy")
      [ ] the property that returns the current .inp path
      [ ] whether the report file path is exposed directly or must be derived
      [ ] how a script shows a message to the user (message box vs. print)
    Everything else uses the Python standard library and runs anywhere.
"""
from __future__ import print_function

import csv
import io
import os
import sys

HEADROOM_WARNING_M = 0.3      # flag junctions with less than 0.3 m to the rim
FT_TO_M = 0.3048


def get_project_paths():
    """Return (inp_path, rpt_path) of the project open in PCSWMM.

    !!! VERIFY: PCSWMM API !!!  This function is the only PCSWMM-specific
    code. It is written defensively: if the PCSWMM module is not available
    (e.g. running from a normal Python prompt) it returns (None, None).
    """
    try:
        import pcpy                                # VERIFY: module name
        inp_path = pcpy.SWMM.FilePath              # VERIFY: property name
    except Exception:
        return None, None
    rpt_path = os.path.splitext(inp_path)[0] + ".rpt"
    return inp_path, rpt_path


def read_section(lines, title):
    """Return the data lines of a report table, e.g. 'Node Depth Summary'.

    A SWMM report table looks like:
        ***********************
        Node Depth Summary
        ***********************
        <header lines starting with ---- or text>
        <data lines>
        <blank line>
    """
    rows = []
    start = None
    for i, line in enumerate(lines):
        if line.strip() == title:
            start = i
            break
    if start is None:
        return rows
    dashes = 0
    for line in lines[start + 1:]:
        if line.strip().startswith("---"):
            dashes += 1                            # 2nd dashed line ends the header
            continue
        if dashes >= 2:
            if not line.strip():
                break
            rows.append(line.split())
    return rows


def read_units(lines):
    """SWMM reports depths in feet for US flow units (CFS, GPM, MGD)."""
    for line in lines:
        if "Flow Units" in line:
            unit = line.split()[-1].upper()
            return "US" if unit in ("CFS", "GPM", "MGD") else "SI"
    return "SI"


def read_rim_depths(inp_path):
    """Junction name -> max depth (rim depth above invert) from the .inp file."""
    depths = {}
    if not inp_path or not os.path.exists(inp_path):
        return depths
    in_junctions = False
    with io.open(inp_path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if s.startswith("["):
                in_junctions = (s.upper() == "[JUNCTIONS]")
                continue
            if in_junctions and s and not s.startswith(";"):
                parts = s.split()
                depths[parts[0]] = float(parts[2])  # Name Elevation MaxDepth ...
    return depths


def export(rpt_path, inp_path=None, csv_path=None):
    with io.open(rpt_path, encoding="utf-8", errors="ignore") as f:
        lines = f.read().splitlines()
    to_m = FT_TO_M if read_units(lines) == "US" else 1.0
    rims = read_rim_depths(inp_path)
    rows = read_section(lines, "Node Depth Summary")
    if not rows:
        raise ValueError("No 'Node Depth Summary' table found in %s" % rpt_path)

    if csv_path is None:
        csv_path = os.path.splitext(rpt_path)[0] + "_max_depths.csv"
    n_flagged = 0
    # 'wb' for the IronPython 2.7 csv module; 'w' with newline='' on Python 3
    if sys.version_info[0] < 3:
        out = open(csv_path, "wb")
    else:
        out = open(csv_path, "w", newline="")
    try:
        w = csv.writer(out)
        w.writerow(["junction", "max_depth_m", "max_hgl_m", "time_of_max",
                    "rim_depth_m", "headroom_m", "flag"])
        for r in rows:
            # columns: Name Type AvgDepth MaxDepth MaxHGL Day hh:mm [RptMaxDepth]
            name, node_type = r[0], r[1]
            if node_type != "JUNCTION":
                continue
            max_depth = float(r[3]) * to_m
            max_hgl = float(r[4]) * to_m
            when = "day %s %s" % (r[5], r[6])
            rim = rims.get(name)
            if rim is None:
                rim_m, headroom, flag = "", "", ""
            else:
                rim_m = rim * to_m
                headroom = rim_m - max_depth
                flag = "LOW HEADROOM" if headroom < HEADROOM_WARNING_M else ""
                if flag:
                    n_flagged += 1
                rim_m, headroom = "%.2f" % rim_m, "%.2f" % headroom
            w.writerow([name, "%.2f" % max_depth, "%.2f" % max_hgl, when, rim_m, headroom, flag])
    finally:
        out.close()
    return csv_path, len(rows), n_flagged


def main():
    inp_path, rpt_path = get_project_paths()
    if rpt_path is None:                           # running outside PCSWMM
        if len(sys.argv) < 2:
            print(__doc__)
            return
        rpt_path = sys.argv[1]
        inp_path = sys.argv[2] if len(sys.argv) > 2 else None
    csv_path, n, flagged = export(rpt_path, inp_path)
    print("Wrote %s  (%d nodes read, %d junctions with headroom < %.1f m)"
          % (csv_path, n, flagged, HEADROOM_WARNING_M))


if __name__ == "__main__":
    main()
