"""Run the official openTELEMAC Malpasset dam-break example from the command line.

Usage (after `source telemac_env.sh`):
    python run_telemac.py            # prepare + run + report mass balance
    python run_telemac.py --ncores 2
    python run_telemac.py --friction-scale 0.8   # sensitivity: Strickler K x 0.8

What it does:
1. copies the official example (mesh, boundary file, user Fortran, NERD
   steering file) from $HOMETEL/examples/telemac2d/malpasset into data/,
2. writes a demo steering file with more frequent graphic output (for smooth
   animations) using TELEMAC's own Python class TelemacCas,
3. launches `telemac2d.py` with MPI, logs the wall-clock runtime,
4. parses the listing for the water-volume (mass) balance.
"""
import argparse
import contextlib
import json
import re
import shutil
import subprocess
import time
from pathlib import Path

import yaml

OFFICIAL_CAS = "t2d_malpasset-nerd.cas"     # NERD = scheme recommended for dam breaks
FILES_TO_COPY = ["geo_malpasset-small.slf", "geo_malpasset-small.cli", OFFICIAL_CAS]


def prepare_case(cfg, friction_scale=1.0):
    """Copy the official example and write our demo steering (.cas) file.

    friction_scale != 1 multiplies the Strickler coefficient (K = 30 in the
    official case) and gives the steering/results files a _K<value> suffix.
    """
    src = Path(cfg["paths"]["telemac_root"]) / "examples" / "telemac2d" / "malpasset"
    dst = Path(cfg["paths"]["telemac_case_dir"]).resolve()
    dst.mkdir(parents=True, exist_ok=True)
    for name in FILES_TO_COPY:
        shutil.copy2(src / name, dst / name)
    shutil.copytree(src / "user_fortran", dst / "user_fortran", dirs_exist_ok=True)

    # TelemacCas reads/validates keywords against the TELEMAC-2D dictionary.
    from execution.telemac_cas import TelemacCas, get_dico
    out = dst / cfg["paths"]["telemac_cas"]
    results = Path(cfg["paths"]["telemac_results"]).name
    with contextlib.chdir(dst):                 # it checks input files relative to cwd
        cas = TelemacCas(OFFICIAL_CAS, get_dico("telemac2d"))
        if friction_scale != 1.0:
            k = round(cas.get("FRICTION COEFFICIENT") * friction_scale, 2)
            cas.set("FRICTION COEFFICIENT", k)
            out = out.with_name(f"{out.stem}_K{k:g}.cas")
            results = f"{Path(results).stem}_K{k:g}.slf"
        cas.set("RESULTS FILE", results)
        cas.set("GRAPHIC PRINTOUT PERIOD", 40)  # every 40 steps x 0.5 s = 20 s
        cas.set("LISTING PRINTOUT PERIOD", 400)
        cas.set("TITLE", "MALPASSET DAM BREAK - CHI DEMO (NERD)")
        cas.write(out.name)
    return out


def run_case(cas_file, ncores, log_file):
    """Run TELEMAC-2D and return wall-clock seconds."""
    cmd = ["telemac2d.py", cas_file.name, "--ncsize", str(ncores)]
    print("Running:", " ".join(cmd))
    t0 = time.perf_counter()
    with open(log_file, "w") as log:
        proc = subprocess.run(cmd, cwd=cas_file.parent, stdout=log, stderr=subprocess.STDOUT)
    seconds = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"TELEMAC failed (exit {proc.returncode}); see {log_file}")
    return seconds


def parse_mass_balance(log_file):
    """Extract the water-volume balance that TELEMAC prints at the end of the run."""
    text = Path(log_file).read_text(errors="ignore")

    def last_float(pattern):
        hits = re.findall(pattern + r"\s*:?\s*([-+0-9.EeDd]+)", text)
        return float(hits[-1].replace("D", "E")) if hits else None

    return {
        "initial_volume_m3": last_float(r"INITIAL VOLUME"),
        "final_volume_m3": last_float(r"FINAL VOLUME"),
        "relative_error_cumulated": last_float(r"RELATIVE ERROR CUMULATED ON VOLUME"),
        "correct_end": "CORRECT END OF RUN" in text,
    }


def main():
    cfg = yaml.safe_load(open("config.yaml"))
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ncores", type=int, default=cfg["telemac"]["ncores"])
    ap.add_argument("--friction-scale", type=float, default=1.0)
    args = ap.parse_args()

    cas_file = prepare_case(cfg, args.friction_scale)
    log_file = cas_file.with_suffix(".log")
    seconds = run_case(cas_file, args.ncores, log_file)
    summary = {"cas": str(cas_file), "ncores": args.ncores,
               "runtime_s": round(seconds, 1), **parse_mass_balance(log_file)}
    print(json.dumps(summary, indent=2))
    cas_file.with_name(cas_file.stem + "_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
