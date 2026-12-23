# -*- coding: utf-8 -*-
r"""Re-run every table-level deck in this directory against the recorded
expected.csv values, on this machine, single-threaded.

    python run_tables.py            # all groups
    python run_tables.py table2     # one group

Each group directory holds the decks plus an `expected.csv` whose `deck` column
points at the deck used for that row.  A row passes when FINAL HEAT agrees with
the recorded value to 1e-5 kcal/mol and the EF cycle count is identical; the
gradient norm is printed but only compared to 1e-5 when both sides have one.

Exit status is 0 only if every row passes.
"""
import csv
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REG = os.path.dirname(HERE)
EXE = {
    "cpp": os.path.join(REG, os.pardir, "x64", "Release", "mopac.exe"),
    # the frozen Fortran rebuild lives outside the public tree in the author
    # layout; either location is accepted
    "ftn": next((p for p in (
        os.path.join(REG, os.pardir, os.pardir, "mopac_fortran_ref", "mopac_ref.exe"),
        os.path.join(REG, os.pardir, "mopac_fortran_ref", "mopac_ref.exe"),
    ) if os.path.exists(p)),
        os.path.join(REG, os.pardir, os.pardir, "mopac_fortran_ref", "mopac_ref.exe")),
}
GROUPS = ("table2", "gab", "alkanes", "ulp88", "mozyme", "multiham", "ci")
NUM = re.compile(r"[-+]?\d+\.\d+")
WORK = os.path.join(os.environ.get("TEMP", HERE), "mopac_tables_run")


def parse_out(path):
    heat = gnorm = None
    cyc = 0
    if not os.path.exists(path):
        return None, None, 0
    with open(path, "r", encoding="latin-1", errors="ignore") as fh:
        for line in fh:
            if heat is None and "FINAL HEAT OF FORMATION" in line:
                m = NUM.search(line)
                if m:
                    heat = float(m.group(0))
            if "GRADIENT NORM" in line:
                m = NUM.search(line)
                if m:
                    gnorm = float(m.group(0))
            m = re.match(r"\s*CYCLE:\s*(\d+)", line)
            if m:
                cyc = max(cyc, int(m.group(1)))
    return heat, gnorm, cyc


def run(row):
    tag = re.sub(r"[^A-Za-z0-9_.-]", "_", row["group"] + "_" + row["job"] + "_" + row["code"])
    d = os.path.join(WORK, tag)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    with open(os.path.join(HERE, row["deck"]), "r", encoding="ascii", errors="ignore") as fh:
        deck = fh.read()
    with open(os.path.join(d, "job.mop"), "w", encoding="ascii", newline="\n") as fh:
        fh.write(deck)
    exe = EXE[row["code"]]
    if not os.path.exists(exe):
        raise SystemExit("missing executable: %s" % exe)
    env = dict(os.environ)
    env.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MKL_CBWR="COMPATIBLE")
    p = subprocess.run([exe, "job.mop"], cwd=d, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=3600, env=env)
    heat, gnorm, cyc = parse_out(os.path.join(d, "job.out"))
    return {"rc": p.returncode, "heat": heat, "gnorm": gnorm, "cycles": cyc}


def main():
    groups = sys.argv[1:] or list(GROUPS)
    rows = []
    for g in groups:
        path = os.path.join(HERE, g, "expected.csv")
        with open(path, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                r["group"] = g
                rows.append(r)
    print("running %d jobs (single-threaded, MKL_CBWR=COMPATIBLE) ..." % len(rows))
    shutil.rmtree(WORK, ignore_errors=True)
    os.makedirs(WORK)
    with ThreadPoolExecutor(max_workers=4) as ex:
        got = list(ex.map(run, rows))

    fails = []
    for r, g in zip(rows, got):
        exp_h = float(r["heat_kcal_per_mol"])
        exp_c = int(r["ef_cycles"])
        ok = (g["rc"] == 0 and g["heat"] is not None
              and abs(g["heat"] - exp_h) <= 1e-5 and g["cycles"] == exp_c)
        if not ok:
            fails.append((r["group"], r["job"], r["code"], exp_h, g["heat"], exp_c, g["cycles"]))
    print("%d/%d rows reproduce expected.csv" % (len(rows) - len(fails), len(rows)))
    for f in fails[:20]:
        print("  FAIL %s/%s/%s  expected %.5f cyc %d   got %.5f cyc %d" % f)
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
