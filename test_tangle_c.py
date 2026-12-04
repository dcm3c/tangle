#!/usr/bin/env python3
"""Check the C interface (tangle_c.h) against the command-line tool.

For every plain .poly given (or every .poly in this directory and ex/), and for
several switch strings, mesh it twice: once with the tangle executable, once
through tangle_triangulate() by way of tangle_c_test. The two must agree
exactly: same exit code, and on success the same points, markers, triangles,
attributes, neighbours, segments and edges, number for number.

    python test_tangle_c.py [--tangle ./tangle] [--driver ./tangle_c_test] [files...]

Files that use tangle's .poly extensions (size limits, arcs, periodic pairs)
are skipped: the C interface does not carry them.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys
import tempfile

# The C interface numbers from 0, so the command line is always run with -z.
SWITCH_SETS = ["pq30", "pq30enA", "pq30aAen", "pq20a", "pjY", "pe"]


def numbers(path):
    """Non-comment lines of a Triangle-format file, as lists of tokens."""
    rows = []
    with open(path) as f:
        for line in f:
            t = line.split('#')[0].split()
            if t:
                rows.append(t)
    return rows


def read_cli(base, sw):
    out = {}
    node = numbers(base + ".1.node")
    n, nattr = int(node[0][0]), int(node[0][2])
    pts = []
    for r in node[1:n + 1]:
        attrs = [float(x) for x in r[3:-1]]
        attrs += [0.0] * (nattr - len(attrs))      # added vertices carry none
        pts.append((float(r[1]), float(r[2]), tuple(attrs), int(r[-1])))
    out["points"] = pts
    ele = numbers(base + ".1.ele")
    n, has = int(ele[0][0]), int(ele[0][2])
    out["triangles"] = [(int(r[1]), int(r[2]), int(r[3])) + ((float(r[4]),) if has else ())
                        for r in ele[1:n + 1]]
    out["neighbors"] = []
    if 'n' in sw:
        nb = numbers(base + ".1.neigh")
        out["neighbors"] = [tuple(int(x) for x in r[1:4]) for r in nb[1:int(nb[0][0]) + 1]]
    poly = numbers(base + ".1.poly")
    ns = int(poly[1][0])
    out["segments"] = [tuple(int(x) for x in r[1:4]) for r in poly[2:2 + ns]]
    out["edges"] = []
    if 'e' in sw:
        ed = numbers(base + ".1.edge")
        out["edges"] = [tuple(int(x) for x in r[1:4]) for r in ed[1:int(ed[0][0]) + 1]]
    return out


def read_dump(text):
    out, key, nattr = {}, None, 0
    for line in text.splitlines():
        t = line.split()
        if not t:
            continue
        if t[0] in ("points", "triangles", "neighbors", "segments", "edges"):
            key = t[0]
            out[key] = []
            if key == "points":
                nattr = int(t[2])
            continue
        if key == "points":
            out[key].append((float(t[0]), float(t[1]),
                             tuple(float(x) for x in t[2:2 + nattr]), int(t[-1])))
        elif key == "triangles":
            out[key].append(tuple(int(x) for x in t[:3]) + tuple(float(x) for x in t[3:]))
        else:
            out[key].append(tuple(int(x) for x in t))
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    exe = ".exe" if os.name == "nt" else ""
    ap = argparse.ArgumentParser()
    ap.add_argument("--tangle", default=os.path.join(here, "tangle" + exe))
    ap.add_argument("--driver", default=os.path.join(here, "tangle_c_test" + exe))
    ap.add_argument("files", nargs="*")
    a = ap.parse_args()
    files = a.files or sorted(glob.glob(os.path.join(here, "*.poly")) +
                              glob.glob(os.path.join(here, "ex", "*.poly")))
    files = [f for f in files if not os.path.basename(f).split('.')[-2].isdigit()]   # skip x.1.poly

    r = subprocess.run([a.driver, "--selftest"], capture_output=True, text=True)
    print(r.stdout.strip().splitlines()[-1] if r.stdout.strip() else "selftest gave no output")
    fails = 1 if r.returncode else 0
    same = refused = skipped = 0
    work = tempfile.mkdtemp(prefix="tangle_c_")
    try:
        for f in files:
            name = os.path.basename(f)
            local = os.path.join(work, "m.poly")
            shutil.copyfile(f, local)
            for sw in SWITCH_SETS:
                d = subprocess.run([a.driver, sw, local], capture_output=True, text=True)
                if d.returncode == 77:
                    skipped += 1
                    break                       # extensions: skip the whole file
                for ext in ("node", "ele", "edge", "neigh", "poly"):
                    p = os.path.join(work, "m.1." + ext)
                    if os.path.exists(p):
                        os.remove(p)
                c = subprocess.run([a.tangle, "-" + sw + "zQ", local], capture_output=True, text=True)
                if c.returncode != d.returncode:
                    print(f"FAIL {name} {sw}: exit code {c.returncode} from tangle, {d.returncode} from the C interface")
                    fails += 1
                    continue
                if c.returncode != 0:
                    refused += 1
                    continue
                cli, api = read_cli(os.path.join(work, "m"), sw), read_dump(d.stdout)
                diff = [k for k in ("points", "triangles", "neighbors", "segments", "edges")
                        if cli[k] != api.get(k)]
                if diff:
                    print(f"FAIL {name} {sw}: differs in {', '.join(diff)}")
                    fails += 1
                else:
                    same += 1
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print(f"{same} runs identical to the command line, {refused} refused identically by both, "
          f"{skipped} files skipped (tangle .poly extensions), {fails} failure(s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
