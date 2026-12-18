"""Regression test: compare program output with reference counts, also when split into parts."""
import json, os, subprocess, sys

prog, ref = sys.argv[1], sys.argv[2]
attesi = [json.loads(l) for l in open(ref)]
h, lo, hi = attesi[0]["h"], attesi[0]["n"], attesi[-1]["n"]
def corri(parte=None):
    env = dict(os.environ)
    if parte:
        env["RIGHE_PARTE"] = parte
    out = subprocess.run([prog, str(h), str(lo), str(hi), "2"], env=env, capture_output=True, text=True, check=True).stdout
    return [json.loads(l) for l in out.splitlines()]
intero = corri()
for a, b in zip(attesi, intero):
    assert (a["hollow"], a["pairs"]) == (b["hollow"], b["pairs"]), (a, b)
k = 3
parti = [corri(f"{i}/{k}") for i in range(k)]
for j, a in enumerate(attesi):
    assert sum(p[j]["hollow"] for p in parti) == a["hollow"]
    assert sum(p[j]["pairs"] for p in parti) == a["pairs"]
print("OK", prog, ref)
