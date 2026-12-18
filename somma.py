"""Somma le parti scaricate da GitHub Actions e controlla che non manchi nulla.

Uso: python3 -B somma.py CARTELLA_ARTEFATTI K
Ogni sottocartella parte-N-i contiene parte.jsonl con il campo "parte":"i/k".
"""
import json
import pathlib
import sys

radice, k = pathlib.Path(sys.argv[1]), int(sys.argv[2])
viste, hollow, pairs, coppie, aree = set(), 0, 0, [], set()
for f in sorted(radice.glob("*/parte.jsonl")):
    for riga in f.read_text().splitlines():
        d = json.loads(riga)
        i, kk = map(int, d["parte"].split("/"))
        assert kk == k, (f, d["parte"])
        assert i not in viste, f"parte {i} duplicata"
        viste.add(i)
        aree.add((d["n"], d["h"]))
        hollow += d["hollow"]
        pairs += d["pairs"]
    err = f.parent / "coppie.err"
    if err.exists() and err.read_text().strip():
        coppie.append(str(err))
mancanti = sorted(set(range(k)) - viste)
assert len(aree) == 1, aree
(n, h), = aree
print(json.dumps({"n": n, "h": h, "hollow": hollow, "pairs": pairs, "parti": k}))
if mancanti:
    sys.exit(f"Parti mancanti {mancanti}")
if coppie:
    print("Coppie o messaggi in", *coppie, sep="\n  ")
