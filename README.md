# Homometric regular polyominoes with different numbers of holes

Exhaustive search, distributed over GitHub Actions, for pairs of regular polyominoes (edge-connected, no 2×2 window with exactly two diagonally opposite cells) that have the same discrete covariogram, where one member has no holes and the other has H holes.

`righe_parte.cpp` enumerates every regular polyomino with H holes and area N by rows, using the bound w + r + S ≤ N + 1 − 3H, and reconstructs all homometric partners from the multiset of distances. With `RIGHE_PARTE=i/k` it processes only part i of k of the leaves, and the k parts add up to the full counts. `somma.py` adds the downloaded parts and checks that none is missing.

Output, one JSON line per area: `hollow` is the number of fixed polyominoes with H holes, and `pairs` is the number of hole-free regular connected partners found, counted over orientations.

```sh
gh workflow run enumera -f fori=3 -f area=28 -f parti=40
gh run download RUN_ID -D parts28
python3 -B somma.py parts28 40
```

Partial sums were checked locally against complete runs (H=1 N=12, H=2 N=20, H=3 N=23, with 3 and 7 parts).

`righe_sim.cpp` gives the same counts about four times faster. It runs the partner reconstruction only for one representative of each orbit under the eight symmetries of the square, and weights it by the orbit size. It also reports `pairs_free` and `orbite`, and it checks that the orbit sizes add up to `hollow`. Choose the program with `-f programma=righe_sim.cpp` (default) or `righe_parte.cpp`.
