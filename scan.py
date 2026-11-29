"""
The family search of Section 4 (Table 1).
"""
import csv
import itertools
import os
import sys
from multiprocessing import Pool

from families import C, Sym, I, is_unimodal, breaks


def centre_family(l, bounds):
    for d, a_max in bounds.items():
        for a in itertools.combinations_with_replacement(range(a_max + 1), d):
            yield (l, *a)


def vertices_of_Sym(c):
    n, level = 1, 1
    for c_j in c:
        level *= c_j
        n += level
    return n


def sym_family():
    for length in range(2, 6):
        for c in itertools.product(range(1, 31), repeat=length):
            if vertices_of_Sym(c) <= 1500:
                yield c


# family name -> (parameters, tree builder); bounds as in the caption of Table 1
FAMILIES = {
    "centre_P2": (lambda: centre_family(2, {2: 120, 3: 60, 4: 30, 5: 20, 6: 14, 7: 11}), C),
    "centre_P1": (lambda: centre_family(1, {2: 120, 3: 60, 4: 30, 5: 20}), C),
    "centre_P3": (lambda: centre_family(3, {2: 60, 3: 30, 4: 16, 5: 11}), C),
    "centre_P4": (lambda: centre_family(4, {2: 40, 3: 20, 4: 12}), C),
    "sym":       (sym_family, Sym),
}
COLUMNS = ["params", "n", "alpha", "breaks", "lc_fail", "depth", "unimodal"]


def analyse(job):
    family, params = job
    i = I(FAMILIES[family][1](*params))
    alpha, fails = len(i) - 1, breaks(i)
    return {"params": " ".join(map(str, params)),
            "n": i[1],                                    # i_1 = number of vertices
            "alpha": alpha,
            "breaks": len(fails),
            "lc_fail": " ".join(map(str, fails)),
            "depth": (alpha - min(fails)) / alpha if fails else 0.0,
            "unimodal": is_unimodal(i)}


def scan(family):
    jobs = [(family, p) for p in FAMILIES[family][0]()]
    with Pool() as pool:
        rows = pool.map(analyse, jobs, chunksize=200)
    os.makedirs("data", exist_ok=True)
    with open(f"data/{family}.csv", "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{family}: {len(rows)} trees, "
          f"{sum(r['breaks'] > 0 for r in rows)} not log-concave, "
          f"{sum(not r['unimodal'] for r in rows)} not unimodal")


if __name__ == "__main__":
    for family in sys.argv[1:] or FAMILIES:
        scan(family)