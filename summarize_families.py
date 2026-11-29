"""
Table 1 and the observations below it, read from the files written by scan.py.
"""
import csv
from collections import Counter

for family in ["centre_P2", "centre_P1", "centre_P3", "centre_P4", "sym"]:
    with open(f"data/{family}.csv") as file:
        trees = list(csv.DictReader(file))
    not_lc = [T for T in trees if T["lc_fail"]]

    print(f"{family}: {len(trees)} trees, {len(not_lc)} not log-concave, "
          f"{sum(T['unimodal'] != 'True' for T in trees)} not unimodal, "
          f"max depth {max(float(T['depth']) for T in trees):.4f}")

    if family == "sym":
        T = max(trees, key=lambda T: int(T["breaks"]))
        print(f"   most breaks: Sym({T['params'].replace(' ', ',')}) with "
              f"{T['breaks']} breaks, n = {T['n']}, alpha = {T['alpha']}")
    else:
        positions = Counter((len(T["params"].split()) - 1,          # d
                             int(T["alpha"]) - int(k))               # j = alpha - k
                            for T in not_lc for k in T["lc_fail"].split())
        print("   breaks (d, j):", dict(sorted(positions.items())))