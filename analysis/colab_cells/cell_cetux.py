# === CETUXIMAB-EPITOPE CONTROL ===========================================
# Is the selectivity enrichment a property of OUR epitope, or of the whole
# cetuximab-competitive patch? Derives cetuximab's own epitope from 1YY9
# (chain A vs Fab chains C+D) and runs the same statistic.
# NOTE: run the specificity + background cells first (needs PREC, maps, bg, df).

import os, urllib.request
from scipy.stats import fisher_exact
import numpy as np, pandas as pd

REF = "/content/1yy9.pdb"
if not os.path.exists(REF):
    urllib.request.urlretrieve("https://files.rcsb.org/download/1YY9.pdb", REF)

def _mindist(q, r, chunk=500):
    out = np.empty(len(q))
    for i in range(0, len(q), chunk):
        c = q[i:i+chunk]
        out[i:i+chunk] = np.sqrt(((c[:, None, :] - r[None, :, :])**2).sum(-1)).min(1)
    return out

# ---- cetuximab epitope straight from 1YY9 ----
recA = read_atoms(REF, chains={"A"})
fab  = np.array([[a[5], a[6], a[7]] for a in read_atoms(REF, chains={"C", "D"})])
A_rn = np.array([a[1] for a in recA])
A_xy = np.array([[a[5], a[6], a[7]] for a in recA])
d = _mindist(A_xy, fab)
cetux_struct = sorted({int(r) for r, dd in zip(A_rn, d) if dd < IFACE_CUT})
print(f"cetuximab epitope: {len(cetux_struct)} residues of 1YY9 chain A "
      f"(within {IFACE_CUT} A of the Fab)")

# ---- map 1YY9 chain A numbering -> precursor, by sequence (don't assume) ----
rn_list, rseq = chain_seq(recA, "A")
ridx, rident = map_to_precursor(rseq)
print(f"  1YY9 chain A -> P00533: {len(ridx)}/{len(rseq)} aligned, {rident} identical")
if len(ridx) < 0.8 * len(rseq) or rident < 0.9 * max(1, len(ridx)):
    raise RuntimeError(f"1YY9 chain A did not align to P00533 "
                       f"({len(ridx)}/{len(rseq)} mapped, {rident} identical) - "
                       f"cannot place the cetuximab epitope in mature numbering")
struct2mature = {rn_list[k]: ridx[k] + 1 - SIGNAL for k in ridx}
cetux_mature = sorted({struct2mature[r] for r in cetux_struct if r in struct2mature})
if not cetux_mature:
    raise RuntimeError("no cetuximab-epitope residues could be mapped to mature numbering")
print(f"  -> mature numbering {min(cetux_mature)}-{max(cetux_mature)} "
      f"({len(cetux_mature)} residues)")

# ---- restrict everything to the domain III window we characterised ----
bgi = bg.set_index("mature")
mine   = set(df.mature) & set(bgi.index)
cetux  = set(cetux_mature) & set(bgi.index)
surface = set(bgi.index[bgi.surface])

ctrl = surface - mine - cetux          # touched by neither
def stat(keys, label):
    k = sorted(set(keys) & surface)
    if not k:
        print(f"  {label:30s}   n/a"); return 0, 0
    u = int(bgi.loc[k, "unique"].sum())
    print(f"  {label:30s} {u:3d}/{len(k):3d}  ({u/len(k):5.1%})")
    return u, len(k)

print(f"\nepitope overlap: {len(mine & cetux)} residues shared "
      f"| mine only {len(mine - cetux)} | cetuximab only {len(cetux - mine)}")
if mine | cetux:
    print(f"  Jaccard = {len(mine & cetux) / len(mine | cetux):.2f}")

print("\nEGFR-unique rate among SURFACE residues:")
a_u, a_n = stat(mine,  "our designs' contacts")
c_u, c_n = stat(cetux, "cetuximab epitope")
k_u, k_n = stat(ctrl,  "control (neither)")

for lbl, (u, n) in [("our contacts", (a_u, a_n)), ("cetuximab", (c_u, c_n))]:
    if n and k_n:
        odds, p = fisher_exact([[u, n - u], [k_u, k_n - k_u]])
        verdict = "enriched" if (p < 0.05 and odds > 1) else \
                  ("depleted" if (p < 0.05 and odds < 1) else "not significant")
        print(f"\n{lbl} vs control: OR {odds:.2f}, p = {p:.3g}  -> {verdict}")

out = pd.DataFrame({"mature": sorted(mine | cetux)})
out["in_our_epitope"] = out.mature.isin(mine)
out["in_cetuximab_epitope"] = out.mature.isin(cetux)
out["egfr"] = [PREC[m + SIGNAL - 1] for m in out.mature]
out["unique"] = [bool(bgi.loc[m, "unique"]) if m in bgi.index else None for m in out.mature]
out.to_csv(f"{OUTDIR}/cetuximab_epitope_compare.csv", index=False)
print(f"\nsaved -> {OUTDIR}/cetuximab_epitope_compare.csv")
