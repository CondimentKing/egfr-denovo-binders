# === WHICH GLYCAN SITE BLOCKS WHICH DESIGN ===============================
# Groups the resolved sugars into glycan trees, anchors each tree to its Asn,
# then attributes every clashing binder atom to a specific site.
# NOTE: run the glycosylation cell first (needs gly, asn_nd2, ref2mature,
#       mature2ref, recA_ca, read_atoms, chain_seq, map_to_precursor, kabsch,
#       apply_rt, ACCEPTED, OUTDIR, SIGNAL, CLASH, MAX_FIT).

import os, glob
from collections import Counter
import numpy as np, pandas as pd

# ---- group glycan residues into connected trees ----
gres = {}
for ch, rn, rname, an, x, y, z in gly:
    gres.setdefault((ch, rn), {"name": rname, "xyz": []})["xyz"].append([x, y, z])
keys = list(gres)
for k in keys:
    gres[k]["xyz"] = np.array(gres[k]["xyz"])

parent = {k: k for k in keys}
def find(a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]; a = parent[a]
    return a
def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb: parent[ra] = rb

for i in range(len(keys)):
    for j in range(i + 1, len(keys)):
        A, B = gres[keys[i]]["xyz"], gres[keys[j]]["xyz"]
        if np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min() < 2.0:
            union(keys[i], keys[j])

# ---- anchor each tree to its Asn ----
tree_site = {}
for ch, rn, rname, an, x, y, z in gly:
    if an != "C1": continue
    p = np.array([x, y, z])
    for arn, nd2 in asn_nd2:
        if np.linalg.norm(p - nd2) < 2.0:
            tree_site[find((ch, rn))] = int(ref2mature.get(arn, arn))

trees = {}
for k in keys:
    trees.setdefault(find(k), []).append(k)
print("glycan trees found:")
for root, members in sorted(trees.items(), key=lambda x: str(tree_site.get(x[0], "?"))):
    site = tree_site.get(root)
    names = "-".join(gres[m]["name"] for m in sorted(members, key=lambda t: t[1]))
    print(f"  site {site if site is not None else 'unanchored':>12}  "
          f"{len(members)} sugar(s): {names}  (chain {members[0][0]})")

# flat atom table with a site label per atom
atom_xyz, atom_site = [], []
for k in keys:
    s = tree_site.get(find(k))
    for p in gres[k]["xyz"]:
        atom_xyz.append(p); atom_site.append(s)
atom_xyz = np.array(atom_xyz); atom_site = np.array([-1 if s is None else s for s in atom_site])

# ---- per design, attribute clashes to sites ----
rows = []
for pdb in sorted(glob.glob(f"{ACCEPTED}/*.pdb")):
    at = read_atoms(pdb, chains={"A", "B"})
    d_nums, d_seq = chain_seq(at, "A")
    idx, _ = map_to_precursor(d_seq)
    d_ca = {a[1]: np.array(a[5:8]) for a in at if a[0] == "A" and a[4] == "CA"}
    pairs = [(d_nums[k], mature2ref.get(idx[k] + 1 - SIGNAL)) for k in idx]
    pairs = [(a, b) for a, b in pairs if b in recA_ca and a in d_ca]
    if len(pairs) < 30: continue
    P = np.array([d_ca[a] for a, b in pairs]); Q = np.array([recA_ca[b] for a, b in pairs])
    R, t = kabsch(P, Q)
    fit = float(np.sqrt(((apply_rt(P, R, t) - Q) ** 2).sum(1).mean()))
    if fit > MAX_FIT: continue
    binder = apply_rt(np.array([a[5:8] for a in at if a[0] == "B"]), R, t)

    D = np.sqrt(((binder[:, None, :] - atom_xyz[None, :, :]) ** 2).sum(-1))
    nearest = D.argmin(1); dmin = D.min(1)
    hit = Counter(int(atom_site[nearest[i]]) for i in np.where(dmin < CLASH)[0])
    rows.append(dict(
        design=os.path.basename(pdb).replace("_model1.pdb", "").replace("_model2.pdb", ""),
        total=int((dmin < CLASH).sum()),
        by_site=", ".join(f"N{s}:{n}" for s, n in sorted(hit.items(), key=lambda x: -x[1])) or "-"))

t = pd.DataFrame(rows).sort_values("total", ascending=False)
pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 60)
print("\n--- clashing atoms attributed to glycan site ---")
print(t.to_string(index=False))
t.to_csv(f"{OUTDIR}/glycan_sites_by_design.csv", index=False)

allhits = Counter()
for r in rows:
    if r["by_site"] == "-": continue
    for part in r["by_site"].split(", "):
        s, n = part.split(":"); allhits[s] += int(n)
print(f"\ntotal clashing atoms per site: "
      f"{', '.join(f'{s}={n}' for s, n in allhits.most_common()) or 'none'}")
blocked = [r['design'] for r in rows if r['total'] > 0]
print(f"designs affected: {len(blocked)}/{len(rows)}")
if allhits:
    top, n = allhits.most_common()[0]
    frac = n / sum(allhits.values())
    print(f"dominant site: {top} ({frac:.0%} of all clashing atoms)")
    print("  -> single-site problem, may be designable around" if frac > 0.7
          else "  -> spread across sites, the whole face is glycan-shadowed")
print(f"saved -> {OUTDIR}/glycan_sites_by_design.csv")
