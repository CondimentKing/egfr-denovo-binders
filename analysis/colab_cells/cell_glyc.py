# === GLYCOSYLATION CHECK =================================================
# EGFR is heavily N-glycosylated. Designs were built against a glycan-free
# domain III, so a sugar sitting in the epitope would block binding on a real
# receptor. Checks (a) glycans resolved in 1YY9 and (b) N-X-S/T sequons that
# may be occupied even without crystallographic density.
# NOTE: needs the specificity cell (read_atoms, chain_seq, map_to_precursor,
#       PREC, SIGNAL, ACCEPTED, df, OUTDIR).

import os, glob, urllib.request
import numpy as np, pandas as pd

REF = "/content/1yy9.pdb"
if not os.path.exists(REF):
    urllib.request.urlretrieve("https://files.rcsb.org/download/1YY9.pdb", REF)

GLYCANS = {"NAG","NDG","BMA","MAN","AMA","FUC","FUL","GAL","GLA","GLC","BGC",
           "SIA","A2G","XYS","NGA","RIB","XYP"}
CLASH, NEAR, MAX_FIT = 3.0, 6.0, 2.0

def read_het(path, chains=None, resnames=None):
    out = []
    for line in open(path):
        if not line.startswith("HETATM"): continue
        ch = line[21]
        if chains is not None and ch not in chains: continue
        rname = line[17:20].strip()
        if resnames is not None and rname not in resnames: continue
        an = line[12:16].strip()
        el = line[76:78].strip() if len(line) >= 78 else ""
        if el.upper() == "H": continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            rn = int(line[22:26])
        except ValueError: continue
        out.append((ch, rn, rname, an, x, y, z))
    return out

def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc

def apply_rt(X, R, t): return (R @ X.T).T + t

def mind(q, r, chunk=500):
    if len(r) == 0 or len(q) == 0: return np.full(len(q), np.inf)
    o = np.empty(len(q))
    for i in range(0, len(q), chunk):
        c = q[i:i+chunk]
        o[i:i+chunk] = np.sqrt(((c[:, None, :] - r[None, :, :])**2).sum(-1)).min(1)
    return o

# ---- 1YY9 chain A -> mature numbering ----
recA = read_atoms(REF, chains={"A"})
rn_list, rseq = chain_seq(recA, "A")
ridx, _ = map_to_precursor(rseq)
ref2mature = {rn_list[k]: ridx[k] + 1 - SIGNAL for k in ridx}
mature2ref = {v: k for k, v in ref2mature.items()}
recA_ca = {a[1]: np.array(a[5:8]) for a in recA if a[4] == "CA"}

# ---- glycans resolved in the structure, and their Asn anchors ----
gly = read_het(REF, resnames=GLYCANS)
print(f"glycan residues in 1YY9 (all chains): {len({(a[0],a[1]) for a in gly})}")
asn_nd2 = [(a[1], np.array(a[5:8])) for a in recA
           if a[4] == "ND2" and a[3] == "ASN"]
sites = {}
for ch, rn, rname, an, x, y, z in gly:
    if an != "C1": continue
    p = np.array([x, y, z])
    for arn, nd2 in asn_nd2:
        if np.linalg.norm(p - nd2) < 2.0:          # covalent C1-ND2 link
            key = int(ref2mature.get(arn, arn))
            sites[key] = sites.get(key, 0) + 1
print(f"N-glycosylation sites resolved on chain A (mature numbering): "
      f"{sorted(sites) if sites else 'none'}")

# ---- sequon scan over the domain III window ----
d3_lo, d3_hi = int(df.mature.min()), int(df.mature.max())
epitope = set(df.mature)
sequons = []
for m in range(300, 495):
    i = m + SIGNAL - 1
    if i + 2 >= len(PREC): break
    if PREC[i] == "N" and PREC[i+1] != "P" and PREC[i+2] in "ST":
        sequons.append(m)
print(f"\nN-X-S/T sequons in mature 300-495: {sequons}")
print(f"  sequons inside the contacted epitope: "
      f"{[s for s in sequons if s in epitope] or 'none'}")
print(f"  resolved-glycan sites inside the epitope: "
      f"{[s for s in sites if s in epitope] or 'none'}")

# ---- steric test: binder vs resolved glycans, per design ----
gly_xyz = np.array([[a[4], a[5], a[6]] for a in gly])
rows = []
for pdb in sorted(glob.glob(f"{ACCEPTED}/*.pdb")):
    at = read_atoms(pdb, chains={"A", "B"})
    d_nums, d_seq = chain_seq(at, "A")
    idx, _ = map_to_precursor(d_seq)
    d_ca = {a[1]: np.array(a[5:8]) for a in at if a[0] == "A" and a[4] == "CA"}
    pairs = [(d_nums[k], mature2ref.get(idx[k] + 1 - SIGNAL)) for k in idx]
    pairs = [(a, b) for a, b in pairs if b in recA_ca and a in d_ca]
    if len(pairs) < 30:
        print(f"SKIP {os.path.basename(pdb)}: only {len(pairs)} CA pairs"); continue
    P = np.array([d_ca[a] for a, b in pairs]); Q = np.array([recA_ca[b] for a, b in pairs])
    R, t = kabsch(P, Q)
    fit = float(np.sqrt(((apply_rt(P, R, t) - Q)**2).sum(1).mean()))
    if fit > MAX_FIT:
        print(f"SKIP {os.path.basename(pdb)}: fit RMSD {fit:.2f} A - frame unreliable")
        continue
    binder = apply_rt(np.array([a[5:8] for a in at if a[0] == "B"]), R, t)
    dg = mind(binder, gly_xyz)
    rows.append(dict(design=os.path.basename(pdb).replace("_model1.pdb","").replace("_model2.pdb",""),
                     fit_rmsd=round(fit, 3),
                     glycan_clashes=int((dg < CLASH).sum()),
                     within_6A=int((dg < NEAR).sum()),
                     min_dist=round(float(dg.min()), 2)))

if rows:
    g = pd.DataFrame(rows).sort_values("glycan_clashes", ascending=False)
    pd.set_option("display.width", 200)
    print("\n--- binder vs resolved glycans ---")
    print(g.to_string(index=False))
    g.to_csv(f"{OUTDIR}/glycan_check.csv", index=False)
    clean = int((g.glycan_clashes == 0).sum())
    print(f"\n{clean}/{len(g)} designs free of glycan clashes")
    print(f"saved -> {OUTDIR}/glycan_check.csv")
