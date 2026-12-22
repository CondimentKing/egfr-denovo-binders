# === FULL-RECEPTOR CLASH CHECK =============================================
# Designs were built against domain III alone. Real EGFR packs domain III
# against domains I, II and IV. This superposes each design's domain III onto
# intact 1YY9 chain A and asks whether the binder occupies occupied space.
# Also measures overlap with the cetuximab Fab (1YY9 chains C+D).

import os, glob, urllib.request
import numpy as np, pandas as pd

ACCEPTED = "/content/drive/MyDrive/EGFR_binders/designs_hardtarget/Accepted"
OUTDIR   = "/content/drive/MyDrive/EGFR_binders/clash_check"
CLASH_CUT, CONTACT_CUT = 3.0, 4.5
MIN_ALIGN = 30          # min shared CA residues needed to trust the superposition
os.makedirs(OUTDIR, exist_ok=True)

# EGFR extracellular domains, mature numbering (approximate literature bounds)
DOMAINS = [("I", 1, 165), ("II", 166, 310), ("III", 311, 480), ("IV", 481, 620)]
def domain_of(rn):
    for nm, lo, hi in DOMAINS:
        if lo <= rn <= hi:
            return nm
    return "?"

# ---------- fetch intact receptor ----------
REF = "/content/1yy9.pdb"
if not os.path.exists(REF):
    urllib.request.urlretrieve("https://files.rcsb.org/download/1YY9.pdb", REF)
    print("downloaded 1YY9.pdb")

def read_atoms(path, chains=None):
    out = []
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            ch = line[21]
            if chains is not None and ch not in chains:
                continue
            if line[16] not in (" ", "A"):
                continue
            name = line[12:16].strip()
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = name[0] if name and not name[0].isdigit() else name[1:2]
            if el.upper() == "H":
                continue
            try:
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                rn = int(line[22:26])
            except ValueError:
                continue
            out.append((ch, rn, line[26], name, x, y, z))
    return out

def ca_map(atoms, chain):
    return {rn: (x, y, z) for ch, rn, ic, an, x, y, z in atoms
            if ch == chain and an == "CA" and ic == " "}

def kabsch(P, Q):
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - Pc).T @ (Q - Qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc

def apply_rt(X, R, t):
    return (R @ X.T).T + t

def min_dists(query, ref, chunk=4000):
    if len(ref) == 0 or len(query) == 0:
        return np.full(len(query), np.inf)
    out = np.empty(len(query))
    for i in range(0, len(query), chunk):
        q = query[i:i + chunk]
        out[i:i + chunk] = np.sqrt(((q[:, None, :] - ref[None, :, :]) ** 2).sum(-1)).min(1)
    return out

# ---------- reference pieces ----------
rec_all = read_atoms(REF, chains={"A"})
rec_ca  = ca_map(rec_all, "A")
fab_xyz = np.array([[a[4], a[5], a[6]] for a in read_atoms(REF, chains={"C", "D"})])
print(f"1YY9 chain A: {len(rec_ca)} residues {min(rec_ca)}-{max(rec_ca)} | Fab atoms: {len(fab_xyz)}")

rows = []
for pdb in sorted(glob.glob(f"{ACCEPTED}/*.pdb")):
    name = os.path.basename(pdb).replace("_model1.pdb", "").replace("_model2.pdb", "")
    des = read_atoms(pdb, chains={"A", "B"})
    des_ca = ca_map([a for a in des if a[0] == "A"], "A")
    common = sorted(set(rec_ca) & set(des_ca))
    frac = len(common) / max(1, len(des_ca))
    if len(common) < MIN_ALIGN:
        print(f"SKIP {name}: {len(common)} shared CA residues (<{MIN_ALIGN}) - too few to superpose")
        continue
    if frac < 0.5:
        print(f"SKIP {name}: only {len(common)}/{len(des_ca)} of the design's target "
              f"residues match 1YY9 numbering - likely precursor/mature offset")
        continue

    P = np.array([des_ca[r] for r in common])
    Q = np.array([rec_ca[r] for r in common])
    R, t = kabsch(P, Q)
    fit = float(np.sqrt(((apply_rt(P, R, t) - Q) ** 2).sum(1).mean()))

    binder = np.array([[a[4], a[5], a[6]] for a in des if a[0] == "B"])
    binder = apply_rt(binder, R, t)

    dom3 = set(common)
    rest = [a for a in rec_all if a[1] not in dom3]
    rest_xyz = np.array([[a[4], a[5], a[6]] for a in rest])

    d = min_dists(binder, rest_xyz)
    clashes = int((d < CLASH_CUT).sum())
    contacts = int((d < CONTACT_CUT).sum())

    per_dom = {}
    for i in np.where(d < CONTACT_CUT)[0]:
        j = int(np.sqrt(((rest_xyz - binder[i]) ** 2).sum(1)).argmin())
        per_dom[domain_of(rest[j][1])] = per_dom.get(domain_of(rest[j][1]), 0) + 1

    dfab = min_dists(binder, fab_xyz)
    fab_n = int((dfab < CONTACT_CUT).sum()) if len(fab_xyz) else -1
    fab_d = round(float(dfab.min()), 2) if len(fab_xyz) else float("nan")
    rows.append(dict(design=name, fit_rmsd=round(fit, 3), n_aligned=len(common),
                     binder_atoms=len(binder), clashes=clashes, contacts=contacts,
                     min_dist=round(float(d.min()), 2),
                     where=",".join(f"{k}:{v}" for k, v in sorted(per_dom.items())) or "-",
                     fab_overlap_atoms=fab_n, fab_min_dist=fab_d))

if not rows:
    raise SystemExit("No designs could be analysed - every file was skipped above. "
                     "Check that Accepted/ is populated and that chain A uses mature numbering.")

df = pd.DataFrame(rows).sort_values("clashes")
pd.set_option("display.width", 200)
print()
print(df.to_string(index=False))
df.to_csv(f"{OUTDIR}/full_receptor_clash.csv", index=False)
print(f"\nsaved -> {OUTDIR}/full_receptor_clash.csv")

bad = df[df.clashes > 0]
print(f"\n{len(df) - len(bad)} of {len(df)} designs are clash-free against the intact receptor")
if len(bad):
    print("designs with steric conflict:", ", ".join(bad.design))
if (df.fit_rmsd > 1.0).any():
    print("WARNING: high fit RMSD - check that chain A really came from 1YY9")
