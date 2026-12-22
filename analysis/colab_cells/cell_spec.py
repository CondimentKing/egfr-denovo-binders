# === ErbB-FAMILY SPECIFICITY =============================================
# Are the contacted EGFR residues unique to EGFR, or shared with HER2/3/4?
# Conserved contacts => likely cross-reactivity. Also checks mouse EGFR,
# which matters if you ever run a mouse model.
try:
    from Bio.Align import PairwiseAligner, substitution_matrices
except ImportError:
    import subprocess, sys
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "biopython"], check=True)
    from Bio.Align import PairwiseAligner, substitution_matrices

import os, glob, urllib.request
from collections import Counter
import numpy as np, pandas as pd

ACCEPTED = "/content/drive/MyDrive/EGFR_binders/designs_hardtarget/Accepted"
OUTDIR   = "/content/drive/MyDrive/EGFR_binders/specificity"
IFACE_CUT = 4.5
HOTSPOTS  = [384, 409, 412, 417, 467]          # mature numbering
SIGNAL    = 24                                  # P00533 precursor = mature + 24
os.makedirs(OUTDIR, exist_ok=True)

PARALOGS = [("EGFR_human", "P00533"), ("HER2", "P04626"),
            ("HER3", "P21860"), ("HER4", "Q15303"), ("EGFR_mouse", "Q01279")]

THREE2ONE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
             "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
             "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M"}

def fetch_fasta(acc):
    p = f"/content/{acc}.fasta"
    if not os.path.exists(p):
        urllib.request.urlretrieve(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", p)
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))

seqs = {}
for nm, acc in PARALOGS:
    seqs[nm] = fetch_fasta(acc)
    print(f"{nm:12s} {acc}  {len(seqs[nm])} aa")
PREC = seqs["EGFR_human"]

def read_atoms(path, chains=None):
    out = []
    for line in open(path):
        if not line.startswith("ATOM"): continue
        ch = line[21]
        if chains is not None and ch not in chains: continue
        if line[16] not in (" ", "A"): continue
        an = line[12:16].strip()
        el = line[76:78].strip() if len(line) >= 78 else ""
        if not el: el = an[0] if an and not an[0].isdigit() else an[1:2]
        if el.upper() == "H": continue
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            rn = int(line[22:26])
        except ValueError: continue
        out.append((ch, rn, line[26], line[17:20].strip(), an, x, y, z))
    return out

def chain_seq(atoms, chain):
    nums, seq, seen = [], [], set()
    for ch, rn, ic, rname, an, x, y, z in atoms:
        if ch != chain or an != "CA" or ic != " " or rn in seen: continue
        seen.add(rn); nums.append(rn); seq.append(THREE2ONE.get(rname, "X"))
    return nums, "".join(seq)

# ---- aligners ----
al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -11, -1, "global"

loc = PairwiseAligner()
loc.substitution_matrix = substitution_matrices.load("BLOSUM62")
loc.open_gap_score, loc.extend_gap_score, loc.mode = -11, -1, "local"

_map_cache = {}
def map_to_precursor(d_seq):
    if d_seq in _map_cache:            # all designs share one target chain
        return _map_cache[d_seq]
    """structure-sequence index (0-based) -> P00533 precursor index (0-based).
    Local alignment, so unobserved loops and construct mutations are tolerated."""
    aln = loc.align(d_seq, PREC)[0]
    ab, bb = aln.aligned
    idx = {}
    for (a0, a1), (b0, b1) in zip(ab, bb):
        for k in range(a1 - a0):
            idx[a0 + k] = b0 + k
    ident = sum(1 for a, b in idx.items() if d_seq[a] == PREC[b])
    _map_cache[d_seq] = (idx, ident)
    return idx, ident

# ---- interface residues straight from the complexes, in MATURE numbering ----
freq, n_ok = Counter(), 0
pdbs = sorted(glob.glob(f"{ACCEPTED}/*.pdb"))
print(f"\nanalysing {len(pdbs)} complexes...")
for pnum, pdb in enumerate(pdbs, 1):
    print(f"  [{pnum}/{len(pdbs)}] {os.path.basename(pdb)}", flush=True)
    at = read_atoms(pdb, chains={"A", "B"})
    d_nums, d_seq = chain_seq(at, "A")
    idx, ident = map_to_precursor(d_seq)
    if len(idx) < 0.8 * len(d_seq) or ident < 0.9 * len(idx):
        print(f"SKIP {os.path.basename(pdb)}: poor alignment to P00533 "
              f"({len(idx)}/{len(d_seq)} mapped, {ident}/{len(idx)} identical)")
        continue
    to_mature = {d_nums[k]: idx[k] + 1 - SIGNAL for k in idx}
    if n_ok == 0:
        print(f"  target maps to mature {min(to_mature.values())}-{max(to_mature.values())} "
              f"| {len(idx)}/{len(d_seq)} residues aligned, {ident} identical")

    A = [(a[1], np.array(a[5:8])) for a in at if a[0] == "A"]
    B = np.array([a[5:8] for a in at if a[0] == "B"])
    axyz = np.array([p for _, p in A])
    dmin = np.empty(len(axyz))         # chunked: avoids a big temporary array
    for i in range(0, len(axyz), 500):
        c = axyz[i:i+500]
        dmin[i:i+500] = np.sqrt(((c[:, None, :] - B[None, :, :]) ** 2).sum(-1)).min(1)
    contacted = {to_mature[rn] for (rn, _), dd in zip(A, dmin)
                 if dd < IFACE_CUT and rn in to_mature}
    for m in contacted:              # once per residue per design, not per atom
        freq[m] += 1
    n_ok += 1

iface = sorted(freq)
if not iface:
    raise SystemExit("No interfaces mapped - every design was skipped above.")
print(f"\n{n_ok} complexes analysed | {len(iface)} distinct contacted residues "
      f"(mature numbering {min(iface)}-{max(iface)})")

# ---- align EGFR precursor to each paralog ----
def col_map(a_gapped, b_gapped):
    """ungapped A index (0-based) -> aligned B character"""
    out, ia = {}, 0
    for ca, cb in zip(a_gapped, b_gapped):
        if ca != "-":
            out[ia] = cb; ia += 1
    return out

maps = {}
for nm, _ in PARALOGS[1:]:
    a = al.align(PREC, seqs[nm])[0]
    maps[nm] = col_map(a[0], a[1])
    ident = sum(1 for i, c in maps[nm].items() if c == PREC[i]) / len(PREC)
    print(f"  EGFR vs {nm:12s} full-length identity {ident:5.1%}")

rows = []
for r in iface:
    pi = r + SIGNAL - 1                      # 0-based precursor index
    ref = PREC[pi] if 0 <= pi < len(PREC) else "?"
    rec = dict(mature=r, egfr=ref, n_designs=freq[r],
               hotspot="YES" if r in HOTSPOTS else "")
    same = 0
    for nm, _ in PARALOGS[1:]:
        c = maps[nm].get(pi, "-")
        rec[nm] = c
        if nm != "EGFR_mouse" and c == ref: same += 1
    rec["human_paralogs_same"] = same     # out of HER2/3/4
    rows.append(rec)

df = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print("\n--- contacted residues, EGFR vs family ---")
print(df.to_string(index=False))
df.to_csv(f"{OUTDIR}/erbb_specificity.csv", index=False)
print(f"\nsaved -> {OUTDIR}/erbb_specificity.csv")

uniq = df[df.human_paralogs_same == 0]
print(f"\nEGFR-unique contacts (differ in all of HER2/3/4): {len(uniq)}/{len(df)} "
      f"({len(uniq)/len(df):.0%})")
hs = df[df.hotspot == "YES"]
if len(hs):
    print("\nhotspots:")
    for _, x in hs.iterrows():
        tag = "EGFR-unique" if x.human_paralogs_same == 0 else f"shared with {x.human_paralogs_same}/3"
        print(f"  {x.egfr}{x.mature}: HER2={x.HER2} HER3={x.HER3} HER4={x.HER4} "
              f"mouse={x.EGFR_mouse}  -> {tag}")
mouse_same = (df.EGFR_mouse == df.egfr).sum()
print(f"\nmouse EGFR conservation at contacts: {mouse_same}/{len(df)} "
      f"({mouse_same/len(df):.0%}) - relevant for mouse-model cross-reactivity")
