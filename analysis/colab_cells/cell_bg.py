# === BACKGROUND SELECTIVITY RATE =========================================
# Is 72% EGFR-unique special, or just what domain III's surface looks like?
# Compares the contacted residues against all of domain III and against the
# solvent-exposed subset, with a Fisher exact test.
# NOTE: run the specificity cell first - this reuses PREC, seqs, maps, df, SIGNAL.

from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.stats import fisher_exact
import glob, os, warnings
import numpy as np, pandas as pd

SASA_CUT = 20.0        # A^2 of side-chain+backbone exposure to count as "surface"

ref_pdb = sorted(glob.glob(f"{ACCEPTED}/*.pdb"))[0]
print(f"surface reference: {os.path.basename(ref_pdb)} (chain A alone, binder removed)")

# ---- per-residue SASA of the FREE target (chain A on its own) ----
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    st = PDBParser(QUIET=True).get_structure("t", ref_pdb)
chainA = st[0]["A"]
for res in list(chainA):                       # strip waters/hetero
    if res.id[0] != " ":
        chainA.detach_child(res.id)
ShrakeRupley().compute(chainA, level="R")
sasa = {res.id[1]: res.sasa for res in chainA}

# ---- structure numbering -> mature, via the cached alignment ----
at = read_atoms(ref_pdb, chains={"A"})
d_nums, d_seq = chain_seq(at, "A")
idx, _ = map_to_precursor(d_seq)
to_mature = {d_nums[k]: idx[k] + 1 - SIGNAL for k in idx}
to_prec   = {d_nums[k]: idx[k] for k in idx}

def is_unique(prec_i):
    ref = PREC[prec_i]
    return all(maps[nm].get(prec_i, "-") != ref for nm in ("HER2", "HER3", "HER4"))

contacted = set(df.mature)
rec = []
for rn, m in to_mature.items():
    rec.append(dict(mature=m, sasa=round(sasa.get(rn, np.nan), 1),
                    surface=sasa.get(rn, 0.0) > SASA_CUT,
                    unique=is_unique(to_prec[rn]),
                    contacted=m in contacted))
bg = pd.DataFrame(rec).sort_values("mature")
bg.to_csv(f"{OUTDIR}/domain3_background.csv", index=False)

def rate(sub, label):
    if len(sub) == 0:
        print(f"  {label:28s}    n/a"); return None
    u = int(sub.unique.sum())
    print(f"  {label:28s} {u:3d}/{len(sub):3d}  ({u/len(sub):5.1%})")
    return u, len(sub)

print(f"\ndomain III positions: {len(bg)} (mature {bg.mature.min()}-{bg.mature.max()})")
print(f"surface (SASA > {SASA_CUT:.0f} A^2): {int(bg.surface.sum())}"
      f" | contacted by >=1 design: {int(bg.contacted.sum())}")

print("\nEGFR-unique rate (differs in ALL of HER2/HER3/HER4):")
rate(bg, "all domain III")
surf = bg[bg.surface]
rate(surf, "domain III surface")
rate(bg[bg.contacted], "your contacts (all)")
con = bg[bg.surface & bg.contacted]
rate(con, "your contacts (surface)")
snc = bg[bg.surface & ~bg.contacted]
rate(snc, "surface, not contacted")

a = int(con.unique.sum()); b = len(con) - a
c = int(snc.unique.sum()); d_ = len(snc) - c
if min(len(con), len(snc)) > 0:
    odds, p = fisher_exact([[a, b], [c, d_]])
    print(f"\nFisher exact, surface contacts ({len(con)}) vs uncontacted surface ({len(snc)}): "
          f"odds ratio {odds:.2f}, p = {p:.3g}")
    if p < 0.05 and odds > 1:
        print("  -> contacts ARE enriched for EGFR-unique residues")
    elif p < 0.05 and odds < 1:
        print("  -> contacts are DEPLETED of EGFR-unique residues")
    else:
        print("  -> no significant difference: the selectivity reflects "
              "domain III's natural divergence, not epitope choice")
print(f"\nsaved -> {OUTDIR}/domain3_background.csv")
