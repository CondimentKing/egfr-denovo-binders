import numpy as np

# ---------- PDB parsing ----------
def read_atoms(path, chains=None, heavy_only=True):
    """Return list of (chain, resnum, icode, resname, atomname, x, y, z)."""
    out = []
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            ch = line[21]
            if chains is not None and ch not in chains:
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            name = line[12:16].strip()
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = name[0] if name and not name[0].isdigit() else (name[1] if len(name) > 1 else "")
            if heavy_only and el.upper() == "H":
                continue
            try:
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                rn = int(line[22:26])
            except ValueError:
                continue
            out.append((ch, rn, line[26], line[17:20].strip(), name, x, y, z))
    return out

def ca_map(atoms, chain):
    """resnum -> xyz for CA atoms of one chain (ignores insertion codes)."""
    m = {}
    for ch, rn, ic, rname, an, x, y, z in atoms:
        if ch == chain and an == "CA" and ic == " ":
            m[rn] = (x, y, z)
    return m

# ---------- superposition ----------
def kabsch(P, Q):
    """R,t minimizing ||(R@P.T).T + t - Q||. P,Q are (N,3)."""
    Pc = P.mean(0); Qc = Q.mean(0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, Qc - R @ Pc

def apply_rt(X, R, t):
    return (R @ X.T).T + t

def rmsd(A, B):
    return float(np.sqrt(((A - B) ** 2).sum(1).mean()))

# ---------- clash counting ----------
def min_dists(query, ref, chunk=20000):
    """For each query atom, min distance to any ref atom. Chunked over query."""
    if len(ref) == 0 or len(query) == 0:
        return np.full(len(query), np.inf)
    out = np.empty(len(query))
    for i in range(0, len(query), chunk):
        q = query[i:i + chunk]
        d = np.sqrt(((q[:, None, :] - ref[None, :, :]) ** 2).sum(-1))
        out[i:i + chunk] = d.min(1)
    return out
