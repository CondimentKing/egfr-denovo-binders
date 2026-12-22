from Bio.SeqUtils.ProtParam import ProteinAnalysis
from itertools import combinations
from collections import Counter
import seqs, json

S, BB = seqs.SEQS, seqs.BACKBONE

# ---------- 1. biophysical panel ----------
rows=[]
for name, s in S.items():
    p = ProteinAnalysis(s)
    mw = p.molecular_weight()
    pI = p.isoelectric_point()
    gravy = p.gravy()
    # molar extinction coefficient, reduced (Pace et al.): 5500*W + 1490*Y + 125*C
    eps = 5500*s.count("W") + 1490*s.count("Y") + 125*s.count("C")
    a280 = eps/mw if mw else 0
    rows.append(dict(name=name, bb=BB[name], n=len(s), mw=mw/1000, pI=pI,
                     gravy=gravy, eps=eps, a280=a280,
                     W=s.count("W"), Y=s.count("Y"), C=s.count("C"),
                     neg=s.count("D")+s.count("E"), pos=s.count("K")+s.count("R")))

print("="*104)
print("BIOPHYSICAL PROPERTIES OF THE TWENTY DESIGNS")
print("="*104)
print(f"{'design':<17}{'len':>4}{'MW/kDa':>9}{'pI':>7}{'GRAVY':>8}{'e280':>8}{'A280(1g/L)':>12}{'D+E':>6}{'K+R':>6}{'net':>6}")
for r in sorted(rows, key=lambda x:(x['bb'], x['name'])):
    net = r['pos']-r['neg']
    print(f"{r['name']:<17}{r['n']:>4}{r['mw']:>9.2f}{r['pI']:>7.2f}{r['gravy']:>8.2f}"
          f"{r['eps']:>8}{r['a280']:>12.3f}{r['neg']:>6}{r['pos']:>6}{net:>+6}")

mws=[r['mw'] for r in rows]; pIs=[r['pI'] for r in rows]; gr=[r['gravy'] for r in rows]
print("-"*104)
print(f"{'range':<17}{min(r['n'] for r in rows)}-{max(r['n'] for r in rows):<2}"
      f"{min(mws):>8.2f}-{max(mws):.2f}  {min(pIs):>5.2f}-{max(pIs):.2f}   {min(gr):>5.2f}-{max(gr):.2f}")
print(f"\nCysteines across all 20 designs: {sum(r['C'] for r in rows)}")
print(f"Designs with zero Trp (no A280 handle): {sum(1 for r in rows if r['W']==0)}")

# ---------- 2. pairwise identity: are 8 backbones really independent? ----------
def ident(a,b):
    n=min(len(a),len(b))
    return 100*sum(1 for i in range(n) if a[i]==b[i])/max(len(a),len(b))

within=[]; between=[]
for (n1,s1),(n2,s2) in combinations(S.items(),2):
    v=ident(s1,s2)
    (within if BB[n1]==BB[n2] else between).append((v,n1,n2))

print("\n"+"="*104)
print("PAIRWISE SEQUENCE IDENTITY  (ungapped, position-by-position)")
print("="*104)
w=[v for v,_,_ in within]; b=[v for v,_,_ in between]
print(f"Within a backbone family  n={len(w):>3}   mean {sum(w)/len(w):5.1f}%   range {min(w):5.1f}-{max(w):5.1f}%")
print(f"Between backbone families n={len(b):>3}   mean {sum(b)/len(b):5.1f}%   range {min(b):5.1f}-{max(b):5.1f}%")
print(f"\nHighest between-family pair (the independence check):")
for v,n1,n2 in sorted(between, reverse=True)[:3]:
    print(f"   {n1:<17} vs {n2:<17} {v:5.1f}%")
print(f"\nLowest within-family pair:")
for v,n1,n2 in sorted(within)[:3]:
    print(f"   {n1:<17} vs {n2:<17} {v:5.1f}%")

# ---------- 3. composition vs natural proteins ----------
# UniProtKB/Swiss-Prot average composition (%), 2024 release
NAT = dict(A=8.25,R=5.53,N=4.06,D=5.45,C=1.38,Q=3.93,E=6.75,G=7.07,H=2.27,I=5.96,
           L=9.66,K=5.84,M=2.42,F=3.86,P=4.70,S=6.56,T=5.34,W=1.08,Y=2.92,V=6.87)
allseq="".join(S.values()); tot=len(allseq); c=Counter(allseq)
print("\n"+"="*104)
print("AMINO ACID COMPOSITION vs NATURAL PROTEINS (Swiss-Prot average)")
print("="*104)
print(f"{'aa':<4}{'designs %':>11}{'natural %':>11}{'ratio':>8}   ")
dev=[]
for aa in sorted(NAT, key=lambda x:-(100*c[x]/tot)/NAT[x] if NAT[x] else 0):
    d=100*c[aa]/tot; r=d/NAT[aa]
    dev.append((r,aa,d,NAT[aa]))
for r,aa,d,n in dev:
    bar = "#"*int(min(r,4)*6)
    print(f"{aa:<4}{d:>11.2f}{n:>11.2f}{r:>8.2f}   {bar}")
print(f"\nTotal residues analysed: {tot}")
