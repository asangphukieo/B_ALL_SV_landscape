# Figure 4A/4B and Figure 5 tile types recomputed only from the reproduced S5/S6 long tables
import csv, sys, collections
O=sys.argv[1]
def load(f):
    d=collections.defaultdict(dict)
    for r in csv.DictReader(open(f)): d[r["sample"]].setdefault(r["gene"],set()).add(r["sv_type"])
    return d
ont=load(f"{O}/S5_ONT/S5_reproduced_long.csv"); ogm=load(f"{O}/S6_OGM/S6_reproduced_long.csv")
print("Figure 4A  sample  ONT_only/shared/OGM_only  shared genes")
U=set()
for s in ["AR001","AR002","ANR003","ANR004"]:
    a,b=set(ont[s]),set(ogm[s]); sh=a&b; U|=sh
    print(f"  {s:7s} {len(a-b)}/{len(sh)}/{len(b-a)}  {', '.join(sorted(sh))}")
ben=set(ont["BN005"])|set(ont["BN006"])
print(f"Figure 4B  benign_only/overlap/B-ALL_only = {len(ben-U)}/{len(ben&U)}/{len(U-ben)}  overlap: {', '.join(sorted(ben&U))}")
print("Figure 5 tiles (ONT type):")
for g in sorted(U):
    print("  ",g, {s:"/".join(sorted(ont[s][g])) for s in ["AR001","AR002","ANR003","ANR004"] if g in ont[s] and g in ogm[s]}, "†" if g in ben else "")
