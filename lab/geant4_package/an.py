import csv,math,collections,sys
S=sys.argv[1]; T=collections.defaultdict(list); cpu=collections.defaultdict(float)
for r in csv.DictReader(open(S+"/runs.csv")):
    k=(r.pop("mv"),float(r.pop("depth_mm")),r.pop("tag")); r.pop("seed"); cpu[k]+=float(r.pop("cpu_s"))
    T[k].append({a:float(b) for a,b in r.items() if b})
def pool(rs,m):
    v=[r["dose_"+m] for r in rs]; n=len(v); mu=sum(v)/n; se=math.sqrt(sum(r["se_"+m]**2 for r in rs))/n
    chi=sum(((r["dose_"+m]-mu)/r["se_"+m])**2 for r in rs); return mu,se,chi,n-1
q=lambda *x: math.sqrt(sum(a*a for a in x))
W={};B={}
for (mv,d) in sorted({k[:2] for k in T}): 
    W[mv,d]=pool([r for k,v in T.items() if k[:2]==(mv,d) for r in v],"water"); w=W[mv,d]
    print("water",mv,d,f"{w[0]:.6f} rel {w[1]/w[0]:.4f} chi2 {w[2]:.1f}/{w[3]}")
R={}
for k in sorted(T):
    s=pool(T[k],"sic"); w=W[k[:2]]; R[k]=(s[0]/w[0],s[0]/w[0]*q(s[1]/s[0],w[1]/w[0])); B[k]=s
    b=B.get((k[0],k[1],"b")); 
    ex={a:round(sum(r[a]*r["dose_sic"] for r in T[k])/sum(r["dose_sic"] for r in T[k]),2) for a in T[k][0] if a.endswith("slab")}
    pb=f"/bare {s[0]/b[0]:.4f}+-{s[0]/b[0]*q(s[1]/s[0],b[1]/b[0]):.4f}" if b else ""
    print(k,f"n={len(T[k])}x4M sic/water {R[k][0]:.4f}+-{R[k][1]:.4f} relse_sic {s[1]/s[0]:.4f} chi2 {s[2]:.1f}/{s[3]} cpu {cpu[k]/60:.0f}min",pb,ex)
def dr(a,b,l):
    if a in R and b in R: x=R[a][0]/R[b][0]; print("DR",l,f"{x:.4f}+-{x*q(R[a][1]/R[a][0],R[b][1]/R[b][0]):.4f}")
for t in ("b","f"):
    dr(("6",2.,t),("6",15.,t),t+" 2/15"); dr(("6",50.,t),("6",15.,t),t+" 50/15"); dr(("10",50.,t),("6",50.,t),t+" 10MV/6MV"); dr(("15",100.,t),("6",50.,t),t+" 15MV/6MV")
dr(("6",2.,"e18"),("6",15.,"f"),"e18 at 2mm only / f 15")
# absolute
rho,Ep=3.21,7.8
for k in R:
    q0=1e9*1*(rho*1e-3*4e-5)/Ep   # C->nC per Gy in SiC, 4 mm2 x 10 um (J/kg*kg/(eV)): (rho g/cm3*1e-3 kg/g*V)/E_pair[V]
    if k[2] in("b","f") and k[1]>=15: print("ABS",k,f"epi {q0*R[k][0]:.2f} nC/Gy; paper/epi {92.5/(q0*R[k][0]):.2f}")
