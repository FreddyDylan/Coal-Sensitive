import numpy as np, csv, sys
from endpoint_solver import response
z=np.load(sys.argv[1]+"/r07_geometry.npz")
kb,kf=z["permeabilities_mD"]; sb,sf=z["sensitivities_per_MPa"]
rows=[r for r in csv.DictReader(open(sys.argv[1]+"/r07_boundaries.csv")) if float(r["fracture_permeability_multiplier"])==1]
worst=0
for name,pad in (("original",0),("extended",6)):
    m=z[f"mask_{name}"].copy(); w=(z[f"{name}_width_z"],z[f"{name}_width_y"],z[f"{name}_width_x"])
    cut=m.copy()
    for c in z["cut_local_zyx"]+pad: 
        assert cut[tuple(c)]; cut[tuple(c)]=False
    for bc in ("affine","sealed"):
        a=response(m,kf,kb,sf,sb,w,"x",bc); b=response(cut,kf,kb,sf,sb,w,"x",bc)
        ref=[r for r in rows if int(r["padding_voxels"])==pad and r["boundary"]==bc][0]
        mine=(a["K"],b["K"],100*(1-b["K"]/a["K"]),a["S"],b["S"],100*(1-b["S"]/a["S"]))
        refv=tuple(float(ref[k]) for k in ("intact_K_mD","cut_K_mD","K_decrease_percent","intact_S_per_MPa","cut_S_per_MPa","S_decrease_percent"))
        rel=max(abs(x-y)/abs(y) for x,y in zip(mine[:2]+mine[3:5],refv[:2]+refv[3:5]))
        worst=max(worst,rel)
        print(f"{name:8s} {bc:6s} K {mine[0]:.10f}->{mine[1]:.10f} dK {mine[2]:.6f}% | S {mine[3]:.10f}->{mine[4]:.10f} dS {mine[5]:.6f}% | Wf {a['Wf']:.4f}->{b['Wf']:.4f} | max rel dev from CSV {rel:.2e}")
print("worst relative deviation of K and S from r07_boundaries.csv:",f"{worst:.2e}")
