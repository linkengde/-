#!/usr/bin/env python3
"""Fast layout-only refresh for Figure 1 and Figure 6 from saved inputs."""
from __future__ import annotations
import csv
import gzip
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import run_postprocess as base

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
DATA=ROOT/"models/real_topology_dual_md/trajectory_dumps/snapshots_0_150ps_every_5ps"
INITIAL={"B":ROOT/"models/real_topology_dual_md/xrt_inspired_candidates/finer_review/B/atoms.data",
         "M3_star":ROOT/"models/real_topology_dual_md/equal_heat_input_100ps/matched_composition/M3_star/atoms.data"}
OLD0=ROOT/"models/real_topology_dual_md/analysis/teacher_progress_figures/melt_spatter_0_15ps/per_atom_classification"
OLD20=ROOT/"models/real_topology_dual_md/analysis/teacher_progress_figures/melt_spatter_20_40ps/per_atom_classification"

def read_initial(path):
    rows=[]; inside=False; started=False
    with path.open() as f:
        for line in f:
            if line.strip().startswith("Atoms #"):
                inside=True; continue
            if not inside: continue
            if not line.strip():
                if started: break
                continue
            fields=line.split()
            if len(fields)>=5 and fields[0].isdigit() and fields[1].isdigit():
                rows.append([int(fields[0]),int(fields[1]),float(fields[2]),float(fields[3]),float(fields[4])]); started=True
    return np.asarray(rows,dtype=float)

def read_dump(path):
    with gzip.open(path,"rt") as f:
        for _ in range(9): next(f)
        return np.loadtxt(f,usecols=(0,1,2,3,4),dtype=float)

def load_class(model,time):
    d=OLD0 if time<=15 else OLD20
    suffix=f"{time:02d}ps"
    path=d/f"{model}_{suffix}.npz"
    with np.load(path,allow_pickle=False) as z:
        ids=np.asarray(z["particle_ids"],dtype=np.int64)
        pos=np.asarray(z["position_A"],dtype=float)
        code=np.asarray(z["class_code_gray2_blue1_red3"],dtype=np.uint8)
        if model=="M3_star" and time==5 and "red_candidate_before_early_micro_exception" in z:
            red=np.asarray(z["red_candidate_before_early_micro_exception"],dtype=bool)
            blue=code==1; code=np.full(len(code),2,dtype=np.uint8); code[blue]=1; code[red]=3
    return ids,pos,code

def save_group1():
    base.configure_plotting()
    records={}
    for ri,model in enumerate(("B","M3_star")):
        initial=read_initial(INITIAL[model])
        for ci,t in enumerate(range(0,31,5)):
            raw=initial if t==0 else read_dump(DATA/model/f"frame_{t*2000:06d}.dump.gz")
            types=raw[:,1].astype(int)
            sk=raw[(types!=4)&(np.abs(raw[:,3]-100)<=5)]
            ids,pos,code=load_class(model,t)
            order=np.argsort(ids); ids=ids[order]; pos=pos[order]; code=code[order]
            records[(model,t)]={"pos":pos,"code":code,"skeleton":sk}
    handles=[Line2D([],[],marker="o",ls="",ms=5,color=base.COLORS[k],label=l) for k,l in
             (("skeleton","Ti₃SiC₂骨架"),("solid","未熔化Ag"),("transition","过渡/失序Ag"),("liquid","液态Ag候选"))]
    for with_scale in (False,True):
        fig,axes=plt.subplots(2,7,figsize=(23,3.8),constrained_layout=False)
        fig.subplots_adjust(left=.075,right=.995,top=.93,bottom=.16,wspace=.02,hspace=.0)
        for ri,model in enumerate(("B","M3_star")):
            for ci,t in enumerate(range(0,31,5)):
                rec=records[(model,t)]; pos=rec["pos"]; code=rec["code"]; sk=rec["skeleton"]
                slice_mask=np.abs(pos[:,1]-100)<=5
                ax=axes[ri,ci]
                for value,color,size,alpha in ((1,base.COLORS["solid"],2.7,.82),(2,base.COLORS["transition"],2.9,.78),(3,base.COLORS["liquid"],3.2,.84)):
                    m=slice_mask&(code==value)
                    if np.any(m): ax.scatter(pos[m,0],pos[m,2],s=size,c=color,alpha=alpha,lw=0,rasterized=True)
                ax.scatter(sk[:,2],sk[:,4],s=2.2,c=base.COLORS["skeleton"],alpha=.75,lw=0,rasterized=True)
                ax.set_xlim(0,200);ax.set_ylim(130,220);ax.set_aspect("equal");ax.axis("off")
                if ri==0: ax.set_title(f"{t} ps",pad=4,weight="bold")
                if ci==0: ax.text(-.06,.5,base.NAMES[model],transform=ax.transAxes,ha="right",va="center",color="#287ca5",weight="bold",fontsize=10)
                if with_scale and ci==6 and ri==1:
                    ax.plot([155,195],[137,137],color="black",lw=2)
                    ax.text(175,133.5,"4 nm",ha="center",va="top",fontsize=8)
        fig.legend(handles=handles,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.53,.005))
        base.save_figure(fig,"图1_熔池XZ截面演化_10A_含比例尺" if with_scale else "图1_熔池XZ截面演化_10A_无边框")

def read_rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        for k,v in list(row.items()):
            if k not in ("model","size_bin","criterion","snapshot_only"):
                try: row[k]=float(v)
                except (TypeError,ValueError): pass
    return rows

def main():
    save_group1()
    summary=read_rows(OUT/"spatter_cluster_snapshot_statistics.csv")
    bins=read_rows(OUT/"spatter_size_mass_bins.csv")
    base.render_spatter(summary,bins)
    print("Layout refresh complete")

if __name__=="__main__": main()
