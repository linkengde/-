#!/usr/bin/env python3
"""Render Stage 7 macro temperature and paired local RVE fields in 3-D views."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
GEOMETRIES={
    "ultrafine_10um":PROJECT/"ultrafine_500nm"/"fvm_inputs"/"qsgs_seed_1105_fvm.npz",
    "micro_200um":PROJECT/"micro_10um"/"fvm_inputs"/"qsgs_seed_1105_fvm.npz",
}
OUT=HERE/"results"/"figures"


def macro_3d():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors
    path=HERE/"results"/"macro_local_refinement"/"fine_final_field.npz"
    with np.load(path,allow_pickle=False) as data:
        r=0.5*(data["r_faces_m"][:-1]+data["r_faces_m"][1:])*1e3
        z=0.5*(data["z_faces_m"][:-1]+data["z_faces_m"][1:])*1e3
        temperature=data["temperature_K"]
        rmax=float(data["r_faces_m"][-1]*1e3);height=float(data["z_faces_m"][-1]*1e3)
    figure=plt.figure(figsize=(10,7),layout="constrained")
    ax=figure.add_subplot(111,projection="3d")
    norm=colors.Normalize(float(temperature.min()),float(temperature.max()))
    cmap=matplotlib.colormaps["inferno"]
    signed_r=np.r_[-r[::-1],r]
    signed_t=np.concatenate((temperature[::-1,:],temperature),axis=0)
    xx,zz=np.meshgrid(signed_r,z,indexing="ij")
    yy=np.zeros_like(xx)
    ax.plot_surface(xx,yy,zz,facecolors=cmap(norm(signed_t)),
                    rstride=2,cstride=2,linewidth=0,shade=False,alpha=.97)
    theta=np.linspace(0,2*np.pi,100)
    rr,tt=np.meshgrid(r,theta,indexing="ij")
    top_t=np.broadcast_to(temperature[:,-1,None],rr.shape)
    ax.plot_surface(rr*np.cos(tt),rr*np.sin(tt),np.full_like(rr,height),
                    facecolors=cmap(norm(top_t)),rstride=1,cstride=2,
                    linewidth=0,shade=False,alpha=.97)
    # Transparent outer wall provides the physical cylinder silhouette.
    wall_z=np.linspace(0,height,50)
    tt,zzw=np.meshgrid(theta,wall_z)
    ax.plot_surface(rmax*np.cos(tt),rmax*np.sin(tt),zzw,color="#94a3b8",
                    alpha=.10,linewidth=0,shade=False)
    sm=cm.ScalarMappable(norm=norm,cmap=cmap);sm.set_array([])
    figure.colorbar(sm,ax=ax,shrink=.72,pad=.08,label="Temperature (K)")
    ax.set(xlabel="r direction (mm)",ylabel="circumferential direction (mm)",
           zlabel="height (mm)",title="Stage 7 macro temperature: axisymmetric cut plane and top surface")
    ax.set_xlim(-rmax,rmax);ax.set_ylim(-rmax,rmax);ax.set_zlim(0,height)
    ax.set_box_aspect((2*rmax,2*rmax,height));ax.view_init(elev=24,azim=-55)
    OUT.mkdir(parents=True,exist_ok=True)
    figure.savefig(OUT/"macro_fine_temperature_3d.png",dpi=180)
    plt.close(figure)


def _downsample_mask(path,n=30):
    with np.load(path,allow_pickle=False) as data:
        ag=np.asarray(data["ag_fraction"],float)
    factor=ag.shape[0]//n
    if factor*n!=ag.shape[0]:raise ValueError("geometry size must divide the requested render resolution")
    blocks=ag.reshape(n,factor,n,factor,n,factor).mean(axis=(1,3,5))
    return blocks<0.5


def rve_morphology_3d():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figure=plt.figure(figsize=(11,5.6),layout="constrained")
    for index,(scale,edge_um) in enumerate((("ultrafine_10um",10),("micro_200um",200)),1):
        ax=figure.add_subplot(1,2,index,projection="3d")
        skeleton=_downsample_mask(GEOMETRIES[scale],30)
        colors=np.empty(skeleton.shape,dtype=object);colors[:]=None
        colors[skeleton]="#0f766e"
        ax.voxels(skeleton,facecolors=colors,edgecolor=(0.02,0.25,0.24,.10),linewidth=.04)
        ax.set(xlabel="x index",ylabel="y index",zlabel="z index",
               title=f"{edge_um} μm RVE: Ti₃SiC₂ network")
        ax.set_box_aspect((1,1,1));ax.view_init(elev=24,azim=-55)
    figure.suptitle("QGS skeleton geometry (downsampled for display; simulation uses conservative 100³ remap)")
    OUT.mkdir(parents=True,exist_ok=True)
    figure.savefig(OUT/"rve_skeletons_3d.png",dpi=180)
    plt.close(figure)


def rve_temperature_slices():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    scales=("ultrafine_10um","micro_200um")
    fields=[]
    for scale in scales:
        with np.load(HERE/"results"/"macro_local_refinement"/"matched_rve_pair"/scale/"final_field.npz",allow_pickle=False) as data:
            fields.append((data["temperature_K"].copy(),data["liquid_fraction"].copy()))
    low=min(float(f[0].min()) for f in fields);high=max(float(f[0].max()) for f in fields)
    figure,axes=plt.subplots(2,3,figsize=(12,7),layout="constrained")
    images=[]
    labels=("x–y midplane","x–z midplane","y–z midplane")
    for row,(scale,(t,liq)) in enumerate(zip(scales,fields)):
        n=t.shape[0];mid=n//2
        slices=(t[:,:,mid].T,t[:,mid,:].T,t[mid,:,:].T)
        for col,(ax,plane) in enumerate(zip(axes[row],slices)):
            im=ax.imshow(plane,origin="lower",cmap="inferno",vmin=low,vmax=high,aspect="auto")
            images.append(im)
            title=labels[col] if col else f"{scale}: {labels[col]}"
            ax.set_title(title);ax.set_xlabel("cell index")
            ax.set_ylabel("cell index")
    figure.colorbar(images[-1],ax=axes.ravel().tolist(),label="Temperature (K)",shrink=.84)
    figure.suptitle("Matched macro-temperature boundary histories: final local RVE temperature slices")
    OUT.mkdir(parents=True,exist_ok=True)
    figure.savefig(OUT/"matched_rve_temperature_slices.png",dpi=180)
    plt.close(figure)


def main():
    macro_3d()
    rve_morphology_3d()
    rve_temperature_slices()
    print(f"Wrote Stage 7 figures to {OUT}")


if __name__=="__main__":main()
