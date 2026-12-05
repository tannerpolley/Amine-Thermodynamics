"""Render the retained AMP comparisons and the vector extraction overlay."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from study import HERE, fit, rows

OUT = HERE / "figures"
COLORS = ["#0072B2","#009E73","#A06B00","#D55E00","#8A4F92"]
ARMS = {"A0":"-","A1":"--"}


def save(fig, stem):
    for extension in ("png","pdf"):
        fig.savefig(OUT/f"{stem}.{extension}",dpi=240,bbox_inches="tight")
    plt.close(fig)


def selected(data, field, value):
    return [r for r in data if float(r[field]) == value]


def xy(data, x, y, factor=1):
    x_y = sorted((float(r[x]),float(r[y])*factor) for r in data if r.get(y) not in (None,""))
    if not x_y:
        return [], []
    return zip(*x_y,strict=True)


def pressure_heat():
    f, axes = plt.subplots(1,2,figsize=(10.0,4.1),layout="constrained")
    ax, ay = axes
    native = fit.read(HERE/"A0-fit-replay.json.gz")
    hartono_p = [dict(r, alpha=r["row"]["alpha_mol_CO2_per_mol_AMP"])
                 for r in native if r["group"] in ("loaded-pressure","hartono-2021-supplemental")]
    hartono_h = rows("hartono-2021-heats.csv")
    morlando = rows("morlando-2025-table2.csv")
    for color,T in zip(COLORS,(313,333,353,373,393),strict=True):
        ax.scatter(*xy(selected(hartono_p,"T_K",T),"alpha","observed",.001),
                   s=15,facecolors="none",edgecolors=color,linewidths=.75,zorder=3)
        ax.scatter(*xy(selected(morlando,"T_K",T+.15),"alpha","P_total_kPa"),s=11,marker="+",c=color,zorder=3)
        if T <= 353:
            ay.scatter(*xy(selected(hartono_h,"T_K",T),"alpha","minus_dH_kJ_mol"),
                       s=16,facecolors="none",edgecolors=color,linewidths=.75,zorder=3)
            ay.scatter(*xy(selected(morlando,"T_K",T+.15),"alpha","minus_dH_kJ_mol"),
                       s=14,marker="+",c=color,zorder=3)
        for arm,style in ARMS.items():
            data = selected(rows(f"{arm}-curves.csv"),"T_K",T)
            ax.plot(*xy(data,"alpha","P_Pa",.001),style,color=color,lw=1.35)
            if T <= 353:
                ay.plot(*xy(data,"alpha","dH_abs_kJ_mol",-1),style,color=color,lw=1.35)
    ax.set(yscale="log",ylabel="Total pressure (kPa)",title="Bubble pressure",xlim=(-.025,1.03))
    ay.set(ylabel=r"Heat released (kJ mol$^{-1}_{\mathrm{CO_2}}$)",title="Incremental absorption heat",xlim=(0,1.03))
    for a in axes:
        a.set_xlabel(r"CO$_2$ loading (mol CO$_2$ / mol AMP)")
    handles = [Line2D([],[],color=c,label=f"{T} °C") for c,T in zip(COLORS,(40,60,80,100,120),strict=True)]
    ax.legend(handles=handles,frameon=False,loc="upper left",ncol=2)
    ay.legend(handles=[
        Line2D([],[],color="#202020",linestyle=style,label=arm) for arm,style in ARMS.items()
    ]+[
        Line2D([],[],color="#202020",marker=m,markerfacecolor="none",ls="none",label=source)
        for m,source in [("o","Hartono 2021"),("+","Morlando 2025")]
    ],frameon=False,loc="upper right",ncol=2)
    f.suptitle("Aqueous AMP at 3 M (26.8 wt% unloaded)",fontsize=13)
    save(f,"fig1_amp_vle_and_heat")


def cp_ice_benchmark():
    f, (ax,ay,az) = plt.subplots(1,3,figsize=(12,4.5),gridspec_kw={"width_ratios":[1.0,.88,1.63]},
                                 layout="constrained")
    for arm,style in ARMS.items():
        cp = selected(rows(f"{arm}-liquid-cp.csv"),"P_MPa",.1)
        for color,alpha in zip(COLORS[:3],(0,.1,.2),strict=True):
            series = selected(cp,"alpha",alpha)
            ax.plot(*xy(series,"T_K","Cp_eq_kJ_kg_K"),style,color=color,lw=1.4)
            if arm=="A0":
                ax.scatter(*xy(series,"T_K","cp_kJ_kg_K"),facecolors="none",edgecolors=color,s=18,linewidths=.9)
        ice = rows(f"{arm}-ice.csv")
        ay.plot(*xy(ice,"w_AMP","predicted_K"),style,color="#333333",lw=1.35,label=arm)
        if arm=="A0":
            ay.scatter(*xy(ice,"w_AMP","T_K"),facecolors="white",edgecolors="#333333",s=19,lw=.85,
                       label="Fosbøl 2011",zorder=3)
    ax.set(xlabel="Temperature (K)",ylabel=r"$C_{p,\mathrm{eq}}$ (kJ kg$^{-1}$ K$^{-1}$)",title="Liquid heat capacity")
    ax.legend(handles=[Line2D([],[],color=c,label=f"α = {a:g}") for c,a in zip(COLORS[:3],(0,.1,.2),strict=True)],
              frameon=False,loc="upper right",fontsize=8)
    ay.set(xlabel="AMP mass fraction",ylabel="Ice liquidus (K)",title="Unloaded ice boundary")
    ay.legend(frameon=False,fontsize=8)
    report = fit.read(HERE/"summary.json")
    labels = ["Hartono 2020 · total $P$","Hartono 2020 · $p_{CO_2}$","Tong 2012 · total $P$",
              "Morlando 2025 · total $P$","Morlando 2025 · $\\Delta P$","Morlando 2025 · heat"]
    keys = ["hartono_2020_total","hartono_2020_pCO2","tong_2012_total","morlando_2025_total","morlando_2025_delta_P","morlando_2025_heat"]
    scores = {arm:{k:d["aard_pct"] for k,d in report["arms"][arm]["benchmark"].items()} for arm in ARMS}
    scores.update({k:report["enrtl_AARD_percent"][k] for k in ("Yi 2024","Morlando 2025")})
    for i,(k,values) in enumerate(scores.items()):
        for j,key in enumerate(keys):
            if key in values:
                az.barh(j+(i-1.5)*.17,values[key],height=.155,color=COLORS[i],label=k if j==0 else None)
    az.set(yticks=range(len(labels)),yticklabels=labels,xlabel="AARD (%)",title="Matched source cohorts")
    az.invert_yaxis()
    az.legend(frameon=False,ncol=2,fontsize=8,loc="upper right")
    save(f,"fig2_amp_cp_sle_and_enrtl")


def overlay(page):
    from digitize import BOTTOM,LEFT,RIGHT,TOP
    fig,ax = plt.subplots(figsize=(6,4.6),layout="constrained")
    img = plt.imread(page)
    # The 150-dpi page retains an 8.5 pt crop margin relative to Cairo SVG output.
    ax.imshow(img)
    h,w = img.shape[:2]
    x0,x1,y0,y1 = w*(149/1276),w*(599/1276),h*(141/1689),h*(496/1689)
    for T,c in zip((313.15,353.15,393.15,322.5),COLORS[:4],strict=True):
        group = selected(rows("mehdizadeh-2013-figure6.csv"),"T_K",T)
        x = [x0+(float(r["svg_x"])-LEFT)/(RIGHT-LEFT)*(x1-x0) for r in group]
        y = [y0+(float(r["svg_y"])-TOP)/(BOTTOM-TOP)*(y1-y0) for r in group]
        ax.scatter(x,y,facecolors="none",edgecolors=c,s=44,lw=.9,label=f"{T-273.15:g} °C")
    ax.set(xlim=(x0-65,x1+12),ylim=(y1+52,y0-12),xticks=[],yticks=[])
    ax.set_axis_off()
    ax.legend(frameon=False,fontsize=8,ncol=4,loc="lower center",bbox_to_anchor=(.5,1))
    fig.savefig(OUT/"digitization_qa.png",dpi=240,bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--page",type=Path)
    options = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":9,
                         "axes.titleweight":"normal","pdf.fonttype":42})
    pressure_heat()
    cp_ice_benchmark()
    if options.page:
        overlay(options.page)
