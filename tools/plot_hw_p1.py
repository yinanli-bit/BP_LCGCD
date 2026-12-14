"""Surface-only report figures from the published tables. Run with a fresh output folder."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import LogLocator, NullFormatter, PercentFormatter, ScalarFormatter
import numpy as np

CODES = ("surface_d5","surface_d7","surface_d9")
P = np.array([.03,.05,.07,.10])
LIMITS = (16,64,128,256)
CAPS = (2,4,8,16,32)
ARMS = ("PW-OFF","SWT-OFF","SWT-TRIVIAL","SWT-DAI")
NAMES = ("PW-OFF","SWT-OFF","SWT-TRIVIAL","SWT-DAI","QNMS","LC-GCD","LCOSD")
COLORS = ("#79569f","#007e73","#3476b8","#d35420","#657282","#a8790f","#192f50")
MARKS = ("s","o","D","^","x","v","P")
LINES = ("-","-","--",(0,(2,1.5)),"--","-.",":")
DARK = "#162f4b"

plt.rcParams.update({
    "font.family":"DejaVu Sans","font.size":9.4,"text.color":DARK,"axes.labelcolor":DARK,
    "axes.edgecolor":"#aab9c8","axes.linewidth":.7,"axes.spines.top":False,"axes.spines.right":False,
    "axes.grid":True,"axes.axisbelow":True,"grid.color":"#d9e1e8","grid.linewidth":.65,
    "legend.frameon":False,"xtick.color":"#465a70","ytick.color":"#465a70","xtick.major.size":3,
    "ytick.major.size":3,"pdf.fonttype":42,"axes.titleweight":"bold","axes.titlesize":11,
    "axes.titlepad":8,"savefig.facecolor":"white"})


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def key(r):
    return r["code"],float(r["p"]),int(r["Tmax"]),r["method"],int(r["L"])


def values(records, name):
    return np.array([float(r[name]) if r[name]!="NA" else np.nan for r in records])


def style(i):
    return dict(color=COLORS[i],marker=MARKS[i],linestyle=LINES[i],lw=1.75,
                ms=[5,6.6,5,5.2,5,5,5][i],mew=1.15,
                markerfacecolor="white" if i in (0,2,5) else COLORS[i])


def line_keys(labels,indices):
    return [Line2D([],[],label=label,**style(i)) for label,i in zip(labels,indices)]


def panel(title,subtitle,legend,rows=2):
    height=1.53+rows*3.10
    fig,ax=plt.subplots(rows,3,figsize=(12.6,height),squeeze=False)
    fig.subplots_adjust(top=1-1.62/height,bottom=.65/height,left=.075,right=.976,hspace=.53,wspace=.31)
    fig.text(.037,1-.13/height,title,va="top",size=17,weight="bold")
    fig.text(.038,1-.52/height,subtitle,va="top",size=10,color="#425f77")
    fig.legend(handles=legend,ncol=len(legend),loc="upper left",bbox_to_anchor=(.03,1-.77/height),
               handlelength=2.5,columnspacing=1.7)
    return fig,ax


def physical(ax):
    ax.set_xscale("log")
    ax.set_xticks(P,labels=["0.03","0.05","0.07","0.10"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Physical error probability  p")
    ax.set_xlim(.027,.112)


def ticks(ax,x,label):
    ax.set_xscale("log",base=2)
    ax.set_xticks(x)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.set_xlabel(label)


def percentage(ax):
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.set_ylim(-.022,1.035)


def ler_line(ax,x,records,i,metric="LER"):
    # Preserve a true zero in the CSV. Break the line and name the observation
    # in axes coordinates, never replacing it with a positive plotting value.
    y=values(records,metric)
    assert (y>=0).all()
    ax.set_yscale("log")
    ax.plot(x,np.where(y>0,y,np.nan),**style(i))
    for j in np.flatnonzero(y==0):
        name=records[j]["method"]
        label=("OFF oracle" if name=="SWT-OFF" else "DAI oracle") if metric=="oracle_LER" else name
        label=records[j]["code"][-2:]+" "+label
        item=f"{label} at {x[j]:g}   0/{int(records[j]['frames']):,}"
        notes=getattr(ax,"zero_notes",[])
        if item not in notes:
            notes.append(item)
        ax.zero_notes=notes


def save(fig,name):
    for ax in fig.axes:
        if ax.get_xlabel().startswith("Physical"):
            assert ax.get_xscale()=="log"
        if "LER" in ax.get_ylabel():
            assert ax.get_yscale()=="log"
        if getattr(ax,"zero_notes",None):
            below = name=="01_decoders"
            ax.text(.025,.04 if below else .965,"\n".join(ax.zero_notes),transform=ax.transAxes,
                    va="bottom" if below else "top",size=8,
                    bbox=dict(facecolor="white",edgecolor="#d9e1e8",boxstyle="round,pad=.32"))
    for fmt in ("png","pdf"):
        with (out/f"{name}.{fmt}").open("xb") as stream:
            fig.savefig(stream,format=fmt,dpi=320 if fmt=="png" else 300,
                        metadata={"CreationDate":None} if fmt=="pdf" else None)
    plt.close(fig)
    print(name,flush=True)


def by_p(c,a,l=128,t=8):
    return [main[c,p,t,a,0 if a=="QNMS" else l] for p in P]


def performance():
    fig,axes=panel("Logical error rate by decoder and distance",
        "Unrotated planar codes   /   T = 8,  L = 128   /   20,000 frames per point   /   legacy lists use Pauli weight and 8 local constraints",
        line_keys(NAMES,range(7)),1)
    for ax,c in zip(axes[0],CODES):
        for i,a in enumerate(NAMES):
            ler_line(ax,P,by_p(c,a),i)
        physical(ax)
        ax.set_title(c[-2:])
        ax.set_ylabel("LER")
        ax.set_ylim(1e-5,1.6)
    save(fig,"01_decoders")

    fig,axes=panel("Distance scaling at a common candidate cap",
        "T = 8,  L = 128   /   20,000 frames per point   /   QNMS includes all unmatched syndromes",
        line_keys(["d5","d7","d9"],[1,3,6]),1)
    for ax,a in zip(axes[0],["QNMS","SWT-OFF","LCOSD"]):
        for c,i in zip(CODES,[1,3,6]):
            ler_line(ax,P,by_p(c,a),i)
        physical(ax)
        ax.set_title(a)
        ax.set_ylabel("LER")
    save(fig,"02_distance")


def search():
    fig,axes=panel("Mean work and the search tail",
        "T = 8,  L = 128   /   20,000 frames per point   /   direct BP returns count as zero in the top row",
        line_keys(ARMS+("DAI median","DAI P95","DAI P99"),range(7)))
    for j,c in enumerate(CODES):
        ax,bx=axes[:,j]
        for i,a in enumerate(ARMS):
            d=by_p(c,a)
            ax.plot(P,values(d,"all_mean"),**style(i))
            bx.plot(P,values(d,"conditional_mean"),**style(i))
        for i,k in enumerate(["p50","p95","p99"],4):
            bx.plot(P,values(d,k),**style(i))
        for chart in (ax,bx):
            physical(chart)
            chart.set_ylim(-3,136)
        ax.set_title(c[-2:]+"   /   All frames")
        ax.set_ylabel("Mean candidates")
        bx.set_title(c[-2:]+"   /   BP failures")
        bx.set_ylabel("Candidates, mean and percentiles")
    save(fig,"03_search")


def work():
    for actual in [False,True]:
        fig,axes=panel("Logical error rate versus "+("realized work" if actual else "candidate budget"),
            "T = 8   /   20,000 frames per point   /   each curve connects budgets 16, 64, 128 and 256   /   shared frames within each panel",
            line_keys(ARMS,range(4)))
        for j,c in enumerate(CODES):
            for ax,p in zip(axes[:,j],[.05,.10]):
                for i,a in enumerate(ARMS):
                    d=[main[c,p,8,a,l] for l in LIMITS]
                    x=values(d,"all_mean") if actual else LIMITS
                    ler_line(ax,x,d,i)
                ax.set_title(f"{c[-2:]}   /   p = {p:.2f}")
                ax.set_ylabel("LER")
                if actual:
                    ax.set_xscale("log")
                    ax.xaxis.set_major_locator(LogLocator(subs=(1,2,5)))
                    ax.xaxis.set_major_formatter(ScalarFormatter())
                    ax.xaxis.set_minor_formatter(NullFormatter())
                    ax.set_xlabel("Mean candidates per frame")
                else:
                    ticks(ax,LIMITS,"Candidate budget  L")
                # Small LER ranges on log axes need readable intermediate labels.
                low,high=ax.get_ylim()
                if high/low < 8:
                    lo,hi=np.log10([low,high])
                    locs=np.geomspace(10**(lo+.06*(hi-lo)),10**(hi-.06*(hi-lo)),4)
                    ax.set_yticks(locs,[f"{v:.2%}" if low>=.001 else f"{v:.3%}" for v in locs])
                    ax.yaxis.set_minor_formatter(NullFormatter())
        save(fig,"05_realized" if actual else "04_budget")


def iteration():
    fig,axes=panel("BP iteration cap, convergence and logical error",
        "SWT-OFF   /   L = 128   /   20,000 paired frames per cap   /   bottom row uses all frames",
        line_keys(["p = 0.05","p = 0.10"],[1,3]))
    for j,c in enumerate(CODES):
        ax,bx=axes[:,j]
        for p,i in zip([.05,.10],[1,3]):
            d=[main[c,p,t,"SWT-OFF",128] for t in CAPS]
            ler_line(ax,CAPS,d,i)
            bx.plot(CAPS,values(d,"bp_fail_rate"),**style(i))
        percentage(bx)
        ax.set_title(c[-2:]+"   /   Logical error")
        bx.set_title(c[-2:]+"   /   Postprocessing")
        for chart in (ax,bx):
            ticks(chart,CAPS,"Maximum BP iterations  T")
        ax.set_ylabel("LER")
        bx.set_ylabel("Trigger rate")
    save(fig,"06_iterations")


def positions():
    fig,axes=panel("Position of the winner and first correct coset",
        "T = 8,  L = 128,  p = 0.10   /   cumulative share of BP failures   /   the missing share at index 128 is the miss rate",
        line_keys(ARMS,range(4)))
    hist=defaultdict(lambda:np.zeros(128,dtype=int))
    for r in rows(run/"search_histograms.csv"):
        c,p,t,a,l=key(r)
        if (p,t,l)==(.10,8,128) and r["metric"] in ("best","first") and r["value"]!="miss":
            hist[c,a,r["metric"]][int(r["value"])-1]+=int(r["count"])
    for j,c in enumerate(CODES):
        n=int(main[c,.1,8,"SWT-OFF",128]["bp_failed"])
        for ax,k,label in zip(axes[:,j],["best","first"],["Winner","First correct coset"]):
            for i,a in enumerate(ARMS):
                y=hist[c,a,k].cumsum()/n
                ax.step(np.arange(1,129),y,where="post",markevery=[0,3,15,63,127],**style(i))
            ax.set_title(f"{c[-2:]}   /   {label}   (n = {n:,})")
            ticks(ax,[1,2,4,8,16,32,64,128],"Candidate index")
            percentage(ax)
            ax.set_ylabel("Cumulative share")
    save(fig,"07_positions")


def coverage():
    fig,axes=panel("Correct coset coverage and oracle logical error",
        "T = 8,  L = 128   /   top row includes direct BP errors   /   bottom row is conditional on BP failure",
        line_keys(["SWT-OFF","DAI","OFF oracle","DAI oracle"],[1,3,6,0]))
    for j,c in enumerate(CODES):
        ax,bx=axes[:,j]
        for a,i,k in [("SWT-OFF",1,6),("SWT-DAI",3,0)]:
            d=by_p(c,a)
            ler_line(ax,P,d,i)
            ler_line(ax,P,d,k,"oracle_LER")
            bx.plot(P,values(d,"hit_rate"),**style(i))
        ax.set_title(c[-2:]+"   /   Actual and oracle")
        ax.set_ylabel("LER")
        ax.set_ylim(2.5e-5,.55)
        bx.set_title(c[-2:]+"   /   Visited lists")
        bx.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
        bx.set_ylabel("Correct coset hit rate")
        for chart in (ax,bx):
            physical(chart)
    save(fig,"08_oracle")

    labels=["Wrong direct BP return","No correct coset in list","Correct coset in list, wrong winner"]
    colors=[COLORS[i] for i in (6,3,1)]
    fig,axes=panel("Why the selected recovery fails",
        "T = 8,  L = 128   /   fractions of logical failures within each method   /   labels show errors out of 20,000 frames",
        [Patch(facecolor=c,label=l) for c,l in zip(colors,labels)])
    for j,c in enumerate(CODES):
        for ax,a in zip(axes[:,j],["SWT-OFF","SWT-DAI"]):
            d=by_p(c,a)
            n=values(d,"errors")
            bottom=np.zeros(len(P))
            for field,color in zip(["direct_wrong","misses","list_hit_but_output_wrong"],colors):
                frac=values(d,field)/np.where(n>0,n,np.nan)
                ax.bar(P,frac,width=.216*P,bottom=bottom,color=color,edgecolor="none")
                bottom+=frac
            for x,num in zip(P,n):
                ax.text(x,1.025,f"{int(num):,}",ha="center",va="bottom",size=9)
            physical(ax)
            ax.set_xlim(.025,.12)
            ax.grid(visible=False,axis="x")
            ax.set_title(f"{c[-2:]}   /   {a}")
            ax.set_ylabel("Share of errors")
            ax.set_ylim(0,1.14)
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    save(fig,"09_failures")


def stops():
    labels = ["Budget reached","Proven bound","DAI only"]
    colors = [COLORS[i] for i in (6,1,3)]
    fig,axes=panel("How the candidate search ends",
        "T = 8,  L = 128   /   denominator is BP failures   /   final budgeted candidates receive no early-stop credit",
        [Patch(facecolor=c,label=l) for c,l in zip(colors,labels)],1)
    for ax,c in zip(axes[0],CODES):
        for a,scale in (("SWT-TRIVIAL",.94),("SWT-DAI",1.06)):
            d=by_p(c,a)
            n=values(d,"bp_failed")
            bottom=np.zeros(len(P))
            for k,color in zip(["budget","strict","dai"],colors):
                part=values(d,k)/n
                ax.bar(P*scale,part,bottom=bottom,width=.102*P,color=color)
                bottom+=part
            assert np.allclose(bottom,1)
        ax.set_title(c[-2:]+"   /   TRIVIAL left, DAI right")
        ax.set_ylabel("Share of searches")
        physical(ax)
        ax.set_xlim(.025,.12)
        ax.grid(visible=False,axis="x")
        percentage(ax)
    save(fig,"11_stops")


def paired():
    def table(directory):
        return {(r["code"],float(r["p"]),r["A"],r["B"]):r
                for r in rows(directory/"paired_comparison.csv")
                if r["T_A"]==r["T_B"]=="8" and r["L_A"]==r["L_B"]=="128"}
    studies=[table(run),table(run/"confirmation")]
    fig,axes=panel("Paired changes in logical outcomes",
        "T = 8,  L = 128   /   positive values mean more failures after the switch   /   each difference uses identical frame IDs",
        line_keys(["Main, 20,000 frames","Second seed, 50,000 frames"],[1,3]))
    for j,c in enumerate(CODES):
        for ax,a,b,label in zip(axes[:,j],ARMS[::2],ARMS[1::2],["PW-OFF to SWT-OFF","TRIVIAL to DAI"]):
            ax.axhline(0,color=DARK,lw=.85)
            for db,i in zip(studies,[1,3]):
                d=[db[c,p,a,b] for p in P]
                ax.plot(P,1e4*values(d,"delta_B_minus_A"),**style(i))
            ax.set_title(f"{c[-2:]}   /   {label}")
            ax.set_ylabel("Net extra errors per 10,000")
            physical(ax)
    save(fig,"10_paired")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    run=args.run
    out=args.out or run/"figures"
    out.mkdir(parents=True,exist_ok=False)
    main={key(r):r for r in rows(run/"summary.csv")}
    performance()
    search()
    work()
    iteration()
    positions()
    coverage()
    paired()
    stops()
