"""Produce the HW-P1 report panels from the distributed CSVs."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter, ScalarFormatter
from matplotlib.lines import Line2D

run = Path(sys.argv[1])
out = run/"figures"
out.mkdir(exist_ok=True)
codes = ["surface_d7", "A2"]
prob = [.03,.05,.07,.10]
budgets = [16,64,128,256]
times = [2,4,8,16,32]
arms = ["PW-OFF","SWT-OFF","SWT-TRIVIAL","SWT-DAI"]
colors = ["#4265b1","#008779","#ac79be","#e16b31","#6c7280","#8f5037","#23364b"]
markers = ["o","s","D","^","x","v","P"]
plt.rcParams.update({"font.size":9, "axes.spines.top":False, "axes.spines.right":False,
                     "axes.edgecolor":"#c3cdd7", "axes.labelcolor":"#293d57",
                     "axes.titleweight":"bold", "text.color":"#18334c", "axes.grid":True,
                     "grid.alpha":.25, "axes.axisbelow":True, "legend.frameon":False,
                     "xtick.color":"#3c5268","ytick.color":"#3c5268"})


def rows(filename):
    with (run/filename).open() as f:
        yield from csv.DictReader(f)


def key(r):
    return r["code"],float(r["p"]),int(r["Tmax"]),r["method"],int(r["L"])


data = {key(r): r for r in rows("summary.csv")}
common = {key(r): r for r in rows("common_failures.csv")}


def field(series, k):
    return np.array([float(r[k]) for r in series])


def style(i):
    return dict(color=colors[i],marker=markers[i],ls=["-","-","--",":","--","-.",":"][i],
                lw=1.7,ms=5,markerfacecolor="white" if i%2==0 else colors[i])


def canvas(title, sub, labels, nr=2, nc=2):
    fig, axes = plt.subplots(nr,nc,figsize=(11,3.15*nr+1.4),squeeze=False)
    fig.subplots_adjust(top=1-1.35/(3.15*nr+1.4),bottom=.09,left=.085,right=.973,hspace=.43,wspace=.24)
    fig.text(.04,.965,title,fontsize=16,weight="bold",va="top")
    fig.text(.04,.915,sub,fontsize=10,va="top")
    if labels:
        fig.legend([Line2D([],[],**style(i)) for i in range(len(labels))],labels,loc="upper left",
                   bbox_to_anchor=(.03,.888),ncol=len(labels))
    return fig,axes


def save(fig, name):
    with (out/(name+".png")).open("xb") as f:
        fig.savefig(f,format="png",dpi=160)
    plt.close(fig)


def point_axis(ax):
    ax.set_xticks(prob,labels=["3%","5%","7%","10%"])
    ax.set_xlabel("Physical error probability")


def compare():
    methods=arms+["QNMS","LC-GCD","LCOSD"]
    fig,axes=canvas("Logical error and search volume",
        "Tmax 8   /   L 128   /   20,000 paired frames per point   /   95% Wilson intervals   /   legacy controls use PW, delta 8",methods)
    for col,c in enumerate(codes):
        ax,bx=axes[:,col]
        for i,a in enumerate(methods):
            d=[data[c,p,8,a,0 if a=="QNMS" else 128] for p in prob]
            y=field(d,"LER")
            ax.errorbar(np.array(prob)+(i-3)*.00062,y,yerr=[y-field(d,"lo95"),field(d,"hi95")-y],
                        capsize=2,elinewidth=.9,**style(i))
            if i<4:
                bx.plot(prob,field(d,"all_mean"),**style(i))
        ax.set_yscale("log")
        ax.set_title(c+"   /   Logical error rate")
        bx.set_title(c+"   /   Full candidates per frame")
        bx.set_ylim(bottom=0)
        for a in (ax,bx):
            point_axis(a)
    save(fig,"performance")


def tradeoff():
    fig,axes=canvas("Candidate budgets and realized work",
        "Tmax 8   /   p = 10%   /   20,000 paired frames per code   /   each line connects L = 16, 64, 128, 256",arms)
    for j,c in enumerate(codes):
        for i,a in enumerate(arms):
            d=[data[c,.1,8,a,l] for l in budgets]
            for ax,x in zip(axes[:,j],[budgets,field(d,"all_mean")]):
                ax.plot(x,field(d,"LER"),**style(i))
                ax.set_ylabel("Logical error rate")
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
                ax.set_title(c)
        axes[0,j].set_xticks(budgets)
        axes[0,j].set_xlabel("Candidate budget L")
        axes[1,j].set_xlabel("Mean full candidates per frame, including direct BP")
    save(fig,"budget")


def stops():
    fig,axes=canvas("Early exits and the conditional search tail",
        "Tmax 8   /   L 128   /   denominator = BP failures among 20,000 frames per point",
        ["OFF mean / p99","TRIVIAL mean","DAI mean","DAI p95","DAI p99"])
    for j,c in enumerate(codes):
        ax,bx=axes[:,j]
        for i,(a,metric) in enumerate([(1,"conditional_mean"),(2,"conditional_mean"),(3,"conditional_mean"),
                                       (3,"p95"),(3,"p99")]):
            d=[data[c,p,8,arms[a],128] for p in prob]
            ax.plot(prob,field(d,metric),**style(i))
        ax.set_title(c+"   /   Candidates per BP failure")
        ax.set_ylim(-3,136)
        point_axis(ax)
        for mode,offset in [(2,-.19),(3,.19)]:
            d=[data[c,p,8,arms[mode],128] for p in prob]
            bot=0
            for label,color in zip(["budget","strict","dai"],[colors[6],colors[1],colors[3]]):
                part=field(d,label)/field(d,"bp_failed")
                bx.bar(np.arange(4)+offset,part,width=.35,bottom=bot,color=color,
                       label=label if mode==3 else None)
                bot+=part
        bx.set_title(c+"   /   TRIVIAL (left), DAI (right)")
        bx.set_xticks(range(4),["3%","5%","7%","10%"])
        bx.yaxis.set_major_formatter(PercentFormatter(1))
        bx.set_xlabel("Physical error probability")
        bx.set_ylim(0,1.23)
        bx.legend(ncol=3,loc="upper center")
    save(fig,"stops")


def positions():
    fig,axes=canvas("Where the winner and first correct coset appear",
        "Tmax 8   /   L 128   /   p = 10%   /   cumulative fraction of BP failures   /   endpoint below 100% = unhit lists",arms)
    hist={}
    for r in rows("search_histograms.csv"):
        c,p,t,a,l=key(r)
        if c in codes and p==.1 and t==8 and l==128 and r["value"]!="miss":
            hist.setdefault((c,a,r["metric"]),np.zeros(129))[int(r["value"])]+=int(r["count"])
    for j,c in enumerate(codes):
        for i,a in enumerate(arms):
            n=int(data[c,.1,8,a,128]["bp_failed"])
            for ax,metric,title in zip(axes[:,j],["best","first"],["Final winner","First correct coset"]):
                y=hist[c,a,metric].cumsum()[1:]/n
                ax.step(np.arange(1,129),y,where="post",markevery=[0,3,15,63,127],**style(i))
                ax.set_xscale("log",base=2)
                ax.set_title(f"{c}   /   {title}   (N = {n:,})")
                ax.set_xlabel("Candidate index")
                ax.set_xticks([1,2,4,8,16,32,64,128])
                ax.xaxis.set_major_formatter(ScalarFormatter())
                ax.set_ylim(-.025,1.04)
                ax.yaxis.set_major_formatter(PercentFormatter(1))
    save(fig,"positions")


def iterations():
    fig,axes=canvas("Iteration cap and the posterior on persistent failures",
        "L 128   /   p = 5% and 10%   /   20,000 frames per series   /   bottom row restricted to failures through round 32",
        ["d7, 5%","d7, 10%","A2, 5%","A2, 10%"])
    for i,(c,p) in enumerate((c,p) for c in codes for p in [.05,.1]):
        for ax,table,metric,title in zip(axes.flat,[data,data,common,common],
            ["LER","bp_fail_rate","mean_logloss","hit_rate"],
            ["SWT-OFF logical error rate","Postprocessing rate","Mean Pauli log loss (nats per qubit)","OFF correct coset hit rate"]):
            vals=field([table[c,p,t,"SWT-OFF",128] for t in times],metric)
            ax.plot(times,vals,**style(i))
            ax.set_xscale("log",base=2)
            ax.set_xticks(times)
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.set_title(title)
            ax.set_xlabel("BP iteration cap")
            if metric in ("LER","mean_logloss"):
                ax.set_yscale("log")
            else:
                ax.yaxis.set_major_formatter(PercentFormatter(1))
                ax.set_ylim(-.02,1.03)
    save(fig,"iterations")


compare()
tradeoff()
stops()
positions()
iterations()
