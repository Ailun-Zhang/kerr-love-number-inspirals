from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple

plt.rcParams.update({
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 8.8,
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "legend.fontsize": 8.6,
    "axes.linewidth": 0.6,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.minor.width": 0.45,
    "ytick.minor.width": 0.45,
    "xtick.major.size": 3.2,
    "ytick.major.size": 3.2,
    "xtick.minor.size": 1.8,
    "ytick.minor.size": 1.8,
    "xtick.top": True,
    "ytick.right": True,
})

HERE = Path(__file__).resolve().parents[1]
dest=HERE/'build'/'figures'
dest.mkdir(parents=True,exist_ok=True)
dat=HERE/'data'
D=np.genfromtxt(dat/'eleven.csv',delimiter=',',names=True)
assert D.size==5511
S=[]
for m in (2,3):
    for n in range(8-m):
        ok=(D['m']==m)&(D['n']==n)&(D['active']==1)
        S.append(dict(n=n,m=m,power_share=D['W'][ok].sum()/D['W'].sum(),score_share=D['u2'][ok].sum()/D['u2'].sum()))
assert abs(sum(i['power_share'] for i in S if i['n']>=3)-.03855515)<1.e-7
assert abs(sum(i['score_share'] for i in S if i['n']>=3)-.66843169)<1.e-7
INK = "#1b4f8a"      # squared weight u^2
GRY = "0.38"         # carrier power
PALE = "0.62"
MARK = {2: "o", 3: "s"}


def ypos(n, m):
    return float(n) if int(m) == 2 else 7.0 + float(n)


# ---------------- figure geometry ----------------
fig = plt.figure(figsize=(7.05, 3.50))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1.0, 1.55], height_ratios=[1.0, 2.55],
              left=0.093, right=0.985, bottom=0.122, top=0.964, wspace=0.17, hspace=0.09)
axa = fig.add_subplot(gs[1, 0])
axb = fig.add_subplot(gs[1, 1], sharey=axa)
axc = fig.add_subplot(gs[0, 1], sharex=axb)
axl = fig.add_subplot(gs[0, 0])
axl.axis("off")

# ---------------- (a) per-harmonic shares ----------------
rows = []
for r in S:
    n, m = int(round(r["n"])), int(round(r["m"]))
    y = ypos(n, m)
    rows.append((n, m, y))
    p, s = float(r["power_share"]), float(r["score_share"])
    axa.plot([p, s], [y, y], color=PALE, lw=0.7, zorder=1, solid_capstyle="butt")
    axa.plot(p, y, MARK[m], ms=5.26, mfc="white", mec=GRY, mew=0.88, zorder=3)
    axa.plot(s, y, MARK[m], ms=4.13, mfc=INK, mec=INK, mew=0.6, zorder=4)

axa.set_xscale("log")
axa.set_xlim(2.4e-3, 1.0)
axa.set_ylim(11.75, -0.95)
axa.set_yticks([y for _, _, y in rows])
axa.set_yticklabels([f"({n},0,{m})" for n, m, _ in rows])
axa.tick_params(axis="y", which="both", left=False, right=False)
axa.set_xlabel("Fraction of total")
axa.set_ylabel(r"Harmonic $J=(n,k,m)$")
for ax in (axa, axb):
    for ysep in (2.5, 9.5):
        ax.axhline(ysep, color="0.72", lw=0.5, ls=(0, (1, 2.2)), zorder=0)
for ylab in (3.05, 10.05):
    axa.text(0.866, ylab, r"$n\geq 3$", ha="right", va="center", fontsize=8.4, color="0.25")


# ---------------- (b) when each harmonic is active ----------------
def wquant(days, w, q):
    """Weighted quantiles in chronological order (days remaining decreasing)."""
    c = np.cumsum(w)
    if c[-1] <= 0:
        return [np.nan for _ in q]
    c = c / c[-1]
    return [float(days[min(np.searchsorted(c, qq), len(days) - 1)]) for qq in q]


act_all = D["active"] > 0.5
for n, m, y in rows:
    sel = (np.round(D["n"]) == n) & (np.round(D["m"]) == m)
    d = D["days"][sel]
    o = np.argsort(-d, kind="stable")
    d = d[o]
    a = D["active"][sel][o] > 0.5
    W = np.where(a, D["W"][sel][o], 0.0)
    U = np.where(a, D["u2"][sel][o], 0.0)
    if not a.any():
        continue
    axb.plot(d, np.where(a, y, np.nan), color=PALE, lw=0.8, zorder=1, solid_capstyle="butt")
    axb.plot(d[a][0], y, "|", ms=5.0, mec=PALE, mew=0.8, zorder=1)
    q10, q50, q90 = wquant(d, U, (0.10, 0.50, 0.90))
    axb.plot(d, np.where(a&(d<=q10)&(d>=q90),y,np.nan),color=INK,lw=1.9,zorder=2,solid_capstyle="butt")
    (p50,) = wquant(d, W, (0.50,))
    axb.plot(p50, y, MARK[m], ms=5.26, mfc="white", mec=GRY, mew=0.88, zorder=3, clip_on=False)
    axb.plot(q50, y, MARK[m], ms=4.13, mfc=INK, mec=INK, mew=0.6, zorder=4, clip_on=False)

axb.set_xlim(84.5, -2.5)
axb.set_xticks([80, 60, 40, 20, 0])
axb.set_xticks(np.arange(0, 81, 5), minor=True)
axb.tick_params(axis="y", which="both", left=False, right=False, labelleft=False)
axb.set_xlabel("Days before the end of the observation")

# ---------------- (c) cumulative shares in time ----------------
da = D["days"][act_all]
o = np.argsort(-da, kind="stable")
da = da[o]
cW = np.cumsum(D["W"][act_all][o])
cU = np.cumsum(D["u2"][act_all][o])
cW, cU = cW / cW[-1], cU / cU[-1]
axc.plot(da, cU, color=INK, lw=1.15, zorder=3)
axc.plot(da, cW, color=GRY, lw=1.05, ls=(0, (4.5, 1.8)), zorder=2)
axc.set_ylim(-0.04, 1.04)
axc.set_yticks([0.0, 0.5, 1.0])
axc.set_yticks([0.25, 0.75], minor=True)
axc.set_yticklabels(["0", "0.5", "1"])
axc.set_ylabel("Cumulative\nfraction")
axc.tick_params(axis="x", which="both", labelbottom=False)

for ax in (axb, axc):
    ax.axvline(14.0, color="0.45", lw=0.5, ls=(0, (1, 2.2)), zorder=0)
axb.text(15.2, 6.0, "14 d", ha="right", va="center", fontsize=8.4, color="0.25")

# ---------------- legend (upper-left cell) and panel tags ----------------
h_pow = (Line2D([], [], color=GRY, lw=1.05, ls=(0, (4.5, 1.8))),
         Line2D([], [], ls="none", marker="o", ms=5.26, mfc="white", mec=GRY, mew=0.88),
         Line2D([], [], ls="none", marker="s", ms=5.26, mfc="white", mec=GRY, mew=0.88))
h_sco = (Line2D([], [], color=INK, lw=1.15),
         Line2D([], [], ls="none", marker="o", ms=4.13, mfc=INK, mec=INK),
         Line2D([], [], ls="none", marker="s", ms=4.13, mfc=INK, mec=INK))
h_act = Line2D([], [], color=PALE, lw=0.8)
h_bar = Line2D([], [], color=INK, lw=1.9, solid_capstyle="butt")
axl.legend([h_pow, h_sco, h_act, h_bar],
           ["Carrier power",
            "Squared weight",
            "Retained samples",
            "Central 80% of weight"],
           handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)},
           loc="upper left", bbox_to_anchor=(-0.12, 1.04), frameon=False,
           handlelength=4.20, handletextpad=0.7, labelspacing=0.25, borderpad=0.0,
           borderaxespad=0.0)

tag = dict(fontsize=9.2, ha="left", va="top")
axa.text(0.03, 0.975, "(a)", transform=axa.transAxes, **tag)
axb.text(0.015, 0.975, "(b)", transform=axb.transAxes, **tag)
axc.text(0.015, 0.93, "(c)", transform=axc.transAxes, **tag)

fig.savefig(dest/'sidebands.pdf',metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None},facecolor="white")
plt.close(fig)
