from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

plt.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix",
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 8.8,
    "axes.labelsize": 9.2, "xtick.labelsize": 8.6, "ytick.labelsize": 8.6,
    "legend.fontsize": 8.5, "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})

root=Path(__file__).resolve().parents[1]
out=root/'build/figures'
out.mkdir(parents=True,exist_ok=True)
d = np.genfromtxt(root/'data/mission.csv', names=True, delimiter=",")
t = np.asarray(d["t"], float)                      # days remaining, decreasing
LAB = ["002", "102", "003", "103", "011", "202", "203", "111"]
BLUE, ORANGE, INK = "#1b5989", "#ba4320", "#1c2b3e"

fig = plt.figure(figsize=(7.05, 3.91))
gs = fig.add_gridspec(2, 1, height_ratios=[1.4, 1.0], hspace=0.245,
                      left=0.071, right=0.899, top=0.973, bottom=0.111)
ax = fig.add_subplot(gs[0])
bx = fig.add_subplot(gs[1], sharex=ax)

# square-root clock: years and the last days are both resolved
fwd = lambda x: np.sqrt(np.clip(x, 0.0, None))
inv = lambda x: np.asarray(x, float) ** 2
ax.set_xscale("function", functions=(fwd, inv))
ax.set_xlim(t.max(), 0.0)
YR = 365.25
ticks = [4 * YR, 3 * YR, 2 * YR, YR, 180, 90, 30, 10, 0]
ax.set_xticks(ticks)
ax.set_xticklabels(["4 yr", "3 yr", "2 yr", "1 yr", "180 d", "90 d", "30 d", "10 d", "0"])
ax.set_xticks([270, 135, 60, 20, 5, 1], minor=True)
plt.setp(ax.get_xticklabels(), visible=False)


def cfrac(w):
    w = np.nan_to_num(np.asarray(w, float))
    c = np.cumsum(w)
    return c / c[-1]


# (a) harmonic frequency tracks; thick = central 80% of that line's SNR^2
ptot = np.array([np.nansum(d["p" + L]) for L in LAB])
ends = []
for L, P in zip(LAB, ptot):
    f = np.asarray(d["f" + L], float)
    c = cfrac(d["p" + L])
    s = np.sqrt(P / ptot.max())
    ax.plot(t, f, color="0.62", lw=0.55, zorder=2, solid_capstyle="butt")
    m = (c >= 0.10) & (c <= 0.90)
    ax.plot(t[m], f[m], color=INK, lw=.82 + 1.86 * s, zorder=3, solid_capstyle="butt")
    ax.plot(np.interp(0.5, c, t), np.interp(0.5, c, f), "o", ms=2.66 + 1.8 * s,
            mfc="white", mec=INK, mew=0.8, zorder=4)
    ends.append(f[-1])
ax.set_yscale("log")
ax.set_ylim(0.8, 19.0)
ax.set_ylabel("Harmonic frequency (mHz)",labelpad=1.)
ax.set_yticks([1, 2, 5, 10])
ax.set_yticklabels(["1", "2", "5", "10"])
ax.tick_params(top=False, which="both")

# direct labels (n,k,m) at the end of each track, spread to avoid overlap
ly = np.log10(np.array(ends))
order = np.argsort(ly)
pos = ly[order].copy()
GAP = 0.0900
for i in range(1, len(pos)):
    pos[i] = max(pos[i], pos[i - 1] + GAP)
pos += ly.mean() - pos.mean()
pos += min(0.0, np.log10(16.9) - pos[-1])
tr = blended_transform_factory(ax.transAxes, ax.transData)
for j, i in enumerate(order):
    n, k, m_ = LAB[i]
    ax.plot([1.,1.027],[ends[i],10**pos[j]],transform=tr,c='#727e86',lw=.49,clip_on=False)
    ax.text(1.034,10**pos[j],f"({n},{k},{m_})",transform=tr,va="center",ha="left",fontsize=8.24,color=INK)
ax.text(1.034, 10 ** (pos[0] - 1.25 * GAP), r"$(n,k,m)$", transform=tr,
        va="center", ha="left", fontsize=8.4, color="0.3")

# where the short return is told apart from Kerr: central 80% of distance^2
cs = cfrac(d["short2"])
q10, q50, q90 = (np.interp(q, cs, t) for q in (0.10, 0.50, 0.90))
for a in (ax, bx):
    a.axvspan(q10, q90, color=BLUE, alpha=0.11, lw=0, zorder=0)
    a.axvline(q50, color=BLUE, lw=0.7, alpha=0.75, zorder=1)
    a.axvline(90, color="0.45", lw=0.5, ls=(0, (2, 2)), zorder=1)

# data gaps (zero-weight epochs)
gap = np.nan_to_num(np.asarray(d["rho2"], float)) == 0
ax.vlines(t[gap], 0.972, 1.0, transform=blended_transform_factory(ax.transData, ax.transAxes),
          color="0.35", lw=0.6, zorder=5)

ax.text(0.012, 0.925, "(a)", transform=ax.transAxes, va="center")

# (b) where each observatory collects the signal vs where the returns separate
tot = lambda k: float(np.sqrt(np.nansum(d[k])))
for key, name, col, ls in (("lisa", "LISA", "#111111", "-"),
                           ("taiji", "Taiji-p", "#67467a", (0, (5, 1.6))),
                           ("tianqin", "TianQin", "#1b8a6b", (0, (1.2, 1.2)))):
    bx.plot(t, cfrac(d[key]), color=col, lw=1.2, ls=ls,
            label=name)
bx.plot(t, cfrac(d["short2"]), color=BLUE, lw=1.7,
        label=r"Short return")
bx.plot(t, cfrac(d["broad2"]), color=ORANGE, lw=1.7, ls=(0, (4, 1.5)),
        label=r"Extended return")
bx.set_ylim(-0.03, 1.03)
bx.set_yticks([0, 0.5, 1])
bx.set_yticks([0.25, 0.75], minor=True)
bx.set_ylabel("Cumulative fraction")
bx.set_xlabel("Time before the end of the observation",labelpad=1.)
bx.text(0.012, 0.89, "(b)", transform=bx.transAxes, va="center")
bx.legend(loc="lower center", bbox_to_anchor=(0.5, 1.035), ncol=5, frameon=False,
          handlelength=2.3, columnspacing=1.4, labelspacing=0.25, borderaxespad=0.2)

print('short return central 80% in days',q10,q50,q90)
print('fractions over the final 90 days', [(key,round(d[key][t<=90].sum()/d[key].sum(),6))for key in ['lisa','taiji','tianqin','short2','broad2']])
fig.savefig(out/'mission.pdf',facecolor='white',metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
plt.close(fig)
