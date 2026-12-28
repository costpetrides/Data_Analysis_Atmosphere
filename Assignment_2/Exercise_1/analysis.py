"""Reproduce the Fourier spectra for Assignment 2, Exercise 1."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "pdf.fonttype":42, "axes.labelsize":10})

a = pd.read_csv(ROOT / "o3aliartos.csv", header=None, names=["day","O3"])
assert np.array_equal(a.day.to_numpy(), np.arange(1,336))
l = pd.read_csv(ROOT / "Likovrisi_2001.csv")
# The last row is labelled 2002, day 365, hour 2400; retain its
# position at the end of day 365, using Julian day and hour as keys.
assert len(l.query("year != 2001")) == 1
assert tuple(l.iloc[-1,:3]) == (2002,365,2400)
idx = (l.julian-1)*24 + l.hour//100-1
assert idx.is_unique and idx.between(0,8759).all()
raw = pd.Series(l.iloc[:,-1].to_numpy(), index=idx).reindex(range(8760))
assert raw.isna().sum() == 144
assert not a.O3.isna().any()
# Following the assignment instructions, apply the FFT to the 8616
# available observations in chronological row order without gap filling.
# The calendar-indexed series "raw" is only used for the time-series plot.
x = l.iloc[:, -1].to_numpy(dtype=float)
assert len(x) == 8616 and np.isfinite(x).all()
assert idx.is_monotonic_increasing

def spectrum(y):
    y = np.asarray(y, dtype=float)
    n = len(y)
    z = y-y.mean()
    h = np.fft.rfft(z)[1:]
    k = np.arange(1,len(h)+1)
    c = 2*np.abs(h)/n
    energy = 2*np.abs(h)**2/n
    if n%2 == 0:
        c[-1] /= 2
        energy[-1] /= 2
    r = energy / np.sum(z*z)
    np.testing.assert_allclose(r.sum(), 1, atol=1e-12)
    return pd.DataFrame({"k":k, "omega":2*np.pi*k/n, "T":n/k,
                         "C":c, "R2":r})

def plot_spectrum(s, unit, filename, marks):
    fig, axes = plt.subplots(2,1,figsize=(7.1,5.1),layout="constrained")
    floor = 10**np.floor(np.log10(s.R2.min()))
    for ax, col, label in [(axes[0],"omega",rf"$\omega_k$ (rad/{unit})"),
                           (axes[1],"T",rf"$T_k$ ({unit})")]:
        ax.vlines(s[col], floor, s.R2, color="#306b8a", lw=.65, alpha=.75)
        ax.set(xscale="log",yscale="log",xlabel=label,ylabel=r"$R_k^2$",
               ylim=(floor,1.3))
        ax.grid(True,which="major",alpha=.22)
        for k, name in marks:
            p=s.loc[s.k.eq(k)].iloc[0]
            ax.scatter(p[col],p.R2,color="#b04b25",s=18,zorder=3)
            # Label positions staggered where periods are close.
            offset = (-4,9) if name in ("335 d","359 d") else (5,8)
            align = "right" if name in ("335 d","359 d") and col=="T" else "left"
            if col=="omega" and name in ("335 d","359 d"):
                offset=(5,8)
            if name == "8 h":
                offset = (5,-11) if col == "omega" else (-5, 6)
                align = "left" if col == "omega" else "right"
            elif name == "12 h" and col == "T":
                offset = (4,8)
            ax.annotate(name,(p[col],p.R2),xytext=offset,textcoords="offset points",
                        fontsize=8,ha=align,color="#813616")
        ax.margins(x=.08)
    fig.savefig(FIG/filename,bbox_inches="tight")
    plt.close(fig)

sa, sl = spectrum(a.O3), spectrum(x)
plot_spectrum(sa,"day","aliartos_spectrum.pdf",[(1,"335 d"),(2,"167.5 d"),(6,"55.8 d"),(18,"18.6 d")])
plot_spectrum(sl,"h","likovrisi_spectrum.pdf",[(1,"359 d"),(359,"24 h"),(718,"12 h"),(1077,"8 h")])

fig,axes=plt.subplots(2,1,figsize=(7.1,3.8),layout="constrained")
axes[0].plot(a.day,a.O3,color="#306b8a",lw=.8)
axes[0].set(xlabel="Day index",ylabel=r"$O_3$ ($\mu$g/m$^3$)",title="Aliartos – daily observations")
axes[1].plot(np.arange(8760)/24+1,raw,color="#306b8a",lw=.45)
for day in sorted(set(range(1,366))-set(l.julian)):
    axes[1].axvspan(day,day+1,color="#b04b25",alpha=.27,lw=0)
axes[1].set(xlabel="Julian day",ylabel=r"$O_3$ ($\mu$g/m$^3$)",title="Likovrisi – hourly observations")
for ax in axes: ax.grid(alpha=.2)
fig.savefig(FIG/"timeseries.pdf",bbox_inches="tight")
plt.close(fig)

for name,s in [("Aliartos",sa),("Likovrisi",sl)]:
    print(name)
    print(s.nlargest(10,"R2").to_string(index=False,float_format=lambda x:f"{x:.8g}"))
    print("R2 sum",s.R2.sum())
print("Missing days",sorted(set(range(1,366))-set(l.julian)))
print("Missing percentage",raw.isna().mean()*100)
print("Daily harmonics")
print(sl.loc[sl.k.isin([359,718,1077])].to_string(index=False))
print("Daily harmonics R2", sl.loc[sl.k.isin([359,718,1077]),"R2"].sum())
print("Observed mean/std", a.O3.mean(),a.O3.std(),raw.mean(),raw.std())
