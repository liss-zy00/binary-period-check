"""Folds ZTF photometry of three binaries at the published and at the measured period, and refines the measured one.
Downloads the light curves from IRSA on the first run. Writes ../results/periods.csv and ../figures/folded.png"""
import os, urllib.request
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
# name: RA, Dec (J2000, deg), published period (d), starting guess (d), number of harmonics
S = {"OZ Dra": (201.84746, 65.48172, .136647, .13676, 8), "BS Tri": (32.37425, 28.54150, .0668501, .06687, 8),
     "SDSS J115857.33+152921.4": (179.73887, 15.48928, .06666328, .36006, 2)}


def load(name, ra, dec):
    p = os.path.join(H, "ztf_" + name.replace(" ", "_") + ".csv")
    if not os.path.exists(p):
        urllib.request.urlretrieve(f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra}+{dec}+0.0006&BAD_CATFLAGS_MASK=32768&FORMAT=csv", p)
    d = pd.read_csv(p); d = d[(d.catflags == 0) & (d.groupby("oid").mag.transform("size") > 20)]
    y = (d.mag - d.groupby("oid").mag.transform("median")).values
    return d.hjd.values, np.clip(y, *np.percentile(y, [.5, 99.8]))


def power(t, y, f, K):
    """Fraction of the variance explained by a Fourier series of K harmonics."""
    Y = y - y.mean(); out = np.empty(len(f))
    for a, fr in enumerate(f):
        ph = 2 * np.pi * ((t - t[0]) * fr % 1)
        X = np.stack([np.ones_like(ph)] + [g(k * ph) for k in range(1, K + 1) for g in (np.cos, np.sin)], 1)
        out[a] = np.linalg.lstsq(X.T @ X, X.T @ Y, rcond=None)[0] @ (X.T @ Y)
    return out / (Y @ Y)


def refine(t, y, P, K):
    T = np.ptp(t); f = np.linspace(1 / P - 2.5 / T, 1 / P + 2.5 / T, 251); f0 = f[power(t, y, f, K).argmax()]
    g = np.linspace(f0 - .3 / T, f0 + .3 / T, 61); best = g[power(t, y, g, K).argmax()]
    night = np.floor(t); u = np.unique(night); ix = {k: np.where(night == k)[0] for k in u}; rng = np.random.default_rng(0)
    B = [g[power(t[s], y[s], g, K).argmax()] for s in (np.concatenate([ix[k] for k in rng.choice(u, len(u))]) for _ in range(40))]
    return 1 / best, max(np.std(B), g[1] - g[0]) / best**2


rows = []; fig, ax = plt.subplots(3, 2, figsize=(10, 8.6), dpi=140, sharex=True)
for r, (name, (ra, dec, Pp, Pg, K)) in enumerate(S.items()):
    t, y = load(name, ra, dec); P, e = refine(t, y, Pg, K)
    q = [power(t, y, np.linspace(1 / p - 1 / np.ptp(t), 1 / p + 1 / np.ptp(t), 41), K).max() for p in (Pp, P)]
    rows.append(dict(name=name, published_d=Pp, measured_d=round(P, 8), error_d=float(f"{e:.1e}"), n_points=len(t), explained_at_published=round(q[0], 3), explained_at_measured=round(q[1], 3)))
    lim = np.percentile(y, [2, 98]) if K == 2 else np.percentile(y, [1, 99.5])
    for c, (p, lab) in enumerate(((Pp, "published"), (P, "measured"))):
        ph = (t - t[0]) / p % 1; b = np.array([np.median(y[(ph * 30).astype(int) == k]) for k in range(30)]); x = (np.arange(60) + .5) / 30
        a = ax[r, c]; a.plot(np.r_[ph, ph + 1], np.r_[y, y], ".", ms=1.2, color="#b9c4cf"); a.plot(x, np.r_[b, b], "o-", ms=3, lw=1.3, color="#2a78d6" if c else "#eb6834")
        a.set_ylim(lim[1] * 1.15, lim[0] * 1.3); a.set_title(f"{name}, {lab}: {p:.7f} d", loc="left", fontsize=9.5); a.grid(alpha=.25, lw=.6); [a.spines[s].set_visible(False) for s in ("top", "right")]
        if c == 0: a.set_ylabel("Change (mag)")
        if r == 2: a.set_xlabel("Phase")
fig.tight_layout(); fig.savefig(os.path.join(H, "figures", "folded.png")); R = pd.DataFrame(rows); R.to_csv(os.path.join(H, "results", "periods.csv"), index=False); print(R.to_string())
