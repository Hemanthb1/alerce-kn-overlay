#!/usr/bin/env python
"""
Overlay an AT2017gfo (GW170817 kilonova) template on ZTF light curves from ALeRCE.

For each object it:
  1. fetches detections and non-detections from ALeRCE (cached locally),
  2. fits the template with two free parameters: merger time t0 (0.5-7 d before
     first detection) and a vertical offset mu (an effective distance modulus),
  3. checks the fit against ZTF non-detections and late-time detections,
  4. writes one PDF page per object plus a ranked summary CSV.

Usage:
    pip install alerce pandas numpy matplotlib
    python kn_overlay.py --url "https://alerce.online/?oid=ZTF18...&oid=..."
    python kn_overlay.py --oids oids.txt          # one oid per line
    python kn_overlay.py --url "..." --template my_at2017gfo.csv

Custom template CSV columns: phase_d, band (g/r), absmag
"""
import argparse
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ---------------------------------------------------------------------------
# AT2017gfo template: APPROXIMATE g/r AB absolute magnitudes vs days since merger,
# read off the Villar et al. (2017) compiled light curve, converted with
# mu = 33.05 (40.7 Mpc) and Milky Way extinction A_g = 0.38, A_r = 0.26.
# Use --template to supply properly binned data from the published compilation.
# ---------------------------------------------------------------------------
_T = np.array([0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 10.5])
_APP = {
    "g": np.array([17.35, 17.45, 17.70, 18.20, 18.80, 19.40, 20.40, 21.10,
                   21.70, 22.20, 22.60, 22.95, 23.50]),
    "r": np.array([17.30, 17.30, 17.45, 17.80, 18.20, 18.55, 19.20, 19.70,
                   20.20, 20.60, 21.00, 21.40, 22.00]),
}
_MU_GFO, _A = 33.05, {"g": 0.38, "r": 0.26}
DEFAULT_TEMPLATE = {b: (_T.copy(), _APP[b] - _MU_GFO - _A[b]) for b in "gr"}

FID2BAND = {1: "g", 2: "r", 3: "i", "g": "g", "r": "r", "i": "i"}
COLORS = {"g": "tab:green", "r": "tab:red"}
SYS_ERR = 0.10       # mag added in quadrature (template + calibration)
FIT_WINDOW = 10.0    # days after first detection used in the fit
LATE_CUT = 15.0      # detections later than this argue strongly against a KN


def load_template(path):
    if path is None:
        return DEFAULT_TEMPLATE
    df = pd.read_csv(path)
    out = {}
    for b in "gr":
        s = df[df.band == b].sort_values("phase_d")
        out[b] = (s.phase_d.to_numpy(float), s.absmag.to_numpy(float))
    return out


def interp_extrap(x, xp, fp):
    """Linear interpolation with linear extrapolation at both ends."""
    y = np.interp(x, xp, fp)
    lo, hi = x < xp[0], x > xp[-1]
    y[lo] = fp[0] + (x[lo] - xp[0]) * (fp[1] - fp[0]) / (xp[1] - xp[0])
    y[hi] = fp[-1] + (x[hi] - xp[-1]) * (fp[-1] - fp[-2]) / (xp[-1] - xp[-2])
    return y


# ---------------------------------------------------------------------------
# Data access
# ---------------------------------------------------------------------------
def _pick(df, *names):
    for n in names:
        if n in df.columns:
            return df[n]
    raise KeyError(f"none of {names} in columns {list(df.columns)}")


def _query(fn, oid):
    try:
        return fn(oid, format="pandas", survey="ztf")
    except TypeError:                     # older client without `survey`
        return fn(oid, format="pandas")


def fetch(client, oid, cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    fd = os.path.join(cache_dir, f"{oid}_det.csv")
    fn = os.path.join(cache_dir, f"{oid}_nondet.csv")
    if os.path.exists(fd):
        det = pd.read_csv(fd)
        nd = pd.read_csv(fn) if os.path.exists(fn) else pd.DataFrame()
        return det, nd

    raw = _query(client.query_detections, oid)
    det = pd.DataFrame({
        "mjd": _pick(raw, "mjd"),
        "band": _pick(raw, "fid", "band").map(FID2BAND),
        "mag": _pick(raw, "magpsf", "mag"),
        "err": _pick(raw, "sigmapsf", "e_mag"),
    }).dropna()
    try:
        rnd = _query(client.query_non_detections, oid)
        nd = pd.DataFrame({
            "mjd": _pick(rnd, "mjd"),
            "band": _pick(rnd, "fid", "band").map(FID2BAND),
            "lim": _pick(rnd, "diffmaglim"),
        }).dropna()
    except Exception:
        nd = pd.DataFrame(columns=["mjd", "band", "lim"])
    det.to_csv(fd, index=False)
    nd.to_csv(fn, index=False)
    return det, nd


# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------
def fit_template(det, nd, tmpl):
    det = det[det.band.isin(["g", "r"])].sort_values("mjd")
    if len(det) == 0:
        return None
    t_first = det.mjd.min()
    win = det[det.mjd <= t_first + FIT_WINDOW]
    if len(win) < 2:
        return dict(t_first=t_first, n_fit=len(win), status="too few points")

    w = 1.0 / (win.err.to_numpy() ** 2 + SYS_ERR ** 2)
    best = None
    for dt in np.arange(0.5, 7.0001, 0.05):
        t0 = t_first - dt
        model = np.empty(len(win))
        for b in "gr":
            m = (win.band == b).to_numpy()
            if m.any():
                model[m] = interp_extrap(win.mjd.to_numpy()[m] - t0, *tmpl[b])
        r = win.mag.to_numpy() - model
        mu = np.sum(w * r) / np.sum(w)
        chi2 = np.sum(w * (r - mu) ** 2)
        if best is None or chi2 < best[0]:
            best = (chi2, t0, mu)

    chi2, t0, mu = best
    dof = max(len(win) - 2, 1)

    # non-detections after t0 that the fitted template says should be detections
    n_viol = 0
    if len(nd):
        ndw = nd[(nd.mjd > t0) & (nd.mjd < t_first) & nd.band.isin(["g", "r"])]
        for b in "gr":
            s = ndw[ndw.band == b]
            if len(s):
                pred = interp_extrap(s.mjd.to_numpy() - t0, *tmpl[b]) + mu
                n_viol += int(np.sum(pred < s.lim.to_numpy() - 0.3))

    return dict(
        t_first=t_first, t0=t0, mu=mu, chi2=chi2, chi2_red=chi2 / dof,
        n_fit=len(win), n_late=int((det.mjd > t_first + LATE_CUT).sum()),
        duration_d=det.mjd.max() - t_first, n_nondet_violations=n_viol,
        D_eff_Mpc=10 ** ((mu + 5) / 5) / 1e6, status="ok",
    )


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def plot_object(pdf, oid, det, nd, fit, tmpl):
    fig, ax = plt.subplots(figsize=(8, 5))
    t_ref = fit["t_first"]
    lo, hi = -3, LATE_CUT

    for b in "gr":
        s = det[(det.band == b) & (det.mjd - t_ref).between(lo, hi)]
        ax.errorbar(s.mjd - t_ref, s.mag, s.err, fmt="o", color=COLORS[b],
                    label=f"ZTF {b}", ms=5)
        if len(nd):
            u = nd[(nd.band == b) & (nd.mjd - t_ref).between(lo, hi)]
            ax.plot(u.mjd - t_ref, u.lim, "v", color=COLORS[b], alpha=0.3, ms=5)
        if fit.get("status") == "ok":
            ph = np.linspace(tmpl[b][0][0], tmpl[b][0][-1], 200)
            ax.plot(ph + fit["t0"] - t_ref, np.interp(ph, *tmpl[b]) + fit["mu"],
                    "--", color=COLORS[b], lw=1.5, label=f"AT2017gfo {b}")

    if fit.get("status") == "ok":
        ax.axvline(fit["t0"] - t_ref, color="k", ls=":", lw=1)
        title = (f"{oid}   chi2/dof={fit['chi2_red']:.2f}   mu={fit['mu']:.2f} "
                 f"(D_eff~{fit['D_eff_Mpc']:.0f} Mpc)\n"
                 f"t0 = first det - {t_ref - fit['t0']:.2f} d   "
                 f"late dets(>{LATE_CUT:.0f} d)={fit['n_late']}   "
                 f"non-det conflicts={fit['n_nondet_violations']}")
    else:
        title = f"{oid}   {fit.get('status')}"
    ax.set_title(title, fontsize=9)
    ax.set_xlim(lo, hi)
    ax.invert_yaxis()
    ax.set_xlabel("Days since first ZTF detection")
    ax.set_ylabel("Difference mag (AB)")
    ax.legend(fontsize=8, loc="best")

    # inset: full light curve
    ins = ax.inset_axes([0.70, 0.06, 0.28, 0.28])
    for b in "gr":
        s = det[det.band == b]
        ins.plot(s.mjd - t_ref, s.mag, ".", color=COLORS[b], ms=2)
    ins.axvspan(lo, hi, color="grey", alpha=0.2)
    ins.invert_yaxis()
    ins.tick_params(labelsize=6)
    ins.set_title("full LC", fontsize=6)

    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", help="ALeRCE explorer URL containing oid=... params")
    ap.add_argument("--oids", help="text file with one oid per line")
    ap.add_argument("--template", help="CSV with phase_d, band, absmag")
    ap.add_argument("--cache", default="alerce_cache")
    ap.add_argument("--out", default="kn_overlay")
    args = ap.parse_args()

    oids = []
    if args.url:
        oids += re.findall(r"oid=(ZTF\w+)", args.url)
    if args.oids:
        oids += [l.strip() for l in open(args.oids) if l.strip()]
    oids = list(dict.fromkeys(oids))
    if not oids:
        ap.error("give --url or --oids")
    print(f"{len(oids)} objects")

    from alerce.core import Alerce
    client = Alerce()
    tmpl = load_template(args.template)

    rows, pages = [], []
    for i, oid in enumerate(oids, 1):
        try:
            det, nd = fetch(client, oid, args.cache)
            fit = fit_template(det, nd, tmpl)
            if fit is None:
                print(f"[{i}/{len(oids)}] {oid}: no g/r detections")
                continue
            rows.append(dict(oid=oid, **fit))
            pages.append((oid, det, nd, fit))
            print(f"[{i}/{len(oids)}] {oid}: {fit.get('status')} "
                  f"chi2/dof={fit.get('chi2_red', np.nan):.2f}")
        except Exception as e:
            print(f"[{i}/{len(oids)}] {oid}: ERROR {e}")

    summ = pd.DataFrame(rows)
    if "chi2_red" in summ:
        summ = summ.sort_values(["n_late", "n_nondet_violations", "chi2_red"],
                                na_position="last")
    summ.to_csv(f"{args.out}_summary.csv", index=False)

    order = {o: k for k, o in enumerate(summ.oid)}
    pages.sort(key=lambda p: order.get(p[0], 1e9))
    with PdfPages(f"{args.out}.pdf") as pdf:
        for oid, det, nd, fit in pages:
            plot_object(pdf, oid, det, nd, fit, tmpl)
    print(f"wrote {args.out}.pdf and {args.out}_summary.csv")


if __name__ == "__main__":
    main()
