#!/usr/bin/env python3
"""Reference-shape reconstruction of open-channel velocity from four Doppler
flowmeters and GMCM-1 surveys.

Python version of reference_shape_reconstruction.m. Both versions use the same
data, the same parameters and the same steps, and give the same numbers.

    python reference_shape_reconstruction.py                       # original_water_dataset.csv next to this file
    python reference_shape_reconstruction.py data.csv Results_py   # explicit input and output
    python reference_shape_reconstruction.py --no-animation        # skip the 3D animation

Steps
  1. Data audit and cleaning (stages S1a, S1b, S2, S3, S4) with removal counts
  2. Synchronisation check by pairwise cross-correlation
  3. Reference transverse shape from the 7 April 2025 GMCM-1 survey
  4. Reconstruction and independent validation against the 12 June 2025
     GMCM-1 survey (no scaling factors)
  5. Two-fold spatial-sampling test (PCHIP and linear) and screening
     uncertainty budget
  6. Sensitivity analysis, baseline corrections, bootstrap intervals,
     indicative discharge
  7. Figures (one file per panel, PNG 600 dpi + vector PDF), tables, summary
  8. 3D animation of the reconstructed field (visualisation only)

Requirements: Python >= 3.9, numpy, pandas, scipy, matplotlib;
ffmpeg for MP4 output of the animation (otherwise a GIF is written).
"""
from __future__ import annotations

import argparse
import itertools
from math import lgamma

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib import animation, font_manager
from matplotlib.colors import LinearSegmentedColormap

# =============================== SETTINGS ===================================
V_MIN, V_MAX = 0.02, 2.0          # m/s, instrument range (Table 1, POTOK-100F)
H_MIN, H_MAX = 0.0, 5000.0        # mm, instrument range
MAD_WINDOW = 25                   # samples (25 x 10 min = 250 min), Equation (2)
MAD_K = 3.0                       # threshold, multiples of 1.4826*MAD
SWAP_THRESHOLD = 10.0             # m/s; above = discharge written to the velocity field
MAX_LAG = 12                      # samples (+/- 2 h)
SYNC_START = pd.Timestamp("2025-04-03")
SYNC_END = pd.Timestamp("2025-06-12 11:50:00")

B = 47.6                                          # bottom width, m
Y_S = np.array([5.95, 17.85, 29.75, 41.65])       # sensor centre lines from left toe, m
Y_V = (np.arange(1, 9) - 0.5) / 8 * B             # 8 GMCM-1 verticals at strip centres, m

CAL_DATE = pd.Timestamp("2025-04-07")
VAL_DATE = pd.Timestamp("2025-06-12")
VAL_WIN = (pd.Timestamp("2025-06-12 00:00"), pd.Timestamp("2025-06-12 11:50"))

FONT_SIZE = 16
COL = np.array([[0.106, 0.392, 0.745],   # D1 dark blue
                [0.851, 0.325, 0.118],   # D2 dark orange
                [0.000, 0.541, 0.431],   # D3 dark teal
                [0.600, 0.420, 0.000]])  # D4 dark ochre
C_BEFORE = (0.106, 0.392, 0.745)
C_AFTER = (0.851, 0.325, 0.118)
GREY = (0.35, 0.35, 0.35)
DIMLESS = "(–)"                    # marks dimensionless / categorical axes
SENS = ["D1", "D2", "D3", "D4"]

# ============================ REFERENCE DATA ================================
# GMCM-1 survey, 7 April 2025. Rows: surface, 0.8, 0.6, 0.2, near bed
# (relative height above the bed, z/h). Columns: verticals V1..V8. Velocity, m/s.
T2 = np.array([[1.157, 1.223, 1.142, 1.391, 1.329, 1.249, 1.297, 1.279],
               [1.003, 1.296, 1.116, 1.217, 1.279, 1.201, 1.244, 1.222],
               [0.883, 1.130, 1.185, 1.021, 1.243, 1.149, 1.183, 1.174],
               [0.711, 1.046, 1.005, 0.970, 0.955, 0.998, 1.017, 1.001],
               [0.566, 0.906, 0.866, 0.930, 0.863, 0.933, 0.934, 0.931]])
Z_T2 = np.array([1.0, 0.8, 0.6, 0.2, 0.0])
# GMCM-1 survey, 12 June 2025, verticals at sensors D1..D4, four points each. Velocity, m/s.
G12 = np.array([[1.48, 1.47, 1.20, 0.99],
                [1.42, 1.36, 1.31, 1.13],
                [1.77, 1.68, 1.50, 1.23],
                [1.80, 1.72, 1.59, 1.40]])
REF12 = G12.mean(axis=1)                         # depth-mean velocity at D1..D4
GMCM_U = REF12 * (6 - REF12) / 100               # GMCM-1 permissible error, +/-(6 - V) %


# ============================== HELPERS =====================================
def pchip(x, y, xq):
    return PchipInterpolator(np.asarray(x, float), np.asarray(y, float))(np.asarray(xq, float))


def movmedian(x, win):
    """MATLAB movmedian: centred window, truncated at the ends."""
    return pd.Series(x).rolling(win, center=True, min_periods=1).median().to_numpy()


def mad_flags(x, ok, win, k):
    flags = np.zeros(x.shape, bool)
    idx = np.flatnonzero(ok)
    if idx.size < 5:
        return flags
    s = x[idx]
    med = movmedian(s, win)
    mad = movmedian(np.abs(s - med), win)
    sig = 1.4826 * mad
    f = (np.abs(s - med) > k * sig) & (sig > 0)
    flags[idx[f]] = True
    return flags


def lagged_corr(x, y, lag):
    if lag >= 0:
        p, q = x[:len(x) - lag], y[lag:]
    else:
        p, q = x[-lag:], y[:len(y) + lag]
    m = ~(np.isnan(p) | np.isnan(q))
    if m.sum() < 30:
        return np.nan
    return np.corrcoef(p[m], q[m])[0, 1]


def window_estimates(t, vel_c, win, shape):
    inside = (t >= win[0]) & (t <= win[1]) & ~np.isnan(vel_c).any(axis=1)
    before = vel_c[inside]
    after = before.mean(axis=1, keepdims=True) * shape
    return before, after, int(inside.sum()), t[inside]


def prctile_simple(x, p):
    """Percentile with linear interpolation, identical to the MATLAB helper."""
    x = np.sort(np.ravel(x)); n = x.size
    r = p / 100 * (n - 1)
    lo, hi = int(np.floor(r)), int(np.ceil(r))
    return x[lo] + (r - lo) * (x[hi] - x[lo])


def gammaln(a):
    return np.vectorize(lgamma)(np.asarray(a, float))


def boot_mean_ci(x):
    """Exact 95 % percentile bootstrap interval of the mean of x.

    All n^n resamples with replacement are represented by the C(2n-1, n-1)
    distinct count vectors c (stars and bars), each with multinomial weight
    n! / prod(c_k!) / n^n. The interval is [first mean with cumulative weight
    >= 0.025, first mean with cumulative weight >= 0.975]; identical to the
    MATLAB helper boot_mean_ci.
    """
    x = np.asarray(x, float).ravel(); n = x.size
    bars = np.array(list(itertools.combinations(range(1, 2 * n), n - 1)))
    c = np.diff(np.hstack([np.zeros((len(bars), 1), int), bars, np.full((len(bars), 1), 2 * n)]), axis=1) - 1
    logw = gammaln(n + 1) - gammaln(c + 1).sum(1) - n * np.log(n)
    w = np.exp(logw)
    m = c @ x / n
    o = np.argsort(m, kind="stable"); m, w = m[o], np.cumsum(w[o])
    return m[np.argmax(w >= 0.025)], m[np.argmax(w >= 0.975)]


def metrics(est, ref):
    est, ref = np.asarray(est, float), np.asarray(ref, float)
    e = est - ref
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.corrcoef(est, ref)[0, 1]
    return dict(MAPE=np.mean(np.abs(e) / ref) * 100, MAE=np.mean(np.abs(e)),
                RMSE=np.sqrt(np.mean(e ** 2)), Bias=np.mean(e), r=r)


def gapped(t, y, gap_min=30):
    """Insert NaN where the record has a gap longer than gap_min, so lines are not bridged."""
    ok = ~np.isnan(y)
    t, y = t[ok], y[ok]
    if t.size == 0:
        return t, y
    br = np.r_[False, np.diff(t) / np.timedelta64(1, "m") > gap_min]
    tt = np.insert(t.astype("datetime64[ns]"), np.flatnonzero(br), t[np.flatnonzero(br) - 1] + np.timedelta64(1, "m"))
    yy = np.insert(y, np.flatnonzero(br), np.nan)
    return tt, yy


# ============================ FIGURE STYLE ==================================
def apply_style():
    names = {f.name for f in font_manager.fontManager.ttflist}
    for fam in ("Palatino Linotype", "Palatino", "TeX Gyre Pagella", "P052", "URW Palladio L"):
        if fam in names:
            break
    else:
        fam = "serif"
        print('Warning: Palatino Linotype is not installed; a generic serif font is used.')
    if fam != "Palatino Linotype":
        print(f'Note: "Palatino Linotype" not found, using "{fam}".')
    plt.rcParams.update({
        "font.family": fam, "font.size": FONT_SIZE, "axes.titlesize": FONT_SIZE,
        "axes.labelsize": FONT_SIZE, "xtick.labelsize": FONT_SIZE, "ytick.labelsize": FONT_SIZE,
        "legend.fontsize": FONT_SIZE, "legend.frameon": False, "axes.grid": True,
        "grid.color": (0.85, 0.85, 0.85), "axes.linewidth": 0.8, "xtick.direction": "out",
        "ytick.direction": "out", "figure.facecolor": "w", "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
        "mathtext.fontset": "custom", "mathtext.rm": fam, "mathtext.it": f"{fam}:italic",
        "mathtext.bf": f"{fam}:bold", "mathtext.sf": fam, "mathtext.cal": fam, "mathtext.tt": fam,
    })


CM = 1 / 2.54


def new_fig(w, h):
    fig, ax = plt.subplots(figsize=(w * CM, h * CM))
    return fig, ax


def save_fig(fig, base):
    fig.savefig(f"{base}.png", dpi=600, bbox_inches="tight")
    fig.savefig(f"{base}.pdf", bbox_inches="tight")
    plt.close(fig)


def time_axis(ax):
    hc = ax.axvline(CAL_DATE, ls="--", color=GREY, lw=1.2)
    hv = ax.axvline(VAL_DATE, ls="-.", color=GREY, lw=1.2)
    ax.set_xlim(pd.Timestamp("2025-04-01"), pd.Timestamp("2026-04-01"))
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[4, 6, 8, 10, 12, 2]))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    ax.set_xlabel("Date (month, year)")
    return hc, hv


def put_legend(ax, handles, labels):
    ax.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)


# =============================== FIGURES ====================================
def fig_records(t, vel, dep, is_corr, prefix):
    """Figure 5 (is_corr=True): record after the field-mapping correction (S2) and the
    instrument-range check (S3); Figure 6 (is_corr=False): record after all stages."""
    nm = "after S2–S3" if is_corr else "after S1a–S4"
    for s in range(4):
        fig, ax = new_fig(26, 13)
        tt, yy = gapped(t, vel[:, s])
        hl, = ax.plot(tt, yy, color=COL[s], lw=0.8)
        hb = ax.axhline(V_MAX, ls=":", color=C_AFTER, lw=1.6)
        if is_corr:
            ax.axhline(V_MIN, ls=":", color=C_AFTER, lw=1.6)
            lim_lbl = "Instrument range (0.02–2 m/s)"
        else:
            lim_lbl = "Upper instrument limit (2 m/s)"
        ax.set_ylim(0, 2.2); ax.set_ylabel("Velocity (m/s)")
        hc, hv = time_axis(ax)
        put_legend(ax, [hl, hb, hc, hv], [f"D{s+1} velocity, {nm}", lim_lbl,
                   "GMCM-1 survey 7 Apr 2025 (calibration)", "GMCM-1 survey 12 Jun 2025 (validation)"])
        save_fig(fig, f"{prefix}_D{s+1}_velocity")

        fig, ax = new_fig(26, 13)
        tt, yy = gapped(t, dep[:, s])
        hl, = ax.plot(tt, yy, color=COL[s], lw=0.8)
        ax.set_ylim(0, 900); ax.set_ylabel("Water depth above sensor (mm)")
        hc, hv = time_axis(ax)
        put_legend(ax, [hl, hc, hv], [f"D{s+1} water depth, {nm}",
                   "GMCM-1 survey 7 Apr 2025 (calibration)", "GMCM-1 survey 12 Jun 2025 (validation)"])
        save_fig(fig, f"{prefix}_D{s+1}_depth")


def fig_mapping(t, vel_raw4, flow4, vel2, swap, base):
    """Figure B1: D4 velocity before, during and after the database field-mapping
    error (S2), 3 April - 10 May 2025. During the error the D4 velocity is taken from
    the discharge field, where the database had written it; the discharge values found
    in the velocity field (m3/h) are not plotted but summarised in Table B1. D2 (after
    the range check S3) is shown for comparison."""
    win = (t >= np.datetime64("2025-04-03")) & (t < np.datetime64("2025-05-10"))
    t0, t1 = pd.Timestamp(t[swap].min()), pd.Timestamp(t[swap].max())
    def series(y, m):
        y = np.where(m & win & (y >= V_MIN) & (y <= V_MAX), y, np.nan); return gapped(t, y)
    fig, ax = new_fig(26, 13)
    hs = ax.axvspan(t0, t1, color=(0.93, 0.93, 0.93), lw=0)
    h0, = ax.plot(*series(vel2, np.ones_like(swap)), color=(0.62, 0.62, 0.62), lw=0.6)
    h1, = ax.plot(*series(vel_raw4, ~swap), color=C_BEFORE, lw=0.8)
    h2, = ax.plot(*series(flow4, swap), color=C_AFTER, lw=0.8)
    ax.set_ylabel("Velocity (m/s)"); ax.set_ylim(0, 1.6)
    ax.set_xlim(pd.Timestamp("2025-04-03"), pd.Timestamp("2025-05-10"))
    ax.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO, interval=1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_xlabel("Date (day, month 2025)")
    put_legend(ax, [h1, h2, h0, hs],
               ["D4 velocity field (correct mapping)", "D4 velocity restored from the discharge field (S2)",
                "D2 velocity after S3 (for comparison)",
                f"Field-mapping error, {t0:%d %b} – {t1:%d %b %Y} ({swap.sum():,} records)"])
    save_fig(fig, base)


def fig_flow(boxes, base):
    n = len(boxes)
    fig = plt.figure(figsize=(26 * CM, 3.1 * n * CM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    ax.set_xlim(0, 1); ax.set_ylim(0, n)
    from matplotlib.patches import FancyBboxPatch
    for k, (title, body) in enumerate(boxes):
        y0 = n - (k + 1) + 0.15; h = 0.7
        ax.add_patch(FancyBboxPatch((0.04, y0), 0.92, h, boxstyle="round,pad=0,rounding_size=0.06",
                                    fc=(0.95, 0.97, 0.99), ec=C_BEFORE, lw=1.2))
        ax.text(0.5, y0 + 0.47, title, ha="center", va="center", weight="bold")
        ax.text(0.5, y0 + 0.20, body, ha="center", va="center")
        if k < n - 1:
            ax.annotate("", xy=(0.5, y0 - 0.30), xytext=(0.5, y0),
                        arrowprops=dict(arrowstyle="-|>", color=C_BEFORE, lw=1.2))
    save_fig(fig, base)


def fig_corr(R, base):
    fig, ax = new_fig(20, 16)
    cmap = LinearSegmentedColormap.from_list("bwr_d", [(0.106, 0.392, 0.745), (1, 1, 1), (0.70, 0.10, 0.10)])
    im = ax.imshow(R, cmap=cmap, vmin=-1, vmax=1)
    cb = fig.colorbar(im, ax=ax); cb.set_label(f"Pearson correlation coefficient, r {DIMLESS}")
    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{R[i, j]:.2f}", ha="center", va="center", color="w" if abs(R[i, j]) > 0.6 else "k")
    ax.set_xticks(range(4), SENS); ax.set_yticks(range(4), SENS); ax.grid(False)
    ax.tick_params(length=0)
    ax.set_xlabel(f"Sensor {DIMLESS}"); ax.set_ylabel(f"Sensor {DIMLESS}")
    save_fig(fig, base)


def fig_box(t, vel_c, base):
    inside = (t >= pd.Timestamp("2025-04-03")) & (t <= SYNC_END)
    fig, ax = new_fig(22, 16)
    for s in range(4):
        v = vel_c[inside, s]; v = v[~np.isnan(v)]
        bp = ax.boxplot(v, positions=[s + 1], widths=0.5, showfliers=False, patch_artist=True)
        for b_ in bp["boxes"]:
            b_.set(facecolor=COL[s], alpha=0.75)
        for med in bp["medians"]:
            med.set(color="k")
        ax.text(s + 1, 2.25, f"CV {v.std(ddof=1) / v.mean() * 100:.1f}%\nn = {v.size}", ha="center")
    ax.set_xticks(range(1, 5), SENS); ax.xaxis.grid(False)
    ax.set_xlim(0.4, 4.6); ax.set_ylim(0, 2.6)
    ax.set_xlabel(f"Sensor {DIMLESS}"); ax.set_ylabel("Velocity (m/s)")
    save_fig(fig, base)


def fig_one_to_one(ref, vb, va, Wb, Wa, gu, n, base):
    fig, ax = new_fig(18, 18)
    lo, hi = 1.1, 1.75
    ax.plot([lo, hi], [lo, hi], "--", color=GREY, lw=1, label="1:1 line")
    ax.errorbar(ref, vb, yerr=[vb - Wb.min(0), Wb.max(0) - vb], xerr=gu, fmt="o", color=C_BEFORE,
                mfc=C_BEFORE, ms=9, lw=1, capsize=4, label=f"Before correction (n = {n})")
    ax.errorbar(ref, va, yerr=[va - Wa.min(0), Wa.max(0) - va], xerr=gu, fmt="s", color=C_AFTER,
                mfc=C_AFTER, ms=9, lw=1, capsize=4, label=f"After correction (n = {n})")
    for s in range(4):
        ax.text(ref[s] - gu[s] - 0.008, vb[s], f"D{s+1}", ha="right", va="center")
    ax.set_aspect("equal"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("GMCM-1 velocity, 12 Jun 2025 (m/s)"); ax.set_ylabel("Doppler velocity (m/s)")
    ax.legend(loc="upper left")
    save_fig(fig, base)


def _grouped_bars(ax, data, colors, labels, width=0.8):
    k = len(data); w = width / k
    bars = []
    for i, (d, c, l) in enumerate(zip(data, colors, labels)):
        x = np.arange(1, len(d) + 1) - width / 2 + w * (i + 0.5)
        bars.append(ax.bar(x, d, w, color=c, label=l))
    return bars


def fig_signed_error(ref, vb, va, n, base):
    fig, ax = new_fig(20, 16)
    _grouped_bars(ax, [vb - ref, va - ref], [C_BEFORE, C_AFTER],
                  [f"Before correction (n = {n})", f"After correction (n = {n})"])
    ax.axhline(0, color="k", lw=1)
    ax.set_xticks(range(1, 5), SENS); ax.xaxis.grid(False)
    ax.set_xlabel(f"Sensor {DIMLESS}"); ax.set_ylabel("Signed error, Doppler − GMCM-1 (m/s)")
    ax.legend(loc="lower left")
    save_fig(fig, base)


def fig_rel_error(ref, vb, va, n, base):
    eb = np.abs(vb - ref) / ref * 100; ea = np.abs(va - ref) / ref * 100
    fig, ax = new_fig(22, 16)
    bars = _grouped_bars(ax, [eb, ea], [C_BEFORE, C_AFTER],
                         [f"Before correction, MAPE {eb.mean():.1f}% (n = {n})",
                          f"After correction, MAPE {ea.mean():.1f}% (n = {n})"])
    for bset in bars:
        for b_ in bset:
            ax.text(b_.get_x() + b_.get_width() / 2, b_.get_height() + 0.4, f"{b_.get_height():.1f}",
                    ha="center", va="bottom")
    ax.set_xticks(range(1, 5), SENS); ax.xaxis.grid(False); ax.set_ylim(0, 34)
    ax.set_xlabel(f"Sensor {DIMLESS}"); ax.set_ylabel("Absolute relative error (%)")
    ax.legend(loc="upper left")
    save_fig(fig, base)


def fig_profile(prof, ref, vb, va, Wb, Wa, gu, n, ci, base):
    yy = np.linspace(Y_V[0], Y_V[-1], 300)
    sc = pchip(Y_V, prof, yy) / pchip(Y_V, prof, Y_S).mean()
    fig, ax = new_fig(30, 18)
    ax.plot(yy, vb.mean() * sc, "-", color=C_AFTER, lw=2, label="Reconstructed profile (7 Apr shape × Doppler mean)")
    ax.errorbar(Y_S, vb, yerr=[vb - Wb.min(0), Wb.max(0) - vb], fmt="o", color=C_BEFORE, mfc=C_BEFORE, mec="w",
                ms=10, lw=1, capsize=4, label=f"Doppler before correction (n = {n}, bars: min–max)")
    ax.errorbar(Y_S, va, yerr=[va - Wa.min(0), Wa.max(0) - va], fmt="s", color=C_AFTER, mfc=C_AFTER, mec="w",
                ms=10, lw=1, capsize=4, label=f"Doppler after correction (n = {n}, bars: min–max)")
    ax.errorbar(Y_S, ref, yerr=gu, fmt="kd", mfc="k", ms=7, lw=1, capsize=4,
                label="GMCM-1, 12 Jun 2025 (bars: permissible error)")
    for s in range(4):
        ax.text(Y_S[s] + 0.8, 1.02, f"D{s+1}", ha="left", va="bottom")
    ax.text(0.02, 0.97,
            f"{n} records per sensor, 4 sensor–reference pairs\n"
            f"MAPE: {ci[0][0]:.1f}% (95% CI {ci[0][2]:.1f}–{ci[0][3]:.1f}) → {ci[0][1]:.1f}% ({ci[0][4]:.1f}–{ci[0][5]:.1f})\n"
            f"RMSE: {ci[1][0]:.3f} m/s ({ci[1][2]:.3f}–{ci[1][3]:.3f}) → {ci[1][1]:.3f} m/s ({ci[1][4]:.3f}–{ci[1][5]:.3f})",
            transform=ax.transAxes, ha="left", va="top",
            bbox=dict(boxstyle="square,pad=0.4", fc="white", ec=GREY, lw=0.8))
    ax.set_xlim(0, B); ax.set_ylim(1.0, 1.9)
    ax.set_xlabel("Transverse distance from left toe of the bed (m)"); ax.set_ylabel("Depth-averaged velocity (m/s)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
    save_fig(fig, base)


def fig_twofold_profile(prof, pred, base):
    fig, ax = new_fig(24, 16)
    gu = prof * (6 - prof) / 100                      # GMCM-1 permissible error, +/-(6 - V) %
    ax.errorbar(Y_V, prof, yerr=gu, fmt="k-o", mfc="k", lw=1.5, capsize=4,
                label="Measured, 7 Apr 2025 (bars: GMCM-1 permissible error)")
    ax.plot(Y_V[1::2], pred[1::2], "s", color=C_BEFORE, mfc=C_BEFORE, ms=9, label="Predicted from odd verticals (n = 4)")
    ax.plot(Y_V[0::2], pred[0::2], "^", color=C_AFTER, mfc=C_AFTER, ms=9, label="Predicted from even verticals (n = 4)")
    ax.set_xlim(0, B)
    ax.set_xlabel("Transverse distance from left toe of the bed (m)"); ax.set_ylabel("Depth-averaged velocity (m/s)")
    ax.legend(loc="lower right")
    save_fig(fig, base)


def fig_twofold_error(e2f, e2f_lin, prof, base):
    a, b = np.abs(e2f), np.abs(e2f_lin)
    ca, cb = boot_mean_ci(a), boot_mean_ci(b)
    fig, ax = new_fig(22, 16)
    _grouped_bars(ax, [a, b], [C_AFTER, C_BEFORE],
                  [f"PCHIP: mean {a.mean():.2f}% (95% CI {ca[0]:.2f}–{ca[1]:.2f}%)",
                   f"Linear: mean {b.mean():.2f}% (95% CI {cb[0]:.2f}–{cb[1]:.2f}%)"])
    ax.hlines(6 - prof, np.arange(1, 9) - 0.45, np.arange(1, 9) + 0.45, colors="k", linestyles="--", lw=1.2,
              label="GMCM-1 permissible error, (6 − V)%")
    ax.set_xticks(range(1, 9), [f"V{i}" for i in range(1, 9)]); ax.xaxis.grid(False)
    ax.set_xlabel(f"Held-out GMCM-1 vertical {DIMLESS}"); ax.set_ylabel("Absolute relative error (%)")
    ax.legend(loc="upper right", title="n = 8 held-out verticals (4 per fold)", alignment="left")
    save_fig(fig, base)


def fig_window_series(tw, Wb, Wa, ref, base):
    fig, ax = new_fig(26, 16)
    hs = []
    for s in range(4):
        ax.plot(tw, Wb[:, s], "--o", color=COL[s], mfc="none", ms=6, lw=1.0)
        h, = ax.plot(tw, Wa[:, s], "-s", color=COL[s], mfc=COL[s], ms=6, lw=1.4)
        ax.axhline(ref[s], ls=":", color=COL[s], lw=2)
        hs.append(h)
    hb, = ax.plot([], [], "k--o", mfc="none", ms=6)
    ha, = ax.plot([], [], "k-s", mfc="k", ms=6)
    hr, = ax.plot([], [], "k:", lw=2)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    ax.set_xlabel("Time, 12 Jun 2025 (hh:mm)"); ax.set_ylabel("Velocity (m/s)")
    ax.legend(hs + [hb, ha, hr], SENS + ["Before correction", "After correction", "GMCM-1 depth-mean velocity"],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4)
    save_fig(fig, base)


def fig_vertical(base):
    fig, ax = new_fig(20, 17)
    c0, c1 = np.array([0.62, 0.78, 0.93]), np.array([0.05, 0.24, 0.50])
    for k in range(8):
        c = c0 + (c1 - c0) * k / 7
        ax.plot(T2[:, k], Z_T2, "-o", color=c, mfc=c, lw=1.4, label=f"V{k+1}")
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("Velocity (m/s)"); ax.set_ylabel(f"Relative height above bed, z/h {DIMLESS}")
    ax.legend(loc="upper left", ncol=2)
    save_fig(fig, base)


# ============================ 3D ANIMATION ==================================
def vertical_shape():
    """Mean relative vertical profile u(z/h)/U_mean from the 7 April survey (Table 3)."""
    phi = (T2 / T2.mean(axis=0)).mean(axis=1)          # 5 points, surface ... near bed
    order = np.argsort(Z_T2)
    return Z_T2[order], phi[order]


def animate_3d(t, vel_c, shape_prof, out_base, start, end, max_frames=150, fps=8):
    """3D animation of the reconstructed velocity field across the section.

    u(y, z, t) = mean of the four Doppler velocities (t) x transverse shape s(y)
                 from the 7 April survey x vertical shape phi(z/h) from the
                 7 April survey.
    VISUALISATION ONLY: between the sensors and over the depth the field follows
    the 7 April shapes and is not independently validated (Section 4.3).
    """
    inside = (t >= start) & (t <= end) & ~np.isnan(vel_c).any(axis=1)
    ti, vi = t[inside], vel_c[inside]
    if ti.size == 0:
        print(f"Animation skipped: no complete records between {start} and {end}.")
        return None
    sel = np.unique(np.linspace(0, ti.size - 1, min(max_frames, ti.size)).round().astype(int))
    ti, vi = ti[sel], vi[sel]

    y = np.linspace(0, B, 120)
    s_y = pchip(Y_V, shape_prof, y) / pchip(Y_V, shape_prof, Y_S).mean()     # transverse shape, mean 1 at sensors
    zz, phi = vertical_shape()
    z = np.linspace(0, 1, 40)
    phi_z = pchip(zz, phi, z)
    Y, Z = np.meshgrid(y, z)
    zf = np.linspace(0, 1, 1001)
    z_mean = zf[np.argmin(np.abs(pchip(zz, phi, zf) - 1))]   # height where u(z) = depth mean
    vmax = np.nanmax(vi.mean(axis=1)) * s_y.max() * phi_z.max()
    vmin = np.nanmin(vi.mean(axis=1)) * s_y.min() * phi_z.min()

    fig = plt.figure(figsize=(26 * CM, 18 * CM))
    ax = fig.add_subplot(111, projection="3d")
    cmap = plt.get_cmap("viridis")
    norm = matplotlib.colors.Normalize(vmin=vmin, vmax=vmax)
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.1)
    cb.set_label("Reconstructed velocity (m/s)")

    def draw(k):
        ax.cla()
        U = vi[k].mean() * s_y[None, :] * phi_z[:, None]
        ax.plot_surface(Y, Z, U, facecolors=cmap(norm(U)), rstride=1, cstride=1,
                        linewidth=0, antialiased=False, shade=False, alpha=0.85)
        for s in range(4):                         # measured Doppler values at the sensors,
            # drawn at the height where the vertical shape equals the depth mean
            ax.plot([Y_S[s]] * 2, [z_mean] * 2, [0, vi[k, s]], color=COL[s], lw=2.5, zorder=10)
            ax.scatter([Y_S[s]], [z_mean], [vi[k, s]], color=COL[s], edgecolor="k", s=60,
                       depthshade=False, zorder=11)
            ax.text(Y_S[s], z_mean, vi[k, s] + 0.12, f"D{s+1} {vi[k, s]:.2f}", color=COL[s],
                    ha="center", zorder=12, fontsize=FONT_SIZE - 2)
        ax.set_xlim(0, B); ax.set_ylim(0, 1); ax.set_zlim(0, vmax * 1.1)
        ax.set_xlabel("Transverse distance y (m)", labelpad=12)
        ax.set_ylabel(f"Relative height above bed z/h {DIMLESS}", labelpad=12)
        ax.set_zlabel("Velocity (m/s)", labelpad=10)
        ax.view_init(elev=22, azim=-118)
        ax.set_title(f"{pd.Timestamp(ti[k]):%d %b %Y %H:%M}   "
                     f"four-sensor mean {vi[k].mean():.2f} m/s\n"
                     "Visualisation: 7 Apr 2025 transverse and vertical shapes; bars = measured Doppler",
                     fontsize=FONT_SIZE - 2)
        return []

    anim = animation.FuncAnimation(fig, draw, frames=len(ti), blit=False)
    if shutil.which("ffmpeg"):
        out = f"{out_base}.mp4"
        anim.save(out, writer=animation.FFMpegWriter(fps=fps, bitrate=3000), dpi=150)
    else:
        out = f"{out_base}.gif"
        anim.save(out, writer=animation.PillowWriter(fps=fps), dpi=100)
    draw(0); fig.savefig(f"{out_base}_first_frame.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


# ================================ MAIN ======================================
def main(argv=None):
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    default_csv = here / "original_water_dataset.csv"
    if not default_csv.exists():                       # repository layout: ../data/
        default_csv = here.parent / "data" / "original_water_dataset.csv"
    ap.add_argument("input_file", nargs="?", default=str(default_csv))
    ap.add_argument("output_folder", nargs="?", default=str(here / "Results_revision_python"))
    ap.add_argument("--no-animation", action="store_true", help="skip the 3D animation")
    ap.add_argument("--anim-start", default="2025-04-07 00:00", help="first time of the 3D animation")
    ap.add_argument("--anim-end", default="2025-06-12 23:59", help="last time of the 3D animation")
    ap.add_argument("--anim-frames", type=int, default=240, help="maximum number of animation frames")
    ap.add_argument("--no-mad", action="store_true")
    ap.add_argument("--tables-only", action="store_true")
    a = ap.parse_args(argv)

    out = Path(a.output_folder); fig_dir = out / "figures"; tab_dir = out / "tables"
    for d in (fig_dir, tab_dir):           # start empty, so files of earlier runs cannot mix in
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
    apply_style()

    # ------------------------------- READ ----------------------------------
    T = pd.read_csv(a.input_file)
    T["time"] = pd.to_datetime(T["time"], format="%Y-%m-%d %H:%M:%S")
    T = T.sort_values("time", kind="stable").reset_index(drop=True)
    t = T["time"].to_numpy()
    vel = T[[f"velocity{i}" for i in range(1, 5)]].to_numpy(float)
    dep = T[[f"depth{i}" for i in range(1, 5)]].to_numpy(float)
    n_raw = len(T)

    # ------------------------- STEP 1: CLEANING -----------------------------
    stages = ["S1a System downtime (all velocities zero)",
              "S1b Frozen transmission (database repeats previous record)",
              "S2 Database field-mapping error (D4 velocity/flow swapped, restored)",
              "S3 Instrument range", "S4 Moving-median MAD"]
    rem_v = np.zeros((5, 4), int); rem_h = np.zeros((5, 4), int)
    ok_v = np.ones(vel.shape, bool); ok_h = np.ones(dep.shape, bool)

    down = (vel == 0).all(axis=1)                                     # S1a
    m = np.repeat(down[:, None], 4, 1)
    rem_v[0] = (m & ok_v).sum(0); rem_h[0] = (m & ok_h).sum(0); ok_v[m] = False; ok_h[m] = False

    vd = np.c_[vel, dep]                                              # S1b
    frozen = np.r_[False, (np.diff(vd, axis=0) == 0).all(axis=1)]
    m = np.repeat(frozen[:, None], 4, 1)
    rem_v[1] = (m & ok_v).sum(0); rem_h[1] = (m & ok_h).sum(0); ok_v[m] = False; ok_h[m] = False

    # S2: 11 Apr - 2 May 2025 the database wrote the D4 discharge into the velocity
    # field and the D4 velocity into the flow field. The velocity is restored.
    swap = vel[:, 3] > SWAP_THRESHOLD
    vel_raw = vel.copy()
    vel[swap, 3] = T["flow4"].to_numpy(float)[swap]
    swap_period = (pd.Timestamp(t[swap].min()), pd.Timestamp(t[swap].max()))
    print(f"S2: D4 velocity restored from the flow field in {swap.sum()} records "
          f"({swap_period[0]} - {swap_period[1]})")

    mv = ~np.isfinite(vel) | (vel < V_MIN) | (vel > V_MAX); mh = ~np.isfinite(dep) | (dep <= H_MIN) | (dep > H_MAX)     # S3
    rem_v[3] = (mv & ok_v).sum(0); rem_h[3] = (mh & ok_h).sum(0); ok_v[mv] = False; ok_h[mh] = False
    vel_s3 = np.where(mv, np.nan, vel); dep_s3 = np.where(mh, np.nan, dep)   # record shown in Figure 5

    mv = np.zeros(vel.shape, bool); mh = np.zeros(dep.shape, bool)              # S4
    for s in range(4):
        mv[:, s] = False if a.no_mad else mad_flags(vel[:, s], ok_v[:, s], MAD_WINDOW, MAD_K)
        mh[:, s] = False if a.no_mad else mad_flags(dep[:, s], ok_h[:, s], MAD_WINDOW, MAD_K)
    rem_v[4] = mv.sum(0); rem_h[4] = mh.sum(0); ok_v[mv] = False; ok_h[mh] = False

    vel_c = np.where(ok_v, vel, np.nan); dep_c = np.where(ok_h, dep, np.nan)
    C = pd.DataFrame({"water_id": T["water_id"], "time": T["time"].dt.strftime("%Y-%m-%d %H:%M:%S")})
    for s in range(4):
        C[f"velocity{s+1}"] = vel_c[:, s]
    for s in range(4):
        C[f"depth{s+1}"] = dep_c[:, s]
    C.to_csv(out / "cleaned_dataset.csv", index=False)

    rows = stages + ["Retained"]
    RemV = pd.DataFrame(np.r_[rem_v, ok_v.sum(0)[None]], index=rows, columns=SENS)
    RemH = pd.DataFrame(np.r_[rem_h, ok_h.sum(0)[None]], index=rows, columns=SENS)
    RemV.to_csv(tab_dir / "removal_counts_velocity.csv"); RemH.to_csv(tab_dir / "removal_counts_depth.csv")
    pct_v = RemV.to_numpy() / n_raw * 100

    # database discharge conversion factor flow1/(v1*h1): change points
    okq = ok_v[:, 0] & ok_h[:, 0] & (vel[:, 0] > 0.05)
    kf = pd.Series(T["flow1"].to_numpy(float)[okq] / (vel[okq, 0] * dep[okq, 0]), index=T["time"][okq])
    kd = kf.resample("D").median().dropna()
    cps = [(kd.index[0], kd.iloc[0])]; last = kd.iloc[0]
    for d_, v_ in kd.iloc[1:].items():
        if abs(v_ - last) / last > 0.15:
            cps.append((d_, v_)); last = v_
    pd.DataFrame(cps, columns=["Date", "DB_flow_factor"]).to_csv(tab_dir / "database_flow_conversion_changes.csv", index=False)

    # ------------------- STEP 2: CROSS-CORRELATION CHECK --------------------
    tw = (t >= SYNC_START) & (t <= SYNC_END)
    G = pd.DataFrame(vel_c[tw], index=T["time"][tw]).resample("10min").mean().to_numpy()
    R0 = np.eye(4); lag_rows = []
    for i, j in itertools.combinations(range(4), 2):
        lags = np.arange(-MAX_LAG, MAX_LAG + 1)
        r = np.array([lagged_corr(G[:, i], G[:, j], L) for L in lags])
        kb = int(np.nanargmax(r)); r0 = r[lags == 0][0]
        R0[i, j] = R0[j, i] = r0
        lag_rows.append((f"D{i+1}-D{j+1}", r0, lags[kb], r[kb], r[kb] - r0))
    pd.DataFrame(lag_rows, columns=["Pair", "r_lag0", "best_lag_samples", "r_best", "gain"]).to_csv(
        tab_dir / "cross_correlation_lags.csv", index=False)

    # ----------------- STEP 3: REFERENCE SHAPE (7 APRIL) --------------------
    prof_main = T2.mean(axis=0)
    r4 = pchip(Y_V, prof_main, Y_S)
    shape = r4 / r4.mean()

    # ------------- STEP 4: VALIDATION AGAINST 12 JUNE SURVEY ----------------
    Wb, Wa, n_win, t_win = window_estimates(t, vel_c, VAL_WIN, shape)
    vb, va = Wb.mean(0), Wa.mean(0)
    Sb, Sa = metrics(vb, REF12), metrics(va, REF12)
    pd.DataFrame({"Sensor": SENS, "GMCM1_12Jun_m_s": REF12, "Doppler_before_m_s": vb, "Doppler_after_m_s": va,
                  "RelErr_before_pct": np.abs(vb - REF12) / REF12 * 100, "RelErr_after_pct": np.abs(va - REF12) / REF12 * 100,
                  "SignedErr_before_m_s": vb - REF12, "SignedErr_after_m_s": va - REF12, "Shape_factor": shape}
                 ).to_csv(tab_dir / "table4_per_sensor.csv", index=False)
    rec_b = (np.abs(Wb - REF12) / REF12 * 100).mean(1); rec_a = (np.abs(Wa - REF12) / REF12 * 100).mean(1)

    # ------ STEP 5: TWO-FOLD SPATIAL SAMPLING + UNCERTAINTY BUDGET ----------
    odd, even = np.arange(0, 8, 2), np.arange(1, 8, 2)
    pred = np.full(8, np.nan); pred[even] = pchip(Y_V[odd], prof_main[odd], Y_V[even])
    pred[odd] = pchip(Y_V[even], prof_main[even], Y_V[odd])
    e2f = (pred - prof_main) / prof_main * 100
    spatial_mare, spatial_rrmse = np.abs(e2f).mean(), np.sqrt((e2f ** 2).mean())

    def lin_extrap(x, y, xq):
        # linear interpolation with linear extrapolation at the ends (MATLAB interp1 'linear','extrap')
        yq = np.interp(xq, x, y)
        lo, hi = xq < x[0], xq > x[-1]
        yq[lo] = y[0] + (xq[lo] - x[0]) * (y[1] - y[0]) / (x[1] - x[0])
        yq[hi] = y[-1] + (xq[hi] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2])
        return yq
    pred_lin = np.full(8, np.nan)
    pred_lin[even] = lin_extrap(Y_V[odd], prof_main[odd], Y_V[even])
    pred_lin[odd] = lin_extrap(Y_V[even], prof_main[even], Y_V[odd])
    e2f_lin = (pred_lin - prof_main) / prof_main * 100
    pd.DataFrame({"Vertical": [f"V{i}" for i in range(1, 9)], "y_m": Y_V, "Measured_m_s": prof_main,
                  "PCHIP_m_s": pred, "PCHIP_err_pct": e2f, "Linear_m_s": pred_lin, "Linear_err_pct": e2f_lin}
                 ).to_csv(tab_dir / "two_fold_pchip_vs_linear.csv", index=False)
    u_potok = 1 / np.sqrt(3)
    u_gmcm = (6 - REF12) / np.sqrt(3)
    u_c = np.sqrt(u_potok ** 2 + u_gmcm ** 2 + spatial_rrmse ** 2)
    U95 = 2 * u_c
    pd.DataFrame({"Component": ["POTOK-100F velocity (+/-1 %, rectangular)",
                                "GMCM-1 permissible error (+/-(6-V) %, rectangular)",
                                "Spatial sampling (two-fold relative RMSE)",
                                "Combined standard uncertainty", "Expanded uncertainty (k = 2)"],
                  "Min_pct": [u_potok, u_gmcm.min(), spatial_rrmse, u_c.min(), U95.min()],
                  "Max_pct": [u_potok, u_gmcm.max(), spatial_rrmse, u_c.max(), U95.max()]}
                 ).to_csv(tab_dir / "uncertainty_budget.csv", index=False)

    # --------------------- STEP 6: SENSITIVITY ANALYSIS ---------------------
    profs = [(T2.mean(0), "depth-mean, 5 points (main)"), (T2[2], "0.6h point"), (T2[0], "surface")]
    poss = [(Y_V, "strip centres (main)"), (np.linspace(Y_S[0], Y_S[3], 8), "verticals spanning D1-D4")]
    wins = [(VAL_WIN, "start-11:50 (main)"),
            ((pd.Timestamp("2025-06-12 10:00"), pd.Timestamp("2025-06-12 12:00")), "10:00-12:00"),
            ((pd.Timestamp("2025-06-12 00:00"), pd.Timestamp("2025-06-12 13:00")), "start-13:00")]
    srows = []
    for pr, pn in profs:
        for po, qn in poss:
            for w, wn in wins:
                r4s = pchip(po, pr, Y_S); sh = r4s / r4s.mean()
                B_, A_, nn, _ = window_estimates(t, vel_c, w, sh)
                mb, ma = metrics(B_.mean(0), REF12), metrics(A_.mean(0), REF12)
                srows.append((pn, qn, wn, nn, mb["MAPE"], ma["MAPE"], ma["Bias"]))
    Sens = pd.DataFrame(srows, columns=["Reference_profile", "Positions", "Doppler_window", "N_records",
                                        "MAPE_before_pct", "MAPE_after_pct", "Bias_after_m_s"])
    Sens.to_csv(tab_dir / "sensitivity.csv", index=False)

    # ---------------- STEP 6b: BASELINE COMPARISON --------------------------
    cal_wins = [((pd.Timestamp("2025-04-07 09:00"), pd.Timestamp("2025-04-07 12:00")), "09:00-12:00"),
                ((pd.Timestamp("2025-04-07 08:00"), pd.Timestamp("2025-04-07 12:00")), "08:00-12:00"),
                ((pd.Timestamp("2025-04-07 10:00"), pd.Timestamp("2025-04-07 12:00")), "10:00-12:00")]
    brows = []
    for w, wn in cal_wins:
        Ba, _, _, _ = window_estimates(t, vel_c, w, shape)
        da = Ba.mean(0)
        K = r4.mean() / da.mean(); k = r4 / da
        brows.append((wn, Sb["MAPE"], metrics(vb * K, REF12)["MAPE"], metrics(vb * k, REF12)["MAPE"], Sa["MAPE"],
                      K, "[" + " ".join(f"{v:.3g}" for v in k) + "]"))
    Base = pd.DataFrame(brows, columns=["Calibration_window_7Apr", "MAPE_no_correction", "MAPE_single_coefficient",
                                        "MAPE_per_sensor_coefficients", "MAPE_reference_shape",
                                        "Single_coefficient", "Per_sensor_coefficients"])
    Base.to_csv(tab_dir / "baseline_comparison.csv", index=False)

    # ------------ STEP 6c: BOOTSTRAP INTERVALS (TABLE 5) --------------------
    bs = []
    for ii in itertools.product(range(4), repeat=4):
        ii = list(ii)
        mb, ma = metrics(vb[ii], REF12[ii]), metrics(va[ii], REF12[ii])
        bs.append([mb["MAPE"], ma["MAPE"], mb["MAE"], ma["MAE"], mb["RMSE"], ma["RMSE"], mb["Bias"], ma["Bias"]])
    bs = np.array(bs)
    pct = lambda x: (prctile_simple(x, 2.5), prctile_simple(x, 97.5))
    fz = lambda r: tuple(np.tanh(np.arctanh(r) + np.array([-1.96, 1.96])))
    CI = np.array([pct(bs[:, 0]) + pct(bs[:, 1]), pct(bs[:, 2]) + pct(bs[:, 3]), pct(bs[:, 4]) + pct(bs[:, 5]),
                   pct(bs[:, 6]) + pct(bs[:, 7]), fz(Sb["r"]) + fz(Sa["r"])])
    pd.DataFrame({"Metric": ["MAPE (%)", "MAE (m/s)", "RMSE (m/s)", "Bias (m/s)", "Pearson r (-)"],
                  "Before": [Sb[k] for k in ("MAPE", "MAE", "RMSE", "Bias", "r")],
                  "After": [Sa[k] for k in ("MAPE", "MAE", "RMSE", "Bias", "r")],
                  "CI_before_low": CI[:, 0], "CI_before_high": CI[:, 1],
                  "CI_after_low": CI[:, 2], "CI_after_high": CI[:, 3]}).to_csv(tab_dir / "table5_summary.csv", index=False)

    # ------------- STEP 6d: INDICATIVE DISCHARGE COMPARISON -----------------
    h12 = np.array([0.55, 0.47, 0.45, 0.40]); bq = B / 4
    Qr, Qb, Qa = (REF12 * h12 * bq).sum(), (vb * h12 * bq).sum(), (va * h12 * bq).sum()
    pd.DataFrame({"Estimate": ["GMCM-1 reference", "Doppler before correction", "Doppler after correction"],
                  "Q_bed_strips_m3_s": [Qr, Qb, Qa], "Difference_pct": [0, (Qb / Qr - 1) * 100, (Qa / Qr - 1) * 100]}
                 ).to_csv(tab_dir / "discharge_comparison.csv", index=False)

    # Table B1: D4 database field-mapping error (S2)
    f4 = T["flow4"].to_numpy(float); wid = T["water_id"].to_numpy()
    def r_d2(m):                                    # cleaned series (after S1a-S4)
        m = m & np.isfinite(vel_c[:, 3]) & np.isfinite(vel_c[:, 1])
        return np.corrcoef(vel_c[m, 3], vel_c[m, 1])[0, 1]
    pre = t < t[swap].min()
    pd.DataFrame({"Item": ["Sensor", "Database water_id range", "First record", "Last record", "Affected records",
                           "Content of velocity field: discharge, min-max (m3/h)",
                           "Content of discharge field: velocity, min-max (m/s)",
                           "Restored velocities outside 0.02-2 m/s", "Records removed by S2",
                           "r with cleaned D2 velocity, before the error (3-11 Apr 2025)",
                           "r with cleaned D2 velocity, restored D4 velocity during the error"],
                  "Value": ["D4", f"{wid[swap].min()}-{wid[swap].max()}", str(pd.Timestamp(t[swap].min())),
                            str(pd.Timestamp(t[swap].max())), int(swap.sum()),
                            f"{vel_raw[swap, 3].min():.0f}-{vel_raw[swap, 3].max():.0f}",
                            f"{f4[swap].min():.2f}-{f4[swap].max():.2f}",
                            int(((f4[swap] < V_MIN) | (f4[swap] > V_MAX)).sum()), 0,
                            f"{r_d2(pre):.2f}", f"{r_d2(swap):.2f}"]}
                 ).to_csv(tab_dir / "tableB1_field_mapping.csv", index=False)

    anim_file = None
    if not a.tables_only:
        # ---------------------------- STEP 7: FIGURES ---------------------------
        fig_records(t, vel_s3, dep_s3, True, fig_dir / "Fig05_corrected")
        fig_mapping(t, vel_raw[:, 3], T["flow4"].to_numpy(float), vel_s3[:, 1], swap, fig_dir / "FigB1_field_mapping")
        fig_records(t, vel_c, dep_c, False, fig_dir / "Fig06_cleaned")
        fig_flow([("Telemetry archive, four POTOK-100F sensors", f"{n_raw} ten-minute records, 3 Apr 2025 - 20 Mar 2026"),
                  ("Data cleaning (Figure 8)", "downtime, database errors, instrument range, moving-median MAD"),
                  ("Synchronisation check", f"pairwise cross-correlation, lags within ±{MAX_LAG} samples (±2 h)"),
                  ("Reference shape, 7 Apr 2025 GMCM-1 survey", "depth-mean velocity at 8 verticals → 4 sensor positions"),
                  ("Reconstruction", "mean Doppler velocity (t) × shape factor $s_i$"),
                  ("Independent validation, 12 Jun 2025 GMCM-1 survey", "MAPE, MAE, RMSE, bias, r; sensitivity analysis")],
                 fig_dir / "Fig07_processing_sequence")
        lbl = lambda r: ", ".join(f"D{s+1} {pct_v[r, s]:.1f}%" for s in range(4))
        fig_flow([("Raw records", f"N = {n_raw}"),
                  ("S1a  System downtime", f"all four velocities zero: {pct_v[0, 0]:.1f}%"),
                  ("S1b  Frozen transmission (database)", f"record repeats the previous record: {pct_v[1, 0]:.1f}%"),
                  ("S2  Database field-mapping error",
                   f"D4 velocity/flow swapped, {swap_period[0]:%d %b} - {swap_period[1]:%d %b %Y}: {swap.sum()} records restored, none removed"),
                  ("S3  Instrument range", "0.02-2 m/s: " + lbl(3)),
                  ("S4  MAD disabled" if a.no_mad else "S4  Moving-median MAD (25 samples, 3 MAD)", lbl(4)),
                  ("Retained velocity records", lbl(5))], fig_dir / "Fig08_cleaning_stages")
        fig_corr(R0, fig_dir / "Fig09_intersensor_correlation")
        fig_box(t, vel_c, fig_dir / "Fig10_velocity_distribution")
        fig_rel_error(REF12, vb, va, n_win, fig_dir / "Fig11_relative_error")
        fig_one_to_one(REF12, vb, va, Wb, Wa, GMCM_U, n_win, fig_dir / "Fig12a_one_to_one")
        fig_signed_error(REF12, vb, va, n_win, fig_dir / "Fig12b_signed_error")
        fig_window_series(t_win, Wb, Wa, REF12, fig_dir / "Fig12c_validation_time_series")
        fig_twofold_profile(prof_main, pred, fig_dir / "Fig13a_two_fold_profile")
        fig_twofold_error(e2f, e2f_lin, prof_main, fig_dir / "Fig13b_two_fold_error")
        ci14 = [(Sb["MAPE"], Sa["MAPE"], *CI[0]), (Sb["RMSE"], Sa["RMSE"], *CI[2])]
        fig_profile(prof_main, REF12, vb, va, Wb, Wa, GMCM_U, n_win, ci14, fig_dir / "Fig14_cross_channel_profile")
        fig_vertical(fig_dir / "Fig15_measured_vertical_profiles_7Apr")

        # ------------------------ STEP 8: 3D ANIMATION --------------------------
        anim_file = None
        if not a.no_animation:
            anim_file = animate_3d(t, vel_c, prof_main, fig_dir / "Animation_3D_reconstructed_field",
                                   pd.Timestamp(a.anim_start), pd.Timestamp(a.anim_end), max_frames=a.anim_frames)

    # ------------------------------- SUMMARY --------------------------------
    L = []
    L.append(f"Raw records: {n_raw} ({pd.Timestamp(t[0])} to {pd.Timestamp(t[-1])})")
    L.append(f"D4 velocity/flow swap (velocity restored from flow field): {swap_period[0]} to {swap_period[1]}, {swap.sum()} records")
    L.append("\nRemoval, % of raw records (velocity):")
    for k, name in enumerate(rows):
        L.append(f"  {name:<70s} " + " ".join(f"{v:6.1f}" for v in pct_v[k]))
    L.append("\nRecords removed per stage (velocity, counts D1-D4):")
    for k, name in enumerate(rows):
        L.append(f"  {name:<70s} " + " ".join(f"{v:6d}" for v in RemV.to_numpy()[k]))
    L.append("\nRecords removed per stage (depth, counts D1-D4):")
    for k, name in enumerate(rows):
        L.append(f"  {name:<70s} " + " ".join(f"{v:6d}" for v in RemH.to_numpy()[k]))
    L.append(f"\nTwo-fold test: PCHIP MARE {np.abs(e2f).mean():.2f} %, rRMSE {np.sqrt((e2f**2).mean()):.2f} %; "
             f"linear MARE {np.abs(e2f_lin).mean():.2f} %, rRMSE {np.sqrt((e2f_lin**2).mean()):.2f} %")
    L.append(f"\nValidation window: {pd.Timestamp(t_win[0])} to {pd.Timestamp(t_win[-1])}, {n_win} records")
    L.append("Shape factors: [" + " ".join(f"{v:.4g}" for v in shape) + "]")
    L.append(f"MAPE {Sb['MAPE']:.2f} -> {Sa['MAPE']:.2f} %, MAE {Sb['MAE']:.3f} -> {Sa['MAE']:.3f} m/s, "
             f"RMSE {Sb['RMSE']:.3f} -> {Sa['RMSE']:.3f} m/s, bias {Sb['Bias']:+.3f} -> {Sa['Bias']:+.3f} m/s, "
             f"r {Sb['r']:.3f} -> {Sa['r']:.3f}")
    L.append(f"Per-record MAPE: before {rec_b.mean():.2f} ({rec_b.min():.2f}-{rec_b.max():.2f}), "
             f"after {rec_a.mean():.2f} ({rec_a.min():.2f}-{rec_a.max():.2f})")
    L.append(f"Two-fold spatial sampling: mean absolute relative error {spatial_mare:.2f} %, relative RMSE {spatial_rrmse:.2f} %")
    L.append(f"Uncertainty: u_c {u_c.min():.2f}-{u_c.max():.2f} %, U(k=2) {U95.min():.1f}-{U95.max():.1f} %")
    L.append(f"Baselines (09:00-12:00 calibration): single coefficient {Base.MAPE_single_coefficient[0]:.2f} %, "
             f"per-sensor {Base.MAPE_per_sensor_coefficients[0]:.2f} %")
    L.append(f"Discharge over bed strips: before {(Qb/Qr-1)*100:+.2f} %, after {(Qa/Qr-1)*100:+.2f} %")
    L.append(f"Sensitivity: MAPE after {Sens.MAPE_after_pct.min():.2f}-{Sens.MAPE_after_pct.max():.2f} % over {len(Sens)} variants")
    if anim_file:
        L.append(f"3D animation: {anim_file}")
    txt = "\n".join(L) + "\n"
    (out / "summary.txt").write_text(txt, encoding="utf-8")
    print(txt)
    print(f"Figures: {fig_dir}\nTables:  {tab_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
