"""Kaon dE/dx from D* and phi candidates: the analysis step of the example Dstar_phiKK_example.py.

Reads the output of Dstar_phiKK_example.py (data and MC), selects kaons WITHOUT using their own dE/dx, subtracts the
background under the D* and phi signals and measures, per kaon-momentum bin, the TPC-wire dE/dx pull under the
kaon hypothesis, pull = (value - expected_kaon) / sigma_kaon (ALPHA's expectation, one curve in beta*gamma per
run): the mean and width of its Gaussian core, data and MC, vs p and vs beta*gamma = p / m_K. A calibrated dE/dx
gives mean 0 and width 1. Only the TPC wires are used (the pads can be added as in Kspipi_example.py).
Plain python (uproot, awkward, numpy, scipy, matplotlib; the Key4hep stack has them). Run from this directory:

    python3 Dstar_phiKK_dEdx.py --data '<dir>/data/*.root' --mc '<dir>/mc/*.root' --out <dir> -j 16 --bootstrap 100

Options: --only dstar|phi|summary runs one step (summary needs neither --data nor --mc); -j sets the number of
worker processes (default 8); --bootstrap N adds N
bootstrap replicas (Poisson weight per event, every fit redone) for the statistical errors: unlike the per-bin fit
errors they include the statistics of the background scales and the correlation of the two probes of a phi pair;
--phi-prompt keeps only prompt phi pairs (default: all pairs, phi from b and c decays included); --phi-veto
none|conv chooses the photon-conversion veto of the phi pairs (default conv).

The file has four sections:
  1. Common helpers: parallel reading, figure style, sideband weights, the Gaussian-core fit of the pull and the
     bootstrap spread.
  2. D*+ -> D0(K- pi+) pi+_slow (and charge conjugates): delta-m sideband subtraction with the wrong-sign shape;
     ds_run() explains the method. Right sign is required explicitly (ds_rs == 1): the finder's flags ds_tight
     and ds_loose do NOT require it, so a selection on ds_tight alone keeps wrong-sign candidates (about a fifth
     of ds_tight in the 1994 data), which carry K/pi-swapped D* (pions in the kaon leg).
  3. phi -> K+ K-: tag and probe with two tag definitions (tag A the main one, tag B a cross-check whose
     difference to tag A enters as a systematic at high momentum); the background under the phi peak comes from
     a fit of m(KK) per probe-momentum bin (threshold function, whose order is varied for a systematic);
     phi_run() explains the method.
  4. Summary (both channels on common axes) and main().
Every window, cut, binning and threshold of the analysis is a PROVISIONAL choice and a named constant: the settings
of the Gaussian-core fit with the pull statistics in section 1, the channel choices at the top of sections 2 and 3.

Output in --out: figures (PNG and PDF) in dstar/, phi/ and summary/; the per-bin results results_{dstar,phi}.json
(list of {channel, method, sample, det, hyp, label, bins}; phi records also name their variant, tag and
background order) and yields_{dstar,phi}.json (cutflow, yields, fits, closure, systematics).
"""
import glob
import json
import multiprocessing as mp
import os
import sys
import zlib
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

# one BLAS thread per process: the work is parallelised over processes (-j)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402


# ====================================================================================================================
# 1. Common helpers
# ====================================================================================================================
M_K = 0.493677        # charged-kaon mass [GeV] (as aleph_units.h)
NA = -999.            # value of a quantity that is not available


# ---- reading ---------------------------------------------------------------------------------------------------
# Two kinds of process pools: the files are read in forkserver workers (forked workers that read with
# uproot/XRootD deadlock), the phi fits run in forked workers that inherit the samples. The parent process must
# therefore not import uproot or ROOT before the fork pools: uproot is imported only inside the readers.
def load(files, per_file, nproc, *args):
    """Run per_file(path, *args) -> dict of 1D numpy arrays on every file in a forkserver process pool and
    concatenate the dicts. per_file must be a module-level function (the pool pickles it)."""
    sys.stdout.flush()   # otherwise the server process inherits and prints the unflushed output again
    with ProcessPoolExecutor(max(1, min(nproc, len(files))), mp_context=mp.get_context("forkserver")) as ex:
        parts = list(ex.map(per_file, files, *[[a] * len(files) for a in args]))
    parts = [p for p in parts if p]
    if not parts:
        return {}
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


# ---- figure style: plain matplotlib defaults, one panel per figure ---------------------------------------------
plt.rcParams.update({k: v for k, v in matplotlib.rcParamsDefault.items() if k != "backend"})
SINGLE = (4.5, 4.05)          # inches; saved at 218 dpi = 980 px wide
DPI = 980 / SINGLE[0]
MS, ELW, LW, LEGFS = 3.9, 1.0, 1.0, 9
COLORS = plt.get_cmap("tab10").colors


def fig_single():
    fig, ax = plt.subplots(figsize=SINGLE)
    fig.subplots_adjust(left=0.17, right=0.96, top=0.90, bottom=0.13)
    return fig, ax


def fig_ratio():
    """Main panel over a data/MC ratio panel, heights 3:1."""
    fig, (ax, axr) = plt.subplots(2, 1, sharex=True, figsize=SINGLE, gridspec_kw=dict(height_ratios=[3, 1]))
    fig.subplots_adjust(left=0.18, right=0.96, top=0.90, bottom=0.12, hspace=0.06)
    return fig, ax, axr


def ax_title(ax, text):
    """Figure title, wrapped onto a second line when it is longer than the axes are wide."""
    import textwrap
    ax.set_title("\n".join(textwrap.wrap(text, 52)), fontsize=9)


def logx(ax, ticks=(0.3, 0.5, 1, 2, 3, 5, 10, 20, 50, 100)):
    """Logarithmic x axis with plain-number ticks at the given values."""
    from matplotlib.ticker import FixedLocator, FuncFormatter
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())


def save(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=DPI)
    fig.savefig(os.path.join(outdir, name + ".pdf"))
    plt.close(fig)


def hist_w(x, edges, w=None):
    """Weighted histogram and the square root of the summed squared weights."""
    w = np.ones_like(x, dtype=float) if w is None else w
    h, _ = np.histogram(x, edges, weights=w)
    e2, _ = np.histogram(x, edges, weights=w * w)
    return h, np.sqrt(e2)


def data_mc_panel(ax, axr, edges, data, data_err, mc_parts, mc_err, ylabel="Candidates", rlim=(0, 2)):
    """Data points over the stacked MC components [(histogram, colour, label), ...] (already normalised) with a
    grey MC statistical band, and the data/MC ratio with a red dashed line at 1."""
    base = np.zeros(len(edges) - 1)
    for h, c, lab in mc_parts:
        ax.stairs(base + h, edges, baseline=base.copy(), fill=True, color=c, lw=0, label=lab)
        base = base + h
    ax.stairs(base + mc_err, edges, baseline=base - mc_err, fill=True, color="grey", alpha=0.35, lw=0,
              label="MC stat. unc.")
    c = 0.5 * (edges[1:] + edges[:-1])
    ax.errorbar(c, data, yerr=data_err, fmt="ko", ms=MS, elinewidth=ELW, label="data")
    ax.set_ylabel(ylabel)
    r = np.divide(data, base, out=np.full_like(base, np.nan), where=base > 0)
    re = np.divide(data_err, base, out=np.full_like(base, np.nan), where=base > 0)
    axr.errorbar(c, r, yerr=re, fmt="ko", ms=MS, elinewidth=ELW)
    axr.axhline(1, color="red", ls="--", lw=LW)
    axr.set_ylim(*rlim)
    axr.set_ylabel("data/MC")
    return base


# ---- background subtraction ------------------------------------------------------------------------------------
def in_win(x, win):
    """x in the window win = (lo, hi), lower edge included."""
    return (x >= win[0]) & (x < win[1])


def window_weights(x, signal, sidebands, scale):
    """Per-candidate weight: +1 in the signal window, -scale in the sidebands, 0 elsewhere.
    signal = (lo, hi); sidebands = [(lo, hi), ...]; scale = expected background in the signal window per
    candidate in the sidebands (for a flat background: signal width / total sideband width)."""
    w = np.zeros(len(x))
    w[(x >= signal[0]) & (x < signal[1])] = 1.
    for lo, hi in sidebands:
        w[(x >= lo) & (x < hi)] = -scale
    return w


# ---- pull statistics -------------------------------------------------------------------------------------------
# PROVISIONAL settings of the Gaussian-core fit (core_gauss, core_fallback) and of its alternative (window_stats)
PULL_EDGES = np.linspace(-6, 6, 49)    # 0.25-wide pull bins of the fitted histogram
CORE_NSIG = 2.0                        # fit window: core mean +- CORE_NSIG x core width
CORE_NITER = 5                         # iterations of the fit window
CORE_SIGMA_RANGE = (0.2, 5.)           # a fitted width outside this range counts as a failed fit
WINDOW_STATS_RANGE = (-3., 3.)         # pull window of the weighted mean and RMS (window_stats)
MIN_SUM_W = 10                         # no mean or width for a bin whose summed weight is not above this


def _curve_fit(f, x, y, p0, sigma):
    """scipy's curve_fit with absolute errors, without the warning for a covariance that cannot be estimated (the
    errors are then infinite, the fitted values unchanged)."""
    import warnings
    from scipy.optimize import OptimizeWarning, curve_fit
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", OptimizeWarning)
        return curve_fit(f, x, y, p0=p0, sigma=sigma, absolute_sigma=True)


def core_gauss(x, w, nsig=CORE_NSIG, niter=CORE_NITER):
    """Mean and width of the Gaussian core of a weighted (possibly sideband-subtracted) distribution: a chi2 fit of
    a Gaussian to the weighted histogram within mean +- nsig*sigma, iterated from the weighted mean and width 1.
    The bin variances are taken from the fitted model times the sample's variance factor sum(w^2)/sum(w), not from
    the observed bin contents: with a few hundred entries, observed-content errors pull the fit towards bins that
    fluctuated down and make the width unstable. Returns (mean, mean_err, sigma, sigma_err), NaNs when the fit fails,
    including a fitted mean outside the histogram range PULL_EDGES (the fit has then left the data)."""
    ok = np.isfinite(x)
    x, w = x[ok], w[ok]
    if w.sum() <= MIN_SUM_W:
        return (np.nan,) * 4
    k = max((w * w).sum() / w.sum(), 1.)       # variance per unit of weighted content (1 without subtraction)
    m = np.average(x, weights=np.clip(w, 0, None)) if np.any(w > 0) else 0.
    s = 1.0
    h, _ = hist_w(x, PULL_EDGES, w)
    c = 0.5 * (PULL_EDGES[1:] + PULL_EDGES[:-1])
    g = lambda t, a, mu, sg: a * np.exp(-0.5 * ((t - mu) / sg) ** 2)
    res = (np.nan,) * 4
    a = max(h.max(), 1.)
    for _ in range(niter):
        sel = np.abs(c - m) < nsig * s
        if sel.sum() < 4:
            return (np.nan,) * 4
        err = np.sqrt(k * np.maximum(g(c[sel], a, m, s), 1.))
        try:
            p, cov = _curve_fit(g, c[sel], h[sel], p0=[a, m, s], sigma=err)
        except Exception:  # noqa: BLE001  (no convergence)
            return (np.nan,) * 4
        a, m, s = p[0], p[1], abs(p[2])
        if not (CORE_SIGMA_RANGE[0] < s < CORE_SIGMA_RANGE[1]):
            return (np.nan,) * 4
        res = (m, np.sqrt(cov[1, 1]), s, np.sqrt(cov[2, 2]))
    if not abs(res[0]) < PULL_EDGES[-1]:
        return (np.nan,) * 4
    return res


def window_stats(x, w, lo=WINDOW_STATS_RANGE[0], hi=WINDOW_STATS_RANGE[1]):
    """Alternative to core_gauss: weighted mean and RMS of the entries in [lo, hi] (not corrected for the
    truncation) and their approximate errors."""
    sel = np.isfinite(x) & (x >= lo) & (x <= hi)
    x, w = x[sel], w[sel]
    sw = w.sum()
    if sw <= MIN_SUM_W:
        return (np.nan,) * 4
    m = (w * x).sum() / sw
    v = max((w * (x - m) ** 2).sum() / sw, 0.)
    neff = sw ** 2 / (w * w).sum()
    return m, np.sqrt(v / neff), np.sqrt(v), np.sqrt(v / (2 * neff))


def bs_spread(values):
    """Spread of bootstrap replicas (replica x ...): half the width of the central 68 % interval (robust against
    the few replicas in which a Gaussian-core fit jumps to another peak) and the standard deviation; replicas without
    a value (NaN: the core fit and its fallback failed) are left out."""
    a = np.asarray(values, float)
    q16, q84 = np.nanpercentile(a, [16, 84], axis=0)
    return 0.5 * (q84 - q16), np.nanstd(a, axis=0, ddof=1)


def pull_summary(p, pull, w, p_edges):
    """Per momentum bin: weighted yield, mean p and beta*gamma (= p / m_K), and the pull mean and width from
    core_gauss and from window_stats. pull = -999 entries (no measurement or no expectation) are dropped and
    counted in n_nodedx. Returns a list of dicts (the JSON schema of the channel results)."""
    out = []
    for lo, hi in zip(p_edges[:-1], p_edges[1:]):
        b = (p >= lo) & (p < hi)
        have = b & (pull > NA + 1)
        ww = w[have]
        sw = ww.sum()
        pm = float((ww * p[have]).sum() / sw) if sw > 0 else 0.5 * (lo + hi)
        g = core_gauss(pull[have], ww)
        t = window_stats(pull[have], ww)
        out.append(dict(p_lo=float(lo), p_hi=float(hi), p_mean=pm, bg_mean=pm / M_K,
                        n=float(sw), n_err=float(np.sqrt((ww * ww).sum())), n_nodedx=float(w[b & ~have].sum()),
                        mean=float(g[0]), mean_err=float(g[1]), sigma=float(g[2]), sigma_err=float(g[3]),
                        wmean=float(t[0]), wmean_err=float(t[1]), wrms=float(t[2]), wrms_err=float(t[3])))
    return out


def core_fallback(x, w, m, s, nsig=CORE_NSIG):
    """Fallback of core_gauss for a bootstrap replica whose own core fit failed: one Gaussian fit (no iteration) in the
    fixed window m +- nsig*s, started at m and s (the nominal core mean and width of the same bin). Returns the same
    tuple as core_gauss (NaNs when even this fit fails or its mean leaves the histogram range: the replica then has no
    value and is left out of the spread; such replicas are counted as core_bs_nlost)."""
    ok = np.isfinite(x) & (x > NA + 1)
    x, w = x[ok], w[ok]
    if not (np.isfinite(m) and np.isfinite(s)) or w.sum() <= MIN_SUM_W:
        return (np.nan,) * 4
    k = max((w * w).sum() / w.sum(), 1.)
    h, _ = hist_w(x, PULL_EDGES, w)
    c = 0.5 * (PULL_EDGES[1:] + PULL_EDGES[:-1])
    sel = np.abs(c - m) < nsig * s
    if sel.sum() < 4:
        return (np.nan,) * 4
    g = lambda t, a, mu, sg: a * np.exp(-0.5 * ((t - mu) / sg) ** 2)   # noqa: E731
    a = max(h[sel].max(), 1.)
    try:
        p, cov = _curve_fit(g, c[sel], h[sel], p0=[a, m, s], sigma=np.sqrt(k * np.maximum(g(c[sel], a, m, s), 1.)))
    except Exception:  # noqa: BLE001  (no convergence)
        return (np.nan,) * 4
    if not (CORE_SIGMA_RANGE[0] < abs(p[2]) < CORE_SIGMA_RANGE[1]) or not abs(p[1]) < PULL_EDGES[-1]:
        return (np.nan,) * 4
    return p[1], np.sqrt(cov[1, 1]), abs(p[2]), np.sqrt(cov[2, 2])


def bs_count_fallback(replicas):
    """Per bin: the number of replicas (lists of bin dicts) in which the core fit failed and the fallback was used."""
    if not replicas:
        return None
    return [int(sum(r[i].get("core_fallback", 0) for r in replicas)) for i in range(len(replicas[0]))]


def write_results(path, records):
    """records: list of dicts {channel, method, sample, det, hyp, bins: pull_summary(...)}; one JSON per channel."""
    with open(path, "w") as f:
        json.dump(records, f, indent=1)


# ====================================================================================================================
# 2. D*+ -> D0(K- pi+) pi+_slow
# ====================================================================================================================
M_D0 = 1.86484          # D0 mass [GeV] (as aleph_units.h)

# ---- PROVISIONAL choices ---------------------------------------------------------------------------------------
# Offline selection = the finder's tight requirements without its mass windows (constants of analyzer_dstar.h)
DS_SELECTION = dict(
    p_k_min=1.0,           # kaon momentum at the D0 vertex [GeV] (TIGHT_PK)
    p_pi_min=1.0,          # pion momentum at the D0 vertex [GeV] (TIGHT_PPI)
    chi2_max=10.,          # D0 vertex-fit chi2, one degree of freedom (TIGHT_CHI2)
    p_pis_min=0.3,         # slow-pion momentum [GeV] (DS_TIGHT_PS)
    cospoint_min=0.95,     # cosine between the D0 momentum and its flight direction (DS_TIGHT_COSPOINT)
    veto_prim_pattern=True,  # drop candidates whose K and pi are primary-vertex tracks and the slow pion not
                             # (bad_pattern)
)
# Windows from Gaussian fits of the 1994 peaks [measured, 1994 data and MC, not by this script]: delta-m core sigma
# 0.56 MeV (data) and 0.52 MeV (MC signal), peak at 145.45 MeV; m(K pi) core sigma 9.7 MeV (data) and 8.1-8.3 MeV
# (MC), peak at 1.864-1.865 GeV
DS_MKPI_HALF = 0.030                  # |m(K pi) - m_D0| window half-width [GeV]: about 3 sigma of data
DS_DM_SIGNAL = (0.1440, 0.1470)       # delta-m signal window [GeV]: peak -2.6 / +2.8 sigma of data
DS_DM_SIDEBAND = (0.1520, 0.1700)     # delta-m upper sideband [GeV]: from 12 sigma above the peak
DS_WS_SWAP_VETO = True                # see "WS reflection" in the docstring of ds_run
# kaon-momentum bins [GeV]: the whole D* kaon range above the 1 GeV kaon cut, roughly logarithmic; 160-490
# sideband-subtracted data kaons with a wire dE/dx per bin in the 1994 sample [measured]
DS_P_EDGES = np.array([1.0, 2.0, 3.0, 4.5, 6.5, 9.0, 13.0, 20.0, 45.0])
DS_DM_FIG_EDGES = np.arange(0.1390, 0.1800, 0.0005)   # delta-m binning of the mass figures [GeV]
DS_MKPI_FIG_EDGES = np.arange(1.70, 2.03, 0.010)      # m(K pi) binning of the mass figure [GeV]

# MC truth classes (ds_trueClass) for the stacked MC; class 1 split into D0 -> K pi and D0 -> K pi + more
DS_CLASSES = ((1, "signal $D^{*}$, $D^0\\to K\\pi$"), (5, "signal $D^{*}$, $D^0\\to K\\pi$+X"),
              (2, "$K/\\pi$ swapped"), (3, "true $D^0$, other $\\pi_s$"), (4, "kaon leg true K, other"),
              (0, "other"))
DS_CLASS_COLOR = {1: COLORS[0], 5: COLORS[9], 2: COLORS[3], 3: COLORS[2], 4: COLORS[1], 0: COLORS[7]}

DS_BRANCHES = ["ds_m_kpi", "ds_dm", "ds_rs", "ds_loose", "ds_tight", "ds_chi2", "ds_cosPoint",
               "ds_K_p", "ds_K_origIdx", "ds_K_isprim", "ds_pi_p", "ds_pi_origIdx", "ds_pi_isprim",
               "ds_pis_p", "ds_pis_origIdx", "ds_pis_isprim", "ds_K_dEdx_wires_value", "ds_K_dEdx_wires_pull_kaon",
               "ds_K_dEdx_wires_expected_kaon", "ds_K_dEdx_wires_expected_pi"]
DS_MC_BRANCHES = ["ds_trueClass", "ds_trueD0nDau", "ds_K_truePdg"]


# ---- selection -------------------------------------------------------------------------------------------------
def ds_base_mask(d, sel=DS_SELECTION):
    """Offline selection without the mass windows and without the charge (RS/WS) requirement."""
    m = ((d["K_p"] > sel["p_k_min"]) & (d["pi_p"] > sel["p_pi_min"]) & (d["chi2"] < sel["chi2_max"])
         & (d["pis_p"] > sel["p_pis_min"]) & (d["cosPoint"] > sel["cospoint_min"]))
    if sel["veto_prim_pattern"]:
        m &= ~((d["K_isprim"] == 1) & (d["pi_isprim"] == 1) & (d["pis_isprim"] == 0))
    return m


def ds_mkpi_ok(m):
    return np.abs(m - M_D0) < DS_MKPI_HALF


def ds_per_file(path, is_mc):
    """Read one producer file; return the candidates passing the offline selection (no windows) or a finder
    flag, flattened, with an event id, the event count and m(K pi) of the K/pi-swapped partner candidate."""
    import awkward as ak
    import uproot
    with uproot.open(path) as f:
        t = f["events"]
        nev = t.num_entries
        a = t.arrays(DS_BRANCHES + (DS_MC_BRANCHES if is_mc else []))
    counts = ak.to_numpy(ak.num(a["ds_dm"]))
    d = {b[3:]: ak.to_numpy(ak.flatten(a[b])) for b in a.fields}
    row = np.repeat(np.arange(nev, dtype=np.int64), counts)
    # the K/pi-swapped partner: the same three tracks with kaon and pion exchanged (none if not stored)
    k, p, s = (d[x].astype(np.int64) for x in ("K_origIdx", "pi_origIdx", "pis_origIdx"))
    assert max(k.max(initial=0), p.max(initial=0), s.max(initial=0)) < 1024
    key = (row << 30) | (k << 20) | (p << 10) | s
    pkey = (row << 30) | (p << 20) | (k << 10) | s
    d["swap_m_kpi"] = np.full(len(key), np.nan)
    if len(key):
        order = np.argsort(key)
        j = order[np.clip(np.searchsorted(key[order], pkey), 0, len(key) - 1)]
        found = key[j] == pkey
        d["swap_m_kpi"][found] = d["m_kpi"][j[found]]
    base = ds_base_mask(d)
    keep = base | (d["loose"] == 1) | (d["tight"] == 1)
    out = {x: v[keep] for x, v in d.items()}
    out["evid"] = np.int64(zlib.crc32(os.path.basename(path).encode()) & 0x7fffffff) * 2 ** 24 + row[keep]   # event id
    out["base"] = base[keep].astype(np.int8)
    out["nevt"] = np.array([nev], np.int64)
    out["ncand_all"] = np.array([len(k)], np.int64)
    out["ncand_all_rs"] = np.array([int((d["rs"] == 1).sum())], np.int64)
    return out


# ---- weights ---------------------------------------------------------------------------------------------------
def ds_weights(d, rs, ws, e=None):
    """Per-candidate weights of the two subtraction methods (see ds_run), per kaon-momentum bin (DS_P_EDGES):
    sideband (main) and wrongsign (cross-check). rs / ws = RS / WS masks of the selected candidates (m(K pi)
    window included, WS veto applied); e = per-candidate event weights (None: 1; a bootstrap replica: Poisson
    weights), which also enter the window counts that give the scales. Returns the two weight arrays and, per
    bin, the window counts and scales."""
    e = np.ones(len(d["dm"])) if e is None else e
    sw, sb = in_win(d["dm"], DS_DM_SIGNAL), in_win(d["dm"], DS_DM_SIDEBAND)
    w_sb, w_ws = np.zeros(len(e)), np.zeros(len(e))
    info = []
    for lo, hi in zip(DS_P_EDGES[:-1], DS_P_EDGES[1:]):
        b = (d["K_p"] >= lo) & (d["K_p"] < hi)
        n = {k: e[b & m].sum() for k, m in (("rs_sw", rs & sw), ("rs_sb", rs & sb), ("ws_sw", ws & sw),
                                              ("ws_sb", ws & sb))}
        w_sb[b & rs & sw] = e[b & rs & sw]
        w_ws[b & rs & sw] = e[b & rs & sw]
        if n["ws_sb"] > 0:
            w_sb[b & rs & sb] = -e[b & rs & sb] * n["ws_sw"] / n["ws_sb"]   # scale s = N_WS(sw) / N_WS(sb)
            w_ws[b & ws & sw] = -e[b & ws & sw] * n["rs_sb"] / n["ws_sb"]   # scale r = N_RS(sb) / N_WS(sb)
        s = n["ws_sw"] / n["ws_sb"] if n["ws_sb"] > 0 else np.nan
        r = n["rs_sb"] / n["ws_sb"] if n["ws_sb"] > 0 else np.nan
        info.append(dict(p_lo=float(lo), p_hi=float(hi), scale_sideband=float(s), scale_wrongsign=float(r),
                         background=float(s * n["rs_sb"]),
                         **{k: float(v) for k, v in n.items()}))
    return w_sb, w_ws, info


# ---- figures ---------------------------------------------------------------------------------------------------
def _ds_mc_class(d):
    cl = d["trueClass"].copy()
    cl[(cl == 1) & (d["trueD0nDau"] > 2)] = 5
    return cl


def _ds_stack(x, edges, cl, scale):
    parts = []
    for c, lab in DS_CLASSES:
        h, _ = np.histogram(x[cl == c], edges)
        parts.append((h * scale, DS_CLASS_COLOR[c], lab))
    _, e = hist_w(x, edges)
    return parts, e * scale


def ds_fig_mass(dd, dm_mc, edges, xlab, title, name, outdir, scale, marks=()):
    """Data histogram of dd over the MC (dm_mc = (values, truth class)) stacked by truth class, scaled by scale."""
    x, xm, cl = dd, dm_mc[0], dm_mc[1]
    hd, ed = hist_w(x, edges)
    parts, em = _ds_stack(xm, edges, cl, scale)
    fig, ax, axr = fig_ratio()
    tot = data_mc_panel(ax, axr, edges, hd, ed, parts, em, ylabel=f"Candidates / {1e3 * (edges[1] - edges[0]):.1f} MeV")
    for v in marks:
        ax.axvline(v, color="grey", ls=":", lw=LW)
        axr.axvline(v, color="grey", ls=":", lw=LW)
    top = max(hd.max(initial=1), tot.max(initial=1))
    ax.set_ylim(0, 1.45 * top)
    ax.legend(loc="upper right", fontsize=LEGFS - 2, frameon=False, ncol=2)
    axr.set_xlabel(xlab)
    ax_title(ax, title)
    save(fig, outdir, name)


def ds_fig_rs_ws(d_rs, d_ws, s_global, edges, outdir):
    fig, ax = fig_single()
    h1, e1 = hist_w(d_rs, edges)
    h2, _ = hist_w(d_ws, edges)
    c = 0.5 * (edges[1:] + edges[:-1])
    ax.errorbar(c, h1, yerr=e1, fmt="ko", ms=MS, elinewidth=ELW, label="right sign (RS)")
    ax.stairs(h2 * s_global, edges, color=COLORS[3], lw=1.3,
              label=f"wrong sign (WS) x {s_global:.2f}\n(normalised in the sideband)")
    for v, lab in ((DS_DM_SIGNAL, "signal"), (DS_DM_SIDEBAND, "sideband")):
        ax.axvspan(*v, color="grey" if lab == "signal" else COLORS[1], alpha=0.15, lw=0, label=f"{lab} window")
    ax.set_xlabel(r"$\Delta m = m(K\pi\pi_s) - m(K\pi)$ [GeV]")
    ax.set_ylabel(f"Candidates / {1e3 * (edges[1] - edges[0]):.1f} MeV")
    ax.set_ylim(0, 1.4 * max(h1.max(initial=1), 1))
    ax.legend(loc="upper right", fontsize=LEGFS - 1, frameon=False)
    ax_title(ax, r"$D^{*}$ data: $\Delta m$, RS and WS, offline selection")
    save(fig, outdir, "dstar_dm_rs_ws_data")


def _ds_pull_hist_fig(i, lo, hi, x_d, w_d, x_m, w_m, x_t, outdir):
    edges = PULL_EDGES
    c = 0.5 * (edges[1:] + edges[:-1])
    hd, ed = hist_w(x_d, edges, w_d)
    hm, _ = hist_w(x_m, edges, w_m)
    ht, _ = hist_w(x_t, edges)
    fig, ax = fig_single()
    nd = hd.sum()
    if hm.sum() > 0:
        ax.stairs(hm * nd / hm.sum(), edges, fill=True, color=COLORS[0], alpha=0.5, lw=0,
                  label="MC, sideband-subtracted")
    if ht.sum() > 0:
        ax.stairs(ht * nd / ht.sum(), edges, color=COLORS[3], lw=1.3, label="MC truth-matched signal")
    ax.errorbar(c, hd, yerr=ed, fmt="ko", ms=MS, elinewidth=ELW, label="data, sideband-subtracted")
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xlabel(r"kaon wire $dE/dx$ pull, kaon hypothesis")
    ax.set_ylabel(f"Kaons / {edges[1] - edges[0]:g} (MC area-normalised to data)")
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylim(min(0, (hd - ed).min(initial=0)) * 1.1, 1.45 * max(hd.max(initial=1), 1))
    ax.legend(loc="upper right", fontsize=LEGFS - 1, frameon=False)
    ax_title(ax, f"$D^{{*}}$ kaons, ${lo:g} < p < {hi:g}$ GeV")
    save(fig, outdir, f"dstar_pull_pbin{i}")


def _ds_bins_xy(bins, q, xvar):
    b = [v for v in bins if np.isfinite(v[q])]
    x = np.array([v[xvar] for v in b])
    f = x / np.array([v["p_mean"] for v in b]) if b else x
    xl = np.array([v["p_lo"] for v in b]) * f
    xh = np.array([v["p_hi"] for v in b]) * f
    # the bootstrap error when computed (option --bootstrap), else the fit error
    return x, [x - xl, xh - x], np.array([v[q] for v in b]), np.array([v.get(q + "_bs_err", v[q + "_err"]) for v in b])


def ds_fig_pull_summary(records, outdir):
    styles = {("data", "sideband"): ("o", "k", True), ("data", "wrongsign"): ("s", "k", False),
              ("mc", "sideband"): ("o", COLORS[0], True), ("mc", "wrongsign"): ("s", COLORS[0], False),
              ("mc", "truth"): ("^", COLORS[3], True)}
    for xvar, xlab, tag in (("p_mean", "kaon momentum $p$ [GeV]", "p"),
                            ("bg_mean", r"kaon $\beta\gamma = p/m_K$", "bg")):
        for q, qlab, ref, yl in (("mean", "pull mean", 0., (-1.0, 1.0)), ("sigma", "pull width", 1., (0.6, 1.6))):
            fig, ax = fig_single()
            for r in records:
                mk, col, fill = styles[(r["sample"], r["method"])]
                x, xe, y, ye = _ds_bins_xy(r["bins"], q, xvar)
                ax.errorbar(x, y, xerr=xe, yerr=ye, fmt=mk, color=col, mfc=col if fill else "white", ms=MS,
                            elinewidth=ELW, label=r["label"])
            ax.axhline(ref, color="red", ls="--", lw=LW)
            f = 1. if tag == "p" else 1. / M_K
            ax.set_xlim(0.8 * DS_P_EDGES[0] * f, 1.1 * DS_P_EDGES[-1] * f)
            logx(ax)
            ax.set_xlabel(xlab)
            ax.set_ylabel(f"{qlab} (Gaussian core)")
            ax.set_ylim(*yl)
            ax.legend(loc="upper left", fontsize=LEGFS - 2, frameon=False)
            ax_title(ax, f"$D^{{*}}$ kaons: wire $dE/dx$ {qlab}, kaon hypothesis")
            save(fig, outdir, f"dstar_pull_{q}_vs_{tag}")


def _ds_wmean(x, w):
    sw = w.sum()
    if not sw > 0:
        return np.nan, np.nan
    m = (w * x).sum() / sw
    v = max((w * (x - m) ** 2).sum() / sw, 0.)
    neff = sw ** 2 / (w * w).sum()
    return m, np.sqrt(v / neff)


def ds_dedx_vs_p(kp, val, ek, epi, w):
    """Per kaon-momentum bin: weighted mean measured dE/dx (and its error) and the weighted mean expected kaon
    and pion values of the same tracks."""
    out = []
    ok = (val > NA + 1) & (ek > NA + 1) & (epi > NA + 1)
    for lo, hi in zip(DS_P_EDGES[:-1], DS_P_EDGES[1:]):
        b = ok & (kp >= lo) & (kp < hi) & (w != 0)
        m, me = _ds_wmean(val[b], w[b])
        out.append(dict(p_lo=float(lo), p_hi=float(hi), p_mean=float(_ds_wmean(kp[b], w[b])[0]), value=float(m),
                        value_err=float(me), expected_kaon=float(_ds_wmean(ek[b], w[b])[0]),
                        expected_pi=float(_ds_wmean(epi[b], w[b])[0])))
    return out


def ds_fig_dedx_vs_p(rows_d, rows_m, outdir):
    fig, ax = fig_single()
    for rows, col, lab, fill in ((rows_d, "k", "data", True), (rows_m, COLORS[0], "MC", False)):
        r = [x for x in rows if np.isfinite(x["value"])]
        p = np.array([x["p_mean"] for x in r])
        ax.errorbar(p, [x["value"] for x in r], yerr=[x["value_err"] for x in r], fmt="o", color=col,
                    mfc=col if fill else "white", ms=MS, elinewidth=ELW, label=f"{lab}: measured (subtracted)")
        ax.plot(p, [x["expected_kaon"] for x in r], "-" if fill else "--", color=COLORS[1], lw=LW,
                label=f"{lab}: ALPHA expected, kaon")
        ax.plot(p, [x["expected_pi"] for x in r], "-" if fill else "--", color=COLORS[2], lw=LW,
                label=f"{lab}: ALPHA expected, pion")
    ax.set_xlim(0.8 * DS_P_EDGES[0], 1.1 * DS_P_EDGES[-1])
    logx(ax)
    ax.set_xlabel("kaon momentum $p$ [GeV]")
    ax.set_ylabel("mean wire $dE/dx$ (1 = minimum ionising)")
    ax.legend(loc="upper left", fontsize=LEGFS - 2, frameon=False)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.35 * (hi - lo))
    ax_title(ax, r"$D^{*}$ kaons: wire $dE/dx$ vs $p$, sideband-subtracted")
    save(fig, outdir, "dstar_dedx_vs_p")


def ds_fig_closure(info_sb, info_ws, truth_n, kfrac_sb, kfrac_ws, outdir):
    c = np.sqrt(DS_P_EDGES[:-1] * DS_P_EDGES[1:])
    xe = [c - DS_P_EDGES[:-1], DS_P_EDGES[1:] - c]
    fig, ax = fig_single()
    for vals, mk, lab in ((info_sb, "o", "sideband"), (info_ws, "s", "wrong sign")):
        y = np.array([v[0] for v in vals]) / np.where(truth_n > 0, truth_n, np.nan)
        ye = np.array([v[1] for v in vals]) / np.where(truth_n > 0, truth_n, np.nan)
        # the two methods subtract the same number per bin: the WS points are shifted to stay visible
        ax.errorbar(c * (1.0 if mk == "o" else 1.06), y, xerr=xe if mk == "o" else None, yerr=ye, fmt=mk,
                    color="k", mfc="k" if mk == "o" else "white", ms=MS,
                    elinewidth=ELW, label=f"{lab}: subtracted yield / truth")
    for vals, mk, lab in ((kfrac_sb, "o", "sideband"), (kfrac_ws, "s", "wrong sign")):
        ax.errorbar(c * 1.04, vals, fmt=mk, color=COLORS[3], mfc=COLORS[3] if mk == "o" else "white",
                    ms=MS, elinewidth=ELW, label=f"{lab}: true-kaon fraction of the subtracted sample")
    ax.axhline(1, color="red", ls="--", lw=LW)
    ax.set_xlim(0.8 * DS_P_EDGES[0], 1.1 * DS_P_EDGES[-1])
    logx(ax)
    ax.set_ylim(0.5, 1.6)
    ax.set_xlabel("kaon momentum $p$ [GeV]")
    ax.set_ylabel("ratio (MC)")
    ax.legend(loc="upper left", fontsize=LEGFS - 2, frameon=False)
    ax_title(ax, r"$D^{*}$ MC closure (truth = class 1, signal window)")
    save(fig, outdir, "dstar_closure")


def ds_fig_kaon_p(kp_d, w_d, kp_m, w_m, scale, outdir):
    edges = DS_P_EDGES
    hd, ed = hist_w(kp_d, edges, w_d)
    hm, em = hist_w(kp_m, edges, w_m)
    wid = np.diff(edges)
    fig, ax, axr = fig_ratio()
    data_mc_panel(ax, axr, edges, hd / wid, ed / wid, [(hm * scale / wid, COLORS[0], "MC")], em * scale / wid,
                  ylabel="Kaons / GeV (subtracted)")
    ax.set_yscale("log")
    logx(axr)
    ax.legend(loc="upper right", fontsize=LEGFS - 1, frameon=False)
    axr.set_xlabel("kaon momentum $p$ [GeV]")
    ax_title(ax, r"$D^{*}$ kaons, sideband-subtracted, data and MC")
    save(fig, outdir, "dstar_kaon_p")


# ---- main ------------------------------------------------------------------------------------------------------
_DS_POOL = {}


def _ds_replica(args):
    """Pool worker: one bootstrap replica of one D* sample (inherited from the parent by fork). The Poisson event
    weights are drawn from the generator state st, the weights and pull summaries redone; where the core fit of a bin
    fails, core_fallback is used. Returns {method: (per bin [n, mean, sigma], per bin fallback flag)}."""
    tag, st = args
    d, rs, ws, truth, ev, nominal = _DS_POOL[tag]
    rng = np.random.default_rng()
    rng.bit_generator.state = st
    e = rng.poisson(1., ev.max() + 1)[ev].astype(np.float64)
    pull = d["K_dEdx_wires_pull_kaon"]
    w_sb, w_ws, _ = ds_weights(d, rs, ws, e)
    out = {}
    for meth, w in [("sideband", w_sb), ("wrongsign", w_ws)] + ([("truth", e * truth)] if truth is not None else []):
        nz = w != 0
        bins = pull_summary(d["K_p"][nz], pull[nz], w[nz], DS_P_EDGES)
        fl = []
        for i, (b, (m0, s0)) in enumerate(zip(bins, nominal[(tag, meth)])):
            fl.append(0)
            if not np.isfinite(b["mean"]) and np.isfinite(m0):
                inb = nz & (d["K_p"] >= DS_P_EDGES[i]) & (d["K_p"] < DS_P_EDGES[i + 1]) & (pull > NA + 1)
                g = core_fallback(pull[inb], w[inb], m0, s0)
                b.update(mean=float(g[0]), sigma=float(g[2]))
                fl[-1] = 1
        out[meth] = ([[b[q] for q in ("n", "mean", "sigma")] for b in bins], fl)
    return out


def ds_bootstrap_errors(records, samples, n_boot, nproc):
    """Bootstrap errors of the D* results: per replica a Poisson(1) weight per event, the per-bin scales and weights
    recomputed (ds_weights), the pull summary redone (_ds_replica, in a fork process pool; the generator of each
    sample is advanced in the parent, so the replicas do not depend on the number of processes). Added to each bin
    of each record: the spread over the replicas of the yield, the pull mean and the pull width (n_bs_err,
    mean_bs_err, sigma_bs_err: half width of the central 68 % interval; *_bs_sd: standard deviation). Unlike the
    per-bin fit errors n_err, mean_err, sigma_err it includes the statistics of the wrong-sign scale. A replica whose
    core fit fails in a bin gets the fallback fit core_fallback started at the nominal mean and width; their number is
    stored as core_bs_nfail (core_bs_nlost: replicas left without a value because the fallback failed too), and the
    spread without these replicas as mean_bs_err_dropfail / sigma_bs_err_dropfail.
    samples = {"data": (d, rs, ws), "mc": (d, rs, ws, truth)}."""
    nominal = {(r["sample"], r["method"]): [(b["mean"], b["sigma"]) for b in r["bins"]] for r in records}
    tasks = []
    for tag, sm in samples.items():
        ev = np.unique(sm[0]["evid"], return_inverse=True)[1]
        _DS_POOL[tag] = (*sm[:3], sm[3] if len(sm) > 3 else None, ev, nominal)
        rng = np.random.default_rng(12345 if tag == "data" else 54321)
        for _ in range(n_boot):
            tasks.append((tag, rng.bit_generator.state))
            rng.poisson(1., ev.max() + 1)          # advance the generator to the next replica
    sys.stdout.flush()
    with mp.get_context("fork").Pool(max(1, nproc)) as pool:
        outs = pool.map(_ds_replica, tasks, chunksize=1)
    _DS_POOL.clear()
    reps, fails = {}, {}
    for (tag, _), o in zip(tasks, outs):
        for meth, (vals, fl) in o.items():
            reps.setdefault((tag, meth), []).append(vals)
            fails.setdefault((tag, meth), []).append(fl)
    for r in records:
        a = np.array(reps[(r["sample"], r["method"])])          # replica x bin x (n, mean, sigma)
        fl = np.array(fails[(r["sample"], r["method"])], bool)  # replica x bin
        hw, sd = bs_spread(a)
        for i, b in enumerate(r["bins"]):
            kept = ~fl[:, i]
            hwd = hw[i, 1:] if kept.all() else bs_spread(a[kept, i, 1:])[0] if kept.sum() > 1 else (np.nan, np.nan)
            b.update(n_bs_err=float(hw[i, 0]), mean_bs_err=float(hw[i, 1]), sigma_bs_err=float(hw[i, 2]),
                     n_bs_sd=float(sd[i, 0]), mean_bs_sd=float(sd[i, 1]), sigma_bs_sd=float(sd[i, 2]),
                     core_bs_nfail=int(fl[:, i].sum()), core_bs_nrep=int(len(fl)),
                     core_bs_nlost=int((~np.isfinite(a[:, i, 1])).sum()),
                     mean_bs_err_dropfail=float(hwd[0]), sigma_bs_err_dropfail=float(hwd[1]))
    return records


def ds_run(data_files, mc_files, outdir, nproc, n_boot=0):
    """D* step: kaon dE/dx from D*+ -> D0(K- pi+) pi+_slow candidates (and charge conjugates), data and MC.

    What it does
      1. Offline selection of the stored candidates (DS_SELECTION): the finder's tight requirements without
         its mass windows (analyzer_dstar.h), then a window on m(K pi). No dE/dx quantity is used anywhere in the
         selection, so the kaon dE/dx is unbiased.
      2. delta-m = m(K pi pi_slow) - m(K pi). Right sign (RS) = the slow pion has the charge of the D0 pion (the
         signal); wrong sign (WS) = the opposite charge (combinatorial background only, see "WS reflection").
         RS is required explicitly (ds_rs == 1): the finder's flags ds_tight and ds_loose do not include it.
         The delta-m signal window and the upper sideband are DS_DM_SIGNAL and DS_DM_SIDEBAND; there is no lower
         sideband because delta-m starts at the pion mass, just below the peak.
      3. Background subtraction per kaon-momentum bin (DS_P_EDGES), two methods with per-candidate weights
         (ds_weights):
           sideband  (main): +1 for RS candidates in the signal window, -s for RS candidates in the upper
                     sideband. The background under the peak rises from the delta-m threshold, so a flat
                     extrapolation is wrong; s = N_WS(signal window) / N_WS(sideband), i.e. the WS delta-m shape
                     gives the ratio, separately in each kaon-momentum bin.
           wrongsign (cross-check): +1 for RS candidates in the signal window, -r for WS candidates in the signal
                     window, r = N_RS(sideband) / N_WS(sideband) per kaon-momentum bin.
         Both methods subtract the same NUMBER of candidates per bin (s N_RS(sb) = r N_WS(sw)); they differ in
         which tracks represent the background dE/dx (RS sideband kaons or WS signal-window kaons).
      4. Per kaon-momentum bin: the subtracted distribution of the kaon wire dE/dx pull under the kaon hypothesis,
         ds_K_dEdx_wires_pull_kaon = (value - expected_kaon) / sigma_kaon (ALPHA's expectation, a per-run
         reference), its Gaussian-core mean and width (core_gauss; the weighted mean and RMS in WINDOW_STATS_RANGE as
         the alternative), data and MC; the dE/dx value vs p with ALPHA's expected kaon and pion values averaged over
         the same tracks.
      5. MC closure: the subtracted kaon yield and pull vs the truth-matched signal (ds_trueClass 1 in the signal
         window) and the fraction of true kaons in the subtracted sample.
      6. With n_boot > 0 (option --bootstrap): bootstrap errors (ds_bootstrap_errors).

    WS reflection. A true D*+ -> D0 pi+ with the K and pi masses exchanged (ds_trueClass 2) has the slow-pion charge
    opposite to its "pion" leg, so it is a WS candidate, and peaks in delta-m when its swapped m(K pi) falls in the
    D0 window. It would bias both methods (too much background). DS_WS_SWAP_VETO removes a WS candidate whose own
    three tracks, with K and pi exchanged (an RS candidate), pass the m(K pi) window. RS candidates are not vetoed.

    Multiple candidates. Every candidate is kept with its weight: a kaon track that appears in several candidates
    (different slow pions or D0 partners) is counted several times. The subtraction remains unbiased because the
    sideband candidates are counted the same way; choosing one candidate per kaon (e.g. the one closest to the
    nominal delta-m) would sculpt the delta-m distribution and is therefore avoided.

    MC normalisation: MC is scaled to data by the ratio of the numbers of selected events (tree entries), so yields
    per selected hadronic event are compared.

    Every window, cut and binning is a PROVISIONAL constant at the top of the D* section (DS_*): the windows come
    from the measured peak widths, the cuts from the finder's tight working point.

    Output in outdir: figures in dstar/ (PNG + PDF), results_dstar.json (per-bin pull statistics, one record per
    method and sample) and yields_dstar.json (cutflow, windows, yields and scales per bin, closure).
    """
    figdir = os.path.join(outdir, "dstar")
    os.makedirs(figdir, exist_ok=True)
    D = load(data_files, ds_per_file, nproc, False)
    M = load(mc_files, ds_per_file, nproc, True)
    nev_d, nev_m = int(D["nevt"].sum()), int(M["nevt"].sum())
    scale = nev_d / nev_m
    Y = dict(selection=DS_SELECTION, mkpi_half_window_GeV=DS_MKPI_HALF, dm_signal_GeV=DS_DM_SIGNAL,
             dm_sideband_GeV=DS_DM_SIDEBAND, ws_swap_veto=DS_WS_SWAP_VETO, p_edges_GeV=DS_P_EDGES.tolist(),
             n_files=dict(data=len(data_files), mc=len(mc_files)), n_events=dict(data=nev_d, mc=nev_m),
             mc_scale_to_data=scale)
    sel = {}
    for tag, d in (("data", D), ("mc", M)):
        base = d["base"] == 1
        rs, ws = base & (d["rs"] == 1), base & (d["rs"] == 0)
        mw = ds_mkpi_ok(d["m_kpi"])
        veto = ds_mkpi_ok(np.nan_to_num(d["swap_m_kpi"], nan=-1.))
        ws_v = ws & mw & ~veto if DS_WS_SWAP_VETO else ws & mw
        sel[tag] = dict(rs=rs & mw, ws=ws_v, ws_noveto=ws & mw, rs_nom=rs)
        sw = in_win(d["dm"], DS_DM_SIGNAL)
        sb = in_win(d["dm"], DS_DM_SIDEBAND)
        Y[f"cutflow_{tag}"] = {
            "candidates stored": int(d["ncand_all"].sum()), "RS candidates stored": int(d["ncand_all_rs"].sum()),
            "offline selection, RS": int(rs.sum()), "offline selection, WS": int(ws.sum()),
            "+ m(K pi) window, RS": int((rs & mw).sum()), "+ m(K pi) window, WS": int((ws & mw).sum()),
            "+ m(K pi) window, WS after the swap veto": int(ws_v.sum()),
            "RS signal window": int((rs & mw & sw).sum()), "RS sideband": int((rs & mw & sb).sum()),
            "WS signal window (vetoed)": int((ws_v & sw).sum()), "WS sideband (vetoed)": int((ws_v & sb).sum()),
            "WS signal window (no veto)": int((ws & mw & sw).sum()),
            "finder ds_tight, RS": int(((d["tight"] == 1) & (d["rs"] == 1)).sum()),
            "finder ds_tight, WS": int(((d["tight"] == 1) & (d["rs"] == 0)).sum()),
            "finder ds_loose, RS": int(((d["loose"] == 1) & (d["rs"] == 1)).sum()),
            "finder ds_loose, WS": int(((d["loose"] == 1) & (d["rs"] == 0)).sum()),
        }
    cl = _ds_mc_class(M)
    s_m = sel["mc"]

    # ---- mass figures ----
    sw_d, sb_d = in_win(D["dm"], DS_DM_SIGNAL), in_win(D["dm"], DS_DM_SIDEBAND)
    # WS histogram normalised to RS in the sideband for the overlay
    n_rs_sb = (sel["data"]["rs"] & sb_d).sum()
    n_ws_sb = max((sel["data"]["ws"] & sb_d).sum(), 1)
    ds_fig_rs_ws(D["dm"][sel["data"]["rs"]], D["dm"][sel["data"]["ws"]], n_rs_sb / n_ws_sb, DS_DM_FIG_EDGES, figdir)
    marks = DS_DM_SIGNAL + DS_DM_SIDEBAND
    ds_fig_mass(D["dm"][sel["data"]["rs"]], (M["dm"][s_m["rs"]], cl[s_m["rs"]]), DS_DM_FIG_EDGES,
                r"$\Delta m$ [GeV]", r"$D^{*}$ RS, offline selection + $m(K\pi)$ window", "dstar_dm_rs_datamc",
                figdir, scale, marks)
    ds_fig_mass(D["dm"][sel["data"]["ws"]], (M["dm"][s_m["ws"]], cl[s_m["ws"]]), DS_DM_FIG_EDGES,
                r"$\Delta m$ [GeV]", r"$D^{*}$ WS, offline + $m(K\pi)$ window, swap veto",
                "dstar_dm_ws_datamc", figdir, scale, marks)
    ds_fig_mass(D["dm"][sel["data"]["ws_noveto"]], (M["dm"][s_m["ws_noveto"]], cl[s_m["ws_noveto"]]),
                DS_DM_FIG_EDGES, r"$\Delta m$ [GeV]", r"$D^{*}$ WS, offline + $m(K\pi)$ window, NO swap veto",
                "dstar_dm_ws_noveto_datamc", figdir, scale, marks)
    sw_m = in_win(M["dm"], DS_DM_SIGNAL)
    ds_fig_mass(D["m_kpi"][sel["data"]["rs_nom"] & sw_d], (M["m_kpi"][s_m["rs_nom"] & sw_m], cl[s_m["rs_nom"] & sw_m]),
                DS_MKPI_FIG_EDGES, r"$m(K\pi)$ [GeV]", r"$D^{*}$ RS, offline selection, $\Delta m$ signal window",
                "dstar_mkpi_datamc", figdir, scale, (M_D0 - DS_MKPI_HALF, M_D0 + DS_MKPI_HALF))

    # ---- subtraction ----
    W = {tag: ds_weights(d, sel[tag]["rs"], sel[tag]["ws"]) for tag, d in (("data", D), ("mc", M))}
    Y["subtraction_per_bin"] = {tag: W[tag][2] for tag in W}
    Y["ws_reflection_mc"] = dict(
        ws_signal_window_class2_no_veto=int((s_m["ws_noveto"] & in_win(M["dm"], DS_DM_SIGNAL) & (cl == 2)).sum()),
        ws_signal_window_class2_after_veto=int((s_m["ws"] & in_win(M["dm"], DS_DM_SIGNAL) & (cl == 2)).sum()),
        rs_signal_window_class1=int((s_m["rs"] & in_win(M["dm"], DS_DM_SIGNAL) & np.isin(cl, (1, 5))).sum()))
    pull = {t: d["K_dEdx_wires_pull_kaon"] for t, d in (("data", D), ("mc", M))}
    truth = s_m["rs"] & in_win(M["dm"], DS_DM_SIGNAL) & np.isin(cl, (1, 5))
    records = []
    for tag, d in (("data", D), ("mc", M)):
        for meth, w, lab in (("sideband", W[tag][0], "sideband-subtracted"), ("wrongsign", W[tag][1], "WS-subtracted")):
            nz = w != 0
            records.append(dict(channel="dstar", method=meth, sample=tag, det="wires", hyp="kaon",
                                label=f"{'data' if tag == 'data' else 'MC'}, {lab}",
                                bins=pull_summary(d["K_p"][nz], pull[tag][nz], w[nz], DS_P_EDGES)))
    records.append(dict(channel="dstar", method="truth", sample="mc", det="wires", hyp="kaon",
                        label="MC, truth-matched signal (class 1)",
                        bins=pull_summary(M["K_p"][truth], pull["mc"][truth], np.ones(int(truth.sum())), DS_P_EDGES)))
    if n_boot > 0:
        ds_bootstrap_errors(records, {"data": (D, sel["data"]["rs"], sel["data"]["ws"]),
                                      "mc": (M, s_m["rs"], s_m["ws"], truth.astype(float))}, n_boot, nproc)
    write_results(os.path.join(outdir, "results_dstar.json"), records)
    # kaons with a wire dE/dx measurement (pull_summary drops the others and counts them in n_nodedx)
    Y["subtracted_kaons_with_dedx"] = {f"{r['sample']}_{r['method']}": dict(
        total=float(sum(b["n"] for b in r["bins"])), per_bin=[round(b["n"], 1) for b in r["bins"]],
        per_bin_err=[round(b["n_err"], 1) for b in r["bins"]],
        without_dedx=float(sum(b["n_nodedx"] for b in r["bins"]))) for r in records}

    # ---- pull figures ----
    for i, (lo, hi) in enumerate(zip(DS_P_EDGES[:-1], DS_P_EDGES[1:])):
        bd = (D["K_p"] >= lo) & (D["K_p"] < hi) & (W["data"][0] != 0) & (pull["data"] > NA + 1)
        bm = (M["K_p"] >= lo) & (M["K_p"] < hi) & (W["mc"][0] != 0) & (pull["mc"] > NA + 1)
        bt = truth & (M["K_p"] >= lo) & (M["K_p"] < hi) & (pull["mc"] > NA + 1)
        _ds_pull_hist_fig(i, lo, hi, pull["data"][bd], W["data"][0][bd], pull["mc"][bm], W["mc"][0][bm],
                          pull["mc"][bt], figdir)
    ds_fig_pull_summary(records, figdir)
    ds_fig_kaon_p(D["K_p"], W["data"][0], M["K_p"], W["mc"][0], scale, figdir)

    # ---- dE/dx value vs p ----
    rows = {}
    for tag, d in (("data", D), ("mc", M)):
        rows[tag] = ds_dedx_vs_p(d["K_p"], d["K_dEdx_wires_value"], d["K_dEdx_wires_expected_kaon"],
                                 d["K_dEdx_wires_expected_pi"], W[tag][0])
    Y["dedx_vs_p_sideband"] = rows
    ds_fig_dedx_vs_p(rows["data"], rows["mc"], figdir)

    # ---- MC closure ----
    istk = np.abs(M["K_truePdg"]) == 321
    truth_n = np.array([((M["K_p"] >= lo) & (M["K_p"] < hi) & truth).sum() for lo, hi in zip(DS_P_EDGES[:-1], DS_P_EDGES[1:])])
    clos, kfr = {}, {}
    for meth, w in (("sideband", W["mc"][0]), ("wrongsign", W["mc"][1])):
        v, kf = [], []
        for lo, hi in zip(DS_P_EDGES[:-1], DS_P_EDGES[1:]):
            b = (M["K_p"] >= lo) & (M["K_p"] < hi)
            v.append((w[b].sum(), np.sqrt((w[b] ** 2).sum())))
            kf.append(float((w[b] * istk[b]).sum() / w[b].sum()) if w[b].sum() > 0 else np.nan)
        clos[meth], kfr[meth] = v, kf
    ds_fig_closure(clos["sideband"], clos["wrongsign"], truth_n, kfr["sideband"], kfr["wrongsign"], figdir)
    Y["closure_mc"] = dict(truth_class1_signal_window=truth_n.tolist(),
                           subtracted=dict((k, [round(a, 1) for a, _ in v]) for k, v in clos.items()),
                           true_kaon_fraction_of_subtracted=kfr)
    with open(os.path.join(outdir, "yields_dstar.json"), "w") as f:
        json.dump(Y, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print(f"dstar: {nev_d} data / {nev_m} MC events; subtracted kaons data (sideband) "
          f"{Y['subtracted_kaons_with_dedx']['data_sideband']['total']:.0f}; figures in {figdir}")
    return Y

# ====================================================================================================================
# 3. phi -> K+ K-: tag-and-probe
# ====================================================================================================================
M_PHI = 1.019461            # phi(1020) mass [GeV] (as kPhi of aleph_units.h)
GAMMA_PHI = 0.004249        # phi(1020) full width [GeV], PDG
M_THR = 2 * M_K             # K+ K- threshold [GeV]
M_E = 0.00051099895         # electron mass [GeV] (as kElectron of aleph_units.h)
PHI_FLAG_PDAU = 1.0         # both kaons above this momentum [GeV] for the finder's flags (WP_PDAU of analyzer_phikk.h)

# ---- PROVISIONAL choices -----------------------------------------------------------------------------------------
PHI_SEL_CHI2_MAX = 10.      # vertex-fit chi2 (ndf = 1) upper cut
PHI_SEL_DPVSIG_MAX = 5.     # prompt-pair option (--phi-prompt): 0 <= |vertex - PV| significance < this
PHI_SIG = (1.0115, 1.0275)  # signal window [GeV]: m_phi +- 8 MeV (about Gamma + 2-3 x resolution), on the bin grid
# MC only: the generator has a narrow f0(980) -> K+K- line at m(KK) ~ 1.000 GeV, absent in data. The window
# PHI_F0_EXCL is left out of every fit and of the sidebands, in data and MC alike; the f0 pairs outside it change
# the MC closure by at most 0.013 per bin [measured, 1994 MC, not by this script].
PHI_F0_EXCL = (0.999, 1.001)
PHI_SB = ((0.995, 0.999), (1.001, 1.004), (1.035, 1.065))   # sidebands [GeV], >= 15 MeV from the peak
PHI_TAG_PULLK_MAX = 2.      # tag: |wire pull_kaon| < this (tags A and B)
PHI_TAG_PULLPI_MIN = 2.     # tag B: also |wire pull_pi| > this
PHI_P_EDGES = np.array([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0])  # [GeV]
# 0.5 MeV bins over the stored m(KK) range [GeV] (M_LO to M_HI of analyzer_phikk.h)
PHI_MASS_EDGES = np.round(np.arange(0.980, 1.1000001, 0.0005), 5)
PHI_FIT_RANGE = (0.9875, 1.100)   # m(KK) range of the fits [GeV] (see _phi_bkg_thr)
PHI_MIN_FIT_ENTRIES = 200   # fewer probes in a momentum bin: use the background scale of the fit of all probes
# dE/dx-free photon-conversion veto of the pair (see phi_pair_mee). A K0s or Lambda mass-window veto is not needed:
# their pairs lie at m(KK) >= 1.065 GeV (K0s) or are negligible in the signal window (Lambda) [measured, 1994 MC,
# not by this script].
PHI_VETO_MEE_MAX = 0.030    # photon conversion: m(e+e-) of the two legs below this [GeV], or
PHI_VETO_MEE_DISPL_MAX = 0.100  # m(e+e-) below this [GeV] for a pair vertex displaced transversely by more than
PHI_VETO_RXY_MIN = 2.0      # this from the beam line [cm] (conversions in the material: their m(e+e-) at the
                            # fitted vertex reaches ~0.1 GeV)
PHI_VETOES = {"none": (), "conv": ("conv",)}
# Order of the Chebyshev series in the exponent of the threshold function (_phi_bkg_thr). The main order 6 was chosen
# by the fit quality in data. It is a compromise [measured on the 1994 MC by injecting a Voigtian signal on the true
# background, not by this script]: order 6 absorbs part of the signal into the background (up to 17 % in the lowest
# momentum bin, at most 3 % above 2 GeV), higher orders absorb more, lower orders leave larger background-shape
# biases. The results are therefore also computed with every order of PHI_THR_ORDERS_SYST, and half the spread
# (max - min) over these orders is quoted as the background-model systematic.
PHI_THR_ORDER = 6
PHI_THR_ORDERS_SYST = (4, 5, 6, 7, 8)
PHI_CORE_MODE_WINDOW = 3.   # _phi_core: pull entries farther than this from the mode are left out of the core fit

# Two tag definitions: tag A is the main one, tag B a cross-check (see phi_run, step 3). In the probe-momentum bins
# from PHI_TAG_SYST_PMIN up, PHI_TAG_SYST_FRACTION x |data tag B - tag A| of the pull mean is a systematic
# (both PROVISIONAL).
PHI_TAG_MAIN, PHI_TAG_CHECK = "A", "B"
PHI_TAG_LIST = (PHI_TAG_MAIN, PHI_TAG_CHECK)
PHI_TAG_SYST_PMIN = 2.0      # [GeV] lower edge of the probe-momentum bins that get the tag systematic
PHI_TAG_SYST_FRACTION = 1.0  # systematic = this x |data tag B - tag A| (1 = the full difference)
PHI_TAGS = {"A": f"tag |pull_K| < {PHI_TAG_PULLK_MAX:g}",
            "B": f"tag |pull_K| < {PHI_TAG_PULLK_MAX:g}, |pull_pi| > {PHI_TAG_PULLPI_MIN:g}"}
PHI_LABELS = {"fit_thr": "threshold-function fit, sideband subtraction (main)",
              "truth": "MC truth: kaons of true phi pairs"}
PHI_CLASS_LABELS = {1: "K+K- from one phi", 2: "K+K-, not from one phi", 3: "one true kaon", 0: "no true kaon"}
PHI_CLASS_COLORS = {1: COLORS[1], 2: COLORS[2], 3: COLORS[0], 0: COLORS[7]}

PHI_LEG_COLS = ("p", "dEdx_wires_value", "dEdx_wires_expected_kaon", "dEdx_wires_sigma_kaon", "dEdx_wires_pull_kaon",
                "dEdx_wires_expected_pi", "dEdx_wires_pull_pi")
PHI_LEG_MC = ("truePdg",)
PHI_PAIR_COLS = ("invM", "chi2", "dpvSig", "same_sign", "wp", "tight", "k1_p", "k2_p", "vx", "vy")
PHI_PAIR_MC = ("trueClass",)
# probe-level names: pr_ = probe leg, tg_ = tag leg
PHI_PR_MAP = {"p": "p", "val": "dEdx_wires_value", "expK": "dEdx_wires_expected_kaon", "sigK": "dEdx_wires_sigma_kaon",
              "pullK": "dEdx_wires_pull_kaon", "expPi": "dEdx_wires_expected_pi"}
PHI_TG_MAP = {"pullK": "dEdx_wires_pull_kaon", "pullPi": "dEdx_wires_pull_pi"}


# ---- pair mass under the electron hypothesis (no dE/dx) ----------------------------------------------------------
def phi_pair_mee(m, p1, p2):
    """From the stored K K mass m and the two leg momenta p1, p2 at the fitted vertex (the momenta the finder used
    for m), the scalar product p1.p2 follows exactly: m^2 = 2 m_K^2 + 2 (E1 E2 - p1.p2). That gives the pair mass
    under the e+e- assignment, for the conversion veto."""
    m, p1, p2 = (np.asarray(x, np.float64) for x in (m, p1, p2))
    e1, e2 = np.sqrt(p1 * p1 + M_K * M_K), np.sqrt(p2 * p2 + M_K * M_K)
    dot = e1 * e2 - 0.5 * (m * m - 2 * M_K * M_K)
    ea, eb = np.sqrt(p1 * p1 + M_E * M_E), np.sqrt(p2 * p2 + M_E * M_E)
    return np.sqrt(np.clip(M_E * M_E + M_E * M_E + 2 * (ea * eb - dot), 0, None))


# ---- reading (one file per worker) -------------------------------------------------------------------------------
def _phi_read_file(path, is_mc):
    """Per-file reader: the cutflow counters (arrays of length 1, summed later) and one entry per probe of the
    pairs that pass the vertex-fit chi2 cut or one of the finder's flags (the prompt requirement is an option
    applied later: its flag is stored)."""
    import uproot
    import awkward as ak
    cols = [f"phi_{c}" for c in PHI_PAIR_COLS + (PHI_PAIR_MC if is_mc else ())]
    for leg in ("k1", "k2"):
        cols += [f"phi_{leg}_{c}" for c in PHI_LEG_COLS + (PHI_LEG_MC if is_mc else ()) if f"phi_{leg}_{c}" not in cols]
    with uproot.open(path) as f:
        t = f["events"]
        nev = t.num_entries
        a = t.arrays(cols)
    d = {c[4:]: np.asarray(ak.flatten(a[c])) for c in cols}
    ncand = np.asarray(ak.num(a["phi_invM"]))
    tag = zlib.crc32(os.path.basename(path).encode()) & 0x7fffffff
    evid = np.int64(tag) * 2 ** 24 + np.repeat(np.arange(nev, dtype=np.int64), ncand)

    m = d["invM"]
    win = (m >= PHI_SIG[0]) & (m < PHI_SIG[1])
    os_ = d["same_sign"] == 0
    chi2 = d["chi2"] < PHI_SEL_CHI2_MAX
    prompt = (d["dpvSig"] >= 0) & (d["dpvSig"] < PHI_SEL_DPVSIG_MAX)
    lowp = np.minimum(d["k1_p"], d["k2_p"]) < PHI_FLAG_PDAU
    out = {"nev": np.array([nev]), "cf_dpvsig_undefined": np.array([np.sum(d["dpvSig"] < 0)])}
    steps = {"stored": np.ones_like(os_), "opposite_sign": os_, "os_chi2": os_ & chi2, "os_prompt": os_ & prompt,
             "os_chi2_prompt": os_ & chi2 & prompt}
    for k, s in steps.items():
        out[f"cf_{k}"] = np.array([s.sum()])
        out[f"cf_{k}_win"] = np.array([(s & win).sum()])
        out[f"cf_{k}_win_lowp"] = np.array([(s & win & lowp).sum()])
        if is_mc:
            out[f"cf_{k}_win_cls1"] = np.array([(s & win & (d["trueClass"] == 1)).sum()])
            out[f"cf_{k}_win_lowp_cls1"] = np.array([(s & win & lowp & (d["trueClass"] == 1)).sum()])

    keep = chi2 | (d["wp"] == 1) | (d["tight"] == 1)
    f4 = lambda x: np.asarray(x, np.float32)    # noqa: E731
    pair = {"mkk": f4(m[keep]), "ss": d["same_sign"][keep].astype(np.int8), "chi2ok": chi2[keep].astype(np.int8),
            "prompt": prompt[keep].astype(np.int8), "evid": evid[keep],
            "mee": f4(phi_pair_mee(m[keep], d["k1_p"][keep], d["k2_p"][keep])),
            "rxy": f4(np.hypot(d["vx"][keep], d["vy"][keep]))}
    if is_mc:
        pair["cls"] = d["trueClass"][keep].astype(np.int8)
    parts = []
    for pr, tg in (("k1", "k2"), ("k2", "k1")):
        q = dict(pair)
        for k, c in PHI_PR_MAP.items():
            q["pr_" + k] = d[f"{pr}_{c}"][keep].astype(np.float32)
        for k, c in PHI_TG_MAP.items():
            q["tg_" + k] = d[f"{tg}_{c}"][keep].astype(np.float32)
        if is_mc:
            q["pr_pdg"] = d[f"{pr}_truePdg"][keep].astype(np.int32)
        parts.append(q)
    for k in parts[0]:
        out[k] = np.concatenate([parts[0][k], parts[1][k]])
    return out


def _phi_load(files, nproc, is_mc):
    d = load(files, _phi_read_file, nproc, is_mc)
    cf = {k: int(d.pop(k).sum()) for k in list(d) if k.startswith("cf_")}
    nev = int(d.pop("nev").sum())
    return d, cf, nev


# ---- m(KK) model -------------------------------------------------------------------------------------------------
def _phi_voigt(m, m0, sg):
    from scipy.special import voigt_profile
    return voigt_profile(m - m0, sg, GAMMA_PHI / 2)


def _phi_bkg_thr(m, a, *c):
    """Background shape: a threshold function q^a exp(sum_k c_k T_k(x)), q = m - 2 m_K, T_k the Chebyshev
    polynomials (k = 1..order, order = number of coefficients c), x = m mapped linearly onto [-1, 1] over the fit
    range PHI_FIT_RANGE (from the K K threshold region to 1.10 GeV), fitted per probe-momentum bin. Lower orders
    (and a short range) miss the kinematic structure of the background at low probe momentum, where the tag and the
    0.3 GeV momentum floor sculpt the m(KK) spectrum."""
    lo, hi = PHI_FIT_RANGE
    q = np.clip(m - M_THR, 0., None)
    x = 2 * (m - lo) / (hi - lo) - 1
    return np.clip(q ** a * np.exp(np.polynomial.chebyshev.chebval(x, [0.] + list(c))), 1e-12, None)


def _phi_integral(f, lo, hi, n=400):
    x = np.linspace(lo, hi, n + 1)
    y = f(x)
    return float(np.sum(0.5 * (y[1:] + y[:-1])) * (hi - lo) / n)


def _phi_bin_integrals(f, edges, nsub=8):
    x = edges[:-1, None] + (np.arange(nsub) + 0.5)[None, :] / nsub * np.diff(edges)[:, None]
    return f(x).mean(axis=1) * np.diff(edges)


def phi_fit_mass(m, m0=None, sg=None, w=None, order=PHI_THR_ORDER):
    """Binned extended Poisson likelihood fit of the m(KK) spectrum (weights w) in PHI_FIT_RANGE: a Voigtian (phi
    width fixed) plus the threshold-function background of the given order. The phi mass m0 and resolution sg are
    free when not given. Returns a dict with the parameters, the signal and background integrals in PHI_SIG and
    PHI_SB, the background scale s = B(PHI_SIG) / B(PHI_SB) and the fit quality (Pearson chi2 over the non-empty
    bins, ndf, and the chi2 p-value: at ndf = 210, chi2/ndf = 1.4 is already a 3.7 sigma excess)."""
    from scipy.optimize import minimize
    from scipy.stats import chi2 as chi2_dist
    lo, hi = PHI_FIT_RANGE
    edges = PHI_MASS_EDGES[(PHI_MASS_EDGES >= lo - 1e-9) & (PHI_MASS_EDGES <= hi + 1e-9)]
    n = np.histogram(m, edges, weights=w)[0]
    lo, hi = edges[0], edges[-1]
    use = ~((edges[:-1] >= PHI_F0_EXCL[0] - 1e-9) & (edges[1:] <= PHI_F0_EXCL[1] + 1e-9))   # bins in the fit
    free = m0 is None
    ntot = max(n[use].sum(), 1.)
    sb_n = sum(n[(edges[:-1] >= a) & (edges[1:] <= b)].sum() for a, b in PHI_SB)
    sb_w = sum(b - a for a, b in PHI_SB)
    ns0 = max(n[(edges[:-1] >= PHI_SIG[0]) & (edges[1:] <= PHI_SIG[1])].sum() - sb_n * (PHI_SIG[1] - PHI_SIG[0]) / sb_w,
              0.02 * ntot)
    s0, sbnd = [0.5] + [0.] * order, [(0.01, 5.)] + [(-20., 20.)] * order   # start values and bounds of the shape
    nsh = len(s0)

    def unpack(x):
        ns, nb, c = x[0], x[1], x[2:2 + nsh]
        mm, ss = (x[2 + nsh], x[3 + nsh]) if free else (m0, sg)
        return ns, nb, c, mm, ss

    def model_f(x):
        ns, nb, c, mm, ss = unpack(x)
        sig = _phi_bin_integrals(lambda t_: _phi_voigt(t_, mm, ss), edges) / _phi_integral(lambda t_: _phi_voigt(t_, mm, ss), lo, hi)
        bkg = _phi_bin_integrals(lambda t_: _phi_bkg_thr(t_, *c), edges) / _phi_integral(lambda t_: _phi_bkg_thr(t_, *c), lo, hi)
        return ns * sig + nb * bkg

    # The constant sum(n - n ln n) over the fitted bins (the NLL of the saturated model, mu = n) is subtracted: the
    # minimum is the same, but the NLL becomes ~ chi2/2 (a few hundred) instead of ~ -2e6 per momentum bin. With the
    # large value, the finite-difference gradients and the relative stopping rules of L-BFGS-B and Powell lose the
    # needed precision and the minimiser stops early, at a point that depends on the start [measured].
    pos = use & (n > 0)
    nll0 = float(np.sum(n[pos] - n[pos] * np.log(n[pos])))

    def nll(x):
        mu = np.clip(model_f(x)[use], 1e-9, None)
        return float(np.sum(mu - n[use] * np.log(mu))) - nll0

    x0 = [ns0, ntot - ns0] + list(s0) + ([M_PHI, 0.0015] if free else [])
    bounds = [(0., 5 * ntot), (0., 5 * ntot)] + list(sbnd) + ([(1.010, 1.030), (0.0002, 0.006)] if free else [])
    scale_x = np.array([max(ntot, 1.), max(ntot, 1.)] + [1.] * nsh + ([0.01, 0.001] if free else []))
    sbounds = [(b0 / s, b1 / s) for (b0, b1), s in zip(bounds, scale_x)]
    r1 = minimize(lambda y: nll(y * scale_x), np.array(x0) / scale_x, method="L-BFGS-B", bounds=sbounds)
    r2 = minimize(lambda y: nll(y * scale_x), r1.x, method="Powell", bounds=sbounds)
    best = r2 if r2.fun <= r1.fun else r1
    if free:
        # with the phi mass and resolution free, the resolution can be a nearly flat direction: one more pass with
        # tighter tolerances reaches the minimum [measured]
        r3 = minimize(lambda y: nll(y * scale_x), best.x, method="L-BFGS-B", bounds=sbounds,
                      options=dict(ftol=1e-14, gtol=1e-9, maxiter=5000))
        r4 = minimize(lambda y: nll(y * scale_x), r3.x, method="Powell", bounds=sbounds, options=dict(ftol=1e-12))
        best = min((best, r3, r4), key=lambda r: r.fun)
    x = best.x * scale_x
    ns, nb, c, mm, ss = unpack(x)
    vnorm = _phi_integral(lambda t_: _phi_voigt(t_, mm, ss), lo, hi)
    S = lambda r: ns * _phi_integral(lambda t_: _phi_voigt(t_, mm, ss), *r) / vnorm   # noqa: E731
    bnorm = _phi_integral(lambda t_: _phi_bkg_thr(t_, *c), lo, hi)
    B = lambda r: nb * _phi_integral(lambda t_: _phi_bkg_thr(t_, *c), *r) / bnorm     # noqa: E731
    b_sig, b_sb = B(PHI_SIG), sum(B(r) for r in PHI_SB)
    mu = model_f(x)
    ok = (n > 0) & use
    chi2 = float(np.sum((n[ok] - mu[ok]) ** 2 / mu[ok].clip(1e-9)))
    ndf = int(ok.sum()) - 2 - nsh - (2 if free else 0)
    return dict(ok=bool(np.isfinite(best.fun)), nll=float(best.fun), order=order, n=float(n.sum()), ns=float(ns),
                nb=float(nb), shape=[float(v) for v in c], m0=float(mm), sigma=float(ss), S_sig=float(S(PHI_SIG)),
                B_sig=float(b_sig), B_sb=float(b_sb), N_sb=float(sb_n), scale=float(b_sig / b_sb) if b_sb > 0 else np.nan,
                chi2=chi2, nbins=int(ok.sum()), ndf=ndf, chi2_pvalue=float(chi2_dist.sf(chi2, max(ndf, 1))),
                edges=edges.tolist(), counts=n.tolist(), mu=mu.tolist(), S_sb=float(sum(S(r) for r in PHI_SB)))


# ---- selections on the probe arrays ------------------------------------------------------------------------------
def _phi_tag(d, tag):
    """Tag requirement on the other leg of the pair (PHI_TAGS): tag A |pull_K| < PHI_TAG_PULLK_MAX, tag B also
    |pull_pi| > PHI_TAG_PULLPI_MIN."""
    t = np.abs(d["tg_pullK"]) < PHI_TAG_PULLK_MAX          # -999 (no dE/dx) fails
    if tag == "B":
        t &= (np.abs(d["tg_pullPi"]) > PHI_TAG_PULLPI_MIN) & (d["tg_pullPi"] > NA + 1)
    return t


def _phi_in_sb(x):
    return np.logical_or.reduce([in_win(x, r) for r in PHI_SB])


def _phi_pbin(p):
    i = np.digitize(p, PHI_P_EDGES) - 1
    i[(p < PHI_P_EDGES[0]) | (p >= PHI_P_EDGES[-1])] = -1
    return i


class PhiSample:
    """Probe arrays of one sample (data or MC), the cutflow, the event count, the normalisation to data and the
    selection of a variant (prompt option, conversion veto, tag; always: opposite-sign pair passing the vertex-fit
    chi2 cut, probe with a wire dE/dx pull)."""

    def __init__(self, name, d, cf, nev):
        self.name, self.d, self.cf, self.nev = name, d, cf, nev
        self.is_mc = "cls" in d
        self.norm = 1.
        self.ib = _phi_pbin(d["pr_p"])
        self.win = in_win(d["mkk"], PHI_SIG)
        self.sb = _phi_in_sb(d["mkk"])
        self.vetoed = {"conv": (d["mee"] < PHI_VETO_MEE_MAX)
                               | ((d["mee"] < PHI_VETO_MEE_DISPL_MAX) & (d["rxy"] > PHI_VETO_RXY_MIN))}
        self.ev_index = np.unique(d["evid"], return_inverse=True)[1]
        self.n_ev_index = int(self.ev_index.max()) + 1 if len(self.ev_index) else 0

    def select(self, prompt, veto, tag):
        d = self.d
        # only probes with a wire dE/dx pull: the m(KK) fits must describe exactly the probes that are subtracted
        # (the dE/dx availability depends on m(KK), so fitting all probes and subtracting those with dE/dx biases)
        s = (d["chi2ok"] == 1) & (d["ss"] == 0) & (d["pr_pullK"] > NA + 1)
        if prompt:
            s &= d["prompt"] == 1
        for v in PHI_VETOES[veto]:
            s &= ~self.vetoed[v]
        return s & _phi_tag(d, tag)

    def event_weights(self, replica):
        """Poisson(1) weight per event for bootstrap replica > 0 (all probes of an event share it; seeded by the
        replica number, so every fit of a replica sees the same weights); None for replica 0."""
        if replica <= 0:
            return None
        rng = np.random.default_rng(1000003 * replica + (7 if self.is_mc else 3))
        return rng.poisson(1., self.n_ev_index)[self.ev_index].astype(np.float64)


# ---- pull statistics -----------------------------------------------------------------------------------------------
def _phi_core(x, w):
    """Gaussian core of a subtracted pull distribution, started at its mode: entries farther than PHI_CORE_MODE_WINDOW
    from the mode (smoothed weighted histogram) are left out before core_gauss, whose own start (the mean of all entries) is pulled
    away from the kaon peak by the residual pion / electron background below 0.8 GeV."""
    ok = np.isfinite(x) & (x > NA + 1)
    x, w = x[ok], w[ok]
    h, _ = np.histogram(x, PULL_EDGES, weights=w)
    if not len(x) or h.max() <= 0:
        return (np.nan,) * 4
    c = 0.5 * (PULL_EDGES[1:] + PULL_EDGES[:-1])
    mode = c[np.argmax(np.convolve(h, np.ones(3) / 3, mode="same"))]
    sel = np.abs(x - mode) < PHI_CORE_MODE_WINDOW
    return core_gauss(x[sel], w[sel])


def _phi_pfix(pm, lo, hi):
    """Weighted mean momentum of a bin, or the bin's geometric centre when the (sideband-subtracted, partly
    negative) weights put it outside the bin."""
    return pm if lo <= pm < hi else float(np.sqrt(lo * hi))


def _phi_summary(S, w, sel, start=None):
    """pull_summary of the probe kaon pull (probes sel, weights w), with the core mean / width from _phi_core.
    start = nominal (mean, width) per bin, given for bootstrap replicas: where the replica's core fit fails,
    core_fallback is used and the bin is flagged with core_fallback = 1."""
    d = S.d
    p, pull, w = d["pr_p"][sel], d["pr_pullK"][sel], w[sel]
    recs = pull_summary(p, pull, w, PHI_P_EDGES)
    for i, r in enumerate(recs):
        b = (p >= r["p_lo"]) & (p < r["p_hi"]) & (pull > NA + 1)
        g = _phi_core(pull[b], w[b])
        if start is not None and not np.isfinite(g[0]) and np.isfinite(start[i][0]):
            g = core_fallback(pull[b], w[b], *start[i])
            r["core_fallback"] = 1
        pm = _phi_pfix(r["p_mean"], r["p_lo"], r["p_hi"])
        r.update(p_mean=pm, bg_mean=pm / M_K,
                 mean=float(g[0]), mean_err=float(g[1]), sigma=float(g[2]), sigma_err=float(g[3]))
    return recs


# ---- one analysis variant: fits, weights, results ----------------------------------------------------------------
def _phi_fit_light(f):
    return {k: v for k, v in f.items() if k not in ("edges", "counts", "mu")}


def phi_variant(S, prompt, veto, replica=0, order=PHI_THR_ORDER, start=None, keep_fits=False, keep_weights=False):
    """The main method for one selection variant (prompt option, veto) of sample S, both tags (bootstrap replica > 0:
    Poisson event weights). Per tag and probe-momentum bin: the m(KK) fit with the threshold function of the given
    order (phi mass and resolution fixed to the reference fit of all tag-A probes of the variant at the main order;
    tag A contains tag B), the sideband-subtraction weights and the pull summary (method "fit_thr"); on MC also the
    truth (true phi-kaon probes in the signal window, "truth"), the true background scale and the signal-window
    purity. start = {tag: {"fit_thr" | "truth": nominal (mean, width) per bin}} for bootstrap replicas (fallback of
    failed core fits, see _phi_summary). keep_fits / keep_weights: also return the fitted histograms (figures) / the
    subtraction weight of every probe."""
    d = S.d
    evw = S.event_weights(replica)
    selA = S.select(prompt, veto, "A")
    # the reference fit always uses the main order: the order variation then changes only the background shape
    ref = phi_fit_mass(d["mkk"][selA], w=None if evw is None else evw[selA])
    out = dict(sample=S.name, prompt=prompt, veto=veto, replica=replica, order=order, ref_fit=_phi_fit_light(ref),
               tags={})
    for tag in PHI_TAG_LIST:
        sel = S.select(prompt, veto, tag)
        idx = np.nonzero(sel)[0]
        m, ib = d["mkk"][idx], S.ib[idx]
        ew = np.ones(len(idx)) if evw is None else evw[idx]
        win, sb = S.win[idx], S.sb[idx]
        cl = d["cls"][idx] if S.is_mc else None
        wsub = np.zeros(len(idx))
        glob = ref if tag == "A" else phi_fit_mass(m, ref["m0"], ref["sigma"], w=ew, order=order)
        bins = []
        for i in range(len(PHI_P_EDGES) - 1):
            b = ib == i
            info = dict(n=float(ew[b].sum()), n_win=float(ew[b & win].sum()))
            f = phi_fit_mass(m[b], glob["m0"], glob["sigma"], w=ew[b], order=order) \
                if ew[b].sum() >= PHI_MIN_FIT_ENTRIES else None
            use_glob = f is None or not f["ok"] or not np.isfinite(f["scale"]) or f["scale"] <= 0
            s = glob["scale"] if use_glob else f["scale"]
            info["fit"] = dict(_phi_fit_light(f or {}), used_global=use_glob, scale_used=s)
            if keep_fits and f is not None:
                info["fit"].update(edges=f["edges"], counts=f["counts"], mu=f["mu"])
            wsub[b] = window_weights(m[b], PHI_SIG, PHI_SB, s) * ew[b]
            if S.is_mc:
                bk = b & (cl != 1)
                nsb = ew[bk & sb].sum()
                info["true_scale"] = float(ew[bk & win].sum() / nsb) if nsb > 0 else np.nan
                info["fit_scale_over_true"] = float(s / info["true_scale"]) if info["true_scale"] > 0 else np.nan
                isk = np.abs(d["pr_pdg"][idx]) == 321
                nw = ew[b & win].sum()
                info["purity_kaon"] = float(ew[b & win & isk].sum() / nw) if nw > 0 else np.nan
                info["purity_phi"] = float(ew[b & win & isk & (cl == 1)].sum() / nw) if nw > 0 else np.nan
            bins.append(info)
        full = lambda wt: np.bincount(idx, weights=wt, minlength=len(d["mkk"])) if len(idx) else np.zeros(len(d["mkk"]))  # noqa: E731
        st = (start or {}).get(tag, {})
        nz = wsub != 0
        res = {"fit_thr": _phi_summary(S, full(wsub), idx[nz] if nz.any() else idx[:0], start=st.get("fit_thr"))}
        if S.is_mc:
            tw = ew * ((cl == 1) & win)
            res["truth"] = _phi_summary(S, full(tw), idx[tw != 0], start=st.get("truth"))
        out["tags"][tag] = dict(results=res, fits=dict(glob=_phi_fit_light(glob), bins=bins))
        if keep_weights:
            out["tags"][tag]["weights"] = full(wsub)
    return out


# ---- figures -----------------------------------------------------------------------------------------------------
def _phi_windows(ax):
    ax.axvspan(*PHI_SIG, color="green", alpha=0.10, lw=0)
    for r in PHI_SB:
        ax.axvspan(*r, color="orange", alpha=0.10, lw=0)


def phi_fig_mass_classes(D, M, out, sel_d, sel_m, name, title, unit):
    """Data m(KK) over the MC stacked by truth class (per-event normalised), with the data/MC ratio."""
    fig, ax, axr = fig_ratio()
    h, e = hist_w(D.d["mkk"][sel_d], PHI_MASS_EDGES)
    parts, e2 = [], np.zeros(len(PHI_MASS_EDGES) - 1)
    for cl in (0, 3, 2, 1):
        s = sel_m & (M.d["cls"] == cl)
        hm, em = hist_w(M.d["mkk"][s], PHI_MASS_EDGES)
        parts.append((hm * M.norm, PHI_CLASS_COLORS[cl], "MC " + PHI_CLASS_LABELS[cl]))
        e2 += (em * M.norm) ** 2
    data_mc_panel(ax, axr, PHI_MASS_EDGES, h, e, parts, np.sqrt(e2), ylabel=f"{unit} / {1e3 * (PHI_MASS_EDGES[1] - PHI_MASS_EDGES[0]):g} MeV", rlim=(0.6, 1.4))
    for a in (ax, axr):
        _phi_windows(a)
    ax.set_ylim(0, 1.75 * max(h.max(), 1))
    ax.legend(fontsize=LEGFS - 2, loc="upper right", ncol=2)
    axr.set_xlabel("m(K+K-) [GeV]")
    ax_title(ax, title)
    save(fig, out, name)


def phi_fig_fit(f, out, name, title, label):
    """One m(KK) fit: entries, fit, background component, windows, fit quality."""
    edges = np.array(f["edges"])
    n, mu = np.array(f["counts"]), np.array(f["mu"])
    c = 0.5 * (edges[1:] + edges[:-1])
    lo, hi = edges[0], edges[-1]
    fig, ax = fig_single()
    ax.errorbar(c, n, yerr=np.sqrt(np.clip(n, 0, None)), fmt="ko", ms=MS * 0.6, elinewidth=ELW, label=label)
    bk = f["nb"] * _phi_bin_integrals(lambda t: _phi_bkg_thr(t, *f["shape"]), edges) \
        / _phi_integral(lambda t: _phi_bkg_thr(t, *f["shape"]), lo, hi)
    ax.plot(c, mu, color="red", lw=LW, label="fit: Voigtian + threshold function")
    ax.plot(c, bk, color="blue", ls="--", lw=LW, label="background component")
    _phi_windows(ax)
    ax.set_xlabel("m(K+K-) [GeV]")
    ax.set_ylabel(f"Probes / {1e3 * (edges[1] - edges[0]):g} MeV")
    ax.set_ylim(0, 1.45 * max(n.max(), 1))
    ax.text(0.97, 0.04, f"B(SIG)/B(SB) = {f['scale']:.3f}\nchi2/ndf = {f['chi2']:.0f}/{f['ndf']}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
    ax.legend(fontsize=LEGFS - 1, loc="upper left")
    ax_title(ax, title)
    save(fig, out, name)


def phi_fig_series(series, key, xvar, ylabel, out, name, title, ref, ylim, vmark=None):
    """Per-bin quantity key ('mean', 'sigma' or a closure value) of several series [(bins, label, marker, colour,
    errors or None)] vs probe p or beta*gamma, small horizontal offsets. vmark = (x, text): a dotted vertical line
    at x (in the units of xvar) and a note in the lower left corner."""
    fig, ax = fig_single()
    for k, (bins, lab, mk, col, err) in enumerate(series):
        x = np.array([b["p_mean" if xvar == "p" else "bg_mean"] for b in bins])
        x = x * (1 + 0.025 * (k - (len(series) - 1) / 2))
        y = np.array([b[key] for b in bins], float)
        ye = np.array(err if err is not None else [b.get(key + "_bs_err", b.get(key + "_err", np.nan)) for b in bins], float)
        ax.errorbar(x, y, yerr=ye, fmt=mk, color=col, ms=MS, elinewidth=ELW, label=lab, mfc=col if k == 0 else "white")
    if ref is not None:
        ax.axhline(ref, color="red", ls="--", lw=LW)
    lo, hi = PHI_P_EDGES[0], PHI_P_EDGES[-1]
    ax.set_xlim(*((0.9 * lo, 1.1 * hi) if xvar == "p" else (0.9 * lo / M_K, 1.1 * hi / M_K)))
    logx(ax)
    ax.set_xlabel("probe momentum p [GeV]" if xvar == "p" else r"probe $\beta\gamma = p/m_K$")
    ax.set_ylabel(ylabel)
    # the default range, widened so that no point and no error bar is cut
    ext = [v for bins, _, _, _, err in series for v in
           (np.array([b[key] for b in bins], float)[:, None] + np.outer(np.nan_to_num(np.array(
               err if err is not None else [b.get(key + "_bs_err", b.get(key + "_err", np.nan)) for b in bins], float)),
               [-1., 1.])).ravel() if np.isfinite(v)]
    ax.set_ylim(min([ylim[0]] + [1.1 * v - 0.1 * ylim[1] for v in ext if v < ylim[0]]),
                max([ylim[1]] + [1.1 * v - 0.1 * ylim[0] for v in ext if v > ylim[1]]))
    if vmark is not None:
        ax.axvline(vmark[0], color="grey", ls=":", lw=LW)
        ax.text(0.03, 0.03, vmark[1], transform=ax.transAxes, fontsize=7, va="bottom")
    ax.legend(fontsize=LEGFS - 2, loc="upper right", frameon=False)
    ax_title(ax, title)
    save(fig, out, name)


def phi_fig_tag_eff_truth(M, out):
    """Tag efficiency on MC truth: true phi-kaon probes in the signal window with / without the tag requirement."""
    d = M.d
    tru0 = (d["chi2ok"] == 1) & (d["ss"] == 0) & M.win & (d["cls"] == 1)
    c = np.sqrt(PHI_P_EDGES[1:] * PHI_P_EDGES[:-1])
    fig, ax = fig_single()
    res = {}
    for k, (opt, col) in enumerate(zip(PHI_TAG_LIST, ("k", COLORS[1]))):
        n0, _ = np.histogram(d["pr_p"][tru0], PHI_P_EDGES)
        n1, _ = np.histogram(d["pr_p"][tru0 & _phi_tag(d, opt)], PHI_P_EDGES)
        f = np.divide(n1, n0, out=np.full(len(n0), np.nan), where=n0 > 0)
        e = np.sqrt(np.clip(f * (1 - f), 0, None) / np.maximum(n0, 1))
        ax.errorbar(c * (1 + 0.02 * k), f, yerr=e, fmt="o", color=col, ms=MS, elinewidth=ELW, label=PHI_TAGS[opt])
        res[opt] = f.tolist()
    logx(ax)
    ax.set_ylim(0, 1.2)
    ax.set_xlabel("probe momentum p [GeV]")
    ax.set_ylabel("tagged / all true phi-kaon probes")
    ax.legend(fontsize=LEGFS - 1, loc="upper right", frameon=False)
    ax_title(ax, "phi -> KK, MC truth: tag efficiency (signal window)")
    save(fig, out, "phi_tag_efficiency_mc")
    return res


def phi_fig_pull_bin(D, M, wd, wm, i, out, name, title):
    """Subtracted probe pull of one momentum bin: data over the MC split into kaons from a phi pair, other kaons
    and other particles (MC area-normalised to the data)."""
    E = PULL_EDGES
    bd = (D.ib == i) & (D.d["pr_pullK"] > NA + 1) & (wd != 0)
    bm = (M.ib == i) & (M.d["pr_pullK"] > NA + 1) & (wm != 0)
    h, e = hist_w(D.d["pr_pullK"][bd], E, wd[bd])
    isK = np.abs(M.d["pr_pdg"]) == 321
    comps = [(bm & ~isK, COLORS[7], "MC not a kaon"), (bm & isK & (M.d["cls"] != 1), COLORS[0], "MC kaon, not a phi pair"),
             (bm & isK & (M.d["cls"] == 1), COLORS[1], "MC kaon from a phi pair")]
    hm_all, _ = np.histogram(M.d["pr_pullK"][bm], E, weights=wm[bm])
    k = h.sum() / hm_all.sum() if hm_all.sum() > 0 else 0.
    parts, e2 = [], np.zeros(len(E) - 1)
    for s, col, lab in comps:
        hm, em = hist_w(M.d["pr_pullK"][s], E, wm[s])
        parts.append((hm * k, col, lab))
        e2 += (em * k) ** 2
    fig, ax, axr = fig_ratio()
    data_mc_panel(ax, axr, E, h, e, parts, np.sqrt(e2), ylabel=f"Subtracted probes / {E[1] - E[0]:g}")
    ax.set_ylim(min(0, 1.2 * min(h.min(), 0)), 1.8 * max(h.max(), 1))
    ax.legend(fontsize=LEGFS - 2, loc="upper left")
    axr.set_xlabel("probe wire dE/dx pull, kaon hypothesis")
    ax_title(ax, title)
    save(fig, out, name)


def phi_fig_dedx_vs_p(S, w, out, name, title):
    """Measured wire dE/dx of the signal-window probes (2D, not subtracted) with ALPHA's expected kaon and pion
    values and the subtracted core: <expected_kaon> + mean_pull * <sigma_kaon> per bin."""
    from matplotlib.colors import LogNorm
    d = S.d
    fig, ax = fig_single()
    raw = (w != 0) & S.win & (d["pr_val"] > 0)
    xb, yb = np.geomspace(PHI_P_EDGES[0], PHI_P_EDGES[-1], 61), np.linspace(0.6, 4.0, 69)
    h, _, _ = np.histogram2d(d["pr_p"][raw], d["pr_val"][raw], [xb, yb])
    if h.sum() > 0:
        ax.pcolormesh(xb, yb, h.T, cmap="Greys", norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), rasterized=True)
    have = (w != 0) & (d["pr_pullK"] > NA + 1) & (d["pr_expPi"] > NA + 1)
    pts = []
    for i in range(len(PHI_P_EDGES) - 1):
        b = have & (S.ib == i)
        ww = w[b]
        sw = ww.sum()
        if sw <= MIN_SUM_W:
            continue
        g = _phi_core(d["pr_pullK"][b], ww)
        eK, eP, sK = (float((ww * d[k][b]).sum() / sw) for k in ("pr_expK", "pr_expPi", "pr_sigK"))
        if np.isfinite(g[0]) and sK > 0:
            pm = _phi_pfix(float((ww * d["pr_p"][b]).sum() / sw), PHI_P_EDGES[i], PHI_P_EDGES[i + 1])
            pts.append(dict(p=pm, expK=eK, expPi=eP, val=eK + g[0] * sK, val_err=abs(g[1] * sK) if np.isfinite(g[1]) else 0.))
    p = np.array([r["p"] for r in pts])
    ax.plot(p, [r["expK"] for r in pts], color=COLORS[1], lw=1.5, label="ALPHA expected, kaon")
    ax.plot(p, [r["expPi"] for r in pts], color=COLORS[0], lw=1.5, ls="--", label="ALPHA expected, pion")
    ax.errorbar(p, [r["val"] for r in pts], yerr=[r["val_err"] for r in pts], fmt="o", color="red", ms=MS,
                elinewidth=ELW, label="subtracted probes (core)")
    ax.set_xscale("log")
    ax.set_xlabel("probe momentum p [GeV]")
    ax.set_ylabel("wire dE/dx (minimum-ionising ~ 1)")
    ax.set_ylim(0.6, 4.0)
    ax.legend(fontsize=LEGFS - 1, loc="upper right")
    ax_title(ax, title)
    save(fig, out, name)
    return pts


# ---- run -----------------------------------------------------------------------------------------------------------
_PHI_POOL = {}


def _phi_task(args):
    """Pool worker: one call of phi_variant on a sample inherited from the parent (fork)."""
    smp, kw = args
    return phi_variant(_PHI_POOL[smp], **kw)


def _phi_key(prompt, veto, tag, order=PHI_THR_ORDER):
    """Name of a variant in the output files, e.g. allpv_conv_A (all pairs, conversion veto, tag A, main order)."""
    return f"{'prompt' if prompt else 'allpv'}_{veto}_{tag}" + (f"_ord{order}" if order != PHI_THR_ORDER else "")


def phi_fig_result(series, q, xvar, ylabel, out, name, title, ref, ylim, note):
    """Calibration result per bin: series [(bins, label, marker, colour, filled, stat errors, total errors[, alpha])];
    the statistical error as the bar with caps; total errors = None, one array or a list of arrays (e.g. statistical
    and order systematic, then also the tag systematic), drawn as light bars behind it, the largest the widest and
    lightest; alpha < 1 draws a cross-check series lighter. note = the text explaining the bars."""
    fig, ax = fig_single()
    for k, ser in enumerate(series):
        bb, lab, mk, col, filled, st, tot = ser[:7]
        al = ser[7] if len(ser) > 7 else 1.
        x = np.array([b["p_mean" if xvar == "p" else "bg_mean"] for b in bb]) * (1 + 0.03 * (k - (len(series) - 1) / 2))
        y = np.array([b[q] for b in bb], float)
        layers = [] if tot is None else (tot if isinstance(tot, list) else [tot])
        for li, e in enumerate(layers):
            wide = len(layers) - 1 - li     # the first layer is the largest: widest and lightest
            ax.errorbar(x, y, yerr=np.array(e, float), fmt="none", ecolor=col, elinewidth=(4 + 3 * wide) * ELW,
                        alpha=0.3 * al if wide == 0 else 0.15 * al)
        ax.errorbar(x, y, yerr=None if st is None else np.array(st, float), fmt=mk, color=col, ms=MS, elinewidth=ELW,
                    capsize=2, mfc=col if filled else "white", label=lab, alpha=al)
    if ref is not None:
        ax.axhline(ref, color="red", ls="--", lw=LW)
    lo, hi = PHI_P_EDGES[0], PHI_P_EDGES[-1]
    ax.set_xlim(*((0.9 * lo, 1.1 * hi) if xvar == "p" else (0.9 * lo / M_K, 1.1 * hi / M_K)))
    logx(ax)
    ax.set_xlabel("probe momentum p [GeV]" if xvar == "p" else r"probe $\beta\gamma = p/m_K$")
    ax.set_ylabel(ylabel)
    ax.set_ylim(*ylim)
    ax.text(0.03, 0.03, note, transform=ax.transAxes, fontsize=7, va="bottom")
    ax.legend(fontsize=LEGFS - 2, loc="upper right", frameon=False)
    ax_title(ax, title)
    save(fig, out, name)


def phi_run(data_files, mc_files, outdir, nproc, prompt=False, veto="conv", n_boot=0):
    """phi step: kaon dE/dx from phi -> K+ K- by tag and probe, data and MC.

    What it does
      1. Offline selection of the stored pairs (the finder stores loose samples): vertex-fit chi2 < PHI_SEL_CHI2_MAX,
         opposite charge. prompt=True (option --phi-prompt) also requires a prompt vertex, 0 <= dpvSig <
         PHI_SEL_DPVSIG_MAX; by default phi from b and c decays are kept (of the opposite-sign true phi pairs,
         phi_trueClass = 1, in the signal window that pass the chi2 cut, the prompt cut would keep 0.874 [measured,
         1994 MC: cutflow_pairs in yields_phi.json]). No momentum cut beyond the finder's 0.3 GeV floor per track:
         the kaons of 0.3-1 GeV are the point of this channel (the finder's flags phi_wp / phi_tight need both kaons
         above PHI_FLAG_PDAU = 1 GeV).
      2. Photon-conversion veto without dE/dx (veto = "conv", default, or "none"): the stored K K mass and the two
         leg momenta give the pair mass under the electron hypothesis (phi_pair_mee); pairs with m(e+e-) <
         PHI_VETO_MEE_MAX, or m(e+e-) < PHI_VETO_MEE_DISPL_MAX with the vertex more than PHI_VETO_RXY_MIN from the
         beam line, are removed (conversions pile up at the K K threshold and put electrons among the probes). The
         probe must have a wire dE/dx pull: the m(KK) fits then describe exactly the probes that are subtracted.
      3. Tag and probe. Each pair gives two probes: each kaon in turn is the probe, the other one the tag. The tag
         must have a wire dE/dx compatible with a kaon: tag A, |pull_kaon| < PHI_TAG_PULLK_MAX; tag B also requires
         |pull_pi| > PHI_TAG_PULLPI_MIN (the tag is also incompatible with a pion). The probe's own dE/dx never
         enters its selection. Both probes of a pair are counted; a track in several pairs is counted once per pair.
         Tag A (PHI_TAG_MAIN) gives the result, tag B (PHI_TAG_CHECK) is a cross-check. The pull mean differs
         between the tags (in MC partly because the simulation correlates the dE/dx of the tracks of an event, so
         a tag selected on its own dE/dx also selects the probe's); the data difference tag B - tag A of the pull
         mean is taken as a systematic of the data pull mean in the bins from PHI_TAG_SYST_PMIN up
         (PHI_TAG_SYST_FRACTION x |B - A|, with its paired bootstrap error; tag_systematic in the yields file,
         mean_syst_tag in results_phi.json).
      4. Background subtraction per probe-momentum bin (PHI_P_EDGES), from a fit of the m(KK) spectrum of the bin
         (phi_fit_mass): a Voigtian for the phi (natural width fixed to the PDG value, mass and resolution fixed to
         the fit of all tag-A probes) plus the threshold function q^a exp(Chebyshev series of order PHI_THR_ORDER),
         q = m - 2 m_K (_phi_bkg_thr), over PHI_FIT_RANGE; the narrow window PHI_F0_EXCL (an f0(980) line of the MC
         generator) is left out of all fits and sidebands, in data and MC alike. Probes in the signal window PHI_SIG
         get weight +1, probes in the sidebands PHI_SB weight -s, with s = B(PHI_SIG) / B(PHI_SB) of the fitted
         background (method name "fit_thr"). A bin with fewer than PHI_MIN_FIT_ENTRIES probes, or whose fit fails,
         takes s from the fit of all probes of the tag.
      5. Per probe-momentum bin, the subtracted pull_kaon distribution: its Gaussian core (mean, width, started at
         the mode of the distribution: _phi_core) and the windowed mean / RMS; data and MC.
      6. Background-model systematic: steps 4-5 are repeated with every threshold-function order of
         PHI_THR_ORDERS_SYST (phi mass and resolution of the main-order reference fit, so that only the background
         shape changes); per bin, tag and sample, half of (max - min) over the orders of the yield, the pull mean
         and the pull width is the systematic (order_systematic in the yields file; n_syst_order, mean_syst_order,
         sigma_syst_order in results_phi.json). The total error of the data pull mean adds the statistical error,
         this systematic and the tag systematic (step 3) in quadrature.
      7. MC closure: the subtracted yield and pull mean / width against the truth (probes of pairs with
         phi_trueClass = 1, same selection, in the signal window); per bin also the true background scale and the
         purity of the signal window.
      8. With n_boot > 0 (option --bootstrap): bootstrap replicas (Poisson weight per event, every fit redone) give
         the statistical errors of the results, of the tag difference and of the closure (paired: the compared
         quantities share most probes). A replica whose Gaussian-core fit fails in a bin gets the fallback fit
         core_fallback (fixed window around the nominal core); the number of such replicas per bin (core_bs_nfail;
         core_bs_nlost: no value at all) and the spread without them (*_bs_err_dropfail) are stored with the results.
    MC is normalised to data by the ratio of the numbers of selected hadronic events (tree entries).
    Output in outdir: figures in phi/ (mass fits in phi/massfits/, pull distributions in phi/pulls/),
    results_phi.json (per-bin pull statistics per tag, background order, method and sample) and yields_phi.json
    (cutflow, fits, closure, systematics)."""
    figdir = os.path.join(outdir, "phi")
    os.makedirs(figdir, exist_ok=True)
    D = PhiSample("data", *_phi_load(list(data_files), nproc, False))
    M = PhiSample("mc", *_phi_load(list(mc_files), nproc, True))
    M.norm = D.nev / M.nev
    orders = tuple(PHI_THR_ORDERS_SYST)
    Y = dict(channel="phi", events=dict(data=D.nev, mc=M.nev), mc_norm_events=M.norm,
             main_variant=dict(prompt=prompt, veto=veto, tags=list(PHI_TAG_LIST), method="fit_thr", thr_order=PHI_THR_ORDER),
             thr_orders_syst=list(orders),
             windows=dict(signal=list(PHI_SIG), sidebands=[list(r) for r in PHI_SB], f0_excluded=list(PHI_F0_EXCL),
                          fit_range=list(PHI_FIT_RANGE)),
             selection=dict(chi2_max=PHI_SEL_CHI2_MAX, prompt_dpvSig_max=PHI_SEL_DPVSIG_MAX, tag_pullK_max=PHI_TAG_PULLK_MAX,
                            tag_pullPi_min=PHI_TAG_PULLPI_MIN),
             vetoes=dict(mee_max=PHI_VETO_MEE_MAX, mee_displaced_max=PHI_VETO_MEE_DISPL_MAX, rxy_min_cm=PHI_VETO_RXY_MIN,
                         sets={k: list(v) for k, v in PHI_VETOES.items()}),
             p_edges=PHI_P_EDGES.tolist(), cutflow_pairs=dict(data=D.cf, mc=M.cf))

    # ---- fits in a fork process pool (the workers inherit the samples, nothing is re-read). Two passes: the nominal
    # fits (every background order), then the bootstrap replicas of the main order, which get the nominal core mean
    # and width per bin as the start of the fallback fit (core_fallback) where their own core fit fails ----
    nom_tasks = [(smp, dict(prompt=prompt, veto=veto, order=o, keep_fits=o == PHI_THR_ORDER,
                            keep_weights=o == PHI_THR_ORDER)) for smp in ("data", "mc") for o in orders]
    _PHI_POOL.update(data=D, mc=M)
    sys.stdout.flush()
    with mp.get_context("fork").Pool(max(1, nproc)) as pool:
        outs = pool.map(_phi_task, nom_tasks, chunksize=1)
        starts = {o["sample"]: {tag: {meth: [(b["mean"], b["sigma"]) for b in bb] for meth, bb in t["results"].items()}
                                for tag, t in o["tags"].items()} for o in outs if o["order"] == PHI_THR_ORDER}
        rep_tasks = [(smp, dict(prompt=prompt, veto=veto, replica=r, start=starts[smp]))
                     for smp in ("data", "mc") for r in range(1, n_boot + 1)]
        outs += pool.map(_phi_task, rep_tasks, chunksize=1)
    _PHI_POOL.clear()
    NOM, BS = {}, {}
    for o in outs:
        for tag, t in o["tags"].items():
            key = (o["sample"], _phi_key(o["prompt"], o["veto"], tag, o["order"]))
            if o["replica"] == 0:
                NOM[key] = dict(o, tags=None, tag=tag, **t)
            else:
                BS.setdefault(key, []).append(t["results"])
    Y["variants"] = sorted({k[1] for k in NOM})

    def bins(smp, key, meth):
        return NOM[(smp, key)]["results"][meth]

    def bs_err(smp, key, meth, q, minus=None, sd=False):
        """Bootstrap spread per bin of q (or of the paired difference with minus = (key2, meth2)): half width of the
        central 68 % interval (sd=True: standard deviation)."""
        reps = BS.get((smp, key), [])
        reps2 = BS.get((smp, minus[0]), []) if minus else None
        if len(reps) < 2 or (minus and len(reps2) != len(reps)):
            return None
        vals = []
        for k, r in enumerate(reps):
            a = np.array([b[q] for b in r[meth]], float)
            if minus:
                a = a - np.array([b[q] for b in reps2[k][minus[1]]], float)
            vals.append(a)
        return bs_spread(vals)[1 if sd else 0].tolist()

    # ---- background-model systematic: the main method with every threshold-function order ----
    osys = {}
    for tag in PHI_TAG_LIST:
        k0 = _phi_key(prompt, veto, tag)
        for smp in ("data", "mc"):
            keys = [_phi_key(prompt, veto, tag, o) for o in orders]
            vals = {q: np.array([[b[q] for b in bins(smp, k, "fit_thr")] for k in keys], float) for q in ("n", "mean", "sigma")}
            row = dict(orders=list(orders), values={q: v.tolist() for q, v in vals.items()})
            for q, v in vals.items():
                with np.errstate(all="ignore"):
                    row[q + "_syst"] = (0.5 * (np.nanmax(v, axis=0) - np.nanmin(v, axis=0))).tolist()
                row[q + "_n_orders_ok"] = np.isfinite(v).sum(axis=0).tolist()
                st = bs_err(smp, k0, "fit_thr", q)
                row[q + "_stat"] = st
                row[q + "_syst_gt_stat"] = None if st is None else [bool(a > b) for a, b in zip(row[q + "_syst"], st)]
            if smp == "mc":   # MC closure per order (the truth does not depend on the order)
                t = {q: np.array([b[q] for b in bins("mc", k0, "truth")], float) for q in ("n", "mean", "sigma")}
                row["closure"] = dict(n=(vals["n"] / np.where(t["n"] > 0, t["n"], np.nan)).tolist(),
                                      mean=(vals["mean"] - t["mean"]).tolist(), sigma=(vals["sigma"] - t["sigma"]).tolist())
                row["fit_scale_over_true"] = [[b.get("fit_scale_over_true", np.nan) for b in NOM[("mc", k)]["fits"]["bins"]]
                                              for k in keys]
            osys.setdefault(tag, {})[smp] = row
    Y["order_systematic"] = osys
    Y["order_systematic_note"] = ("main method (fit_thr); values[order index][bin] for the orders listed; *_syst = half "
                                  "of (max - min) over these orders (an order whose core fit failed is left out; "
                                  "*_n_orders_ok counts the orders used); *_stat = bootstrap statistical error of the "
                                  "main order (half width of the central 68 % of the replicas; None without "
                                  "--bootstrap); *_syst_gt_stat flags the bins where the systematic exceeds it; n = "
                                  "subtracted probes (MC not scaled)")

    # ---- tag systematic: tag B - tag A of the data pull mean, paired bootstrap errors ----
    kA, kB = _phi_key(prompt, veto, PHI_TAG_MAIN), _phi_key(prompt, veto, PHI_TAG_CHECK)
    tsys = dict(p_min=PHI_TAG_SYST_PMIN, fraction=PHI_TAG_SYST_FRACTION, main_tag=PHI_TAG_MAIN, check_tag=PHI_TAG_CHECK)
    for smp, meth in (("data", "fit_thr"), ("mc", "fit_thr"), ("mc_truth", "truth")):
        s_ = smp.split("_")[0]
        row = {}
        for q in ("mean", "sigma"):
            row[q] = (np.array([b[q] for b in bins(s_, kB, meth)], float)
                      - np.array([b[q] for b in bins(s_, kA, meth)], float)).tolist()
            row[q + "_bs_err"] = bs_err(s_, kB, meth, q, minus=(kA, meth))
        tsys[smp] = row
    tsys["mean_syst"] = [float(PHI_TAG_SYST_FRACTION * abs(x)) if lo_ >= PHI_TAG_SYST_PMIN - 1e-9 and np.isfinite(x) else 0.
                         for x, lo_ in zip(tsys["data"]["mean"], PHI_P_EDGES[:-1])]
    Y["tag_systematic"] = tsys
    Y["tag_systematic_note"] = (f"main tag {PHI_TAG_MAIN}, cross-check tag {PHI_TAG_CHECK}; per probe-momentum bin, main "
                                f"method: data, mc = tag {PHI_TAG_CHECK} - tag {PHI_TAG_MAIN} of the subtracted pull mean "
                                "and width, mc_truth = the same for the true phi kaons; *_bs_err = paired bootstrap error "
                                "(the two tags share events and probes); mean_syst = fraction x |data difference| for bins "
                                "with p_lo >= p_min, else 0: the tag systematic of the data pull mean, added in quadrature "
                                "to the statistical error and the background-order systematic (mean_syst_tag in "
                                "results_phi.json); the width difference is shown, not used as a systematic")

    # ---- results: per tag, background order and method, data and MC (bootstrap errors and systematics added) ----
    records = []
    for (smp, key), v in sorted(NOM.items()):
        for meth, bb in v["results"].items():
            rec = dict(channel="phi", method=meth, sample=smp, det="wires", hyp="kaon", variant=key, prompt=v["prompt"],
                       veto=v["veto"], tag=v["tag"], thr_order=v["order"], label=PHI_LABELS[meth], bins=bb)
            for q in ("n", "mean", "sigma"):
                e = bs_err(smp, key, meth, q)
                if e is not None:
                    for b, x, y in zip(rec["bins"], e, bs_err(smp, key, meth, q, sd=True)):
                        b[q + "_bs_err"], b[q + "_bs_sd"] = x, y
            # replicas whose core fit failed (fallback fit used instead), and the spread without them
            reps = [r_[meth] for r_ in BS.get((smp, key), [])]
            nf = bs_count_fallback(reps)
            for i, b in enumerate(rec["bins"] if nf else []):
                b["core_bs_nfail"], b["core_bs_nrep"] = nf[i], len(reps)
                b["core_bs_nlost"] = int(sum(not np.isfinite(r_[i]["mean"]) for r_ in reps))
                for q in ("mean", "sigma"):
                    kept = [r_[i][q] for r_ in reps if not r_[i].get("core_fallback")]
                    b[q + "_bs_err_dropfail"] = float(bs_spread(kept)[0]) if len(kept) > 1 else np.nan
            if meth == "fit_thr" and v["order"] == PHI_THR_ORDER:   # main order and method
                for q in ("n", "mean", "sigma"):
                    for b, x in zip(rec["bins"], osys[v["tag"]][smp][q + "_syst"]):
                        b[q + "_syst_order"] = x
                if smp == "data" and v["tag"] == PHI_TAG_MAIN:
                    for b, x in zip(rec["bins"], tsys["mean_syst"]):
                        b["mean_syst_tag"] = x
            records.append(rec)
    write_results(os.path.join(outdir, "results_phi.json"), records)

    # ---- MC closure: method - truth (yield: ratio), paired bootstrap errors ----
    closure = {}
    for (smp, key), v in NOM.items():
        if smp != "mc":
            continue
        row = {}
        for q in ("n", "mean", "sigma"):
            a = np.array([b[q] for b in v["results"]["fit_thr"]], float)
            t = np.array([b[q] for b in v["results"]["truth"]], float)
            row[q] = (np.divide(a, t, out=np.full(len(a), np.nan), where=t > 0) if q == "n" else a - t).tolist()
            e = bs_err("mc", key, "fit_thr", q, minus=(key, "truth"))
            if e is not None and q == "n":
                e = (np.array(e) / np.where(t > 0, t, np.nan)).tolist()
            row[q + "_bs_err"] = e
        closure[f"{key}:fit_thr"] = row
    Y["mc_closure"] = closure
    Y["mc_closure_note"] = ("n: subtracted / truth (truth = true phi-kaon probes in the signal window); mean, sigma: "
                            "method - truth; errors from the bootstrap (paired)")
    Y["n_bootstrap"] = n_boot
    Y["fits"] = {f"{smp}:{key}": dict(ref=v["ref_fit"], glob=v["fits"]["glob"],
                                      bins=[{k: (_phi_fit_light(x) if isinstance(x, dict) else x) for k, x in b.items()}
                                            for b in v["fits"]["bins"]])
                 for (smp, key), v in NOM.items()}

    # ---- figures, both tags ----
    vtxt = f"{'prompt pairs' if prompt else 'all pairs'}, veto {veto}"
    c = np.sqrt(PHI_P_EDGES[1:] * PHI_P_EDGES[:-1])
    for tag in PHI_TAG_LIST:
        mk = _phi_key(prompt, veto, tag)
        WM = {smp: NOM[(smp, mk)]["weights"] for smp in ("data", "mc")}    # subtraction weights per probe
        for v_ in dict.fromkeys(("none", veto)):
            phi_fig_mass_classes(D, M, figdir, D.select(prompt, v_, tag), M.select(prompt, v_, tag),
                                 f"phi_mkk_probes_{_phi_key(prompt, v_, tag)}", f"phi -> KK probes, tag {tag}, "
                                 f"{'prompt pairs' if prompt else 'all pairs'}, veto {v_}", "Probes")
        for smp in ("data", "mc"):
            for i, b in enumerate(NOM[(smp, mk)]["fits"]["bins"]):
                if "edges" in b["fit"]:
                    phi_fig_fit(b["fit"], os.path.join(figdir, "massfits"), f"phi_fit_thr_{smp}_tag{tag}_pbin{i:02d}",
                                f"{smp} probes, tag {tag}, {PHI_P_EDGES[i]:g} < p < {PHI_P_EDGES[i + 1]:g} GeV, {vtxt}",
                                "data" if smp == "data" else "MC")
        # fit quality per bin
        fig, ax = fig_single()
        for k, (smp, col) in enumerate((("data", "k"), ("mc", COLORS[0]))):
            y = [b["fit"].get("chi2", np.nan) / max(b["fit"].get("ndf", 1), 1) for b in NOM[(smp, mk)]["fits"]["bins"]]
            ax.plot(c * (1 + 0.02 * (k - 0.5)), y, "o", color=col, ms=MS, label="data" if smp == "data" else "MC")
        ax.axhline(1, color="red", ls="--", lw=LW)
        logx(ax)
        ax.set_ylim(0, 3)
        ax.set_xlabel("probe momentum p [GeV]")
        ax.set_ylabel("chi2 / ndf of the m(KK) fit")
        ax.legend(fontsize=LEGFS - 2, loc="upper right", frameon=False)
        ax_title(ax, f"phi -> KK: fit quality per bin, tag {tag}, {vtxt}")
        save(fig, figdir, f"phi_fit_quality_vs_p_tag{tag}")
        for i in range(len(PHI_P_EDGES) - 1):
            phi_fig_pull_bin(D, M, WM["data"], WM["mc"], i, os.path.join(figdir, "pulls"),
                             f"phi_pull_fit_thr_tag{tag}_pbin{i:02d}",
                             f"phi probes, tag {tag}, {PHI_P_EDGES[i]:g} < p < {PHI_P_EDGES[i + 1]:g} GeV; MC area-normalised")
        Y.setdefault("dedx_vs_p_main", {})[tag] = {
            S.name: phi_fig_dedx_vs_p(S, WM[S.name], figdir, f"phi_dedx_vs_p_{S.name}_tag{tag}",
                                      f"phi probes ({S.name}), tag {tag}, {vtxt}: wire dE/dx") for S in (D, M)}
        # calibration and closure of this tag, data and MC (statistical errors)
        for xvar in ("p", "bg"):
            for q, yl, ref, lim in (("mean", "pull mean (Gaussian core)", 0., (-1.0, 1.0)),
                                    ("sigma", "pull width (Gaussian core)", 1., (0.5, 1.6))):
                phi_fig_series([(bins("data", mk, "fit_thr"), "data, main method", "o", "k", None),
                                (bins("mc", mk, "fit_thr"), "MC, main method", "s", COLORS[3], None),
                                (bins("mc", mk, "truth"), "MC truth phi kaons", "D", COLORS[0], None)],
                               q, xvar, yl, figdir, f"phi_pull_{q}_vs_{xvar}_tag{tag}", f"phi kaons, tag {tag}: wire dE/dx pull, {vtxt}",
                               ref, lim)
        # background-model systematic: the result for every order, data and MC closure
        ocol = {o: COLORS[k] for k, o in enumerate(orders)}
        for smp in ("data", "mc"):
            row = osys[tag][smp]
            for q, yl, ref, lim in (("mean", "pull mean (Gaussian core)", 0., (-1.0, 1.0)),
                                    ("sigma", "pull width (Gaussian core)", 1., (0.5, 1.6)),
                                    ("n", f"subtracted probes / order {PHI_THR_ORDER}", 1., (0., 2.))):
                ser = []
                for k, o in enumerate(orders):
                    v = np.array(row["values"][q][k], float)
                    if q == "n":
                        v = v / np.where(np.array(row["values"]["n"][orders.index(PHI_THR_ORDER)]) > 0,
                                         row["values"]["n"][orders.index(PHI_THR_ORDER)], np.nan)
                    bb = [dict(b, **{q: v[i]}) for i, b in enumerate(bins(smp, mk, "fit_thr"))]
                    st = row[q + "_stat"] if (o == PHI_THR_ORDER and q != "n") else None
                    ser.append((bb, f"order {o}" + (" (main)" if o == PHI_THR_ORDER else ""), "o", ocol[o],
                                st if st is not None else [np.nan] * len(bb)))
                phi_fig_series(ser, q, "p", yl, figdir, f"phi_order_{smp}_{q}_tag{tag}",
                               f"phi, {'data' if smp == 'data' else 'MC'}, tag {tag}: background-function order", ref, lim)
            if smp == "mc":
                for q, yl, ref, lim in (("n", "subtracted / truth (yield)", 1., (0., 2.)),
                                        ("mean", "pull mean: method - truth", 0., (-1.0, 1.0))):
                    ser = [([dict(b, **{q: row["closure"][q][k][i]}) for i, b in enumerate(bins("mc", mk, "truth"))],
                            f"order {o}" + (" (main)" if o == PHI_THR_ORDER else ""), "o", ocol[o], [np.nan] * len(PHI_P_EDGES[1:]))
                           for k, o in enumerate(orders)]
                    phi_fig_series(ser, q, "p", yl, figdir, f"phi_order_mc_closure_{q}_tag{tag}",
                                   f"phi, MC closure, tag {tag}: background-function order", ref, lim)
    Y["tag_efficiency_mc_truth"] = phi_fig_tag_eff_truth(M, figdir)
    # the calibration result: data, main tag with the statistical error, the order systematic and (pull mean) the tag
    # systematic; the cross-check tag lighter, with its statistical error; the MC truth of the main tag. Statistical
    # error: the bootstrap error, or without bootstrap replicas the fit error

    def stat(tag, q):
        e = osys[tag]["data"][q + "_stat"]
        if e is None:
            e = [b[q + "_err"] for b in bins("data", _phi_key(prompt, veto, tag), "fit_thr")]
        return np.where(np.isfinite(np.array(e, float)), e, np.nan)

    for xvar in ("p", "bg"):
        for q, yl, ref, lim in (("mean", "pull mean (Gaussian core)", 0., (-1.0, 1.0)),
                                ("sigma", "pull width (Gaussian core)", 1., (0.5, 1.6))):
            boot = osys[PHI_TAG_MAIN]["data"][q + "_stat"] is not None
            st = stat(PHI_TAG_MAIN, q)
            so = np.array(osys[PHI_TAG_MAIN]["data"][q + "_syst"], float)
            layers = [np.hypot(st, so)]
            if q == "mean":
                layers = [np.sqrt(st ** 2 + so ** 2 + np.array(tsys["mean_syst"], float) ** 2)] + layers
            ser = [(bins("data", kA, "fit_thr"), f"data, tag {PHI_TAG_MAIN} (main)", "o", "k", True, st, layers),
                   (bins("data", kB, "fit_thr"), f"data, tag {PHI_TAG_CHECK} (cross-check)", "s", COLORS[1], False,
                    stat(PHI_TAG_CHECK, q), None, 0.55),
                   (bins("mc", kA, "truth"), f"MC truth phi kaons, tag {PHI_TAG_MAIN}", "D", COLORS[0], False, None, None)]
            note = (f"error bars: statistical ({'bootstrap' if boot else 'fit errors, no bootstrap'})\n"
                    f"light bars (tag {PHI_TAG_MAIN}): with the background-order systematic in quadrature")
            if q == "mean":
                note += f"\nwidest, lightest: also the tag systematic (p > {PHI_TAG_SYST_PMIN:g} GeV)"
            phi_fig_result(ser, q, xvar, yl, figdir, f"phi_result_{q}_vs_{xvar}",
                           f"phi kaons, tag {PHI_TAG_MAIN} (main), tag {PHI_TAG_CHECK} (cross-check), {vtxt}", ref, lim, note)
    # tag B - tag A, data, MC and MC truth (paired bootstrap errors); for the pull mean the source of the tag systematic
    for q, yl in (("mean", "pull mean"), ("sigma", "pull width")):
        nb_ = len(PHI_P_EDGES) - 1
        ser = [([dict(b, **{q: tsys[s_][q][i]}) for i, b in enumerate(bins("data", kA, "fit_thr"))], lab, mk, col,
                tsys[s_][q + "_bs_err"] or [np.nan] * nb_)
               for s_, lab, mk, col in (("data", "data", "o", "k"), ("mc", "MC, main method", "s", COLORS[3]),
                                        ("mc_truth", "MC truth phi kaons", "D", COLORS[0]))]
        fr = "" if PHI_TAG_SYST_FRACTION == 1 else f"{PHI_TAG_SYST_FRACTION:g} x "
        vm = (PHI_TAG_SYST_PMIN, f"right of the dotted line: {fr}|data| = tag systematic") if q == "mean" else None
        phi_fig_series(ser, q, "p", f"{yl}: tag {PHI_TAG_CHECK} - tag {PHI_TAG_MAIN}", figdir, f"phi_tagdiff_{q}_vs_p",
                       f"phi kaons: tag {PHI_TAG_CHECK} - tag {PHI_TAG_MAIN}, {vtxt}", 0., (-0.6, 0.6), vmark=vm)
    with open(os.path.join(outdir, "yields_phi.json"), "w") as f:
        json.dump(Y, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    return Y

# ====================================================================================================================
# 4. Summary and main
# ====================================================================================================================
# the summary panels: (channel, method, phi tag) drawn for data and MC; the main method of each channel, the main phi
# tag and, lighter, the cross-check tag
SUMMARY_METHODS = (("dstar", "sideband", None), ("phi", "fit_thr", PHI_TAG_MAIN), ("phi", "fit_thr", PHI_TAG_CHECK))
CHANNEL_LABEL = {"dstar": r"$D^{*}$ kaons", "phi" + PHI_TAG_MAIN: rf"$\phi$ tag {PHI_TAG_MAIN} (main)",
                 "phi" + PHI_TAG_CHECK: rf"$\phi$ tag {PHI_TAG_CHECK} (check)"}
MARKER = {"dstar": "o", "phi" + PHI_TAG_MAIN: "s", "phi" + PHI_TAG_CHECK: "^"}


def files_of(pattern):
    out = []
    for p in pattern:
        out += sorted(glob.glob(p)) if any(ch in p for ch in "*?[") else [p]
    return out


def pick(records, channel, method, sample, variant=None):
    for r in records:
        if r["channel"] == channel and r["method"] == method and r["sample"] == sample \
                and (variant is None or r.get("variant") == variant):
            return r
    return None


def summary(outdir):
    """Pull mean and width per bin, vs p and vs beta*gamma, data and MC, both channels on the same axes (the main
    method of each channel; for phi the main variant written in yields_phi.json, the main tag and, lighter and with
    the statistical error only, the cross-check tag). Error bars: the bootstrap statistical error when available
    (else the fit error); for the main phi tag also light bars for the total with the background-model systematic
    (order variation) in quadrature and, wider and lighter, also with the tag systematic (data pull mean)."""
    records = []
    for ch in ("dstar", "phi"):
        path = os.path.join(outdir, f"results_{ch}.json")
        if os.path.exists(path):
            records += json.load(open(path))
    if not records:
        print("summary: no results_*.json in", outdir)
        return
    phi_main = {}
    if os.path.exists(os.path.join(outdir, "yields_phi.json")):
        mv = json.load(open(os.path.join(outdir, "yields_phi.json")))["main_variant"]
        phi_main = {t: _phi_key(mv["prompt"], mv["veto"], t) for t in mv["tags"]}
    figdir = os.path.join(outdir, "summary")
    for xvar, xlab in (("p_mean", "kaon momentum $p$ [GeV]"), ("bg_mean", r"kaon $\beta\gamma = p/m_K$")):
        for q, qlab, ref in (("mean", "pull mean", 0.), ("sigma", "pull width", 1.)):
            fig, ax = fig_single()
            for ch, meth, tag in SUMMARY_METHODS:
                if ch == "phi" and tag not in phi_main:
                    continue
                lab = ch + (tag or "")
                check = tag == PHI_TAG_CHECK
                for sample, col, fill in (("data", COLORS[1] if check else "k", True),
                                          ("mc", COLORS[2] if check else COLORS[0], False)):
                    r = pick(records, ch, meth, sample, phi_main.get(tag) if ch == "phi" else None)
                    if r is None:
                        continue
                    b = [x for x in r["bins"] if np.isfinite(x[q])]
                    x = np.array([v[xvar] for v in b]) * (1.03 if check else 1.)
                    xl = np.array([v["p_lo"] for v in b]) * (x / np.array([v["p_mean"] for v in b]))
                    xh = np.array([v["p_hi"] for v in b]) * (x / np.array([v["p_mean"] for v in b]))
                    y = np.array([v[q] for v in b])
                    ye = np.array([v.get(q + "_bs_err", v[q + "_err"]) for v in b], float)
                    al = 0.5 if check else 1.
                    if not check and all(q + "_syst_order" in v for v in b):
                        so = np.hypot(ye, [v[q + "_syst_order"] for v in b])
                        if all(q + "_syst_tag" in v for v in b):
                            ax.errorbar(x, y, yerr=np.hypot(so, [v[q + "_syst_tag"] for v in b]), fmt="none",
                                        ecolor=col, elinewidth=7 * ELW, alpha=0.15)
                        ax.errorbar(x, y, yerr=so, fmt="none", ecolor=col, elinewidth=4 * ELW, alpha=0.3)
                    ax.errorbar(x, y, xerr=[x - xl, xh - x], yerr=ye, fmt=MARKER[lab], color=col, ms=MS,
                                elinewidth=ELW, mfc=col if fill else "white", alpha=al,
                                label=f"{CHANNEL_LABEL[lab]}, {'data' if sample == 'data' else 'MC'}")
            ax.axhline(ref, color="red", ls="--", lw=LW)
            logx(ax, [0.3, 0.5, 1, 2, 5, 10, 20, 40] if xvar == "p_mean" else [0.5, 1, 2, 5, 10, 20, 50, 100])
            ax.set_xlabel(xlab)
            ax.set_ylabel(f"{qlab}, kaon hypothesis")
            ax.set_ylim(*((-1.5, 2.3) if q == "mean" else (0.4, 2.3)))
            ax.set_title(f"Kaon wire dE/dx {qlab} (Gaussian core)", fontsize=12)
            ax.legend(loc="upper left", fontsize=LEGFS - 2, ncol=2, frameon=False)
            save(fig, figdir, f"summary_pull_{q}_vs_{xvar.split('_')[0]}")
    print("summary: figures in", figdir)


def main():
    ap = ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", nargs="+", default=[],
                    help="producer output files on data (globs allowed); not needed with --only summary")
    ap.add_argument("--mc", nargs="+", default=[],
                    help="producer output files on MC (globs allowed); not needed with --only summary")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("-j", type=int, default=8,
                    help="parallel processes (file reading, fits, bootstrap replicas; default 8)")
    ap.add_argument("--only", choices=("dstar", "phi", "summary"),
                    help="run one step only (summary: the figures from the results_*.json already in --out)")
    ap.add_argument("--phi-prompt", action="store_true",
                    help=f"phi: keep only prompt pairs (0 <= vertex-PV distance significance < {PHI_SEL_DPVSIG_MAX:g}); "
                         "default: all pairs, phi from b and c decays included")
    ap.add_argument("--phi-veto", choices=tuple(PHI_VETOES), default="conv",
                    help="phi: dE/dx-free photon-conversion veto of the pairs: conv (default) or none")
    ap.add_argument("--bootstrap", type=int, default=0, metavar="N",
                    help="N bootstrap replicas (Poisson weight per event, every fit redone) for the statistical errors of "
                         "the yields, the pull means and widths, the phi tag difference and the MC closure")
    a = ap.parse_args()
    if a.only != "summary" and not (a.data and a.mc):
        ap.error("--data and --mc are required (except with --only summary)")
    data, mc = files_of(a.data), files_of(a.mc)
    os.makedirs(a.out, exist_ok=True)
    print(f"{len(data)} data files, {len(mc)} MC files -> {a.out}", flush=True)
    if a.only in (None, "dstar"):
        ds_run(data, mc, a.out, a.j, n_boot=a.bootstrap)
    if a.only in (None, "phi"):
        phi_run(data, mc, a.out, a.j, prompt=a.phi_prompt, veto=a.phi_veto, n_boot=a.bootstrap)
    if a.only in (None, "summary"):
        summary(a.out)


if __name__ == "__main__":
    main()
