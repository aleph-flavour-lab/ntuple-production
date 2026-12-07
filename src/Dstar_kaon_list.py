"""List of the kaon tracks of D*+ -> D0(K- pi+) pi+ candidates (and charge conjugates), for dE/dx studies.

Reads the output of Dstar_example.py (data and/or MC), selects D* candidates and writes one row per kaon
track, with its momentum, its TPC-wire dE/dx and, on MC, its truth. Plain python (uproot, awkward, numpy;
the Key4hep stack has them). Run from this directory (src/):

    python3 Dstar_kaon_list.py --data 'dstar_data*.root' --mc 'dstar_mc*.root' --out dstar_lists -j 8

--data and --mc take a file name or a quoted glob (at least one of the two); --out is the output directory
(default: the current one); -j is the number of worker processes reading files (default 8).
Output: dstar_kaons_data.root and dstar_kaons_mc.root, each with one flat tree "kaons".

Selection. No dE/dx quantity enters it, so the dE/dx of the listed tracks is not biased by any dE/dx
requirement: the list can be used to study (calibrate) the kaon dE/dx. A candidate is kept if it is right
sign (ds_rs == 1: slow pion with the charge of the D0 pion; the finder's flags ds_tight and ds_loose do not
require it, and wrong-sign candidates include K/pi-swapped D0s, i.e. pions in the kaon leg) and passes the cuts
defined at the top of this file. All cut values are PROVISIONAL.

Uniqueness. The same kaon track can belong to several candidates (other slow pion, other D0 pion). A track
(event, ds_K_origIdx) is listed once if at least one of its candidates passes; n_cand counts those candidates.
p and costheta are taken from the first passing candidate: they are evaluated at the candidate's D0 vertex and
differ by less than 0.03 GeV and 0.0005 between candidates of the same track (measured on the 1994 sample).

The list is not pure: it contains combinatorial background, mostly pions at low momentum. On MC the true
identity of each track is known: the kaon purity in a momentum bin is the fraction of rows with
|truePdg| == 321 (tracks with a wire dE/dx in the 1994 MC: 0.57 at 1-2 GeV, 0.78 at 2-3 GeV, above 0.85
from 3 GeV; measured on the 1994 sample).

Columns (one row per kaon track; -999 = not available, e.g. a track without wire dE/dx):
    run, event                  run and event number
    K_idx                       index of the track in Tracks (ds_K_origIdx)
    q                           charge [e]
    p, costheta                 momentum magnitude [GeV] and polar-angle cosine at the D0 vertex
    dEdx_wires_value            measured TPC-wire dE/dx (about 1 for a minimum-ionising particle)
    dEdx_wires_nSamples         number of wire samples
    dEdx_wires_{expected,sigma,pull}_{kaon,pi}
                                ALPHA's expected dE/dx and resolution under the kaon / pion hypothesis,
                                pull = (value - expected) / sigma
    n_cand                      number of passing candidates with this kaon track (1 for about 99.5 % of the
                                tracks of the 1994 sample)
  MC only (ALPHA's best-match MC particle of the track; 0 = no match, -999 = event without ALPHA MC banks):
    truePdg, trueMotherPdg      PDG code of the matched particle (321 = K+, 211 = pi+) and of its first parent
    from_true_Dstar             1 = at least one passing candidate with this track as the kaon has
                                ds_trueClass == 1 (Dstar_example.py): the kaon leg is a true K- and the pion
                                leg a true pi+, both with the same true D0 as parent; that D0's parent is a
                                true D*+, which is also the parent of the slow-pion leg, a true pi+ (charge
                                conjugates included). The D0 may decay to further particles as well (e.g. a
                                photon or a pi0; ds_trueD0nDau in Dstar_example.py counts the D0 daughters).
                                Else 0
"""
import glob
import multiprocessing as mp
import os
import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np
import uproot

# ---- PROVISIONAL selection: tight cuts of the D* finder (constant of analyzer_dstar.h in brackets) ----
P_K_MIN = 1.0             # kaon momentum at the D0 vertex [GeV] (TIGHT_PK)
P_PI_MIN = 1.0            # pion momentum at the D0 vertex [GeV] (TIGHT_PPI)
CHI2_MAX = 10.            # D0 vertex-fit chi2, one degree of freedom (TIGHT_CHI2)
P_PIS_MIN = 0.3           # slow-pion momentum [GeV] (DS_TIGHT_PS)
COSPOINT_MIN = 0.95       # cosine between the D0 momentum and its flight direction (DS_TIGHT_COSPOINT)
VETO_PRIM_PATTERN = True  # drop candidates whose kaon and pion are primary-vertex tracks and the slow pion
                          # is not (bad_pattern)
# ---- PROVISIONAL mass windows, from Gaussian fits of the 1994 peaks (core sigma: m(K pi) 9.7 MeV in data,
# 8.1-8.3 MeV in MC; delta-m 0.56 MeV in data, 0.52 MeV in MC, peak at 145.45 MeV)
M_D0 = 1.86484            # D0 mass [GeV] (M_D0 = AlephMasses::kD0 of aleph_units.h)
MKPI_HALF = 0.030         # |m(K pi) - M_D0| < MKPI_HALF [GeV]: about 3 sigma of data
DM_WINDOW = (0.1440, 0.1470)  # delta-m = m(K pi pi_slow) - m(K pi) window [GeV], lower edge included

NA = -999                 # value of a quantity that is not available
DEDX = ["value", "nSamples", "expected_kaon", "sigma_kaon", "pull_kaon", "expected_pi", "sigma_pi", "pull_pi"]
COLUMNS = ["run", "event", "K_idx", "q", "p", "costheta"] + [f"dEdx_wires_{x}" for x in DEDX] + ["n_cand"]
MC_COLUMNS = ["truePdg", "trueMotherPdg", "from_true_Dstar"]
BRANCHES = (["ds_m_kpi", "ds_dm", "ds_rs", "ds_chi2", "ds_cosPoint", "ds_pi_p", "ds_pis_p", "ds_K_isprim",
             "ds_pi_isprim", "ds_pis_isprim", "ds_K_origIdx", "ds_K_q", "ds_K_p", "ds_K_costheta"]
            + [f"ds_K_dEdx_wires_{x}" for x in DEDX])
MC_BRANCHES = ["ds_trueClass", "ds_K_truePdg", "ds_K_trueMotherPdg"]


def selected(d):
    """Mask of the candidates passing the selection; d = dict of flat per-candidate arrays (no 'ds_' prefix)."""
    m = ((d["rs"] == 1) & (d["K_p"] > P_K_MIN) & (d["pi_p"] > P_PI_MIN) & (d["chi2"] < CHI2_MAX)
         & (d["pis_p"] > P_PIS_MIN) & (d["cosPoint"] > COSPOINT_MIN)
         & (np.abs(d["m_kpi"] - M_D0) < MKPI_HALF) & (d["dm"] >= DM_WINDOW[0]) & (d["dm"] < DM_WINDOW[1]))
    if VETO_PRIM_PATTERN:
        m &= ~((d["K_isprim"] == 1) & (d["pi_isprim"] == 1) & (d["pis_isprim"] == 0))
    return m


def read_file(path, is_mc):
    """Kaon tracks of the passing candidates of one file: dict of 1D arrays (COLUMNS, and MC_COLUMNS on MC)."""
    with uproot.open(path) as f:
        if is_mc and "ds_trueClass" not in f["events"].keys():
            raise ValueError(f"{path} has no MC truth branches (ds_trueClass): a data file? use --data")
        a = f["events"].arrays(["run_number", "event_number"] + BRANCHES + (MC_BRANCHES if is_mc else []))
    ncand = ak.to_numpy(ak.num(a["ds_dm"]))
    evt_row = np.repeat(np.arange(len(ncand)), ncand)     # event index within the file, per candidate
    run = np.repeat(ak.to_numpy(a["run_number"][:, 0]), ncand)
    event = np.repeat(ak.to_numpy(a["event_number"][:, 0]), ncand)
    d = {b[3:]: ak.to_numpy(ak.flatten(a[b])) for b in a.fields if b.startswith("ds_")}
    sel = selected(d)
    d = {k: v[sel] for k, v in d.items()}
    # one row per (event, kaon track): first passing candidate of each track, n_cand = passing candidates
    assert ((d["K_origIdx"] >= 0) & (d["K_origIdx"] < 1024)).all(), f"{path}: kaon track index outside 0-1023"
    key = evt_row[sel].astype(np.int64) * 1024 + d["K_origIdx"]
    _, first, inverse, n_cand = np.unique(key, return_index=True, return_inverse=True, return_counts=True)
    out = dict(run=run[sel][first], event=event[sel][first], K_idx=d["K_origIdx"][first], q=d["K_q"][first],
               p=d["K_p"][first], costheta=d["K_costheta"][first], n_cand=n_cand.astype(np.int32))
    for x in DEDX:
        out[f"dEdx_wires_{x}"] = d[f"K_dEdx_wires_{x}"][first]
    if is_mc:
        out["truePdg"] = d["K_truePdg"][first]
        out["trueMotherPdg"] = d["K_trueMotherPdg"][first]
        n_true = np.bincount(inverse, weights=(d["trueClass"] == 1), minlength=len(first))
        out["from_true_Dstar"] = (n_true > 0).astype(np.int8)
    return out, len(ncand), int(sel.sum())


def make_list(pattern, is_mc, outdir, nproc):
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"Dstar_kaon_list.py: no file matches {pattern}")
    # forkserver workers: forked workers that read with uproot can deadlock
    with ProcessPoolExecutor(max(1, min(nproc, len(files))), mp_context=mp.get_context("forkserver")) as ex:
        try:
            parts = list(ex.map(read_file, files, [is_mc] * len(files)))
        except ValueError as e:
            sys.exit(f"Dstar_kaon_list.py: {e}")
    cols = COLUMNS + (MC_COLUMNS if is_mc else [])
    T = {c: np.concatenate([p[0][c] for p in parts]) for c in cols}
    sample = "mc" if is_mc else "data"
    path = os.path.join(outdir, f"dstar_kaons_{sample}.root")
    with uproot.recreate(path) as f:
        f["kaons"] = T
    print(f"{sample}: {len(files)} files, {sum(p[1] for p in parts)} events, "
          f"{sum(p[2] for p in parts)} candidates pass, {len(T['p'])} unique kaon tracks, "
          f"{int((T['dEdx_wires_value'] == NA).sum())} of them without wire dE/dx -> {path}", flush=True)


def main():
    ap = ArgumentParser(description="List of the kaon tracks of selected D* candidates (see the docstring).")
    ap.add_argument("--data", help="Dstar_example.py output on data: file name or quoted glob")
    ap.add_argument("--mc", help="Dstar_example.py output on MC: file name or quoted glob")
    ap.add_argument("--out", default=".", help="output directory (default: current directory)")
    ap.add_argument("-j", type=int, default=8, help="number of worker processes reading files (default 8)")
    args = ap.parse_args()
    if not args.data and not args.mc:
        ap.error("give --data and/or --mc")
    os.makedirs(args.out, exist_ok=True)
    for pattern, is_mc in ((args.data, False), (args.mc, True)):
        if pattern:
            make_list(pattern, is_mc, args.out, args.j)


if __name__ == "__main__":
    main()
