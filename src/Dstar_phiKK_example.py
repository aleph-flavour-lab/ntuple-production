"""D*+ -> D0(K- pi+) pi+ and phi -> K+ K- example. Runs stage1's D* and phi
finders and writes, per candidate, its masses, momentum, vertex and the
finder's flags, and per daughter track its kinematics, its TPC-wire dE/dx with
ALPHA's particle hypotheses and (on MC) its truth. The kaons of both channels
are selected without any dE/dx quantity, so their dE/dx is an unbiased kaon
sample for dE/dx studies: phi kaons at low momentum, D* kaons at high momentum.
Run from this directory (src/), on data and on MC:

    fccanalysis run Dstar_phiKK_example.py -i <data.root> -o <out.root> -j 16 -- --doData
    fccanalysis run Dstar_phiKK_example.py -i <mc.root> -o <out.root> -j 16

Dstar_phiKK_dEdx.py then shows how to obtain a background-subtracted kaon
sample and its dE/dx from this output.

The input is an EDM4hep file of a converter version that writes ALPHA's dE/dx
collections (dEdxWiresPID; on MC also dEdxWiresQDEDXMPID,
dEdxWiresQDEDXMMCLink, trackMCLink and the MCParticles parents). An input
without them (an older conversion) stops with an error naming them, before
any event is read.

Options after `--`: --doData (no truth branches, data beam spot), --MCflavour N
(MC only: keep events of one primary quark flavour, 1-5 = d u s c b, default
all), --year, --noRunList and --excludeRuns RUN [RUN ...] (the run selection of
stage1, from run_list.py; the last two data only), --beamspotJson PATH (data
only). An unknown option is an error.

The events kept are stage1's: on data the runs of the run list and event class
16, on MC the class-16 events with a primary quark (of flavour N with
--MCflavour, as stage1; of any flavour without it), and in both at least two
jets. Every selected event is written, also without a candidate. For stage1
run with its default reconstruction options (in particular without --oldPV,
--oldTrackSel and --oldV0), event by event: ds_X equals stage1's dstar_X,
ds_{K,pi,pis}_X equals dstar_trk{K,Pi,Pis}_X, phi_X equals phikk_X and
phi_{k1,k2}_X equals phikk_trk{1,2}_X, for every X the two have in common;
the legs' wire dE/dx and truth branches equal stage1's per-track trk_* branches
at their origIdx. Only the TPC wires are written: the pad dE/dx can be added as
in Kspipi_example.py.

The candidates are all those of the finders, which store deliberately loose
samples to be re-cut offline (analyzer_dstar.h, analyzer_phikk.h): no mass
window beyond the stored one is applied here, so the sidebands are kept.
Neither finder uses dE/dx.

Output branches. event_number, run_number, n_ds and n_phi have one value per
event, every other branch one entry per candidate. Unit in [], value when
undefined in (); h = ele, mu, pi, kaon, proton.
  Event
    event_number, run_number           event and run number
    n_ds, n_phi                        number of D* / phi candidates in the event
  D* candidate: one entry per (D0 candidate, third track); no three-track fit
    ds_m_kpi                           K pi mass at the fitted D0 vertex [GeV]
    ds_dm                              m(K pi pi_slow) - m(K pi) [GeV]; stored range 0-0.2
    ds_p, ds_px, ds_py, ds_pz          D* momentum (K + pi at the D0 vertex + slow pion at its perigee) [GeV]
    ds_costheta                        cosine of the D* polar angle
    ds_xE                              D* energy / beam energy (45.6 GeV)
    ds_d0_px, ds_d0_py, ds_d0_pz       D0 momentum [GeV]
    ds_chi2                            D0 vertex-fit chi2 (one degree of freedom)
    ds_vx, ds_vy, ds_vz                D0 vertex [cm]
    ds_dpv, ds_dpvSig                  |D0 vertex - primary vertex| [cm] and its significance (-1)
    ds_cosPoint                        cosine between the D0 momentum and its flight direction (-99)
    ds_cosThetaStar                    kaon helicity angle in the D0 rest frame (-99)
    ds_L, ds_sigL, ds_Lxy, ds_sigLxy   D0 decay length along its momentum, 3D / transverse, and its
                                       uncertainty [cm] (L: -99 for a vanishing momentum; sig: -1)
    ds_rs                              1 = right sign (slow pion with the charge of the D0 pion), 0 = wrong sign
    ds_loose, ds_tight                 the finder's working-point flags (1 = passes; windows in analyzer_dstar.h)
    ds_d0idx                           index of the D0 candidate in the event: entries with the same value
                                       share the kaon and pion
    ds_nsec                            number of legs not used by the primary vertex (0-3)
  phi candidate: one entry per track pair
    phi_invM                           K K mass at the fitted vertex [GeV]; stored range 0.98-1.10
    phi_p, phi_px, phi_py, phi_pz      pair momentum [GeV]
    phi_alpha, phi_qt                  Armenteros-Podolanski alpha and qT [GeV]
    phi_bandEll                        1 on the exact phi -> K K Armenteros ellipse (-1)
    phi_chi2                           vertex-fit chi2 (one degree of freedom)
    phi_vx, phi_vy, phi_vz             fitted vertex [cm]
    phi_dpv, phi_dpvSig                |vertex - primary vertex| [cm] and its significance (-1)
    phi_same_sign                      1 = same-charge pair (background control), 0 = opposite charge
    phi_wp, phi_tight                  the finder's flags: wp = |m - m_phi| < 12 MeV, both kaons above
                                       1 GeV, |vertex - PV| < 1 cm; tight = |m - m_phi| < 5 MeV and the
                                       same with both sigma(d0) below 100 um. Both flags require kaons
                                       above 1 GeV: lower-momentum kaons are in the unflagged candidates
  Legs: ds_K, ds_pi, ds_pis (kaon, pion and slow pion of the D*; the slow pion is the
  third track, not refitted) and phi_k1, phi_k2 (higher- / lower-momentum kaon), each with
    <leg>_origIdx                      index of the track in Tracks (-1)
    <leg>_q                            charge [e]
    <leg>_p, <leg>_costheta            momentum magnitude [GeV] and polar-angle cosine at the fitted
                                       vertex (slow pion: at its perigee) (costheta -99)
    <leg>_d0, <leg>_z0, <leg>_sigd0    impact parameters w.r.t. the beam spot and sigma(d0) [cm] (sigd0 -1)
    <leg>_nvdet, <leg>_nitc, <leg>_nTPC   VDET / ITC / TPC hits of the track (-1)
    <leg>_chi2ndf                      track-fit chi2 / ndf (-1)
    <leg>_isprim                       1 = used by the primary-vertex fit
    ds_<leg>_pool                      D* legs only: 0 = primary-vertex track, 1 = not
    <leg>_isChargedHad                 1 = charged hadron in the energy flow (type 0, pion assumed); 0 =
                                       another type (electron, muon, YV0V V0 track); -1 = no linked
                                       particle of type 0 to 5. The electron identification uses dE/dx:
                                       do not select on it in a dE/dx study
  Leg wire dE/dx, normalised to about 1 for a minimum-ionising particle; -999 = not available
    <leg>_dEdx_wires_{value,nSamples}  measured dE/dx (dEdxWiresPID, ALPHA's QDEDX) and its number of samples
    <leg>_dEdx_wires_expected_<h>, _sigma_<h>
                                       ALPHA's expected dE/dx and resolution for hypothesis h, momentum
                                       error included (-999; also for a hypothesis ALPHA cannot evaluate)
    <leg>_dEdx_wires_pull_<h>          (value - expected_<h>) / sigma_<h> (-999)
    <leg>_dEdx_wiresQDEDXM_{value,expected_<h>,sigma_<h>,pull_<h>}
                                       MC only: the same from ALPHA's parametrised simulation QDEDXM
                                       (-999, also in an event without the ALPHA MC banks)
  MC truth (PDG codes: +321 = K+, +211 = pi+)
    <leg>_truePdg, <leg>_trueMotherPdg ALPHA's best-match MC particle of the track (KBESTM) and its first
                                       parent; 0 = no match (or no parent); -999 = event without the
                                       ALPHA MC banks
    ds_trueClass                       1 = signal: the kaon leg is a true K-+ and the pion leg a true pi+-
                                       of the same D0 (anti-D0), whose parent is the D*+- that is also the
                                       parent of the slow-pion leg (a true pi+-); 2 = the same decay chain
                                       with kaon and pion legs swapped; 3 = kaon and pion legs from the
                                       same D0 with the right assignment, slow pion not its D* sibling;
                                       4 = kaon leg a true charged kaon otherwise; 0 = other; -999 = no
                                       ALPHA MC banks or a leg without a track
    ds_trueD0nDau                      number of daughters of the true D0 in classes 1-3 (2 = D0 -> K pi
                                       without a radiated photon); -1 otherwise
    phi_trueClass                      1 = both legs true charged kaons of opposite charge from the same
                                       phi (PDG 333); 2 = both legs true charged kaons otherwise; 3 = one
                                       leg a true charged kaon; 0 = none; -999 as ds_trueClass
    phi_truePhiMotherPdg               class 1: PDG code of the phi's first parent (0 = none); else 0

About the dE/dx. As in Kspipi_example.py: on MC with a TPC simulation of
version 216 or later dEdxWiresPID holds the full-simulation dE/dx; QDEDXM is
given for comparison. The leg dE/dx branches have the names of stage1's
per-track trk_dEdx_wires_* branches with the leg prefix instead of trk_.
stage1's leg branches dstar_trk*_dEdx_wires_{value,error} and
phikk_trk*_dEdx_wires_{value,error} are different: they read the dEdxWires
collection of a dummy hypothesis (see Kspipi_example.py).

Reconstruction chain of stage1's default, written out as in Kspipi_example.py
up to the secondary tracks, then:
    V0 module (pv_good only) -> the tight Ks / Lambda daughters, which both finders exclude
    phi finder (pv_good only): AlephPhiKK::findPhiKK on the baseline tracks
    D* finder (pv_good only):  AlephDstar::findDstar on the baseline tracks
The per-leg dE/dx and truth come from the arrays over Tracks of AlephVars::trackDedx
and trackBestMatchTruth, read at the leg's origIdx (ROOT::VecOps::Take); the
candidate truth classes from the helpers declared in TRUTH_CODE below.
"""
import os
import sys
from argparse import ArgumentParser
import ROOT
# fccanalysis loads this file by path, so this directory's modules are made importable here
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_list

DATA_CLASS_BIT = 16         # event class kept on data (as in stage1)
MC_FLAVOURS = {1: "dd", 2: "uu", 3: "ss", 4: "cc", 5: "bb"}   # --MCflavour values (as in stage1)
# per-run beam-spot positions of the data
BEAMSPOT_JSON = "/eos/experiment/fcc/ee/analyses/case-studies/aleph/utils/beamspot_position_data/beamspot.json"
# ALPHA dE/dx hypotheses h, in the order of AlephVars in analyzer_alephvars.h (as in stage1)
DEDX_HYPOS = ("ele", "mu", "pi", "kaon", "proton")
# converter collections the dE/dx and truth branches read; the second set MC only (as in stage1)
ALEPH_DEDX_COLLS = ("dEdxWiresPID", "_dEdxWiresPID_parameters")
ALEPH_TRUTH_COLLS = ("dEdxWiresQDEDXMPID", "_dEdxWiresQDEDXMPID_parameters", "_dEdxWiresQDEDXMMCLink_from",
                     "_dEdxWiresQDEDXMMCLink_to", "_MCParticles_parents", "trackMCLink", "_trackMCLink_from",
                     "_trackMCLink_to")

# candidate branches: (output suffix, member of the finder's candidate block)
DS_CAND = ("m_kpi", "dm", "p", "px", "py", "pz", "costheta", "xE", "chi2", "vx", "vy", "vz", "dpv", "dpvSig",
           "cosPoint", "cosThetaStar", "rs", "loose", "tight", "d0idx", "nsec", "L", "sigL", "Lxy", "sigLxy",
           "d0_px", "d0_py", "d0_pz")
DS_KIN = ("m_kpi", "p", "px", "py", "pz", "costheta", "xE", "chi2", "vx", "vy", "vz", "dpv", "dpvSig",
          "cosPoint", "cosThetaStar")   # members of DstarBlock.kin
PHI_CAND = ("invM", "p", "px", "py", "pz", "alpha", "qt", "bandEll", "chi2", "vx", "vy", "vz", "dpv", "dpvSig",
            "same_sign", "wp", "tight")
# legs: (output prefix, member of the finder's output)
DS_LEGS = (("ds_K", "ds.trkK"), ("ds_pi", "ds.trkPi"), ("ds_pis", "ds.trkPis"))
PHI_LEGS = (("phi_k1", "trk1"), ("phi_k2", "trk2"))
LEG_TRK = ("origIdx", "q", "p", "costheta", "d0", "z0", "sigd0", "nvdet", "nitc", "chi2ndf", "isprim")

# Candidate truth classes from ALPHA's best-match truth of the legs (docstring: ds_trueClass, phi_trueClass)
TRUTH_CODE = r"""
namespace DsPhiExampleTruth {
using ROOT::VecOps::RVec;
using FCCAnalyses::AlephVars::TrackTruth;
inline int parentOf(int i, const RVec<edm4hep::MCParticleData>& mc, const RVec<podio::ObjectID>& par) {
  if (i < 0 || i >= (int)mc.size()) return -1;
  const auto& p = mc[i];
  if (p.parents_end <= p.parents_begin || p.parents_begin >= par.size()) return -1;
  return par[p.parents_begin].index;
}
struct DsTruth { RVec<int> cls, d0nDau; };
inline DsTruth dstar(const RVec<int>& k, const RVec<int>& pi, const RVec<int>& pis, const TrackTruth& t,
                     const RVec<edm4hep::MCParticleData>& mc, const RVec<podio::ObjectID>& par) {
  DsTruth o{RVec<int>(k.size(), -999), RVec<int>(k.size(), -1)};
  const int n = t.pdg.size();
  for (size_t c = 0; c < k.size(); ++c) {
    const int a = k[c], b = pi[c], s = pis[c];
    if (a < 0 || a >= n || b < 0 || b >= n || s < 0 || s >= n) continue;
    if (t.pdg[a] == -999 || t.pdg[b] == -999 || t.pdg[s] == -999) continue;
    int cls = 0;
    const int d0 = t.motherIdx[a];
    const bool sameD0 = d0 >= 0 && d0 == t.motherIdx[b] && std::abs(t.motherPdg[a]) == 421;
    if (sameD0) {
      const int sg = t.motherPdg[a] > 0 ? 1 : -1;          // D0 (+1) or anti-D0 (-1)
      const bool right = t.pdg[a] == -321 * sg && t.pdg[b] == 211 * sg;
      const bool swapped = t.pdg[a] == 211 * sg && t.pdg[b] == -321 * sg;
      const int ds = parentOf(d0, mc, par);
      const bool fromDs = ds >= 0 && mc[ds].PDG == 413 * sg && t.motherIdx[s] == ds && t.pdg[s] == 211 * sg;
      if (right && fromDs) cls = 1;
      else if (swapped && fromDs) cls = 2;
      else if (right) cls = 3;
      if (cls > 0) o.d0nDau[c] = mc[d0].daughters_end - mc[d0].daughters_begin;
    }
    if (cls == 0 && std::abs(t.pdg[a]) == 321) cls = 4;
    o.cls[c] = cls;
  }
  return o;
}
struct PhiTruth { RVec<int> cls, phiMotherPdg; };
inline PhiTruth phi(const RVec<int>& k1, const RVec<int>& k2, const TrackTruth& t,
                    const RVec<edm4hep::MCParticleData>& mc, const RVec<podio::ObjectID>& par) {
  PhiTruth o{RVec<int>(k1.size(), -999), RVec<int>(k1.size(), 0)};
  const int n = t.pdg.size();
  for (size_t c = 0; c < k1.size(); ++c) {
    const int a = k1[c], b = k2[c];
    if (a < 0 || a >= n || b < 0 || b >= n) continue;
    if (t.pdg[a] == -999 || t.pdg[b] == -999) continue;
    const bool ka = std::abs(t.pdg[a]) == 321, kb = std::abs(t.pdg[b]) == 321;
    int cls = ka && kb ? 2 : (ka || kb ? 3 : 0);
    if (ka && kb && t.pdg[a] == -t.pdg[b] && t.motherIdx[a] >= 0 && t.motherIdx[a] == t.motherIdx[b] &&
        t.motherPdg[a] == 333) {
      cls = 1;
      const int g = parentOf(t.motherIdx[a], mc, par);
      o.phiMotherPdg[c] = g >= 0 ? mc[g].PDG : 0;
    }
    o.cls[c] = cls;
  }
  return o;
}
}  // namespace DsPhiExampleTruth
"""


class Analysis():

    def __init__(self, cmdline_args):
        parser = ArgumentParser(description='D* and phi example arguments (after --)')
        parser.add_argument('--doData', action='store_true',
                            help='Run on data: class filter and beam spot from the JSON, no truth branches.')
        parser.add_argument('--MCflavour', default=None, type=int,
                            help='MC only: keep events of this primary quark flavour (1 = dd ... 5 = bb); default all.')
        parser.add_argument('--year', default='1994',
                            help='Year of the run list (data).')
        parser.add_argument('--excludeRuns', nargs='+', action='extend', default=[], type=run_list.run_number, metavar='RUN',
                            help='Data only: drop these run numbers in addition to the run list.')
        parser.add_argument('--noRunList', action='store_true',
                            help='Data only: keep every run instead of the run list (--excludeRuns still applies).')
        parser.add_argument('--beamspotJson', default=os.environ.get("ALEPH_BEAMSPOT_JSON", BEAMSPOT_JSON),
                            help='Data only: per-run beam-spot positions.')
        self.ana_args, unknown = parser.parse_known_args(cmdline_args['remaining'])
        if unknown:
            print(f"----> ERROR: unrecognised arguments: {' '.join(unknown)}")
            sys.exit(1)
        if not self.ana_args.doData and (self.ana_args.excludeRuns or self.ana_args.noRunList):
            print("----> ERROR: --excludeRuns and --noRunList apply to data only (--doData).")
            sys.exit(1)
        if self.ana_args.doData and self.ana_args.MCflavour is not None:
            print("----> WARNING: Incompatible input arguments: --MCflavour defined with --doData, will be ignored.")
        if self.ana_args.MCflavour is not None and self.ana_args.MCflavour not in MC_FLAVOURS:
            print(f"----> ERROR: Requested unknown --MCflavour {self.ana_args.MCflavour}. Options: "
                  + ", ".join(f"{k} = {v}" for k, v in MC_FLAVOURS.items()))
            sys.exit(1)

        # input and output come from the fccanalysis command line: no process list
        if not cmdline_args.get('input') and not cmdline_args.get('input_file_list'):
            sys.exit("Dstar_phiKK_example.py: give the input file(s) with -i and the output file with -o")
        self.n_threads = 16      # -j on the command line overrides

        self.include_paths = ["aleph_units.h", "analyzer.h", "analyzer_pvnew.h", "analyzer_truth.h", "analyzer_trkaux.h",
                              "analyzer_v0new.h", "analyzer_alephvars.h", "analyzer_phikk.h", "analyzer_dstar.h"]

    def analyzers(self, df):

        # ---- converter collections of the dE/dx and truth branches ------------
        have = set(str(c) for c in df.GetColumnNames())
        absent = [c for c in ALEPH_DEDX_COLLS + (() if self.ana_args.doData else ALEPH_TRUTH_COLLS) if c not in have]
        if absent:
            print(f"----> ERROR: the input lacks the converter collections {', '.join(absent)}: it comes from an "
                  "older converter version; convert it again with a current one.")
            sys.exit(1)

        # ---- event filter (stage1's) ------------------------------------------
        if self.ana_args.doData:
            df = run_list.filter_runs(df, self.ana_args.year, self.ana_args.excludeRuns, self.ana_args.noRunList)
            df = df.Filter(f"AlephSelection::sel_class_filter({DATA_CLASS_BIT})(ClassBitset)")
        else:
            # class 16 with a primary quark: getJetPID is -1 otherwise
            df = df.Define("jetPID", "AlephSelection::getJetPID(ClassBitset, MCParticles)")
            df = df.Filter("jetPID > 0" if self.ana_args.MCflavour is None else f"jetPID == {self.ana_args.MCflavour}")
        # at least two jets of the exclusive two-jet clustering of the analysis particles (as stage1)
        df = df.Define("RecoParticlesNoLumiCal_subset", "AlephSelection::filterParticles(RecoParticles, _RecoParticles_tracks.index, ParticleID, _ParticleID_particle.index, AlephSelection::isAnalysisType())")
        df = df.Define("RecoParticlesNoLumiCal",         "RecoParticlesNoLumiCal_subset.particles")
        df = df.Define("ParticleIDNoLumiCal",            "RecoParticlesNoLumiCal_subset.pid")
        df = df.Define("_RecoParticlesNoLumiCal_tracks", "RecoParticlesNoLumiCal_subset.tracks")
        df = df.Define("AnalysisParticles", "AlephSelection::filterParticles(RecoParticlesNoLumiCal_subset, AlephSelection::notSoftNeutral(AlephSelection::kNeutralMinE)).particles")
        df = df.Define("pjetc", "JetClusteringUtils::set_pseudoJets(ReconstructedParticle::get_px(AnalysisParticles), ReconstructedParticle::get_py(AnalysisParticles), "
                                "ReconstructedParticle::get_pz(AnalysisParticles), ReconstructedParticle::get_e(AnalysisParticles))")
        df = df.Define("_jet", "JetClustering::clustering_ee_kt(2, 2, 1, 0)(pjetc)")
        df = df.Filter("JetConstituentsUtils::count_jets(JetConstituentsUtils::build_constituents_cluster(AnalysisParticles, JetClusteringUtils::get_constituents(_jet))) > 1")
        df = df.Define("event_number", "EventHeader.eventNumber")
        df = df.Define("run_number", "EventHeader.runNumber")

        # ---- track selection, beam spot, primary vertex, secondary tracks (as Kspipi_example.py) ----
        df = df.Define("tracks_selected_baseline_result", "AlephSelection::select_tracks_baseline(Tracks, _Tracks_trackStates, _Tracks_subdetectorHitNumbers, AlephSelection::kTrackMinTPCHits, AlephSelection::kTrackMaxAbsZ0)")
        df = df.Define("trackstates_selected_baseline", "tracks_selected_baseline_result.trackStates")
        df = df.Define("selBaselineOrigIdx", "tracks_selected_baseline_result.origIdx")
        if self.ana_args.doData:
            df = df.Define("BeamspotVec", f'AlephSelection::get_beamspot(run_number[0], true, "{self.ana_args.beamspotJson}")')
            df = df.Define("Beamspot_x", "BeamspotVec.X()")
            df = df.Define("Beamspot_y", "BeamspotVec.Y()")
            df = df.Define("Beamspot_z", "BeamspotVec.Z()")
        else:
            df = df.Define("Beamspot_x", "0.0")
            df = df.Define("Beamspot_y", "0.0")
            df = df.Define("Beamspot_z", "0.0")
        # the JSON is in 10 um units
        df = df.Define("Beamspot_x_cm", "Beamspot_x*1e-3")
        df = df.Define("Beamspot_y_cm", "Beamspot_y*1e-3")
        df = df.Define("Beamspot_z_cm", "Beamspot_z*1e-3")
        df = df.Define("tracks_selected_for_vertexfit_result",
                       "AlephSelection::select_tracks_impactparameters_bs(tracks_selected_baseline_result, FCCAnalyses::AlephPVNew::PVN_D0_MAX, FCCAnalyses::AlephPVNew::PVN_Z0_MAX, Beamspot_x_cm, Beamspot_y_cm, Beamspot_z_cm)")
        df = df.Define("trackstates_selected_for_vertexfit", "tracks_selected_for_vertexfit_result.trackStates")
        # the vertex fitter wants d0 and omega with the opposite sign
        df = df.Define("trackstates_selected_for_vertexfit_flipped", "AlephSelection::flipD0_copy(trackstates_selected_for_vertexfit)")
        df = df.Define("trackstates_selected_baseline_flipped", "AlephSelection::flipD0_copy(trackstates_selected_baseline)")
        df = df.Define("PVSelNew", "FCCAnalyses::AlephPVNew::select_primary_tracks(trackstates_selected_for_vertexfit_flipped, "
                                   "FCCAnalyses::AlephPVNew::beamSpot(Beamspot_x_cm, Beamspot_y_cm, Beamspot_z_cm))")
        df = df.Define("pv_good", "int(FCCAnalyses::AlephPVNew::goodPV(PVSelNew))")
        df = df.Define("RecoedPrimaryTracks_looseBS",
                       "FCCAnalyses::AlephPVNew::primaryTracksFromSel(trackstates_selected_for_vertexfit_flipped, PVSelNew, Beamspot_x_cm, Beamspot_y_cm, Beamspot_z_cm)")
        df = df.Define("VertexObject_looseBS", "FCCAnalyses::AlephPVNew::toFCCVertex(PVSelNew)")
        df = df.Define("SecondaryTracks_looseBS", "VertexFitterSimple::get_NonPrimaryTracks(trackstates_selected_baseline_flipped, RecoedPrimaryTracks_looseBS)")
        # Tracks indices of the secondary and of the primary-vertex tracks
        df = df.Define("sec2origIdx", "FCCAnalyses::AlephTruth::secondaryToOriginalTrack(SecondaryTracks_looseBS, trackstates_selected_baseline_flipped, selBaselineOrigIdx)")
        df = df.Define("prim2origIdx", "FCCAnalyses::AlephTruth::secondaryToOriginalTrack(RecoedPrimaryTracks_looseBS, trackstates_selected_baseline_flipped, selBaselineOrigIdx)")
        # Tracks index -> index of its particle in RecoParticlesNoLumiCal (-1 = none)
        df = df.Define("rpOfTrack", "FCCAnalyses::AlephTrkAux::rpIndexByTrack(RecoParticlesNoLumiCal, _RecoParticlesNoLumiCal_tracks, Tracks.size())")

        # ---- V0 module: the tight Ks / Lambda daughters leave the D* and phi track pools ----
        df = df.Define("V0sNew_event", "pv_good ? FCCAnalyses::AlephV0New::findV0s(SecondaryTracks_looseBS, VertexObject_looseBS, FCCAnalyses::AlephUnits::kBz) "
                                       ": FCCAnalyses::AlephV0New::V0Collection{}")
        df = df.Define("v0n_claimed_orig", "FCCAnalyses::AlephTrkAux::claimedOrigIdx("
                                           "FCCAnalyses::AlephV0New::candDaughterOrigIdx(V0sNew_event, sec2origIdx, 0), "
                                           "FCCAnalyses::AlephV0New::candDaughterOrigIdx(V0sNew_event, sec2origIdx, 1), V0sNew_event.tight)")

        # ---- per-track auxiliaries of the finders (baseline-track order) ------
        TRKAUX = "FCCAnalyses::AlephTrkAux"
        df = df.Define("trkaux_nvdet", f"{TRKAUX}::subdetHits(selBaselineOrigIdx, Tracks.subdetectorHitNumbers_begin, Tracks.subdetectorHitNumbers_end, _Tracks_subdetectorHitNumbers, 0)")
        df = df.Define("trkaux_nitc",  f"{TRKAUX}::subdetHits(selBaselineOrigIdx, Tracks.subdetectorHitNumbers_begin, Tracks.subdetectorHitNumbers_end, _Tracks_subdetectorHitNumbers, 1)")
        df = df.Define("trkaux_chi2ndf", f"{TRKAUX}::trackChi2Ndf(selBaselineOrigIdx, Tracks.chi2, Tracks.ndf)")
        df = df.Define("trkaux_isprim",  f"{TRKAUX}::flagInSet(selBaselineOrigIdx, prim2origIdx)")

        # ---- phi -> K+ K- and D*+ -> D0(K- pi+) pi+ finders (every selection value in their headers) ----
        df = df.Define("PhiKKCands_event", "pv_good ? FCCAnalyses::AlephPhiKK::findPhiKK(trackstates_selected_baseline_flipped, "
                                           "selBaselineOrigIdx, trkaux_nvdet, trkaux_nitc, trkaux_chi2ndf, trkaux_isprim, "
                                           "VertexObject_looseBS, FCCAnalyses::AlephUnits::kBz, v0n_claimed_orig, "
                                           "Beamspot_x_cm, Beamspot_y_cm, Beamspot_z_cm) : FCCAnalyses::AlephPhiKK::PhiKKCands{}")
        df = df.Define("dstar_pool_all", "FCCAnalyses::AlephDstar::poolClass(selBaselineOrigIdx, prim2origIdx, sec2origIdx)")
        df = df.Define("DstarCands_event", "pv_good ? FCCAnalyses::AlephDstar::findDstar(trackstates_selected_baseline_flipped, "
                                           "selBaselineOrigIdx, trkaux_nvdet, trkaux_nitc, trkaux_chi2ndf, trkaux_isprim, "
                                           "dstar_pool_all, VertexObject_looseBS, v0n_claimed_orig, FCCAnalyses::AlephUnits::kBz, "
                                           "Beamspot_x_cm, Beamspot_y_cm, Beamspot_z_cm) : FCCAnalyses::AlephDstar::DstarCands{}")

        # ---- candidate branches -----------------------------------------------
        self.branches = ["event_number", "run_number", "n_ds", "n_phi"]
        df = df.Define("n_ds", "int(DstarCands_event.ds.dm.size())")
        df = df.Define("n_phi", "int(PhiKKCands_event.invM.size())")
        for b in DS_CAND:
            df = df.Define(f"ds_{b}", f"DstarCands_event.ds.{'kin.' if b in DS_KIN else ''}{b}")
            self.branches.append(f"ds_{b}")
        for b in PHI_CAND:
            df = df.Define(f"phi_{b}", f"PhiKKCands_event.{b}")
            self.branches.append(f"phi_{b}")

        # ---- per-leg branches -------------------------------------------------
        AV = "FCCAnalyses::AlephVars"
        dets = [("wires", "dEdxWiresPID", "kNParDedx", "false")]
        if not self.ana_args.doData:
            dets.append(("wiresQDEDXM", "dEdxWiresQDEDXMPID", "kNParQDEDXM", "true"))
        for name, coll, npar, empty_ok in dets:
            df = df.Define(f"trkDedx_{name}", f'{AV}::trackDedx({coll}, _{coll}_parameters, Tracks.size(), '
                                              f'{AV}::{npar}, "{coll}", {empty_ok})')
        if not self.ana_args.doData:
            df = df.Define("trkBestMatch", f"{AV}::trackBestMatchTruth(Tracks.size(), dEdxWiresQDEDXMPID.empty(), "
                                           "_dEdxWiresQDEDXMMCLink_from, _dEdxWiresQDEDXMMCLink_to, MCParticles, "
                                           "_MCParticles_parents, _trackMCLink_from, _trackMCLink_to, "
                                           "trackMCLink.weight)")
        for leg, member in [(l, f"DstarCands_event.{m}") for l, m in DS_LEGS] + \
                           [(l, f"PhiKKCands_event.{m}") for l, m in PHI_LEGS]:
            for b in LEG_TRK + (("pool",) if leg.startswith("ds_") else ()):
                df = df.Define(f"{leg}_{b}", f"{member}.{b}")
                self.branches.append(f"{leg}_{b}")
            df = df.Define(f"{leg}_nTPC", f"{TRKAUX}::subdetHits({leg}_origIdx, Tracks.subdetectorHitNumbers_begin, Tracks.subdetectorHitNumbers_end, _Tracks_subdetectorHitNumbers, 2)")
            df = df.Define(f"{leg}_isChargedHad", f"{TRKAUX}::legIsChargedHad({leg}_origIdx, rpOfTrack, ParticleIDNoLumiCal)")
            self.branches += [f"{leg}_nTPC", f"{leg}_isChargedHad"]
            # the leg's Tracks index in the index type of Take; -1 becomes out of range (-999)
            df = df.Define(f"_{leg}_take", f"ROOT::VecOps::RVec<std::size_t>({leg}_origIdx.begin(), {leg}_origIdx.end())")
            for name, _, _, _ in dets:
                members = [("value", "value")] + ([("nSamples", "nSamples")] if name != "wiresQDEDXM" else []) + \
                          [(f"{q}_{h}", f"{q}[{k}]") for k, h in enumerate(DEDX_HYPOS) for q in ("expected", "sigma", "pull")]
                for b, m in members:
                    df = df.Define(f"{leg}_dEdx_{name}_{b}", f"ROOT::VecOps::Take(trkDedx_{name}.{m}, _{leg}_take, {AV}::kNotAvailable)")
                    self.branches.append(f"{leg}_dEdx_{name}_{b}")
            if not self.ana_args.doData:
                for b, m in (("truePdg", "pdg"), ("trueMotherPdg", "motherPdg")):
                    df = df.Define(f"{leg}_{b}", f"ROOT::VecOps::Take(trkBestMatch.{m}, _{leg}_take, {AV}::kNotAvailableInt)")
                    self.branches.append(f"{leg}_{b}")

        # ---- MC: candidate truth classes --------------------------------------
        if not self.ana_args.doData:
            if not hasattr(ROOT, "DsPhiExampleTruth"):
                ROOT.gInterpreter.Declare(TRUTH_CODE)
            df = df.Define("_dsTruth", "DsPhiExampleTruth::dstar(ds_K_origIdx, ds_pi_origIdx, ds_pis_origIdx, trkBestMatch, MCParticles, _MCParticles_parents)")
            df = df.Define("ds_trueClass", "_dsTruth.cls")
            df = df.Define("ds_trueD0nDau", "_dsTruth.d0nDau")
            df = df.Define("_phiTruth", "DsPhiExampleTruth::phi(phi_k1_origIdx, phi_k2_origIdx, trkBestMatch, MCParticles, _MCParticles_parents)")
            df = df.Define("phi_trueClass", "_phiTruth.cls")
            df = df.Define("phi_truePhiMotherPdg", "_phiTruth.phiMotherPdg")
            self.branches += ["ds_trueClass", "ds_trueD0nDau", "phi_trueClass", "phi_truePhiMotherPdg"]
        return df

    def output(self):
        return self.branches
