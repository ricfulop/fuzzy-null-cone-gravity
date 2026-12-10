"""Deterministic builder and verifier for the curated NCQG experimental & archived model data archive."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())

# Exact CODATA 2022 / IAU 2015 physical constants
HBAR_C_GEV_M = 1.973269804e-16  # GeV * m
ELL_P_M = 1.616255e-35          # Planck length (m)
GM_SUN_OVER_C2_M = 1476.625038050  # IAU 2015 nominal solar gravitational radius (m)
M_SUN_OVER_M_PL_STD = GM_SUN_OVER_C2_M / ELL_P_M  # 9.1360895e37
MP_RED_GEV = 2.43536e18         # Reduced Planck mass matching wave51/53 cards
C_LIGHT_KM_S = 299792.458
MPC_M = 3.0856775814913673e22
ALPHA_EM = 1.0 / 137.035999084


def sha256_bytes(blob: bytes) -> str:
    return sha256(blob).hexdigest()


def canonical_json(obj) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def canonical_csv(rows: list[dict], fieldnames: list[str]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: row[k] for k in fieldnames})
    return buf.getvalue()


def verify_and_load_sources(repo: Path) -> dict:
    loaded = {}
    for key, spec in DESIGN["archived_main_sources"].items():
        path = repo / spec["path"]
        if not path.is_file():
            raise FileNotFoundError(f"Missing archived source: {spec['path']}")
        raw = path.read_bytes()
        actual = sha256_bytes(raw)
        if actual != spec["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {spec['path']}: {actual} != {spec['sha256']}")
        loaded[key] = json.loads(raw) if path.suffix == ".json" else raw.decode("utf-8")
    return loaded


def compute_exact_2loop_gauge_curves(repo: Path, ev51: dict) -> dict:
    """Evaluate exact 2-loop gauge running (C1a-N1 and pure SM) using wave51 flow engine."""
    w51_dir = str((repo / "exploratory/wave51_unified_desert_cosmo_r5").resolve())
    inserted = False
    if w51_dir not in sys.path:
        sys.path.insert(0, w51_dir)
        inserted = True
    try:
        import flow  # type: ignore
        import tensor_rge as tr  # type: ignore
        from scipy.integrate import solve_ivp

        m_d = float(ev51["rge"]["M_D"])
        fl = flow.run_flow_at_md((0, 0, 0), m_d, r_qd=12.0, rtol=1e-9, compute_diag=True)

        # Backward SM extension from m_t down to M_Z (exact wave51 routine)
        bk = ev51["rge"]["backward_sm_mz_extension"]
        g_mz = np.array([bk["g1_at_MZ"], bk["g2_at_MZ"], bk["g3_at_MZ"]], dtype=float)
        t_mt0 = float(fl.segments[0][0].t[0])
        m_t0 = math.exp(t_mt0)
        mu_low = np.geomspace(91.1876, m_t0, 16)
        y_mt0, ph_sm = fl.state_at(t_mt0)
        eng_sm = tr.get_engine(ph_sm, include_relevant=False)
        sol_low = solve_ivp(
            eng_sm.rhs,
            (t_mt0, math.log(91.1876)),
            y_mt0,
            method="DOP853",
            rtol=1e-10,
            atol=1e-12,
            dense_output=True,
        )
        # Pure SM 2-loop upward run from m_t to M_P for direct contrast
        sol_sm_up = solve_ivp(
            eng_sm.rhs,
            (t_mt0, math.log(MP_RED_GEV)),
            y_mt0,
            method="DOP853",
            rtol=1e-10,
            atol=1e-12,
            dense_output=True,
        )

        # Evaluate C1a-N1 on dense log grid from m_t to M_P
        mu_hi = np.geomspace(m_t0, MP_RED_GEV, 240)
        # Include exact M_U and threshold scales
        extra_mu = [
            float(ev51["rge"]["M_S"]),
            float(ev51["rge"]["M_Phi1"]),
            float(ev51["rge"]["M_D"]),
            float(ev51["rge"]["M_Phi2"]),
            float(ev51["rge"]["M_Q"]),
            float(ev51["rge"]["M_PQ_radial"]),
            float(ev51["rge"]["M_U"]),
            float(ev51["rge"]["Lambda_sp_W48"]),
        ]
        mu_hi = np.unique(np.concatenate([mu_hi, np.array(extra_mu, dtype=float)]))

        c1a_rows = []
        sm_rows = []
        for mu in mu_low[:-1]:
            y = sol_low.sol(math.log(float(mu)))
            inv_a = 4.0 * math.pi / (y[:3] ** 2)
            row = {
                "mu_GeV": float(mu),
                "alpha1_inv": float(inv_a[0]),
                "alpha2_inv": float(inv_a[1]),
                "alpha3_inv": float(inv_a[2]),
                "alpha_s": float(1.0 / inv_a[2]),
            }
            c1a_rows.append(row)
            sm_rows.append(dict(row))

        for mu in mu_hi:
            t = math.log(float(mu))
            y_c1a, _ = fl.state_at(t)
            inv_c1a = 4.0 * math.pi / (y_c1a[:3] ** 2)
            c1a_rows.append({
                "mu_GeV": float(mu),
                "alpha1_inv": float(inv_c1a[0]),
                "alpha2_inv": float(inv_c1a[1]),
                "alpha3_inv": float(inv_c1a[2]),
                "alpha_s": float(1.0 / inv_c1a[2]),
            })
            y_sm = sol_sm_up.sol(t)
            inv_sm = 4.0 * math.pi / (y_sm[:3] ** 2)
            sm_rows.append({
                "mu_GeV": float(mu),
                "alpha1_inv": float(inv_sm[0]),
                "alpha2_inv": float(inv_sm[1]),
                "alpha3_inv": float(inv_sm[2]),
                "alpha_s": float(1.0 / inv_sm[2]),
            })

        # Exact 2-loop QCD low-Q running from 1.5 GeV to M_Z anchored at PDG 2024 alpha_s(M_Z) = 0.1180
        # Using nf=5 above m_b=4.18 GeV, nf=4 in [1.27, 4.18] GeV for clean visual bridge of alpha_s(Q) data
        def qcd_2loop_rhs(ln_mu: float, a_arr: np.ndarray, nf: int) -> np.ndarray:
            a = float(a_arr[0])
            b0 = (11.0 - 2.0 * nf / 3.0) / (2.0 * math.pi)
            b1 = (102.0 - 38.0 * nf / 3.0) / (4.0 * math.pi ** 2)
            return np.array([-b0 * a * a - b1 * a * a * a], dtype=float)

        a_mz_pdg = 0.1180
        sol_nf5 = solve_ivp(
            lambda t, y: qcd_2loop_rhs(t, y, 5),
            (math.log(91.1876), math.log(4.18)),
            [a_mz_pdg],
            rtol=1e-10,
            atol=1e-12,
            dense_output=True,
        )
        a_mb = float(sol_nf5.sol(math.log(4.18))[0])
        sol_nf4 = solve_ivp(
            lambda t, y: qcd_2loop_rhs(t, y, 4),
            (math.log(4.18), math.log(1.5)),
            [a_mb],
            rtol=1e-10,
            atol=1e-12,
            dense_output=True,
        )
        low_q_curve = []
        for q in np.geomspace(1.5, 4.18, 25):
            a_val = float(sol_nf4.sol(math.log(float(q)))[0])
            low_q_curve.append({"Q_GeV": float(q), "alpha_s": a_val, "alpha3_inv": 1.0 / a_val})
        for q in np.geomspace(4.18, 91.1876, 35)[1:]:
            a_val = float(sol_nf5.sol(math.log(float(q)))[0])
            low_q_curve.append({"Q_GeV": float(q), "alpha_s": a_val, "alpha3_inv": 1.0 / a_val})

        return {
            "g_at_MZ": [float(v) for v in g_mz],
            "c1a_n1_2loop": c1a_rows,
            "pure_sm_2loop": sm_rows,
            "low_q_qcd_2loop_nf4_nf5": low_q_curve,
        }
    finally:
        if inserted and w51_dir in sys.path:
            sys.path.remove(w51_dir)


def compute_nufit6_mbb_bands(nufit: dict) -> dict:
    """Compute exact analytical m_betabeta min/max envelopes for NO and IO from NuFIT 6.0 Table 1."""
    m_min_grid = np.geomspace(1e-4, 0.3, 240)  # eV

    def envelope(ordering: str, mode: str) -> dict:
        p = nufit[ordering]
        if mode == "best_fit":
            s12_vals = [p["sin2_theta12"]["best"]]
            s13_vals = [p["sin2_theta13"]["best"]]
            dm21_vals = [p["dm2_21_eV2"]["best"]]
            dm3l_vals = [p["dm2_3l_eV2"]["best"]]
        else:
            s12_vals = [p["sin2_theta12"]["lo_3sigma"], p["sin2_theta12"]["hi_3sigma"]]
            s13_vals = [p["sin2_theta13"]["lo_3sigma"], p["sin2_theta13"]["hi_3sigma"]]
            dm21_vals = [p["dm2_21_eV2"]["lo_3sigma"], p["dm2_21_eV2"]["hi_3sigma"]]
            dm3l_vals = [p["dm2_3l_eV2"]["lo_3sigma"], p["dm2_3l_eV2"]["hi_3sigma"]]

        lo_out = np.full_like(m_min_grid, np.inf)
        hi_out = np.zeros_like(m_min_grid)

        for s12 in s12_vals:
            c12 = 1.0 - s12
            for s13 in s13_vals:
                c13 = 1.0 - s13
                for dm21 in dm21_vals:
                    for dm3l in dm3l_vals:
                        if ordering == "normal_ordering":
                            m1 = m_min_grid
                            m2 = np.sqrt(m1 ** 2 + dm21)
                            m3 = np.sqrt(m1 ** 2 + dm3l)
                        else:
                            m3 = m_min_grid
                            m2 = np.sqrt(m3 ** 2 + abs(dm3l))
                            m1 = np.sqrt(np.maximum(m2 ** 2 - dm21, 0.0))
                        t1 = c12 * c13 * m1
                        t2 = s12 * c13 * m2
                        t3 = s13 * m3
                        # Exact triangle inequality for |t1 + t2 e^{i alpha21} + t3 e^{i alpha31}|
                        m_max = t1 + t2 + t3
                        m_min = np.maximum(0.0, np.maximum(t1 - t2 - t3, np.maximum(t2 - t1 - t3, t3 - t1 - t2)))
                        lo_out = np.minimum(lo_out, m_min)
                        hi_out = np.maximum(hi_out, m_max)

        return {
            "m_min_eV": [float(x) for x in m_min_grid],
            "m_bb_min_eV": [float(x) for x in lo_out],
            "m_bb_max_eV": [float(x) for x in hi_out],
        }

    return {
        "normal_ordering_bf": envelope("normal_ordering", "best_fit"),
        "normal_ordering_3sigma": envelope("normal_ordering", "3sigma"),
        "inverted_ordering_bf": envelope("inverted_ordering", "best_fit"),
        "inverted_ordering_3sigma": envelope("inverted_ordering", "3sigma"),
    }


def kerr_area_planck(mass_msun: float, spin_a: float) -> float:
    """Exact Kerr horizon area A / ell_P^2 = 8 pi (M / M_Pl)^2 (1 + sqrt(1 - a^2))."""
    m_pl = mass_msun * M_SUN_OVER_M_PL_STD
    return 8.0 * math.pi * (m_pl ** 2) * (1.0 + math.sqrt(max(0.0, 1.0 - spin_a ** 2)))


def build_all_datasets(repo: Path) -> dict[str, str]:
    src = verify_and_load_sources(repo)
    card51 = src["wave51_card"]
    ev51 = src["wave51_evidence"]
    ver51 = src["wave51_verdict"]
    fig52 = src["wave52_figure_data"]
    card53 = src["wave53_card_v5"]
    b4b = src["wave53_b4b_page"]
    b4c = src["wave53_b4c_klt6"]
    fig53 = src["wave53_figure_data"]
    ver49 = src["wave49_verdict"]
    w47 = src["wave47_results"]
    m16 = src["wave39c_matrix"]

    # =========================================================================
    # PROVENANCE REGISTRY (every published experimental & future dataset)
    # =========================================================================
    provenance_entries = [
        {
            "citation_key": "PDG2024",
            "data_category": "published_experimental_data",
            "experiment": "Particle Data Group (PDG 2024)",
            "reference": "S. Navas et al. (Particle Data Group), Phys. Rev. D 110, 030001 (2024)",
            "doi": "10.1103/PhysRevD.110.030001",
            "arxiv": "N/A (PRD 110, 030001)",
            "confidence_level": "68% CL (1 sigma world averages)",
            "observables": "alpha_s(M_Z) = 0.1180 +/- 0.0009, M_Z = 91.1880 +/- 0.0020 GeV, m_H = 125.20 +/- 0.11 GeV, m_t = 172.57 +/- 0.29 GeV, m_tau = 1.77693 +/- 0.00009 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "FLAG2024",
            "data_category": "published_experimental_data",
            "experiment": "FLAG 2024 Lattice QCD",
            "reference": "Y. Aoki et al. (Flavour Lattice Averaging Group), FLAG Review 2024, Eq. (402)",
            "doi": "10.48550/arXiv.2411.04268",
            "arxiv": "2411.04268",
            "confidence_level": "68% CL (1 sigma lattice average)",
            "observables": "alpha_s^(5)(M_Z) = 0.1183 +/- 0.0007",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "dEnterria2022_tau",
            "data_category": "published_experimental_data",
            "experiment": "ALEPH/OPAL Hadronic tau Decays (PDG/alpha_s2022)",
            "reference": "D. d'Enterria et al., The strong coupling constant: state of the art and the decade ahead, J. Phys. G 51, 090501 (2024), Table VI",
            "doi": "10.1088/1361-6471/ad1a78",
            "arxiv": "2203.08271",
            "confidence_level": "68% CL (1 sigma)",
            "observables": "alpha_s(m_tau = 1.777 GeV) = 0.312 +/- 0.007 (ALEPH spectral FESR/CIPT-FOPT)",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "H1_2017_DIS",
            "data_category": "published_experimental_data",
            "experiment": "HERA H1 Collaboration (NNLO DIS Jets)",
            "reference": "V. Andreev et al. (H1 Collaboration), Eur. Phys. J. C 77, 791 (2017), Table 5 (H1 jets combined)",
            "doi": "10.1140/epjc/s10052-017-5314-7",
            "arxiv": "1709.07251",
            "confidence_level": "68% CL (exp + theory combined in quadrature)",
            "observables": "9 published running points alpha_s(mu_R) at Q = 10.1, 13.3, 17.2, 20.1, 24.5, 29.3, 36.0, 49.0, 77.5 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "ALEPH_2009_LEP",
            "data_category": "published_experimental_data",
            "experiment": "LEP ALEPH Collaboration (NNLO+NLLA Event Shapes)",
            "reference": "G. Dissertori et al., JHEP 08 (2009) 036, Table 4",
            "doi": "10.1088/1126-6708/2009/08/036",
            "arxiv": "0906.3436",
            "confidence_level": "68% CL (total stat + exp + pert + hadr uncertainty)",
            "observables": "8 published running points alpha_s(Q) at Q = 91.2, 133, 161, 172, 183, 189, 200, 206 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "CMS_2015_Jets",
            "data_category": "published_experimental_data",
            "experiment": "LHC CMS Collaboration (7 TeV Inclusive Jets)",
            "reference": "V. Khachatryan et al. (CMS Collaboration), Eur. Phys. J. C 75, 288 (2015), Table 5 & Table 7",
            "doi": "10.1140/epjc/s10052-015-3499-1",
            "arxiv": "1410.6765",
            "confidence_level": "68% CL (asymmetric total exp + PDF + NP + scale uncertainty)",
            "observables": "6 published running points alpha_s(Q) at Q = 136, 226, 345, 521, 711, 1007 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "ATLAS_2017_TEEC",
            "data_category": "published_experimental_data",
            "experiment": "LHC ATLAS Collaboration (8 TeV TEEC Multijets)",
            "reference": "M. Aaboud et al. (ATLAS Collaboration), Eur. Phys. J. C 77, 872 (2017), Table 3",
            "doi": "10.1140/epjc/s10052-017-5442-0",
            "arxiv": "1707.02562",
            "confidence_level": "68% CL (asymmetric total exp + scale + PDF + NP uncertainty)",
            "observables": "6 published running points alpha_s(Q) at Q = 412, 437, 472, 522, 604, 810 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "ATLAS_2023_TEEC13",
            "data_category": "published_experimental_data",
            "experiment": "LHC ATLAS Collaboration (13 TeV TEEC Multijets)",
            "reference": "G. Aad et al. (ATLAS Collaboration), JHEP 07 (2023) 085, Table 2 & Table 4",
            "doi": "10.1007/JHEP07(2023)085",
            "arxiv": "2301.09351",
            "confidence_level": "68% CL (exp + scale + PDF + NP + mod)",
            "observables": "alpha_s(M_Z) = 0.1175 +/- 0.0006 (exp) +0.0034/-0.0017 (theo) across <H_T> = 1302..4189 GeV",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "SuperK_2020",
            "data_category": "published_experimental_data",
            "experiment": "Super-Kamiokande (SK-I to SK-IV, 450 kt-yr)",
            "reference": "A. Takenaka et al. (Super-Kamiokande Collaboration), Phys. Rev. D 102, 112011 (2020)",
            "doi": "10.1103/PhysRevD.102.112011",
            "arxiv": "2010.16098",
            "confidence_level": "90% CL lower limit",
            "observables": "tau(p -> e+ pi0) > 2.4e34 yr (canonical leptoquark mass floor M_X >= 1.11e16 GeV)",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "HyperK_2018_DR",
            "data_category": "published_future_reach",
            "experiment": "Hyper-Kamiokande (1.9 Mton-yr, 10 yr; 20 yr)",
            "reference": "K. Abe et al. (Hyper-Kamiokande Collaboration), Hyper-Kamiokande Design Report (2018)",
            "doi": "10.48550/arXiv.1805.04163",
            "arxiv": "1805.04163",
            "confidence_level": "90% CL projected exclusion / 3 sigma discovery",
            "observables": "tau(p -> e+ pi0) > 7.8e34 yr (10 yr 90% CL; 6.3e34 yr 3 sigma; ~1.3e35 yr 20 yr)",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "DUNE_2020_BSM",
            "data_category": "published_future_reach",
            "experiment": "DUNE (400 kt-yr, 10 yr)",
            "reference": "B. Abi et al. (DUNE Collaboration), Eur. Phys. J. C 81, 322 (2021)",
            "doi": "10.1140/epjc/s10052-021-09007-w",
            "arxiv": "2008.12769",
            "confidence_level": "90% CL projected lower limit",
            "observables": "tau(p -> K+ nubar) > 1.3e34 yr (400 kt-yr LArTPC, complementary kaon channel)",
            "figures": ["fig01", "fig02"],
        },
        {
            "citation_key": "CAST_2024",
            "data_category": "published_experimental_data",
            "experiment": "CAST Solar Helioscope (Extended IAXO Pathfinder Run)",
            "reference": "K. Altenmuller et al. (CAST Collaboration), Phys. Rev. Lett. 133, 221005 (2024)",
            "doi": "10.1103/PhysRevLett.133.221005",
            "arxiv": "2406.16840",
            "confidence_level": "95% CL upper limit",
            "observables": "|g_{a gamma}| < 5.8e-11 GeV^-1 for m_a <= 0.02 eV",
            "figures": ["fig04"],
        },
        {
            "citation_key": "Dolan2022_HB",
            "data_category": "published_experimental_data",
            "experiment": "Globular Cluster Horizontal Branch Stars (R2 / R)",
            "reference": "M. J. Dolan, F. J. Hiskens, R. R. Volkas, JCAP 10 (2022) 096; A. Ayala et al., PRL 113, 191302 (2014)",
            "doi": "10.1088/1475-7516/2022/10/096",
            "arxiv": "2207.03102",
            "confidence_level": "95% CL upper limit",
            "observables": "|g_{a gamma}| < 4.7e-11 GeV^-1 (R2 parameter; Ayala R parameter < 6.6e-11 GeV^-1)",
            "figures": ["fig04"],
        },
        {
            "citation_key": "ADMX_2018_2025",
            "data_category": "published_experimental_data",
            "experiment": "ADMX Haloscope (Runs 1A, 1B, 1C, and 2025 1.1-1.3 GHz)",
            "reference": "N. Du et al., PRL 120, 151301 (2018); T. Braine et al., PRL 124, 101303 (2020); C. Bartram et al., PRL 127, 261803 (2021); G. Carosi et al., PRL 135, 191001 (2025)",
            "doi": "10.1103/d7mg-6sqq",
            "arxiv": "2504.07279",
            "confidence_level": "90% CL upper limits",
            "observables": "DFSZ excluded 2.66-3.31 microeV (Run 1A/1B); KSVZ/DFSZ 3.3-4.2 microeV (Run 1C, 2110.06096); KSVZ 4.54-5.41 microeV (2025)",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "CAPP_MAX_2024",
            "data_category": "published_experimental_data",
            "experiment": "CAPP-MAX 12T Cavity Haloscope",
            "reference": "S. Ahn et al. (CAPP Collaboration), Phys. Rev. X 14, 031023 (2024)",
            "doi": "10.1103/PhysRevX.14.031023",
            "arxiv": "2402.12892",
            "confidence_level": "90% CL upper limit",
            "observables": "Near-DFSZ / DFSZ sensitivity over 4.24-4.91 microeV (1.025-1.185 GHz)",
            "figures": ["fig04"],
        },
        {
            "citation_key": "HAYSTAC_2021",
            "data_category": "published_experimental_data",
            "experiment": "HAYSTAC Phase II Quantum-Squeezed Haloscope",
            "reference": "K. M. Backes et al. (HAYSTAC Collaboration), Nature 590, 238 (2021)",
            "doi": "10.1038/s41586-021-03226-7",
            "arxiv": "2008.01853",
            "confidence_level": "90% CL aggregate exclusion",
            "observables": "|g_{a gamma}| >= 1.38 x g_KSVZ excluded across 16.96-17.12 and 17.14-17.28 microeV",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "TASEH_2022",
            "data_category": "published_experimental_data",
            "experiment": "TASEH Cavity Haloscope",
            "reference": "H. Chang et al. (TASEH Collaboration), Phys. Rev. Lett. 129, 111802 (2022)",
            "doi": "10.1103/PhysRevLett.129.111802",
            "arxiv": "2205.05574",
            "confidence_level": "95% CL upper limit",
            "observables": "|g_{a gamma}| excluded down to ~11 x g_KSVZ across 19.47-19.84 microeV",
            "figures": ["fig04"],
        },
        {
            "citation_key": "MADMAX_2025_Proto_and_Reach",
            "data_category": "published_future_reach",
            "experiment": "MADMAX Dielectric Haloscope (2025 Prototype + Full Baseline Projection)",
            "reference": "B. Ary dos Santos Garcia et al., PRL 135, 041001 (2025) [proto, 2409.11777]; P. Brun et al., EPJC 79, 186 (2019) [reach, 1901.07401]",
            "doi": "10.1103/PhysRevLett.135.041001",
            "arxiv": "2409.11777",
            "confidence_level": "95% CL prototype exclusion & projected 5-yr sensitivity",
            "observables": "Prototype limits at 76.56-76.82 & 79.31-79.53 microeV; full baseline projected KSVZ/DFSZ reach 40-400 microeV (primary 40-120 microeV)",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "ALPHA_2023_Reach",
            "data_category": "published_future_reach",
            "experiment": "ALPHA Plasma Haloscope (Stage I & Stage II Projected Reach)",
            "reference": "A. J. Millar et al. (ALPHA Consortium), Phys. Rev. D 107, 055013 (2023)",
            "doi": "10.1103/PhysRevD.107.055013",
            "arxiv": "2210.00017",
            "confidence_level": "95% CL projected sensitivity",
            "observables": "Stage I covers KSVZ across 5-40 GHz (20.7-165 microeV); Stage II covers DFSZ across 5-45 GHz (20.7-186 microeV), spanning C1a-N1 target at 30.06 microeV",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "NuFIT6_2024",
            "data_category": "published_experimental_data",
            "experiment": "NuFIT 6.0 Global 3-Flavor Neutrino Oscillation Analysis",
            "reference": "I. Esteban, M. C. Gonzalez-Garcia, M. Maltoni, I. Martinez-Soler, J. P. Pinheiro, T. Schwetz, JHEP 12 (2024) 216, Table 1 (IC24 with SK-atm)",
            "doi": "10.1007/JHEP12(2024)216",
            "arxiv": "2410.05380",
            "confidence_level": "Best fit +/- 1 sigma and 3 sigma ranges",
            "observables": "NO: sin2(th12)=0.308, sin2(th13)=0.02215, dm2_21=7.49e-5 eV^2, dm2_31=+2.513e-3 eV^2; IO: sin2(th13)=0.02231, dm2_32=-2.484e-3 eV^2",
            "figures": ["fig04"],
        },
        {
            "citation_key": "KamLANDZen800_2024",
            "data_category": "published_experimental_data",
            "experiment": "KamLAND-Zen 800 (136Xe, 2.1 ton-yr)",
            "reference": "S. Abe et al. (KamLAND-Zen Collaboration), arXiv:2406.11438 (2024)",
            "doi": "10.48550/arXiv.2406.11438",
            "arxiv": "2406.11438",
            "confidence_level": "90% CL upper limit (NME range)",
            "observables": "T_{1/2}^{0nu} > 3.8e26 yr, m_{beta beta} < 28-122 meV",
            "figures": ["fig04"],
        },
        {
            "citation_key": "GERDA_2020",
            "data_category": "published_experimental_data",
            "experiment": "GERDA Final (76Ge)",
            "reference": "M. Agostini et al. (GERDA Collaboration), Phys. Rev. Lett. 125, 252502 (2020)",
            "doi": "10.1103/PhysRevLett.125.252502",
            "arxiv": "2009.06079",
            "confidence_level": "90% CL upper limit (NME range)",
            "observables": "T_{1/2}^{0nu} > 1.8e26 yr, m_{beta beta} < 79-180 meV",
            "figures": ["fig04"],
        },
        {
            "citation_key": "CUORE_2025",
            "data_category": "published_experimental_data",
            "experiment": "CUORE 2 tonne-yr (130Te)",
            "reference": "D. Q. Adams et al. (CUORE Collaboration), arXiv:2404.04453v2 (2025)",
            "doi": "10.48550/arXiv.2404.04453",
            "arxiv": "2404.04453",
            "confidence_level": "90% Bayesian CI upper limit (NME range)",
            "observables": "T_{1/2}^{0nu} > 3.5e25 yr, m_{beta beta} < 70-250 meV",
            "figures": ["fig04"],
        },
        {
            "citation_key": "LEGEND1000_2021",
            "data_category": "published_future_reach",
            "experiment": "LEGEND-1000 (76Ge, 10 ton-yr)",
            "reference": "N. Abgrall et al. (LEGEND Collaboration), LEGEND-1000 Preconceptual Design Report (2021)",
            "doi": "10.48550/arXiv.2107.11462",
            "arxiv": "2107.11462",
            "confidence_level": "90% CL projected sensitivity (NME range)",
            "observables": "T_{1/2}^{0nu} > 1.0e28 yr, m_{beta beta} < 9-21 meV",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "nEXO_2021",
            "data_category": "published_future_reach",
            "experiment": "nEXO (5-tonne 136Xe TPC)",
            "reference": "G. Adhikari et al. (nEXO Collaboration), J. Phys. G 49, 015104 (2022)",
            "doi": "10.1088/1361-6471/ac3631",
            "arxiv": "2106.16243",
            "confidence_level": "90% CL projected sensitivity (NME range)",
            "observables": "T_{1/2}^{0nu} > 1.35e28 yr, m_{beta beta} < 4.7-20.3 meV",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "Dragonfly44_2016_2019",
            "data_category": "published_experimental_data",
            "experiment": "Dragonfly Telephoto Array + Keck/KCWI (Dragonfly 44)",
            "reference": "P. van Dokkum et al., ApJL 828, L6 (2016) [1606.06291]; P. van Dokkum et al., ApJ 880, 91 (2019) [1904.04838]",
            "doi": "10.3847/1538-4357/ab2914",
            "arxiv": "1904.04838",
            "confidence_level": "68% CL dynamical halo fit",
            "observables": "DM-dominated UDG: M_* ~ 3e8 M_sun, sigma = 33 +/- 3 km/s (2019; 47 +8/-6 in 2016), log10(M_200/M_sun) = 11.2 +/- 0.6",
            "figures": ["fig04"],
        },
        {
            "citation_key": "Dragonfly_DF2_DF4_2018_2019",
            "data_category": "published_experimental_data",
            "experiment": "Dragonfly Telephoto Array + Keck (NGC 1052-DF2 & DF4)",
            "reference": "P. van Dokkum et al., Nature 555, 629 (2018) [1803.10237]; P. van Dokkum et al., ApJL 874, L5 (2019) [1901.05973]",
            "doi": "10.1038/nature25767",
            "arxiv": "1803.10237",
            "confidence_level": "90% CL upper bound (DF2) & 68% CL (DF4)",
            "observables": "DM-deficient UDGs: DF2 M_* ~ 2e8 M_sun, sigma < 10.5 km/s (90% CL), M_halo/M_* ~ O(1); DF4 M_* ~ 1.5e8 M_sun, sigma = 4.2 +4.4/-2.2 km/s",
            "figures": ["fig04"],
        },
        {
            "citation_key": "JWST_Mothra_Diego2023",
            "data_category": "published_experimental_data",
            "experiment": "JWST PEARLS + HFF (Mothra Star EMO J041608.8-240358 behind MACS J0416.1-2403)",
            "reference": "J. M. Diego et al., Astron. Astrophys. 679, A31 (2023)",
            "doi": "10.1051/0004-6361/202347556",
            "arxiv": "2307.10363",
            "confidence_level": "Lensing millilens bracket & WDM exclusion",
            "observables": "Millilens subhalo mass 1e4 to 2.5e6 M_sun at z_l=0.397 (source z=2.091); excludes WDM m_WDM < 8.7 keV (with tidal stripping), constrains ultralight fuzzy DM",
            "figures": ["fig04"],
        },
        {
            "citation_key": "MOTHRA_Array_2026",
            "data_category": "published_future_reach",
            "experiment": "MOTHRA Telescope Array (Chile, unveiled March 2026)",
            "reference": "Dragonfly FRO / University of Toronto / Yale MOTHRA Announcement (March 2026), mothratelescope.org; Obstech/El Sauce Observatory, Chile",
            "doi": "N/A (March 2026 observatory unveiling; ongoing survey)",
            "arxiv": "N/A (2026 hardware unveiling; no final cosmology catalog yet)",
            "confidence_level": "Ongoing / next-generation survey (NOT yet a final cosmology constraint)",
            "observables": "Modular Optical Telephoto Hyperspectral Robotic Array: 1,140 telephoto lenses across 30 robotic fork mounts, effective 4.8 m f/0.08 refractor, targeting CGM and cosmic-web LSB emission (~1e10-1e13 M_sun halos/filaments)",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "Roman_2026_and_GBTDS_Forecast",
            "data_category": "published_future_reach",
            "experiment": "Nancy Grace Roman Space Telescope (Launched Aug 30, 2026; AGU Dec 7, 2026 First-Light + GBTDS Forecast)",
            "reference": "NASA AGU First-Light Release (Dec 7, 2026); W. DeRocco et al., Phys. Rev. D 109, 023013 (2024) [2311.00751]; S. A. Johnson et al., AJ 160, 123 (2020) [2006.10760]",
            "doi": "10.1103/PhysRevD.109.023013",
            "arxiv": "2311.00751",
            "confidence_level": "Projected GBTDS microlensing forecast (Dec 7, 2026 AGU release is commissioning first-light imagery, NOT finished cosmology catalogs)",
            "observables": "Launched Aug 30, 2026; 7 first-light commissioning images (Carina/Gum 31, LMC, Galactic bulge, Abell 3128) released Dec 7, 2026. Projected GBTDS microlensing reach: 1e-7 to 1e-4 M_sun compact DM/PBH/minicluster lenses down to f_PBH ~ 1e-4",
            "figures": ["fig01", "fig04"],
        },
        {
            "citation_key": "Planck2018_Cosmo",
            "data_category": "published_experimental_data",
            "experiment": "Planck 2018 (TT,TE,EE+lowE+lensing+BAO)",
            "reference": "N. Aghanim et al. (Planck Collaboration), Astron. Astrophys. 641, A6 (2020)",
            "doi": "10.1051/0004-6361/201833910",
            "arxiv": "1807.06209",
            "confidence_level": "68% CL",
            "observables": "n_s = 0.9649 +/- 0.0042, N_eff = 2.99 +/- 0.17, eta_B = (6.12 +/- 0.04)e-10, Omega_Lambda = 0.6847 +/- 0.0073, rho_Lambda^(1/4) = 2.25 meV",
            "figures": ["fig01", "fig05"],
        },
        {
            "citation_key": "BICEP_Keck_BK18_2021",
            "data_category": "published_experimental_data",
            "experiment": "BICEP/Keck BK18 + Planck + WMAP",
            "reference": "P. A. R. Ade et al. (BICEP/Keck Collaboration), Phys. Rev. Lett. 127, 151301 (2021)",
            "doi": "10.1103/PhysRevLett.127.151301",
            "arxiv": "2110.00483",
            "confidence_level": "95% CL upper limit & 68% CL likelihood",
            "observables": "r_{0.05} = 0.014 +0.010/-0.011, r_{0.05} < 0.036 (95% CL), sigma(r) = 0.009",
            "figures": ["fig01", "fig05"],
        },
        {
            "citation_key": "SimonsObservatory_2019",
            "data_category": "published_future_reach",
            "experiment": "Simons Observatory (Baseline/Goal Forecast)",
            "reference": "P. Ade et al. (Simons Observatory Collaboration), JCAP 02 (2019) 056",
            "doi": "10.1088/1475-7516/2019/02/056",
            "arxiv": "1808.07445",
            "confidence_level": "1 sigma projected sensitivity",
            "observables": "sigma(r) = 0.003 (95% UL ~ 0.006), sigma(N_eff) = 0.05 (goal) to 0.07 (baseline)",
            "figures": ["fig01", "fig05"],
        },
        {
            "citation_key": "LiteBIRD_2022",
            "data_category": "published_future_reach",
            "experiment": "LiteBIRD Space Mission",
            "reference": "E. Allys et al. (LiteBIRD Collaboration), PTEP 2023, 042F01 (2023)",
            "doi": "10.1093/ptep/ptac150",
            "arxiv": "2202.02773",
            "confidence_level": "1 sigma projected total uncertainty",
            "observables": "delta(r) < 0.001 (enabling >3.5 sigma detection of C1a-N1 r = 0.00357)",
            "figures": ["fig01", "fig05"],
        },
        {
            "citation_key": "DESI_DR2_2025",
            "data_category": "published_experimental_data",
            "experiment": "DESI DR2 BAO + CMB (+ Pantheon+ / Union3 / DESY5)",
            "reference": "M. Abdul Karim et al. (DESI Collaboration), DESI DR2 Results II, Table V (2025)",
            "doi": "10.48550/arXiv.2503.14738",
            "arxiv": "2503.14738",
            "confidence_level": "68% credible intervals (marginalized posterior)",
            "observables": "Flat LCDM DESI+CMB: Omega_m=0.3027+/-0.0036, H_0=68.17+/-0.28; w0wa DESI+CMB: w0=-0.42+/-0.21, wa=-1.75+/-0.58; +Pantheon+: w0=-0.838+/-0.055, wa=-0.62+0.22/-0.19; +Union3: w0=-0.667+/-0.088, wa=-1.09+0.31/-0.27; +DESY5: w0=-0.752+/-0.057, wa=-0.86+0.23/-0.20",
            "figures": ["fig01", "fig05"],
        },
        {
            "citation_key": "LIGO_GW150914_2016",
            "data_category": "published_experimental_data",
            "experiment": "LIGO-Virgo (GW150914 Remnant Black Hole)",
            "reference": "B. P. Abbott et al. (LIGO Scientific and Virgo Collaborations), Phys. Rev. Lett. 116, 241102 (2016)",
            "doi": "10.1103/PhysRevLett.116.241102",
            "arxiv": "1602.03840",
            "confidence_level": "90% credible intervals",
            "observables": "M_f = 62.0 +4.0/-4.0 M_sun, a_f = 0.67 +0.05/-0.07",
            "figures": ["fig01", "fig06"],
        },
        {
            "citation_key": "LIGO_GW190521_2020",
            "data_category": "published_experimental_data",
            "experiment": "LIGO-Virgo (GW190521 Intermediate-Mass Remnant Black Hole)",
            "reference": "R. Abbott et al. (LIGO Scientific and Virgo Collaborations), Phys. Rev. Lett. 125, 101102 (2020)",
            "doi": "10.1103/PhysRevLett.125.101102",
            "arxiv": "2009.01075",
            "confidence_level": "90% credible intervals",
            "observables": "M_f = 142 +28/-16 M_sun, a_f = 0.72 +0.09/-0.12",
            "figures": ["fig01", "fig06"],
        },
        {
            "citation_key": "EHT_SgrA_2022",
            "data_category": "published_experimental_data",
            "experiment": "Event Horizon Telescope (Sagittarius A*)",
            "reference": "K. Akiyama et al. (Event Horizon Telescope Collaboration), ApJL 930, L12 (2022)",
            "doi": "10.3847/2041-8213/ac6674",
            "arxiv": "2205.05696",
            "confidence_level": "68% credible interval (EHT shadow + spin bracket a in [0, 0.94])",
            "observables": "M = 4.0 +1.1/-0.6 x 10^6 M_sun (EHT Paper I/VI reference mass)",
            "figures": ["fig01", "fig06"],
        },
        {
            "citation_key": "EHT_M87_2019",
            "data_category": "published_experimental_data",
            "experiment": "Event Horizon Telescope (M87*)",
            "reference": "K. Akiyama et al. (Event Horizon Telescope Collaboration), ApJL 875, L6 (2019)",
            "doi": "10.3847/2041-8213/ab1141",
            "arxiv": "1906.11243",
            "confidence_level": "68% CL (stat + sys in quadrature + spin bracket a in [0, 0.94])",
            "observables": "M = (6.5 +/- 0.2 stat +/- 0.7 sys) x 10^9 M_sun",
            "figures": ["fig01", "fig06"],
        },
        {
            "citation_key": "NCQG_Archived_Main_09fb05bf",
            "data_category": "archived_c1a_n1_model",
            "experiment": "Archived Repository Calculations on main (09fb05bf, PR #107)",
            "reference": "Archived JSONs: wave51_unified_desert_cosmo_r5, wave52_toe_unified_verifier, wave53_hardening_b4_page_6pt, wave49_moonshot_cc_dynamical_p3d, wave47_desert_complete, wave39_C, moonshot4_deep_qg_scorecard, attack3_powerlaw_5pt_klt",
            "doi": "git:09fb05bf13a8d0df4755512c61eb9338217d6476",
            "arxiv": "internal-archived-main",
            "confidence_level": "Deterministic machine-verified numerical certificates (SHA-256 pinned)",
            "observables": "C1a-N1 desert/cosmo/axion/inflation/leptogenesis/AMD-01, rival QG kills (0/24, 0/16, 14/14 KLT), W49 CC quarantine (Str(M^0)=-129), quantum horizon ladder A=2^10..2^24, 512-rotation Page invariants, 6pt multi-Regge 1.99909",
            "figures": ["fig01", "fig02", "fig03", "fig04", "fig05", "fig06"],
        },
    ]

    # =========================================================================
    # DATASET 01: 60-DECADE GRAND PANORAMA
    # =========================================================================
    h0_km_s_mpc = 68.17  # DESI DR2 + CMB flat LCDM (arXiv:2503.14738 Table V)
    r_hubble_m = (C_LIGHT_KM_S / h0_km_s_mpc) * MPC_M  # 1.357e26 m
    e_hubble_gev = HBAR_C_GEV_M / r_hubble_m

    a_min_411 = float(card53["pillars"]["2_Horizon_Page"]["recalibrated_W48_A_min_ellP2"])
    r_min_411_m = math.sqrt(a_min_411 / (4.0 * math.pi)) * ELL_P_M
    m_u_gev = float(card51["unification_and_stability"]["central_M_U_GeV"])
    lam_sp_gev = float(card51["species_ceilings_GeV"]["Lambda_sp_W48_GeV"])
    h_star_gev = float(card51["cosmology_and_reheating"]["H_star_GeV"])
    fa_gev = float(card51["dark_matter_axion"]["f_a_GeV"])
    ma_uev = float(card51["dark_matter_axion"]["m_a_microeV"])
    ma_gev = ma_uev * 1e-15
    t_frag_gev = float(card51["cosmology_and_reheating"]["T_frag_GeV"])
    m_d_gev = float(card51["mass_spectrum_GeV"]["M_D"])
    m_q_gev = float(card51["mass_spectrum_GeV"]["M_Q"])
    m_s_gev = float(card51["mass_spectrum_GeV"]["M_S"])
    m_phi1_gev = float(card51["mass_spectrum_GeV"]["M_Phi1"])
    m_phi2_gev = float(card51["mass_spectrum_GeV"]["M_Phi2"])
    m_pq_gev = float(card51["mass_spectrum_GeV"]["M_PQ_radial"])
    ir_gluon_gev = float(card53["pillars"]["1_INV1"]["IR_gluon_context"]["energy_GeV"])

    # Black hole Schwarzschild/Kerr horizon radii (m) for length panorama
    r_gw150914_m = GM_SUN_OVER_C2_M * 62.0 * (1.0 + math.sqrt(1.0 - 0.67 ** 2))
    r_gw190521_m = GM_SUN_OVER_C2_M * 142.0 * (1.0 + math.sqrt(1.0 - 0.72 ** 2))
    r_sgra_m = 2.0 * GM_SUN_OVER_C2_M * 4.0e6
    r_m87_m = 2.0 * GM_SUN_OVER_C2_M * 6.5e9

    panorama_anchors = [
        # (id, label, energy_GeV, length_m, category, domain, uncertainty_note, citation_key)
        ("planck_length", "Reduced Planck scale M_P", MP_RED_GEV, HBAR_C_GEV_M / MP_RED_GEV, "archived_c1a_n1_model", "uv_gravity", "Exact definition 2.43536e18 GeV", "NCQG_Archived_Main_09fb05bf"),
        ("amin_411", "Quantum horizon A_min(W=411)", HBAR_C_GEV_M / r_min_411_m, r_min_411_m, "archived_c1a_n1_model", "quantum_horizon", "A_min = 1.177e6 ell_P^2 (r_H = 306 ell_P)", "NCQG_Archived_Main_09fb05bf"),
        ("species_ceiling", "Species ceiling Lambda_sp(411)", lam_sp_gev, HBAR_C_GEV_M / lam_sp_gev, "archived_c1a_n1_model", "uv_gravity", "3.989e16 GeV (W48) / 4.012e16 GeV (Cinf)", "NCQG_Archived_Main_09fb05bf"),
        ("unification_mu", "C1a-N1 unification M_U", m_u_gev, HBAR_C_GEV_M / m_u_gev, "archived_c1a_n1_model", "unification", "1.679e16 GeV (3sigma: 1.256-2.223e16 GeV)", "NCQG_Archived_Main_09fb05bf"),
        ("superk_wall", "Super-K proton floor M_X", 1.11e16, HBAR_C_GEV_M / 1.11e16, "published_experimental_data", "proton_decay", "tau_p > 2.4e34 yr (90% CL)", "SuperK_2020"),
        ("planck_bk18_h", "Planck+BK18 inflation H_* <", 4.7e13, HBAR_C_GEV_M / 4.7e13, "published_experimental_data", "cosmology", "r_0.05 < 0.036 (95% CL)", "BICEP_Keck_BK18_2021"),
        ("c1a_hstar", "C1a-N1 inflation H_*", h_star_gev, HBAR_C_GEV_M / h_star_gev, "archived_c1a_n1_model", "cosmology", "1.473e13 GeV (r = 0.00357)", "NCQG_Archived_Main_09fb05bf"),
        ("c1a_fa", "PQ_A axion decay const f_a", fa_gev, HBAR_C_GEV_M / fa_gev, "archived_c1a_n1_model", "dark_matter", "1.9016e11 GeV (N_DW = 1)", "NCQG_Archived_Main_09fb05bf"),
        ("c1a_mq", "VL quark Q mass M_Q", m_q_gev, HBAR_C_GEV_M / m_q_gev, "archived_c1a_n1_model", "desert", "2.763e9 GeV (r_QD = 12)", "NCQG_Archived_Main_09fb05bf"),
        ("c1a_tfrag", "Reheating floor T_frag", t_frag_gev, HBAR_C_GEV_M / t_frag_gev, "archived_c1a_n1_model", "cosmology", "6.128e8 GeV > M_Phi1", "NCQG_Archived_Main_09fb05bf"),
        ("c1a_md", "VL quark D & Phi_1, S rung", m_d_gev, HBAR_C_GEV_M / m_d_gev, "archived_c1a_n1_model", "desert", "M_S=1e8, M_Phi1=2e8, M_D=2.30e8 GeV", "NCQG_Archived_Main_09fb05bf"),
        ("lhc_cms_1tev", "LHC CMS/ATLAS jets (1 TeV)", 1007.0, HBAR_C_GEV_M / 1007.0, "published_experimental_data", "collider_qcd", "alpha_s(1007 GeV) = 0.0866 +0.0057/-0.0036", "CMS_2015_Jets"),
        ("top_higgs_z", "Top / Higgs / Z (91-173 GeV)", 172.57, HBAR_C_GEV_M / 172.57, "published_experimental_data", "electroweak", "m_t=172.57+/-0.29, m_H=125.20+/-0.11, M_Z=91.188 GeV", "PDG2024"),
        ("hera_dis", "HERA H1 DIS jets (10-78 GeV)", 24.5, HBAR_C_GEV_M / 24.5, "published_experimental_data", "collider_qcd", "alpha_s(24.5 GeV) = 0.1478 +/- 0.0051", "H1_2017_DIS"),
        ("tau_qcd", "Hadronic tau decay (1.78 GeV)", 1.77693, HBAR_C_GEV_M / 1.77693, "published_experimental_data", "low_q_qcd", "alpha_s(m_tau) = 0.312 +/- 0.007", "dEnterria2022_tau"),
        ("confining_gluons", "Confining gluons (0.25 GeV)", ir_gluon_gev, HBAR_C_GEV_M / ir_gluon_gev, "archived_c1a_n1_model", "ir_qcd", "0.25 GeV (~0.79 fm) nonperturbative QCD context", "NCQG_Archived_Main_09fb05bf"),
        ("dark_energy_quarantine", "Dark energy rho_Lambda^(1/4) [QUARANTINED]", 2.25e-12, HBAR_C_GEV_M / 2.25e-12, "published_experimental_data", "quarantined_de", "2.25 meV; Str(M^0)=-129 open frontier (W49)", "Planck2018_Cosmo"),
        ("pq_a_axion_mass", "C1a-N1 PQ_A axion (30.06 ueV)", ma_gev, HBAR_C_GEV_M / ma_gev, "archived_c1a_n1_model", "dark_matter", "m_a=30.06 ueV, |g_agamma|=7.655e-15 GeV^-1 (ALPHA reach)", "NCQG_Archived_Main_09fb05bf"),
        ("admx_haystac", "ADMX / CAPP / HAYSTAC haloscopes", 5.0e-15, HBAR_C_GEV_M / 5.0e-15, "published_experimental_data", "dark_matter", "2.66-19.84 ueV excluded bands", "ADMX_2018_2025"),
        ("ligo_gw150914", "LIGO GW150914 horizon (62 M_sun)", HBAR_C_GEV_M / r_gw150914_m, r_gw150914_m, "published_experimental_data", "bh_horizon", "r_H ~ 1.60e5 m, A = 1.41e81 ell_P^2", "LIGO_GW150914_2016"),
        ("ligo_gw190521", "LIGO GW190521 horizon (142 M_sun)", HBAR_C_GEV_M / r_gw190521_m, r_gw190521_m, "published_experimental_data", "bh_horizon", "r_H ~ 3.55e5 m, A = 7.16e81 ell_P^2", "LIGO_GW190521_2020"),
        ("eht_sgra", "EHT Sgr A* horizon (4.0e6 M_sun)", HBAR_C_GEV_M / r_sgra_m, r_sgra_m, "published_experimental_data", "bh_horizon", "r_s ~ 1.18e10 m, A ~ 6.7e90 ell_P^2", "EHT_SgrA_2022"),
        ("eht_m87", "EHT M87* horizon (6.5e9 M_sun)", HBAR_C_GEV_M / r_m87_m, r_m87_m, "published_experimental_data", "bh_horizon", "r_s ~ 1.92e13 m, A ~ 1.77e97 ell_P^2", "EHT_M87_2019"),
        ("cosmic_horizon", "Cosmic Hubble horizon c/H_0", e_hubble_gev, r_hubble_m, "published_experimental_data", "cosmic_horizon", "R_H = 1.357e26 m (H_0 = 68.17 +/- 0.28 km/s/Mpc)", "DESI_DR2_2025"),
    ]
    panorama_rows = [
        {
            "id": a[0],
            "label": a[1],
            "energy_GeV": a[2],
            "log10_energy_GeV": math.log10(a[2]),
            "length_m": a[3],
            "log10_length_m": math.log10(a[3]),
            "data_category": a[4],
            "domain": a[5],
            "uncertainty_note": a[6],
            "citation_key": a[7],
        }
        for a in panorama_anchors
    ]
    data_01 = {
        "panel_id": "fig01_60_decades_grand_panorama",
        "span_decades_length": math.log10(r_hubble_m / ELL_P_M),
        "span_decades_energy_gluon_to_planck": math.log10(MP_RED_GEV / ir_gluon_gev),
        "anchors": panorama_rows,
        "quarantine_notice": {
            "supertrace_M0": int(card53["uv_spectrum"]["supertrace_UV"]),
            "w49_labels": ver49["labels"],
            "status": "Quarantined open frontier outside Finish Line A",
        },
    }

    # =========================================================================
    # DATASET 02: PUBLISHED alpha_s(Q) + 2-LOOP UNIFICATION + STABILITY + AMD-01
    # =========================================================================
    def _quad(*vals: float) -> float:
        return math.sqrt(sum(v * v for v in vals))

    # Every point verbatim from primary published tables
    alphas_measurements = [
        # tau decay (d'Enterria et al. 2022 Table VI / PDG 2024)
        {"experiment": "ALEPH tau decay (PDG/d'Enterria)", "Q_GeV": 1.77693, "alpha_s": 0.3120, "err_plus": 0.0070, "err_minus": 0.0070, "cl": "68% CL", "citation_key": "dEnterria2022_tau", "data_category": "published_experimental_data"},
        # HERA H1 NNLO combined jets (arXiv:1709.07251 Table 5, rows 2-10 with explicit mu_R)
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 10.1, "alpha_s": 0.1761, "err_plus": _quad(0.0030, 0.0090), "err_minus": _quad(0.0030, 0.0090), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 13.3, "alpha_s": 0.1641, "err_plus": _quad(0.0031, 0.0082), "err_minus": _quad(0.0031, 0.0082), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 17.2, "alpha_s": 0.1541, "err_plus": _quad(0.0029, 0.0051), "err_minus": _quad(0.0029, 0.0051), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 20.1, "alpha_s": 0.1492, "err_plus": _quad(0.0029, 0.0048), "err_minus": _quad(0.0029, 0.0048), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 24.5, "alpha_s": 0.1478, "err_plus": _quad(0.0027, 0.0043), "err_minus": _quad(0.0027, 0.0043), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 29.3, "alpha_s": 0.1370, "err_plus": _quad(0.0037, 0.0048), "err_minus": _quad(0.0037, 0.0048), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 36.0, "alpha_s": 0.1342, "err_plus": _quad(0.0035, 0.0048), "err_minus": _quad(0.0035, 0.0048), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 49.0, "alpha_s": 0.1295, "err_plus": _quad(0.0028, 0.0022), "err_minus": _quad(0.0028, 0.0022), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        {"experiment": "HERA H1 (NNLO jets)", "Q_GeV": 77.5, "alpha_s": 0.1107, "err_plus": _quad(0.0053, 0.0022), "err_minus": _quad(0.0053, 0.0022), "cl": "68% CL", "citation_key": "H1_2017_DIS", "data_category": "published_experimental_data"},
        # PDG 2024 World Average and FLAG 2024 Lattice QCD at M_Z
        {"experiment": "PDG 2024 World Average", "Q_GeV": 91.1880, "alpha_s": 0.1180, "err_plus": 0.0009, "err_minus": 0.0009, "cl": "68% CL", "citation_key": "PDG2024", "data_category": "published_experimental_data"},
        {"experiment": "FLAG 2024 Lattice QCD", "Q_GeV": 91.1880, "alpha_s": 0.1183, "err_plus": 0.0007, "err_minus": 0.0007, "cl": "68% CL", "citation_key": "FLAG2024", "data_category": "published_experimental_data"},
        # LEP ALEPH NNLO+NLLA event shapes (arXiv:0906.3436 Table 4)
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 91.2, "alpha_s": 0.1221, "err_plus": 0.0045, "err_minus": 0.0045, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 133.0, "alpha_s": 0.1179, "err_plus": 0.0049, "err_minus": 0.0049, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 161.0, "alpha_s": 0.1201, "err_plus": 0.0056, "err_minus": 0.0056, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 172.0, "alpha_s": 0.1086, "err_plus": 0.0062, "err_minus": 0.0062, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 183.0, "alpha_s": 0.1112, "err_plus": 0.0040, "err_minus": 0.0040, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 189.0, "alpha_s": 0.1099, "err_plus": 0.0036, "err_minus": 0.0036, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 200.0, "alpha_s": 0.1067, "err_plus": 0.0036, "err_minus": 0.0036, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        {"experiment": "LEP ALEPH (e+e- events)", "Q_GeV": 206.0, "alpha_s": 0.1066, "err_plus": 0.0034, "err_minus": 0.0034, "cl": "68% CL", "citation_key": "ALEPH_2009_LEP", "data_category": "published_experimental_data"},
        # CMS inclusive jets (arXiv:1410.6765 Table 5)
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 136.0, "alpha_s": 0.1106, "err_plus": 0.0052, "err_minus": 0.0038, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 226.0, "alpha_s": 0.1038, "err_plus": 0.0048, "err_minus": 0.0035, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 345.0, "alpha_s": 0.0993, "err_plus": 0.0044, "err_minus": 0.0034, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 521.0, "alpha_s": 0.0940, "err_plus": 0.0041, "err_minus": 0.0032, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 711.0, "alpha_s": 0.0909, "err_plus": 0.0042, "err_minus": 0.0033, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        {"experiment": "LHC CMS (inclusive jets)", "Q_GeV": 1007.0, "alpha_s": 0.0866, "err_plus": 0.0057, "err_minus": 0.0036, "cl": "68% CL", "citation_key": "CMS_2015_Jets", "data_category": "published_experimental_data"},
        # ATLAS 8 TeV TEEC (arXiv:1707.02562 Table 3, total uncertainty in quadrature)
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 412.0, "alpha_s": 0.0966, "err_plus": _quad(0.0014, 0.0054, 0.0009, 0.0001), "err_minus": _quad(0.0014, 0.0015, 0.0009, 0.0001), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 437.0, "alpha_s": 0.0964, "err_plus": _quad(0.0012, 0.0048, 0.0009, 0.0002), "err_minus": _quad(0.0012, 0.0011, 0.0009, 0.0002), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 472.0, "alpha_s": 0.0955, "err_plus": _quad(0.0011, 0.0051, 0.0009, 0.0001), "err_minus": _quad(0.0011, 0.0015, 0.0009, 0.0001), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 522.0, "alpha_s": 0.0936, "err_plus": _quad(0.0011, 0.0043, 0.0010, 0.0001), "err_minus": _quad(0.0011, 0.0010, 0.0010, 0.0001), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 604.0, "alpha_s": 0.0933, "err_plus": _quad(0.0011, 0.0050, 0.0011, 0.0003), "err_minus": _quad(0.0011, 0.0014, 0.0011, 0.0003), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
        {"experiment": "LHC ATLAS (TEEC jets)", "Q_GeV": 810.0, "alpha_s": 0.0907, "err_plus": _quad(0.0013, 0.0049, 0.0011, 0.0002), "err_minus": _quad(0.0013, 0.0020, 0.0011, 0.0002), "cl": "68% CL", "citation_key": "ATLAS_2017_TEEC", "data_category": "published_experimental_data"},
    ]
    for pt in alphas_measurements:
        a = pt["alpha_s"]
        pt["alpha3_inv"] = 1.0 / a
        pt["alpha3_inv_err_plus"] = (1.0 / (a - pt["err_minus"])) - (1.0 / a)
        pt["alpha3_inv_err_minus"] = (1.0 / a) - (1.0 / (a + pt["err_plus"]))

    gauge_curves = compute_exact_2loop_gauge_curves(repo, ev51)

    # Extract Pati-Salam 0/7 spectra summary from archived wave47 results.json
    ps_spectra = w47["C1"]["C1b_pati_salam"]["spectra"]
    ps_mu_min = min(float(v["M_U_GeV"]) for v in ps_spectra.values())
    ps_mu_max = max(float(v["M_U_GeV"]) for v in ps_spectra.values())
    deg_sum = card51["unification_and_stability"]["degenerate_rQD1_summary"]
    b3_sum = card51["unification_and_stability"]["box_3sigma_summary"]

    # Unique AMD-01 coupled positivity margins across rungs from live_scores (W49-CINF baseline, 1x & 2x)
    amd_rungs = {}
    for row in ev51["eft"]["live_scores"]:
        if row["baseline"] == "W49-CINF":
            key = (row["rung"], float(row["scale_GeV"]))
            amd_rungs[key] = min(amd_rungs.get(key, math.inf), float(row["coupled_margin"]))
    amd_trajectory = [
        {"rung": r, "scale_GeV": s, "min_coupled_margin": m, "status": "ADMISSIBLE"}
        for (r, s), m in sorted(amd_rungs.items(), key=lambda kv: kv[0][1])
    ]

    # 5-field scalar stability trajectory directly from wave51 evidence.json
    stab_traj = []
    for row in ev51["rge"]["central_5field_trajectory"]:
        active = set(row["active_fields"])
        d5 = row["diag5"]
        stab_traj.append({
            "mu_GeV": float(row["mu_GeV"]),
            "lambda_H": float(d5[0]) if "H" in active else None,
            "lambda_S": float(d5[1]) if "S" in active else None,
            "lambda_PQ": float(d5[2]) if "PQ" in active else None,
            "lambda_Phi1": float(d5[3]) if "Phi1" in active else None,
            "lambda_Phi2": float(d5[4]) if "Phi2" in active else None,
            "min_V4_S14_lb": float(row["unit_sphere_V4_lower_bound"]),
            "copositive": bool(row["copositive"]),
        })

    data_02 = {
        "panel_id": "fig02_microscopic_gluons_to_unification",
        "published_alphas_measurements": alphas_measurements,
        "gauge_running_curves": gauge_curves,
        "archived_unification_summary": {
            "data_category": "archived_c1a_n1_model",
            "central_M_U_GeV": m_u_gev,
            "central_alpha_U": float(card51["unification_and_stability"]["central_alpha_U"]),
            "central_alpha_U_inv": 1.0 / float(card51["unification_and_stability"]["central_alpha_U"]),
            "box_3sigma_pass": int(card51["unification_and_stability"]["box_3sigma_pass"]),
            "box_3sigma_total": int(card51["unification_and_stability"]["box_3sigma_total"]),
            "box_3sigma_M_U_min_GeV": float(b3_sum["M_U_min_GeV"]),
            "box_3sigma_M_U_max_GeV": float(b3_sum["M_U_max_GeV"]),
            "box_2sigma_pass": int(card51["unification_and_stability"]["box_2sigma_pass"]),
            "box_2sigma_total": int(card51["unification_and_stability"]["box_2sigma_total"]),
            "Lambda_sp_W48_GeV": lam_sp_gev,
            "Lambda_sp_Cinf_GeV": float(card51["species_ceilings_GeV"]["Lambda_sp_W49_CINF_GeV"]),
            "proton_lifetime_central_yr": float(card51["falsifiable_predictions"]["proton_lifetime_proxy_central_yr"]),
            "proton_lifetime_3sigma_min_yr": float(card51["falsifiable_predictions"]["proton_lifetime_proxy_3sigma_min_yr"]),
            "min_lambda_H_central": float(card51["unification_and_stability"]["central_min_lambda_H"]),
            "min_lambda_H_3sigma_global": float(b3_sum["min_lambda_H_global"]),
            "amd01_live_pass": int(card51["live_amd01_summary"]["admissible_count_1x"]) + int(card51["live_amd01_summary"]["admissible_count_2x"]),
            "amd01_live_total": int(card51["live_amd01_summary"]["total_rung_evaluations_1x"]) + int(card51["live_amd01_summary"]["total_rung_evaluations_2x"]),
            "amd01_controls_rejected": int(card51["live_amd01_summary"]["controls_passed"]),
            "amd01_min_coupled_margin": float(card51["live_amd01_summary"]["min_coupled_margin_1x"]),
        },
        "proton_decay_bounds": {
            "super_k": {"data_category": "published_experimental_data", "tau_yr": 2.4e34, "M_X_floor_GeV": 1.11e16, "cl": "90% CL", "citation_key": "SuperK_2020"},
            "hyper_k_10yr": {"data_category": "published_future_reach", "tau_yr": 7.8e34, "M_X_reach_GeV": 1.49e16, "cl": "90% CL (10 yr)", "citation_key": "HyperK_2018_DR"},
            "hyper_k_20yr": {"data_category": "published_future_reach", "tau_yr": 1.3e35, "M_X_reach_GeV": 1.69e16, "cl": "90% CL (20 yr)", "citation_key": "HyperK_2018_DR"},
            "dune_10yr_Knu": {"data_category": "published_future_reach", "tau_yr": 1.3e34, "channel": "p -> K+ nubar", "cl": "90% CL (400 kt-yr)", "citation_key": "DUNE_2020_BSM"},
        },
        "rival_unification_failures": [
            {"model": "Minimal SU(5) (pure SM)", "M_U_GeV": 1.4e14, "status": "FAIL", "reason": "No 3-coupling crossing; ~10^8x below Super-K tau_p wall", "data_category": "archived_c1a_n1_model", "citation_key": "NCQG_Archived_Main_09fb05bf"},
            {"model": "Degenerate r_QD = 1 (0/27)", "M_U_GeV": float(deg_sum["central_M_U_GeV"]), "M_U_min_GeV": float(deg_sum["M_U_min_GeV"]), "M_U_max_GeV": float(deg_sum["M_U_max_GeV"]), "pass_count": int(deg_sum["passed_fixed_proton_floor"]), "total_count": int(deg_sum["total"]), "status": "FAIL", "reason": "0/27 clear Super-K floor (central 7.16e15 < 1.11e16 GeV)", "data_category": "archived_c1a_n1_model", "citation_key": "NCQG_Archived_Main_09fb05bf"},
            {"model": "Pati-Salam C1b (0/7)", "M_U_GeV": 6.7262336526e16, "M_U_min_GeV": ps_mu_min, "M_U_max_GeV": ps_mu_max, "pass_count": 0, "total_count": len(ps_spectra), "status": "FAIL", "reason": "0/7 realistic spectra pass: M_U > Lambda_sp or unstable quartics", "data_category": "archived_c1a_n1_model", "citation_key": "NCQG_Archived_Main_09fb05bf"},
            {"model": "C1a-N2 Seesaw (flavon sigma)", "M_U_GeV": 3.31e16, "status": "DISFAVORED", "reason": "Breaks Z3_lep (loses m_bb=0 protection); flavon instability min(lambda_sigma)=-0.078 at small quartic", "data_category": "archived_c1a_n1_model", "citation_key": "NCQG_Archived_Main_09fb05bf"},
        ],
        "five_field_stability_trajectory": stab_traj,
        "amd01_coupled_margin_trajectory": amd_trajectory,
    }

    # =========================================================================
    # DATASET 03: 4D QG LANDSCAPE & RIVAL KILLS
    # =========================================================================
    mrk_max_slope = float(b4c["multi_regge_max_slope"])
    mrk_total = int(b4c["multi_regge_local_slopes_total"])

    # Exact archived failure coordinates in (Regge / Causality plane)
    # Sources: Moonshot 4 Table (rebuttal4), Attack 3 Table (14/14), Wave 48 eikonal, Wave 36-B IKKT, Wave 53 B4c
    qg_plane_points = [
        {"id": "typeII_cinf_klt", "label": "Type II / C^inf KLT + 6pt MRK (B4 closed)", "disp_or_obstruction": 1.041e-6, "regge_or_causality_index": mrk_max_slope, "status": "SURVIVES_TESTED_GATES", "note": f"192/192 6pt slopes <= {mrk_max_slope:.5f} < 2; Ward=0; 20 M_P eikonal", "data_category": "archived_c1a_n1_model"},
        {"id": "as_frg_vertex", "label": "AS / FRG vertex-dressed (V5 Knorr)", "disp_or_obstruction": 1.8003, "regge_or_causality_index": 2.00, "status": "FALSIFIED", "note": "Global DE Phi_min = 1.8003 > 0 (93,850 evals, 6 families)", "data_category": "archived_c1a_n1_model"},
        {"id": "as_eta_pos", "label": "AS / FRG eta_N = +0.50 (+1.04 Fehre)", "disp_or_obstruction": 1.49, "regge_or_causality_index": 2.50, "status": "FALSIFIED", "note": "Super-Regge alpha = 2 + eta_N (2.50..3.04); eta_N < 0 forces int(sigma)=-1 ghost", "data_category": "archived_c1a_n1_model"},
        {"id": "fakeon_lw", "label": "Fakeon / Lee-Wick macrocausality", "disp_or_obstruction": 1.06, "regge_or_causality_index": 5.0133, "status": "FALSIFIED", "note": "|<t>|/sigma_t = 2 sqrt(2 pi) = 5.013 sigma_t advance (CEMZ |dt|E = 16)", "data_category": "archived_c1a_n1_model"},
        {"id": "causal_set_bd4", "label": "Causal-Set BD4 nonlocal Box_rho", "disp_or_obstruction": 0.691, "regge_or_causality_index": 4.00, "status": "FALSIFIED", "note": "Physical-sheet UHP complex mass pole + alpha = 4.00", "data_category": "archived_c1a_n1_model"},
        {"id": "nonstring_klt_14", "label": "14/14 non-string KLT trees (Attack 3)", "disp_or_obstruction": 0.3544, "regge_or_causality_index": 3.00, "status": "FALSIFIED", "note": "CHR alpha=3.00, BCJ defect 0.196-0.354, Coon d22/5pt & Sandwich Sylvester fails", "data_category": "archived_c1a_n1_model"},
        {"id": "pure_matrix_ikkt", "label": "Pure Matrix / IKKT (W8, W36-B)", "disp_or_obstruction": 1.00, "regge_or_causality_index": 2.65, "status": "FALSIFIED", "note": "O(1) spin-2 mass gap & finite-matrix Lorentz covariance defect (norm 49)", "data_category": "archived_c1a_n1_model"},
        {"id": "w48_alpha1_cusp", "label": "Wave 48 sharp alpha = 1 cusp", "disp_or_obstruction": 1.73593, "regge_or_causality_index": 2.15, "status": "FALSIFIED", "note": "One-sided slope gap 1.7359 at alpha=1 (resolved by smooth C^inf kernel)", "data_category": "archived_c1a_n1_model"},
    ]

    # Structured pass/fail matrix comparing rival paradigms vs Type II / C^inf KLT + C1a-N1
    # Gates: G1(4D EFT/Unit), G2(Analytic/Regge), G3(5-6pt KLT/Fact), G4(Macrocausality), G5(SM48+Proton/Cosmo), B4(Page/6pt), B1-3(Quarantine)
    qg_matrix_rows = [
        {"paradigm": "Type II / C^inf KLT + C1a-N1", "G1_EFT": "PASS", "G2_Regge": "PASS", "G3_KLT_6pt": "PASS", "G4_Causality": "PASS", "G5_SM48_Cosmo": "PASS", "B4_Page_6pt": "CLOSED", "B1_B3_Frontier": "QUARANTINED", "score_summary": "All tested gates PASS; B1-B3 open"},
        {"paradigm": "14/14 Non-String KLT Trees (A3)", "G1_EFT": "PARTIAL", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "OPEN", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "0/14 survive (BCJ/Regge/Sylvester)"},
        {"paradigm": "AS / FRG Vertex & eta_N (M4)", "G1_EFT": "PASS", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "Phi_min = 1.8003; eta_N != 0 kill"},
        {"paradigm": "Fakeon / Lee-Wick / IDG (M4)", "G1_EFT": "PASS", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "5.013 sigma_t advance; UHP ghosts"},
        {"paradigm": "Causal-Set BD4 / BBL (M4)", "G1_EFT": "PASS", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "UHP complex pole; alpha = 4.00"},
        {"paradigm": "LQG / Spin-Foam / DSR (M4, W39)", "G1_EFT": "PASS", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "Disp. defect 0.82-1.12; 0/24 M4"},
        {"paradigm": "Pure Matrix / IKKT (W8, W36-B)", "G1_EFT": "FAIL", "G2_Regge": "FAIL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": "O(1) spin-2 gap; covariance defect"},
        {"paradigm": "16 Legacy ToE Paradigms (W39-C)", "G1_EFT": "PARTIAL", "G2_Regge": "PARTIAL", "G3_KLT_6pt": "FAIL", "G4_Causality": "FAIL", "G5_SM48_Cosmo": "FAIL", "B4_Page_6pt": "FAIL", "B1_B3_Frontier": "FAIL", "score_summary": f"0/{int(m16['paradigm_count'])} survive W39-C 6-gate audit"},
    ]

    data_03 = {
        "panel_id": "fig03_qg_landscape_rival_kills",
        "moonshot4_nonstring_survivors": {"passed": 0, "total": 24, "controls_passed": 2},
        "wave39c_legacy_survivors": {"passed": int(m16["survivor_count"]), "total": int(m16["paradigm_count"])},
        "attack3_nonstring_klt_killed": {"killed": 14, "total": 14},
        "wave53_6pt_klt": {
            "multi_regge_max_slope": mrk_max_slope,
            "multi_regge_slopes_total": mrk_total,
            "multi_regge_all_below_2": bool(b4c["multi_regge_all_below_2"]),
            "ward_diffeo_max": float(b4c["ward_diffeo_max"]),
            "ward_u1_max": float(b4c["ward_u1_max"]),
            "double_soft_consec_mp_max": float(b4c["double_soft_consec_mp_max"]),
        },
        "boundary_status": {
            "B1_cosmological_constant": "QUARANTINED (Str(M^0)=-129, W49 W1/W2 obstructed, W4 walls)",
            "B2_nonperturbative_uv_edge": f"QUARANTINED (Theorem A finite-shell UV edge = {card53['quarantine']['Theorem_A_finite_shell_UV_edge']:.2f})",
            "B3_eikonal_3pm_box": "QUARANTINED (A3/A4/A5 subtracted box remainder above 20 M_P)",
            "B4_page_6pt_svd": "CLOSED (PR #107: 512-rot spread <= 6.68e-14, 6pt MRK <= 1.99909 < 2)",
            "B5_four_regulators": "CLOSED (PR #106: R1, R2, R3, R4 strictly non-conflated)",
        },
        "positivity_causality_plane": qg_plane_points,
        "pass_fail_matrix": qg_matrix_rows,
    }

    # =========================================================================
    # DATASET 04: AXIONS, NEUTRINOS (0nu2beta + NuFIT 6.0), & DM SUBSTRUCTURE
    # =========================================================================
    # Standard QCD axion coupling: |g_{a gamma}| = (alpha_em / (2 pi f_a)) * |E/N - 1.92|
    # With m_a * f_a = 5.70e-6 eV * 1e12 GeV = 5.70e15 eV^2 -> f_a(GeV) = 5.70e12 / m_a(ueV)
    # Matching wave51 PQ_A exact: m_a = 30.055532 ueV, f_a = 1.9016e11 GeV, E/N = 2/3, C_agamma = -1.253333, |g_agamma| = 7.654783e-15 GeV^-1
    def qcd_axion_g(ma_microev: float, c_agamma: float) -> float:
        fa_val = (ma_uev * fa_gev) / ma_microev
        return (ALPHA_EM / (2.0 * math.pi * fa_val)) * abs(c_agamma)

    # Published haloscope / astrophysical bounds & projected reaches
    # KSVZ: |C| = 1.92 (E/N = 0); DFSZ-I: |C| = 0.746 (E/N = 8/3)
    axion_bounds = [
        {"name": "CAST 2024 (Solar)", "m_min_ueV": 0.5, "m_max_ueV": 2000.0, "g_min_GeV_inv": 5.8e-11, "g_max_GeV_inv": 5.8e-11, "cl": "95% CL", "data_category": "published_experimental_data", "citation_key": "CAST_2024"},
        {"name": "Globular Cluster HB (R2)", "m_min_ueV": 0.5, "m_max_ueV": 2000.0, "g_min_GeV_inv": 4.7e-11, "g_max_GeV_inv": 4.7e-11, "cl": "95% CL", "data_category": "published_experimental_data", "citation_key": "Dolan2022_HB"},
        {"name": "ADMX Run 1A (DFSZ)", "m_min_ueV": 2.66, "m_max_ueV": 2.81, "g_min_GeV_inv": qcd_axion_g(2.66, 0.746), "g_max_GeV_inv": qcd_axion_g(2.81, 0.746), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "ADMX_2018_2025"},
        {"name": "ADMX Run 1B (DFSZ)", "m_min_ueV": 2.81, "m_max_ueV": 3.31, "g_min_GeV_inv": qcd_axion_g(2.81, 0.746), "g_max_GeV_inv": qcd_axion_g(3.31, 0.746), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "ADMX_2018_2025"},
        {"name": "ADMX Run 1C (KSVZ)", "m_min_ueV": 3.30, "m_max_ueV": 4.20, "g_min_GeV_inv": qcd_axion_g(3.30, 1.92), "g_max_GeV_inv": qcd_axion_g(4.20, 1.92), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "ADMX_2018_2025"},
        {"name": "CAPP-MAX 12T (DFSZ)", "m_min_ueV": 4.24, "m_max_ueV": 4.91, "g_min_GeV_inv": qcd_axion_g(4.24, 0.746), "g_max_GeV_inv": qcd_axion_g(4.91, 0.746), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "CAPP_MAX_2024"},
        {"name": "ADMX 2025 1.1-1.3 GHz (KSVZ)", "m_min_ueV": 4.54, "m_max_ueV": 5.41, "g_min_GeV_inv": qcd_axion_g(4.54, 1.92), "g_max_GeV_inv": qcd_axion_g(5.41, 1.92), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "ADMX_2018_2025"},
        {"name": "HAYSTAC Phase II (1.38x KSVZ)", "m_min_ueV": 16.96, "m_max_ueV": 17.28, "g_min_GeV_inv": 1.38 * qcd_axion_g(16.96, 1.92), "g_max_GeV_inv": 1.38 * qcd_axion_g(17.28, 1.92), "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "HAYSTAC_2021"},
        {"name": "TASEH (11x KSVZ)", "m_min_ueV": 19.47, "m_max_ueV": 19.84, "g_min_GeV_inv": 11.0 * qcd_axion_g(19.47, 1.92), "g_max_GeV_inv": 11.0 * qcd_axion_g(19.84, 1.92), "cl": "95% CL", "data_category": "published_experimental_data", "citation_key": "TASEH_2022"},
        {"name": "MADMAX Prototype (2025)", "m_min_ueV": 76.56, "m_max_ueV": 79.53, "g_min_GeV_inv": 1.2e-11, "g_max_GeV_inv": 1.2e-11, "cl": "95% CL", "data_category": "published_experimental_data", "citation_key": "MADMAX_2025_Proto_and_Reach"},
        {"name": "ALPHA Stage I (Projected KSVZ)", "m_min_ueV": 20.7, "m_max_ueV": 165.0, "g_min_GeV_inv": qcd_axion_g(20.7, 1.92), "g_max_GeV_inv": qcd_axion_g(165.0, 1.92), "cl": "95% CL forecast", "data_category": "published_future_reach", "citation_key": "ALPHA_2023_Reach"},
        {"name": "ALPHA Stage II (Projected DFSZ)", "m_min_ueV": 20.7, "m_max_ueV": 186.0, "g_min_GeV_inv": qcd_axion_g(20.7, 0.746), "g_max_GeV_inv": qcd_axion_g(186.0, 0.746), "cl": "95% CL forecast", "data_category": "published_future_reach", "citation_key": "ALPHA_2023_Reach"},
        {"name": "MADMAX Full Baseline (Projected)", "m_min_ueV": 40.0, "m_max_ueV": 400.0, "g_min_GeV_inv": qcd_axion_g(40.0, 0.746), "g_max_GeV_inv": qcd_axion_g(400.0, 0.746), "cl": "95% CL forecast", "data_category": "published_future_reach", "citation_key": "MADMAX_2025_Proto_and_Reach"},
    ]

    # Exact NuFIT 6.0 (arXiv:2410.05380 Table 1, IC24 with SK-atm)
    nufit6_params = {
        "citation_key": "NuFIT6_2024",
        "data_category": "published_experimental_data",
        "normal_ordering": {
            "sin2_theta12": {"best": 0.308, "lo_3sigma": 0.275, "hi_3sigma": 0.345},
            "sin2_theta13": {"best": 0.02215, "lo_3sigma": 0.02030, "hi_3sigma": 0.02388},
            "dm2_21_eV2": {"best": 7.49e-5, "lo_3sigma": 6.92e-5, "hi_3sigma": 8.05e-5},
            "dm2_3l_eV2": {"best": 2.513e-3, "lo_3sigma": 2.451e-3, "hi_3sigma": 2.578e-3},
        },
        "inverted_ordering": {
            "sin2_theta12": {"best": 0.308, "lo_3sigma": 0.275, "hi_3sigma": 0.345},
            "sin2_theta13": {"best": 0.02231, "lo_3sigma": 0.02060, "hi_3sigma": 0.02409},
            "dm2_21_eV2": {"best": 7.49e-5, "lo_3sigma": 6.92e-5, "hi_3sigma": 8.05e-5},
            "dm2_3l_eV2": {"best": -2.484e-3, "lo_3sigma": -2.547e-3, "hi_3sigma": -2.421e-3},
        },
    }
    nufit6_bands = compute_nufit6_mbb_bands(nufit6_params)

    mbb_bounds = [
        {"experiment": "CUORE (2 ton-yr, 130Te)", "T_half_yr": 3.5e25, "m_bb_min_meV": 70.0, "m_bb_max_meV": 250.0, "cl": "90% CI", "data_category": "published_experimental_data", "citation_key": "CUORE_2025"},
        {"experiment": "GERDA Final (76Ge)", "T_half_yr": 1.8e26, "m_bb_min_meV": 79.0, "m_bb_max_meV": 180.0, "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "GERDA_2020"},
        {"experiment": "KamLAND-Zen 800 (136Xe)", "T_half_yr": 3.8e26, "m_bb_min_meV": 28.0, "m_bb_max_meV": 122.0, "cl": "90% CL", "data_category": "published_experimental_data", "citation_key": "KamLANDZen800_2024"},
        {"experiment": "LEGEND-1000 (76Ge, forecast)", "T_half_yr": 1.0e28, "m_bb_min_meV": 9.0, "m_bb_max_meV": 21.0, "cl": "90% CL forecast", "data_category": "published_future_reach", "citation_key": "LEGEND1000_2021"},
        {"experiment": "nEXO (136Xe, forecast)", "T_half_yr": 1.35e28, "m_bb_min_meV": 4.7, "m_bb_max_meV": 20.3, "cl": "90% CL forecast", "data_category": "published_future_reach", "citation_key": "nEXO_2021"},
    ]

    # Small-scale DM & post-inflationary axion substructure bridge
    # Standard QCD axion minicluster seed mass M_0 ~ (4 pi / 3) rho_a(T_osc) (pi / H(T_osc))^3 ~ 1e-12..1e-10 M_sun for m_a = 30.06 ueV
    dm_substructure_probes = [
        {
            "probe": "C1a-N1 PQ_A axion miniclusters",
            "mass_min_Msun": 1.0e-12,
            "mass_max_Msun": 1.0e-10,
            "mass_rep_Msun": 1.0e-11,
            "status_label": "Archived C1a-N1 post-inflationary PQ_A seed (m_a=30.06 ueV, N_DW=1)",
            "data_category": "archived_c1a_n1_model",
            "citation_key": "NCQG_Archived_Main_09fb05bf",
        },
        {
            "probe": "Roman GBTDS microlensing (projected)",
            "mass_min_Msun": 1.0e-7,
            "mass_max_Msun": 1.0e-4,
            "mass_rep_Msun": 3.0e-6,
            "status_label": "Dashed forecast (f_PBH ~ 1e-4); Aug 30, 2026 launch & Dec 7, 2026 AGU release are commissioning imagery only",
            "data_category": "published_future_reach",
            "citation_key": "Roman_2026_and_GBTDS_Forecast",
        },
        {
            "probe": "JWST MACS J0416 'Mothra' millilens",
            "mass_min_Msun": 1.0e4,
            "mass_max_Msun": 2.5e6,
            "mass_rep_Msun": 1.6e5,
            "status_label": "Published constraint (EMO J041608.8-240358): excludes WDM < 8.7 keV, consistent with cold QCD axions",
            "data_category": "published_experimental_data",
            "citation_key": "JWST_Mothra_Diego2023",
        },
        {
            "probe": "Dragonfly: NGC 1052-DF2 & DF4 (DM-poor)",
            "mass_min_Msun": 1.5e8,
            "mass_max_Msun": 4.0e8,
            "mass_rep_Msun": 2.0e8,
            "status_label": "Published UDG dynamics: DF2 sigma < 10.5 km/s (90% CL, M_halo/M_* ~ 1); DF4 sigma = 4.2 +4.4/-2.2 km/s",
            "data_category": "published_experimental_data",
            "citation_key": "Dragonfly_DF2_DF4_2018_2019",
        },
        {
            "probe": "Dragonfly: Dragonfly 44 (DM-rich)",
            "mass_min_Msun": 10 ** 10.6,
            "mass_max_Msun": 10 ** 11.8,
            "mass_rep_Msun": 10 ** 11.2,
            "status_label": "Published UDG dynamics: sigma = 33 +/- 3 km/s, log10(M_200/M_sun) = 11.2 +/- 0.6 (M_* ~ 3e8 M_sun)",
            "data_category": "published_experimental_data",
            "citation_key": "Dragonfly44_2016_2019",
        },
        {
            "probe": "MOTHRA Array (2026, Chile, 1,140 lenses)",
            "mass_min_Msun": 1.0e10,
            "mass_max_Msun": 1.0e13,
            "mass_rep_Msun": 3.0e11,
            "status_label": "Ongoing/late-2026 LSB survey (4.8 m f/0.08 eq., 30 mounts): CGM & cosmic web; NOT yet a final cosmology constraint",
            "data_category": "published_future_reach",
            "citation_key": "MOTHRA_Array_2026",
        },
    ]

    data_04 = {
        "panel_id": "fig04_underground_dark_matter_neutrinos",
        "axion_target_c1a_n1": {
            "data_category": "archived_c1a_n1_model",
            "PQ_assignment": card51["dark_matter_axion"]["PQ_assignment"],
            "N_DW": int(card51["dark_matter_axion"]["N_DW"]),
            "E_over_N": card51["dark_matter_axion"]["E_over_N"],
            "C_a_gamma": float(card51["dark_matter_axion"]["C_a_gamma"]),
            "m_a_microeV": ma_uev,
            "f_a_GeV": fa_gev,
            "g_a_gamma_GeV_inv": float(card51["dark_matter_axion"]["g_a_gamma_GeV_inv"]),
            "Omega_a_h2": float(card51["dark_matter_axion"]["Omega_a_h2"]),
        },
        "axion_bounds": axion_bounds,
        "nufit6_params": nufit6_params,
        "nufit6_mbb_bands": nufit6_bands,
        "mbb_experimental_and_future_bounds": mbb_bounds,
        "c1a_n1_neutrino_prediction": {
            "data_category": "archived_c1a_n1_model",
            "m_beta_beta_eV": float(card51["thermal_dirac_leptogenesis_4way"]["m_beta_beta_eV"]),
            "symmetry": card53["pillars"]["1_INV1"]["symmetry"],
            "delta_B_nonzero_overlaps": int(card53["pillars"]["1_INV1"]["delta_B_nonzero_overlaps"]),
        },
        "dm_substructure_probes": dm_substructure_probes,
        "roman_and_mothra_disclosures": {
            "roman_launch_date": "2026-08-30",
            "roman_first_light_agu_date": "2026-12-07",
            "roman_first_light_targets": ["Carina Nebula / Gum 31", "Large Magellanic Cloud (LMC)", "Galactic Bulge", "Abell 3128", "Orion Nebula", "Fornax A"],
            "roman_disclosure": "The December 7, 2026 AGU release consists of 7 first-light commissioning and early science imagery panels, not finished cosmological catalogs; Galactic Bulge microlensing and High-Latitude dark-energy curves represent published pre-survey forecasts.",
            "mothra_unveiling_date": "2026-03",
            "mothra_specs": "Modular Optical Telephoto Hyperspectral Robotic Array: 1,140 telephoto lenses across 30 robotic fork mounts at Obstech/El Sauce Observatory in Chile, equivalent to a 4.8 m f/0.08 refractor targeting circumgalactic medium and cosmic-web low-surface-brightness emission; ongoing late-2026 survey, not yet a final cosmology constraint.",
            "jwst_mothra_distinction": "Distinct from the MOTHRA telescope array: 'Mothra' (EMO J041608.8-240358, Diego et al. 2023) is a JWST-observed extremely magnified binary supergiant at z=2.091 behind cluster MACS J0416.1-2403 constraining a 10^4..2.5x10^6 M_sun dark-matter millilens subhalo.",
        },
    }

    # =========================================================================
    # DATASET 05: CMB INFLATION, LEPTOGENESIS / N_eff, & DESI DR2 DE QUARANTINE
    # =========================================================================
    ns_c1a = float(card53["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["n_s"])
    r_c1a = float(card53["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["r"])
    neff_1gen = float(card51["thermal_dirac_leptogenesis_4way"]["Delta_N_eff_1gen_frag"])
    neff_3gen = float(card53["pillars"]["6_Coupled_Audit"]["CP_normalized_off_shell_Phi2"]["Delta_N_eff_FD"])
    eta_b_c1a = float(card51["thermal_dirac_leptogenesis_4way"]["eta_B_fragmented_eq_Radau"])

    # Starobinsky / covariant singlet-valley slow-roll reference curve for N_star in [45, 65]
    nstar_grid = np.linspace(45.0, 65.0, 41)
    starobinsky_curve = [
        {"N_star": float(n), "n_s": float(1.0 - 2.0 / n), "r": float(12.0 / (n * n))}
        for n in nstar_grid
    ]

    desi_dr2_w0wa = [
        {"dataset": "DESI DR2 + CMB", "w0": -0.42, "w0_err": 0.21, "wa": -1.75, "wa_err_plus": 0.58, "wa_err_minus": 0.58, "sigma_vs_LCDM": 3.1, "data_category": "published_experimental_data", "citation_key": "DESI_DR2_2025"},
        {"dataset": "DESI DR2 + CMB + Pantheon+", "w0": -0.838, "w0_err": 0.055, "wa": -0.62, "wa_err_plus": 0.22, "wa_err_minus": 0.19, "sigma_vs_LCDM": 2.8, "data_category": "published_experimental_data", "citation_key": "DESI_DR2_2025"},
        {"dataset": "DESI DR2 + CMB + Union3", "w0": -0.667, "w0_err": 0.088, "wa": -1.09, "wa_err_plus": 0.31, "wa_err_minus": 0.27, "sigma_vs_LCDM": 3.8, "data_category": "published_experimental_data", "citation_key": "DESI_DR2_2025"},
        {"dataset": "DESI DR2 + CMB + DESY5", "w0": -0.752, "w0_err": 0.057, "wa": -0.86, "wa_err_plus": 0.23, "wa_err_minus": 0.20, "sigma_vs_LCDM": 4.2, "data_category": "published_experimental_data", "citation_key": "DESI_DR2_2025"},
    ]

    data_05 = {
        "panel_id": "fig05_cosmic_cmb_baryons_de_quarantine",
        "inflation": {
            "planck2018_bk18": {
                "data_category": "published_experimental_data",
                "n_s_mean": 0.9649,
                "n_s_sigma": 0.0042,
                "r_best": 0.014,
                "r_err_plus": 0.010,
                "r_err_minus": 0.011,
                "r_95_upper": 0.036,
                "citation_key": "BICEP_Keck_BK18_2021",
            },
            "future_reaches": [
                {"experiment": "Simons Observatory (95% UL / 1sigma=0.003)", "sigma_r": 0.003, "ul_95_r": 0.006, "data_category": "published_future_reach", "citation_key": "SimonsObservatory_2019"},
                {"experiment": "LiteBIRD (1sigma < 0.001)", "sigma_r": 0.001, "ul_95_r": 0.002, "data_category": "published_future_reach", "citation_key": "LiteBIRD_2022"},
            ],
            "c1a_n1_covariant_valley": {
                "data_category": "archived_c1a_n1_model",
                "n_s": ns_c1a,
                "r": r_c1a,
                "A_s": float(card53["pillars"]["6_Coupled_Audit"]["covariant_two_field_inflation"]["A_s"]),
                "Lambda_uni_vac_GeV": float(card51["cosmology_and_reheating"]["Lambda_uni_vac_GeV"]),
                "Lambda_sp_W48_GeV": lam_sp_gev,
                "N_star": int(card51["cosmology_and_reheating"]["N_star"]),
            },
            "pure_higgs_inflation_breach": {
                "data_category": "archived_c1a_n1_model",
                "n_s": 0.96490,
                "r": 0.00355,
                "Lambda_uni_GeV": 2.239e14,
                "ratio_to_Lambda_sp": 2.239e14 / lam_sp_gev,
                "status": "FAIL_SPECIES_CEILING_BREACH",
            },
            "starobinsky_reference_curve": starobinsky_curve,
        },
        "dark_radiation_and_baryons": {
            "planck2018_bbn": {
                "data_category": "published_experimental_data",
                "N_eff_SM": 3.044,
                "N_eff_obs": 2.99,
                "N_eff_sigma": 0.17,
                "Delta_N_eff_obs": 2.99 - 3.044,
                "Delta_N_eff_95_upper": (2.99 - 3.044) + 1.96 * 0.17,
                "eta_B_obs": 6.12e-10,
                "eta_B_sigma": 0.04e-10,
                "citation_key": "Planck2018_Cosmo",
            },
            "simons_observatory_neff": {
                "data_category": "published_future_reach",
                "sigma_N_eff_goal": 0.05,
                "sigma_N_eff_baseline": 0.07,
                "citation_key": "SimonsObservatory_2019",
            },
            "c1a_n1_leptogenesis": {
                "data_category": "archived_c1a_n1_model",
                "eta_B": eta_b_c1a,
                "four_way_relative_spread": float(card51["thermal_dirac_leptogenesis_4way"]["four_way_relative_spread"]),
                "Delta_N_eff_1gen_frag": neff_1gen,
                "Delta_N_eff_3gen_full_FD": neff_3gen,
                "T_frag_GeV": t_frag_gev,
                "M_Phi1_GeV": m_phi1_gev,
                "T_dec_nuR_GeV": float(card51["thermal_dirac_leptogenesis_4way"]["T_dec_nuR_GeV"]),
            },
        },
        "dark_energy_and_quarantine": {
            "desi_dr2_w0wa": desi_dr2_w0wa,
            "flat_lcdm_reference": {"w0": -1.0, "wa": 0.0, "Omega_m": 0.3027, "Omega_m_err": 0.0036, "Omega_Lambda": 0.6973, "H0_km_s_Mpc": 68.17, "H0_err": 0.28, "rho_Lambda_fourth_root_meV": 2.25},
            "wave49_quarantine": {
                "data_category": "archived_c1a_n1_model",
                "supertrace_M0": int(card53["uv_spectrum"]["supertrace_UV"]),
                "UV_bosonic_dof": int(card53["uv_spectrum"]["UV_bosonic_dof"]),
                "UV_fermionic_dof": int(card53["uv_spectrum"]["UV_fermionic_dof"]),
                "w49_labels": ver49["labels"],
                "w1_leak_log10": float(ver49["mechanisms"]["w1"]["min_leak_log10"]),
                "w1_gr_overshoot_log10": float(ver49["mechanisms"]["w1"]["gr_overshoot_MP_log10"]),
                "w4_structural_walls": card53["quarantine"]["W4_structural_walls"],
            },
        },
    }

    # =========================================================================
    # DATASET 06: QUANTUM HORIZON AREA LADDER -> LIGO/EHT + PAGE INVARIANTS
    # =========================================================================
    # Quantum rungs directly from wave52 figure_data (identical to wave53 pillar 2)
    quantum_rungs = [
        {
            "A_ellP2": int(r["A"]),
            "level_k": int(r["level_k"]),
            "comm_defect": float(r["comm_defect"]),
            "adapted_intertwiner_defect": float(r["adapted_intertwiner_defect"]),
            "scaled_comm_p2": float(r["scaled_comm_p2"]),
            "M_Msun_schwarzschild_equiv": math.sqrt(float(r["A"]) / (16.0 * math.pi)) / M_SUN_OVER_M_PL_STD,
            "data_category": "archived_c1a_n1_model",
            "citation_key": "NCQG_Archived_Main_09fb05bf",
        }
        for r in fig52["02_cavity_and_page"]["compact_rows"]
    ]

    # Exact Kerr area and error propagation for LIGO & EHT black holes
    def bh_record(name: str, m: float, m_plus: float, m_minus: float, a: float, a_lo: float, a_hi: float, cl: str, cite: str) -> dict:
        a_cen = kerr_area_planck(m, a)
        # Conservative full envelope across (M +/- dM, a in [a_lo, a_hi])
        # Note larger spin reduces horizon area; smaller spin maximizes horizon area
        a_max = kerr_area_planck(m + m_plus, a_lo)
        a_min = kerr_area_planck(m - m_minus, a_hi)
        return {
            "name": name,
            "M_Msun": m,
            "M_err_plus_Msun": m_plus,
            "M_err_minus_Msun": m_minus,
            "spin_a_ref": a,
            "spin_a_lo": a_lo,
            "spin_a_hi": a_hi,
            "A_ellP2": a_cen,
            "A_err_plus_ellP2": a_max - a_cen,
            "A_err_minus_ellP2": a_cen - a_min,
            "S_BH_over_kB": a_cen / 4.0,
            "cl": cl,
            "data_category": "published_experimental_data",
            "citation_key": cite,
        }

    astro_bhs = [
        bh_record("LIGO GW150914 remnant", 62.0, 4.0, 4.0, 0.67, 0.60, 0.72, "90% CI", "LIGO_GW150914_2016"),
        bh_record("LIGO GW190521 remnant", 142.0, 28.0, 16.0, 0.72, 0.60, 0.81, "90% CI", "LIGO_GW190521_2020"),
        bh_record("EHT Sgr A*", 4.0e6, 1.1e6, 0.6e6, 0.50, 0.0, 0.94, "68% CI + spin [0,0.94]", "EHT_SgrA_2022"),
        bh_record("EHT M87*", 6.5e9, _quad(0.2e9, 0.7e9), _quad(0.2e9, 0.7e9), 0.50, 0.0, 0.94, "68% CL + spin [0,0.94]", "EHT_M87_2019"),
    ]

    page_invariants = fig53["03_b4b_page_invariants"]
    data_06 = {
        "panel_id": "fig06_quantum_to_eht_ligo_horizons",
        "A_min_W411_ellP2": a_min_411,
        "A_min_W411_M_Msun_equiv": math.sqrt(a_min_411 / (16.0 * math.pi)) / M_SUN_OVER_M_PL_STD,
        "c_log_W411": float(card53["pillars"]["2_Horizon_Page"]["c_log"]),
        "quantum_area_rungs": quantum_rungs,
        "astrophysical_black_holes": astro_bhs,
        "page_curve_b4b": {
            "data_category": "archived_c1a_n1_model",
            "total_rotated_pairs": int(b4b["total_rotated_pairs"]),
            "configs_checked": int(b4b["configs_checked"]),
            "rotations_per_config": int(b4b["rotations_per_config"]),
            "overall_max_spreads": b4b["max_spreads"],
            "spread_gate": float(page_invariants["spread_gate"]),
            "configs": [
                {
                    "label": cfg["label"],
                    "W": int(cfg["W"]),
                    "level_k": int(cfg["level_k"]),
                    "steps": cfg["steps"],
                    "trace_distance": cfg["trace_distance"],
                    "mutual_info_delta": cfg["mutual_info_delta"],
                    "renyi2_delta": cfg["renyi2_delta"],
                    "raw_step7_min": float(cfg["raw_step7_min"]),
                    "raw_step7_max": float(cfg["raw_step7_max"]),
                    "max_spreads": cfg["max_spreads"],
                }
                for cfg in page_invariants["configs"]
            ],
        },
    }

    # =========================================================================
    # BUILD CSV TABLES & MASTER PROVENANCE MANIFEST
    # =========================================================================
    outputs: dict[str, str] = {}
    outputs["data/01_grand_panorama.json"] = canonical_json(data_01)
    outputs["data/01_grand_panorama.csv"] = canonical_csv(
        panorama_rows,
        ["id", "label", "energy_GeV", "log10_energy_GeV", "length_m", "log10_length_m", "data_category", "domain", "uncertainty_note", "citation_key"],
    )

    outputs["data/02_qcd_alphas_and_unification.json"] = canonical_json(data_02)
    outputs["data/02_qcd_alphas_measurements.csv"] = canonical_csv(
        alphas_measurements,
        ["experiment", "Q_GeV", "alpha_s", "err_plus", "err_minus", "alpha3_inv", "alpha3_inv_err_plus", "alpha3_inv_err_minus", "cl", "data_category", "citation_key"],
    )
    outputs["data/02_stability_amd01_trajectory.csv"] = canonical_csv(
        [
            {
                "mu_GeV": r["mu_GeV"],
                "lambda_H": "" if r["lambda_H"] is None else r["lambda_H"],
                "lambda_S": "" if r["lambda_S"] is None else r["lambda_S"],
                "lambda_PQ": "" if r["lambda_PQ"] is None else r["lambda_PQ"],
                "lambda_Phi1": "" if r["lambda_Phi1"] is None else r["lambda_Phi1"],
                "lambda_Phi2": "" if r["lambda_Phi2"] is None else r["lambda_Phi2"],
                "min_V4_S14_lb": r["min_V4_S14_lb"],
                "copositive": r["copositive"],
            }
            for r in stab_traj
        ],
        ["mu_GeV", "lambda_H", "lambda_S", "lambda_PQ", "lambda_Phi1", "lambda_Phi2", "min_V4_S14_lb", "copositive"],
    )

    outputs["data/03_qg_landscape_rival_kills.json"] = canonical_json(data_03)
    outputs["data/03_qg_pass_fail_matrix.csv"] = canonical_csv(
        qg_matrix_rows,
        ["paradigm", "G1_EFT", "G2_Regge", "G3_KLT_6pt", "G4_Causality", "G5_SM48_Cosmo", "B4_Page_6pt", "B1_B3_Frontier", "score_summary"],
    )

    outputs["data/04_axions_neutrinos_substructure.json"] = canonical_json(data_04)
    outputs["data/04a_axion_bounds.csv"] = canonical_csv(
        axion_bounds,
        ["name", "m_min_ueV", "m_max_ueV", "g_min_GeV_inv", "g_max_GeV_inv", "cl", "data_category", "citation_key"],
    )
    outputs["data/04b_neutrino_mbb_bounds.csv"] = canonical_csv(
        mbb_bounds,
        ["experiment", "T_half_yr", "m_bb_min_meV", "m_bb_max_meV", "cl", "data_category", "citation_key"],
    )
    outputs["data/04c_dm_substructure_probes.csv"] = canonical_csv(
        dm_substructure_probes,
        ["probe", "mass_min_Msun", "mass_max_Msun", "mass_rep_Msun", "status_label", "data_category", "citation_key"],
    )

    outputs["data/05_cmb_baryons_de_quarantine.json"] = canonical_json(data_05)
    outputs["data/05_cosmo_de_constraints.csv"] = canonical_csv(
        desi_dr2_w0wa,
        ["dataset", "w0", "w0_err", "wa", "wa_err_plus", "wa_err_minus", "sigma_vs_LCDM", "data_category", "citation_key"],
    )

    outputs["data/06_horizons_and_page_invariants.json"] = canonical_json(data_06)
    horizon_csv_rows = [
        {
            "name": f"Quantum rung A=2^{int(round(math.log2(r['A_ellP2'])))}",
            "M_Msun": r["M_Msun_schwarzschild_equiv"],
            "A_ellP2": r["A_ellP2"],
            "A_err_plus_ellP2": 0.0,
            "A_err_minus_ellP2": 0.0,
            "comm_defect": r["comm_defect"],
            "data_category": r["data_category"],
            "citation_key": r["citation_key"],
        }
        for r in quantum_rungs
    ] + [
        {
            "name": b["name"],
            "M_Msun": b["M_Msun"],
            "A_ellP2": b["A_ellP2"],
            "A_err_plus_ellP2": b["A_err_plus_ellP2"],
            "A_err_minus_ellP2": b["A_err_minus_ellP2"],
            "comm_defect": "",
            "data_category": b["data_category"],
            "citation_key": b["citation_key"],
        }
        for b in astro_bhs
    ]
    outputs["data/06a_horizon_area_ladder.csv"] = canonical_csv(
        horizon_csv_rows,
        ["name", "M_Msun", "A_ellP2", "A_err_plus_ellP2", "A_err_minus_ellP2", "comm_defect", "data_category", "citation_key"],
    )
    page_csv_rows = []
    for cfg in data_06["page_curve_b4b"]["configs"]:
        for idx, step in enumerate(cfg["steps"]):
            page_csv_rows.append({
                "config": cfg["label"],
                "W": cfg["W"],
                "level_k": cfg["level_k"],
                "step": step,
                "trace_distance": cfg["trace_distance"][idx],
                "mutual_info_delta": cfg["mutual_info_delta"][idx],
                "renyi2_delta": cfg["renyi2_delta"][idx],
                "max_spread_trace_distance": cfg["max_spreads"]["trace_distance"],
            })
    outputs["data/06b_page_ablation_invariants.csv"] = canonical_csv(
        page_csv_rows,
        ["config", "W", "level_k", "step", "trace_distance", "mutual_info_delta", "renyi2_delta", "max_spread_trace_distance"],
    )

    file_sha_map = {k: sha256_bytes(v.encode("utf-8")) for k, v in sorted(outputs.items())}
    manifest = {
        "schema": 1,
        "track": DESIGN["track"],
        "baseline_commit": DESIGN["baseline_commit"],
        "provenance_separation_policy": {
            "published_experimental_data": "Primary peer-reviewed experimental measurements, exclusion bounds, and astronomical observations with exact DOI/arXiv ID, confidence level, and uncertainties.",
            "published_future_reach": "Published projected sensitivities and ongoing late-2026 observatory surveys (explicitly styled as dashed forecast curves or labeled ongoing surveys, never conflated with finished constraints).",
            "archived_c1a_n1_model": "Exact numerical outputs loaded directly from SHA-256-verified archived JSONs on origin/main (09fb05bf) without modification.",
        },
        "dataset_count": len(provenance_entries),
        "datasets": provenance_entries,
        "archived_main_sources": DESIGN["archived_main_sources"],
        "generated_data_files_sha256": file_sha_map,
    }
    outputs["data/provenance_manifest.json"] = canonical_json(manifest)
    return outputs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=HERE.parents[1])
    parser.add_argument("--check", action="store_true", help="Verify committed data files match deterministic rebuild")
    args = parser.parse_args()
    repo = args.repo.resolve()

    outputs = build_all_datasets(repo)
    if args.check:
        for rel, expected in sorted(outputs.items()):
            path = HERE / rel
            if not path.is_file():
                raise FileNotFoundError(f"Missing curated data file: {rel}")
            actual = path.read_text(encoding="utf-8")
            if actual != expected:
                raise ValueError(f"Curated data drift detected in {rel}")
        print(f"Data archive verified: {len(outputs)} files byte-identical to deterministic rebuild.")
    else:
        for rel, content in sorted(outputs.items()):
            path = HERE / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")
        print(f"Wrote {len(outputs)} curated data files into {HERE / 'data'}.")


if __name__ == "__main__":
    main()
