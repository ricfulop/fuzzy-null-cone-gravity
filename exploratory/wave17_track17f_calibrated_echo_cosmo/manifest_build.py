"""Build data_manifest.json: every input's URL, retrieval route, local path (under the shared cache) and sha256.

Run after the acquisition scripts in acquisition/. Files absent from the cache are recorded with
status "missing" so the manifest also documents failed routes. Inputs are untrusted data: they are
hashed and read, never executed.
"""
import json
import sys

from common import HUB, HERE, ROOTS, dumps, sha256

G = "gwosc_long_strain_w17f"
INPUTS = {
    # --- long strain -------------------------------------------------------------------------------
    "strain_GW150914_H1_4096": {
        "relative_path": f"{G}/GW150914_H1/H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "gwosc_url": "https://www.gw-openscience.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "retrieved_from": "https://web.archive.org/web/20221227190330id_/https://www.gw-openscience.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "route": "Internet Archive capture (2022-12-27) of the GWOSC event-API 4,096 s file; payload SHA-1 equals the capture's CDX digest W62F2WSHOCMOMDMO4SW6YJ4O637K5DAI",
        "role": "primary echo data"},
    "strain_GW150914_L1_4096": {
        "relative_path": f"{G}/GW150914_L1/L-L1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "gwosc_url": "https://www.gw-openscience.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "retrieved_from": "https://web.archive.org/web/20221227193004id_/https://www.gw-openscience.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126257415-4096.hdf5",
        "route": "Internet Archive capture (2022-12-27) of the GWOSC event-API 4,096 s file; payload SHA-1 equals the capture's CDX digest SPMYFDLXW3PN2Z644FNVD4IBO5YQM434",
        "role": "primary echo data"},
    "strain_GW190519_H1_4096": {
        "relative_path": f"{G}/GW190519_H1_osdf/H-H1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5",
        "gwosc_url": "https://gwosc.org/archive/data/O3a_4KHZ_R1/1241513984/H-H1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5",
        "retrieved_from": "OSDF caches, namespace /gwdata/O3a/strain.4k/hdf.v1/H1/1241513984/ (see strain_acquisition.json)",
        "route": "GWOSC O3a bulk 4 kHz file served by OSDF caches (origin unreachable)",
        "role": "primary echo data"},
    "strain_GW190519_L1_4096": {
        "relative_path": f"{G}/GW190519_L1_osdf/L-L1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5",
        "gwosc_url": "https://gwosc.org/archive/data/O3a_4KHZ_R1/1241513984/L-L1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5",
        "retrieved_from": "OSDF caches, namespace /gwdata/O3a/strain.4k/hdf.v1/L1/1241513984/ (see strain_acquisition.json)",
        "route": "GWOSC O3a bulk 4 kHz file served by OSDF caches (origin unreachable)",
        "role": "primary echo data"},
    "mirror_GW190519_H1_16k": {
        "relative_path": f"{G}/GW190519_hf_parquet_extract/H1_1242312704_1242316800_16k.npy",
        "gwosc_url": "https://gwosc.org/archive/data/O3a_16KHZ_R1/1241513984/H-H1_GWOSC_O3a_16KHZ_R1-1242312704-4096.hdf5",
        "retrieved_from": "https://huggingface.co/datasets/astro-legacy-archive/gwosc-o3a-strain (H1-1242177536-1242488832-Strain.parquet, row groups 2112-2175, dataset sha c170a66f0768ea9aeaa97c65ba5a8e1d8bda8906)",
        "route": "third-party parquet re-encoding of the GWOSC 16 kHz bulk files; cross-check only",
        "role": "cross-check"},
    "mirror_GW190519_L1_16k": {
        "relative_path": f"{G}/GW190519_hf_parquet_extract/L1_1242312704_1242316800_16k.npy",
        "gwosc_url": "https://gwosc.org/archive/data/O3a_16KHZ_R1/1241513984/L-L1_GWOSC_O3a_16KHZ_R1-1242312704-4096.hdf5",
        "retrieved_from": "https://huggingface.co/datasets/astro-legacy-archive/gwosc-o3a-strain (L1-1242275840-1242316800-Strain.parquet, row groups 576-639)",
        "route": "third-party parquet re-encoding of the GWOSC 16 kHz bulk files; cross-check only",
        "role": "cross-check"},
    # --- 32 s GWOSC event files (Wave 16 hash-pinned, retrieved from gwosc.org on 2026-12-02) -------
    "gwosc32_GW150914_H1": {"relative_path": "ligo_gwosc/GW150914_H1_32s_4khz.hdf5",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
                            "role": "validation of the long files"},
    "gwosc32_GW150914_L1": {"relative_path": "ligo_gwosc/GW150914_L1_32s_4khz.hdf5",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126259447-32.hdf5",
                            "role": "validation of the long files"},
    "gwosc32_GW190519_H1": {"relative_path": "wave14_echo/GW190519_153544_H1.h5",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/H-H1_GWOSC_4KHZ_R1-1242315347-32.hdf5",
                            "role": "validation of the long files"},
    "gwosc32_GW190519_L1": {"relative_path": "wave14_echo/GW190519_153544_L1.h5",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/L-L1_GWOSC_4KHZ_R1-1242315347-32.hdf5",
                            "role": "validation of the long files"},
    "gwosc_meta_GW150914": {"relative_path": "ligo_gwosc/GW150914_meta.json",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3", "role": "event GPS"},
    "gwosc_meta_GW190519": {"relative_path": "wave14_echo/GW190519_153544.json",
                            "gwosc_url": "https://gwosc.org/eventapi/json/GWTC-2.1-confident/GW190519_153544/v2", "role": "event GPS"},
    # --- remnant posteriors -----------------------------------------------------------------------
    "pe_GW190519_gwtc2p1_mixed_cosmo": {
        "relative_path": "pe_samples_w17f/GW190519_gwtc2p1/IGWN-GWTC2p1-v2-GW190519_153544_PEDataRelease_mixed_cosmo.h5",
        "gwosc_url": "https://zenodo.org/api/records/6513631/files/IGWN-GWTC2p1-v2-GW190519_153544_PEDataRelease_mixed_cosmo.h5/content",
        "md5_published": "11bd2027d08efa5f5070327f54451053", "role": "joint remnant posterior"},
    "pe_GW150914_gwtc1": {"relative_path": "pe_samples_w17f/GW150914_gwtc1/GW150914_GWTC-1.hdf5",
                          "gwosc_url": "https://dcc.ligo.org/public/0157/P1800370/005/GW150914_GWTC-1.hdf5",
                          "role": "joint remnant posterior"},
    # --- cosmology (Wave 16 hash-pinned, CobayaSampler public data) ----------------------------------
    "desi_dr2_mean": {"relative_path": "bao/desi_dr2_bao_mean.txt",
                      "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
                      "role": "DESI DR2 BAO"},
    "desi_dr2_cov": {"relative_path": "bao/desi_dr2_bao_cov.txt",
                     "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
                     "role": "DESI DR2 BAO"},
    "desy5_hd": {"relative_path": "sn/DES-SN5YR_HD.csv",
                 "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DESY5/DES-SN5YR_HD.csv", "role": "SN"},
    "desy5_cov": {"relative_path": "sn/DES-SN5YR_covsys_000.txt",
                  "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/DESY5/covsys_000.txt", "role": "SN"},
    "pantheon_dat": {"relative_path": "sn/Pantheon+SH0ES.dat",
                     "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/PantheonPlus/Pantheon+SH0ES.dat", "role": "SN"},
    "pantheon_cov": {"relative_path": "sn/Pantheon+SH0ES_STAT+SYS.cov",
                     "gwosc_url": "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov", "role": "SN"},
}

W16 = "wave16-audit-x16f-downloads"
W17 = "wave17-track17f-downloads"
CODELOAD = "https://codeload.github.com"
# --- cosmology inputs: root "scratch" is the artifacts directory, "cache" the Track 17F cache --------
COSMO_INPUTS = {
    "plik_lite_cobaya": {"root": "scratch", "relative_path": f"{W16}/cobaya_pliklite/plik_lite_2018_AL.zip",
                         "url": "https://github.com/CobayaSampler/planck_native_data/releases/download/v1/plik_lite_2018_AL.zip",
                         "role": "Planck 2018 plik-lite TTTEEE (X16F hash-pinned copy)"},
    "plik_lite_prince": {"root": "scratch", "relative_path": f"{W16}/prince/planck-lite.zip",
                         "url": f"{CODELOAD}/heatherprince/planck-lite-py/zip/2c0d0f67e59ce781654cf62dd7fb10757b0e60be",
                         "role": "two low-l TT bins (X16F hash-pinned copy)"},
    "simall_lowE": {"root": "scratch", "relative_path": f"{W16}/native/planck_2018_lowE.zip",
                    "url": "https://github.com/CobayaSampler/planck_native_data/releases/download/v1/planck_2018_lowE.zip",
                    "role": "SimAll low-l EE (X16F hash-pinned copy)"},
    "pr4_lensing_src": {"root": "scratch", "relative_path": f"{W17}/pr4_lensing_src/e08f1dc256f0c442662a708eb22e2cb488408fee",
                        "url": f"{CODELOAD}/carronj/planck_PR4_lensing/zip/e08f1dc256f0c442662a708eb22e2cb488408fee",
                        "role": "Planck PR4 lensing reconstruction (PS1 dataset, CMBlikes format)"},
    "sn_data_union3": {"root": "scratch", "relative_path": f"{W17}/sn_union3/61d96434cafc2770928322c38e5a750e686368ae",
                       "url": f"{CODELOAD}/CobayaSampler/sn_data/zip/61d96434cafc2770928322c38e5a750e686368ae",
                       "role": "Union3 (UNITY1.5) binned SN distance moduli and covariance"},
    "act_dr6_lenslike_src": {"root": "scratch", "relative_path": f"{W17}/act_dr6_lenslike_src/5d54308ec60acbf545fd4e46a10091cc6f8a2237",
                             "url": f"{CODELOAD}/ACTCollaboration/act_dr6_lenslike/zip/5d54308ec60acbf545fd4e46a10091cc6f8a2237",
                             "role": "ACT DR6 lensing likelihood code (read as reference, not run)"},
    "act_dr6_lite_src": {"root": "scratch", "relative_path": f"{W17}/act_dr6_lite_src/627aeafb88ae5ad1aa66b406bea2d65cfa66a27d",
                         "url": f"{CODELOAD}/ACTCollaboration/DR6-ACT-lite/zip/627aeafb88ae5ad1aa66b406bea2d65cfa66a27d",
                         "role": "ACT DR6 CMB-only likelihood code (read as reference, not run)"},
    "cobaya_src": {"root": "scratch", "relative_path": f"{W17}/cobaya_src/b76b6fed2a6c8c5594c6f92d5058bef10079746a",
                   "url": f"{CODELOAD}/CobayaSampler/cobaya/zip/b76b6fed2a6c8c5594c6f92d5058bef10079746a",
                   "role": "Cobaya likelihood code and reference tests (read, not run)"},
    "camspec_npipe": {"root": "scratch", "relative_path": f"{W17}/camspec_npipe/CamSpec_NPIPE.zip",
                      "url": "https://github.com/CobayaSampler/planck_native_data/releases/download/v1/CamSpec_NPIPE.zip",
                      "role": "Planck PR4 CamSpec 12.6cl TTTEEE data"},
    "act_dr6_lensing_data": {"root": "scratch", "relative_path": f"{W17}/act_dr6_lensing_data/ACT_dr6_likelihood_v1.2.tgz",
                             "url": "https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz",
                             "role": "ACT DR6 lensing bandpowers, covariances and correction matrices"},
    "act_dr6_cmbonly_data": {"root": "scratch", "relative_path": f"{W17}/act_dr6_cmbonly_data/dr6_data_cmbonly.tar.gz",
                             "url": "https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/dr6_data_cmbonly.tar.gz",
                             "role": "ACT DR6 CMB-only (foreground-marginalised) SACC file"},
    "act_dr6_cmbonly_arrays": {"root": "scratch", "relative_path": f"{W17}/act_dr6_cmbonly_data/act_dr6_cmbonly_arrays.npz",
                               "derived_by": "acquisition/act_lite_to_npz.py (sacc 2.4) from dr6_data_cmbonly.fits",
                               "role": "ACT DR6 CMB-only arrays (data, windows, covariance)"},
    "act_dr6_lens_compact": {"root": "cache", "relative_path": "cosmo/act_dr6_lens_compact.npz",
                             "derived_by": "acquisition/act_lens_to_npz.py (log acquisition/logs/act_lens_compact.json)",
                             "role": "ACT DR6 lensing pre-multiplied correction matrices"},
    "camspec_npipe_data": {"root": "cache", "relative_path": "cosmo/camspec_npipe_data.npz",
                           "derived_by": "acquisition/camspec_to_npz.py (log acquisition/logs/camspec_npipe_cut.json)",
                           "role": "CamSpec PR4 TTTEEE cut data vector"},
    "camspec_npipe_chol": {"root": "cache", "relative_path": "cosmo/camspec_npipe_chol.npy",
                           "derived_by": "acquisition/camspec_to_npz.py (log acquisition/logs/camspec_npipe_cut.json)",
                           "role": "Cholesky factor of the cut CamSpec PR4 covariance"},
}

# Files committed in this folder that were copied from allowed earlier waves (provenance; never quarantined commits).
LOCAL_INPUTS = {
    "inputs/imr_waveforms_x16f.json": {
        "source": "git show 847b6f4:exploratory/wave16_audit_x16f_cosmo_echo/imr_waveforms.json",
        "commit": "847b6f4 (Wave 16 X16F audit; not a descendant of c3c4dca, a0a5f68 or 417c8be)",
        "content": "IMRPhenomXPHM h+, hx at mass scales 0.95, 1.0, 1.05 (lalsimulation 6.2.0), catalogue medians"},
    "kerr16e/echo.py": {"source": "exploratory/wave16_track16e_kerr_wall_response/echo.py", "source_sha256_without_provenance_line": "ff0f2b2f3c03b034eed3838e605afa279782fbbcf52c2df35f39699e47725003", "commit": "7ae8031"},
    "kerr16e/kerr_core.py": {"source": "exploratory/wave16_track16e_kerr_wall_response/kerr_core.py", "source_sha256_without_provenance_line": "cc7815e44e55558d80bd37036d48b344e907ac8c71ef6f2f230404cc90bdde51", "commit": "7ae8031"},
    "kerr16e/wall_model.py": {"source": "exploratory/wave16_track16e_kerr_wall_response/wall_model.py", "source_sha256_without_provenance_line": "3b02e3c8671ec45de3181ff251b2739bda93f118f974866ef235ccd1547ecb62", "commit": "7ae8031"},
    "kerr16e/echo_template.json": {"source": "exploratory/wave16_track16e_kerr_wall_response/echo_template.json", "source_sha256": "d0c157a7792198c396bb3cea40b6a88bf7b0060c05975bb5816a9f54a2c3bf4f",
                                   "commit": "7ae8031"},
    "kerr16e/data/bh_grid_a0p69.json": {"source": "exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p69.json", "source_sha256": "c3701e11fecb063577b269ff3c365b171d882b476abd0216857da6ab75f66ad8",
                                        "commit": "7ae8031"},
    "kerr16e/data/bh_grid_a0p79.json": {"source": "exploratory/wave16_track16e_kerr_wall_response/data/bh_grid_a0p79.json", "source_sha256": "545b426d3fa4d485356d1b39cb3de073d852e3e202b81273a71e6dff6cdf6d21",
                                        "commit": "7ae8031"},
}


def main():
    out = {"cache_root": str(HUB), "note": "Paths are relative to cache_root unless an entry names another root (scratch = the artifacts directory, cache = the Track 17F cache). No raw strain is committed.", "inputs": {}}
    for key, entry in {**INPUTS, **COSMO_INPUTS}.items():
        path = ROOTS[entry.get("root", "hub")] / entry["relative_path"]
        rec = dict(entry)
        if path.exists():
            rec["sha256"] = sha256(path)
            rec["bytes"] = path.stat().st_size
            rec["status"] = "present"
        else:
            rec["status"] = "missing"
        out["inputs"][key] = rec
    out["local_inputs"] = {
        name: {**meta, "sha256": sha256(HERE / name), "bytes": (HERE / name).stat().st_size}
        for name, meta in LOCAL_INPUTS.items()}
    routes = HERE / "strain_acquisition.json"
    if routes.exists():
        out["acquisition_routes"] = json.loads(routes.read_text())
    (HERE / "data_manifest.json").write_text(dumps(out) + "\n")
    for k, v in out["inputs"].items():
        print(k, v["status"], v.get("sha256", "")[:16])


if __name__ == "__main__":
    sys.exit(main())
