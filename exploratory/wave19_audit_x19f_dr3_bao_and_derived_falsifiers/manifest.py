"""Write input_manifest.json: every file in inputs/ with sha256 and provenance, plus downloads kept outside the
folder (recorded by URL and sha256 only)."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COBAYA = "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/"
IRSA_ZIP = ("https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/"
            "COM_CosmoParams_base-plikHM-TTTEEE-lowl-lowE_R3.00.zip")
X19F = "exploratory/wave19_track19f_dr3_bao_and_derived_falsifiers"
PROVENANCE = {
    "desi_dr2_bao_mean.txt": f"{COBAYA}desi_gaussian_bao_ALL_GCcomb_mean.txt (identical to 19F inputs/ at 32bc5ed)",
    "desi_dr2_bao_cov.txt": f"{COBAYA}desi_gaussian_bao_ALL_GCcomb_cov.txt (identical to 19F inputs/ at 32bc5ed)",
    "planck2018_plikHM_TTTEEE_lowl_lowE_lensing.covmat":
        f"{IRSA_ZIP} :: base/plikHM_TTTEEE_lowl_lowE_lensing/dist/base_plikHM_TTTEEE_lowl_lowE_lensing.covmat",
    "planck2018_lensing.paramnames":
        f"{IRSA_ZIP} :: base/plikHM_TTTEEE_lowl_lowE_lensing/base_plikHM_TTTEEE_lowl_lowE_lensing.paramnames",
    "planck2018_lensing_chain_extract.tsv":
        f"{IRSA_ZIP} :: chains _1.._4.txt, 14 columns, rebuilt byte-identically by tools/extract_planck_chain.py",
    "wave17f_cosmo_fit_results.json":
        "git show 7623682:exploratory/wave17_track17f_calibrated_echo_cosmo/cosmo_fit_results.json",
    "x19f_dr3_preregistration_32bc5ed.json": f"git show 32bc5ed:{X19F}/dr3_preregistration.json",
    "x19f_protocol_32bc5ed.json": f"git show 32bc5ed:{X19F}/protocol.json",
    "x19f_wave20_handoff_5673431.json": f"git show 5673431:{X19F}/wave20_handoff.json",
    "x19f_echo_preregistration_5673431.json": f"git show 5673431:{X19F}/echo_preregistration.json",
    "x19f_inventory_5673431.tsv": f"git show 5673431:{X19F}/inventory.tsv",
    "gwosc_eventapi_GWTC-5.0_GW250114_082203_v2.json":
        "https://gwosc.org/eventapi/json/GWTC-5.0/GW250114_082203/v2/ (metadata only; identical bytes from "
        "https://gwosc.org/eventapi/json/event/GW250114_082203/)",
    "gwosc_api_v2_events_GW250114_082203.json": "https://gwosc.org/api/v2/events/GW250114_082203 (metadata only)",
}
EXTERNAL_DOWNLOADS = [
    {"url": IRSA_ZIP, "sha256": "52cf6793f14e250ffc1436ce7f6fe6d92f6a066c433ec9efc66e4178f3d45a1f",
     "kept": "scratch only (65 MB); covmat, paramnames and chain extract copied to inputs/"},
    {"url": "https://arxiv.org/html/2503.14738v1", "sha256": "be1f0059300aac11ac2b458457b603d4fe1b19636c3dd1493a3290b60066e601",
     "kept": "scratch only; DESI DR2 BAO paper, Tables 3-4 read with tools/dr2_table_rows.py"},
    {"url": "https://arxiv.org/html/2503.14738v2", "sha256": "a611c34c2dbc8c5de18ece016bde34b8ae5981a395d515d7ebbd1b1edd0c96d3",
     "kept": "scratch only"},
    {"url": "https://arxiv.org/html/2503.14738v3", "sha256": "9d5bc4eabc91382fe92dedb276974f9efa1417c69c99c44d9c7665134acd975c",
     "kept": "scratch only; Table 4 row LRG3+ELG1 z_eff 0.934 D_M/r_d 21.576 +/- 0.152"},
    {"url": "https://arxiv.org/html/2503.14738v4", "sha256": "ef8602c851d0177d43960c882d8b473e759329c9cfc5d613243abcf964717c1c",
     "kept": "scratch only; 6 kB placeholder page, no tables"},
    {"url": "DESI index and arXiv Atom title listings", "sha256": "per response, in release_status_audit.json",
     "kept": "responses hashed and discarded; titles and ids only"},
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build():
    files = sorted(p for p in (ROOT / "inputs").iterdir() if p.is_file())
    missing = [p.name for p in files if p.name not in PROVENANCE]
    if missing:
        raise KeyError(f"no provenance for {missing}")
    return {"schema": "x19f_input_manifest_v1",
            "inputs": {p.name: {"sha256": sha(p), "bytes": p.stat().st_size, "source": PROVENANCE[p.name]}
                       for p in files},
            "external_downloads": EXTERNAL_DOWNLOADS,
            "dr3_or_later_bao_data_downloaded": False}


if __name__ == "__main__":
    (ROOT / "input_manifest.json").write_text(json.dumps(build(), indent=1, allow_nan=False) + "\n")
    print("manifest", len(build()["inputs"]), "inputs")
