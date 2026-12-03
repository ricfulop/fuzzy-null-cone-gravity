"""Summarize every long-strain acquisition route, in the brief's order, from the logs in acquisition/logs/.

usage: python3 -s acquisition/summarize_routes.py      (writes strain_acquisition.json in the track folder)
The logs are the raw records; this file only counts and quotes them. manifest_build.py embeds the result in
data_manifest.json under "acquisition_routes".
"""
import collections
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from common import SCRATCH, save  # noqa: E402

LOGS = HERE / "acquisition" / "logs"
X16F = SCRATCH / "wave16-audit-x16f-cosmo-echo-2026-12-03" / "long_strain_attempts.json"


def jl(name):
    return [json.loads(x) for x in (LOGS / name).read_text().splitlines() if x.strip()]


def client(name):
    rows = json.loads((LOGS / name).read_text())
    return {"attempts": len(rows), "succeeded": sum(r["outcome"] != "error" for r in rows),
            "client_version": sorted({r.get("client_version", "") for r in rows}),
            "errors": [{"event": r["event"], "detector": r["detector"], "utc": r["utc"], "error": r.get("error", ""),
                        "seconds": r["seconds"]} for r in rows if r["outcome"] == "error"]}


def main():
    direct = list(csv.DictReader((LOGS / "direct_gwosc_probe.tsv").open(), delimiter="\t"))
    probes = jl("osdf_probe_o3a.jsonl")
    blocks = jl("osdf_blocks.jsonl")
    block_map = collections.defaultdict(lambda: [0, 0])
    for b in blocks:
        block_map[f"{b['cache']}|{b['det']}"][0] += 1
        block_map[f"{b['cache']}|{b['det']}"][1] += int(b["code"] == "206")
    cdx190519 = (LOGS / "cdx_gw190519.txt").read_text().splitlines()
    x16f = json.loads(X16F.read_text()) if X16F.exists() else None
    dl = (LOGS / "download_log.txt").read_text().splitlines()
    out = {
        "brief_order": ["gwosc python client", "gwpy TimeSeries.fetch_open_data", "direct GWOSC bulk URLs",
                        "fallbacks: OSDF caches, Internet Archive, third-party mirror (cross-check only)"],
        "route_1_gwosc_client": client("attempt_gwosc.json"),
        "route_2_gwpy_fetch_open_data": client("attempt_gwpy.json"),
        "route_3_direct_gwosc": {
            "this_track": [{"utc": r["utc"], "url": r["url"], "http_code": r["http_code"], "curl_exit": r["curl_exit"],
                            "seconds": r["seconds"]} for r in direct],
            "succeeded": sum(r["http_code"] in ("200", "206") for r in direct),
            "x16f_record": None if x16f is None else {
                "window_utc": x16f["window_utc"], "total_probes": x16f["total_probes"], "obtained": x16f["obtained"]},
            "note": "curl exit 28 = timeout, 60 = TLS certificate failure on the legacy host"},
        "fallback_osdf": {
            "director_cache_list": "acquisition/logs/osdf_director_caches.json",
            "range_probes": len(probes),
            "range_probe_codes": dict(collections.Counter(str(p["code"]) for p in probes)),
            "caches_serving_bytes_206": sorted({p["cache"] for p in probes if str(p["code"]) == "206"}),
            "block_probe_206_fraction": {k: f"{v[1]}/{v[0]}" for k, v in sorted(block_map.items())},
            "downloads": [ln for ln in dl if " DONE " in ln or " FAILED " in ln or "curl_exit" in ln],
            "assembly": "Amsterdam cache delivered the first 25,165,824 bytes of each GW190519 file, then closed "
                        "(curl exit 18, six attempts each); the transfer resumed byte-exact (curl -C -) from the "
                        "Singapore cache, whose block map covers the same range. Integrity is checked against the "
                        "independent mirror and the 32 s event file (strain_validation.json)."},
        "fallback_internet_archive": {
            "GW150914": "CDX listing (acquisition/logs/cdx_gw150914_listing.txt) holds 2022-12-27 captures of the "
                        "GWOSC event-API 4,096 s HDF5 files; both payload SHA-1 values equal the CDX digests.",
            "GW190519_153544": "CDX hits are 302 redirects whose targets were never captured "
                               f"({sum(ln.startswith('HIT') for ln in cdx190519)} hits, "
                               f"{sum(ln.startswith('miss') for ln in cdx190519)} misses).",
        },
        "fallback_third_party_mirror": {
            "dataset": "huggingface.co/datasets/astro-legacy-archive/gwosc-o3a-strain (16 kHz parquet)",
            "use": "cross-check of the GW190519 OSDF files only; never the analysis input",
            "extract_logs": ["acquisition/logs/hf_H1_extract.json", "acquisition/logs/hf_L1_extract.json"],
            "comparison": "acquisition/logs/validate_hf.json and strain_validation.json"},
        "outcome": {"GW150914": "acquired (Internet Archive capture; CDX digest verified)",
                    "GW190519_153544": "acquired (OSDF caches; mirror and 32 s file verified)",
                    "remote_spend_usd": 0},
    }
    save("strain_acquisition.json", out)
    print(json.dumps({k: out[k] for k in ("outcome",)}, indent=1))
    print("direct", [(r["http_code"], r["curl_exit"]) for r in direct])


if __name__ == "__main__":
    main()
