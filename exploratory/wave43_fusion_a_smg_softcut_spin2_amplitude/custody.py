"""Read immutable comparator inputs and enforce branch/file boundaries."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import types

BASE = "41c9103d4139b2107d9999b92626c6f3e0ee792d"
FREEZE = "db1167a01d42600869fc23779cc31da786bec1aa"
BRANCH = "research/wave43-fusion-a-smg-softcut-spin2-amplitude-2026-12-07"
LANE = "exploratory/wave43_fusion_a_smg_softcut_spin2_amplitude"
MIRROR = "wave43-fusion-a-smg-softcut-spin2-amplitude-2026-12-07"
QUARANTINE = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)
A5 = "exploratory/wave25_A5_common_cross_channel_cert"
A1 = "exploratory/wave25_A1c_wgc_matrix_cert"
A2 = "exploratory/wave25_A2d_hh_flatspace_b4_corridor"
A3 = "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor"
MPS = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair/mps.py"
W26 = "2d7ad976731483480fc7aa340900f0ed10494a7c"
AUDIT = "exploratory/wave42_audit_x26_1r_coupled_eft_sdp/results"
PINS = {
    f"{A5}/wave25_handoff.json": "d81a35c921b66aaace82743821dec9759cd60ca1b36a63db781f6b2184848623",
    f"{A5}/results/c3_results.json": "2c3f875112d208220f1e763fd3c1e0110de9a286fbcbf6b2a173c14491eadbc3",
    f"{A5}/results/c4_results.json": "6c847050f31a48aa1cf0b18830fbc4522530735068a76f4e8b106876b7e58cf0",
    f"{A1}/wave25_handoff.json": "1dbeaafe758468649cf0e6e56ede25d84ed719f48401b9708faa235bc2898fe0",
    f"{A1}/results/e3_sm_rn_wgc_and_ir.json": "c3d650645476f237224e946037b8fd62ca25d81ea76e8fd5c003f7fa9811b4c8",
    f"{A1}/inputs/beta_g2_handoff.json": "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc",
    f"{A1}/inputs/w_sector_v1.json": "b34bd3e93279a0ce9e27ddfb5cc8757a2f2a61715e1268868cc971bae552fa4f",
    f"{A2}/wave25_handoff.json": "dcc37b5b4dedc537646a62c2f1b878b6b08362d8c3df74d77749525856dff2e8",
    f"{A3}/a3g_handoff.json": "eeb8c9ba8d9a85f1f2a26f9d511159064b34d0b546a5537c8a731c74f6789088",
    f"{AUDIT}/verdict.json": "c2e1e4d7057379f52bf92e8c57fad738860b374c678ced723c55811f499015ed",
    f"{AUDIT}/sum_rules.json": "fd49638ddbbec0301a4b00a5126a00ae9a0c546e09c70d62219c14fc58d319f1",
    f"{AUDIT}/corridor.json": "7e3eeac1046e28a2b4e3341e321fb05219cd53cb0545f9271f6a8c06c0eae484",
    MPS: "f4eda30512c8100013ef4bdbca3a91c41c3ba702944361a2e541e096db89b5c2",
}


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def check_chain(repo, here):
    here = Path(here)
    assert git(repo, "rev-parse", f"{FREEZE}^").decode().strip() == BASE
    assert set(git(repo, "diff", "--name-only", BASE, FREEZE).decode().splitlines()) == {
        f"{LANE}/design_gate.json", f"{LANE}/verdict.py"}
    for name in ("design_gate.json", "verdict.py"):
        assert (here/name).read_bytes() == git(repo, "show", f"{FREEZE}:{LANE}/{name}")
    for bad in QUARANTINE:
        assert git(repo, "cat-file", "-t", bad).strip() == b"commit"
        result = subprocess.run(["git", "-C", str(repo), "merge-base", "--is-ancestor", bad, "HEAD"])
        assert result.returncode == 1
    names = git(repo, "diff", "--name-only", BASE, "HEAD").decode().splitlines()
    assert all(name.startswith(f"{LANE}/") for name in names)


def read_pins(repo):
    sources = {}
    for name, digest in PINS.items():
        raw = git(repo, "show", f"{BASE}:{name}")
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Pin mismatch: {name}")
        sources[name] = raw if name == MPS else json.loads(raw)
    assert git(repo, "show", f"{W26}:{MPS}") == sources[MPS]
    module = types.ModuleType("pinned_w26_1r_mps")
    exec(compile(sources[MPS], MPS, "exec"), module.__dict__)
    return sources, module


def compare(sources):
    a5 = sources[f"{A5}/results/c3_results.json"]
    a1 = sources[f"{A1}/results/e3_sm_rn_wgc_and_ir.json"]
    a2 = sources[f"{A2}/wave25_handoff.json"]["a5_c3_pending_channel_certificate"]
    a3 = sources[f"{A3}/a3g_handoff.json"]["a5_c3_pending_channel_certificate"]
    scale = Fraction(a5["common_M_primary_GeV"])
    corridors = {}
    for scheme in ("1e-6", "1e-10", "H0_over_me"):
        row = a5["per_mir_scheme"][scheme]
        floor = a1["ir_impact_parameter_ceilings"][scheme]["b_tilde_max_lb"]
        floor = Fraction(int(floor["man"])) * Fraction(2)**floor["exp"]
        hh = a2["per_mir_scheme"][scheme]["hh_joint_b_raw_Mb_max_int"]
        hpsi = a3["per_mir_scheme"][scheme]["b_raw_Mb_max_binding"]
        raw = Fraction(row["common_bmax_Mb_linear_dimless"])
        tilde = Fraction(row["common_bmax_tilde_dimless"])
        assert Fraction(row["common_bmax_physical_GeV_inv"]) == raw/scale
        assert hh == Fraction(row["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"])
        assert hpsi == Fraction(row["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])
        assert min(hh, hpsi) > raw and floor > tilde
        corridors[scheme] = {
            "a5_tilde": str(tilde), "a5_raw": str(raw), "a2d_raw": hh,
            "a3g_raw": hpsi, "a1c_tilde_floor": str(floor),
            "a1c_tilde_floor_approx": format(float(floor), ".10g"),
        }
    common = sources[f"{A5}/wave25_handoff.json"]
    a1_handoff = sources[f"{A1}/wave25_handoff.json"]
    audit = sources[f"{AUDIT}/verdict.json"]
    assert audit["criteria"]["c2_corridor"] and not audit["criteria"]["m1_uv_gate"]
    c4 = sources[f"{A5}/results/c4_results.json"]
    return {
        "a5_status": common["link1_global_verdict"], "a5_full_pass": common["link1_full_pass_granted"],
        "a5_c4_mutations": [c4["mutations_passed"], c4["mutations_total"]],
        "a5_c1": a5["common_c1"], "mass_unit_GeV": str(scale),
        "a1c_c1": a1_handoff["e2_summary"]["benchmarks"]["pure_g2_sharp"]["c1_eff_exact_rational"],
        "a1c_mixed_c1": a1_handoff["e3_summary"]["rn_wgc_c1_g2_f2_4beta"],
        "w26_1r_audit_verdict": audit["verdict"], "corridors": corridors,
        "physical_amplitude_residuals": dict.fromkeys(("A5", "A1c", "A2d", "A3g")),
    }
