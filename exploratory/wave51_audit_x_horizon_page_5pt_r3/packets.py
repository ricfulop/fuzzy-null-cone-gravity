"""Replay the untouched source reducer in a child and exercise packet tampering."""
import base64
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import zlib

HERE = Path(__file__).resolve().parent

CHILD = """
import base64, importlib.util, json, pathlib, sys
root = pathlib.Path(sys.argv[1])
spec = importlib.util.spec_from_file_location('source_reducer', root/'verdict.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
packet = json.load(sys.stdin)
decode = base64.b64decode
result = module.evaluate(decode(packet['payload']), packet['ledger'], decode(packet['transport']),
                         (root/'inputs/toe_parameter_card.json').read_bytes(),
                         (root/'inputs/species.json').read_bytes())
print(json.dumps(result, allow_nan=False, sort_keys=True))
"""


def read_source(root):
    data = root/"results"
    return ((data/"spark_payload.json").read_bytes(), json.loads((data/"spark_ledger.json").read_bytes()),
            gzip.decompress((data/"spark_transport.txt.gz").read_bytes()))


def child(root, packet):
    payload, ledger, transport = packet
    encode = lambda raw: base64.b64encode(raw).decode()
    value = dict(payload=encode(payload), ledger=ledger, transport=encode(transport))
    cp = subprocess.run([sys.executable,"-I","-B","-c",CHILD,str(root)], input=json.dumps(value),
                        text=True, capture_output=True, check=True, timeout=45)
    return json.loads(cp.stdout)


def repack(packet, evidence, *, admission_change=None):
    old, ledger, transport = packet
    admission = json.loads(transport.splitlines()[0].split(b" ",1)[1])
    completion = json.loads(transport.splitlines()[-1].split(b" ",1)[1])
    if admission_change:
        admission.update(admission_change)
        completion.update(admission_change)
    payload = json.dumps(evidence,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    encoded = base64.b64encode(zlib.compress(payload,9))
    pieces = [encoded[i:i+19000] for i in range(0,len(encoded),19000)]
    completion.update(chunks=len(pieces),bytes=len(payload),sha256=sha256(payload).hexdigest())
    rows = [b"R3_ADMITTED "+json.dumps(admission,sort_keys=True).encode()]
    rows.extend(b"R3_DATA "+str(i).encode()+b" "+chunk for i,chunk in enumerate(pieces))
    rows.append(b"R3_LEDGER "+json.dumps(completion,sort_keys=True).encode())
    serialized = b"\n".join(rows)+b"\n"
    return payload, {**ledger,**completion,"transport_sha256":sha256(serialized).hexdigest()}, serialized


def attacks(root):
    packet = read_source(root)
    out = {}
    original = json.loads(packet[0])

    def edit(name, f):
        data = deepcopy(original)
        f(data)
        out[name] = child(root,repack(packet,data))

    def h1_valid(a):
        for r in a["h1"]["rotation"]:
            r["comm_defect"] /= 1000
            r["adapted_intertwiner_defect"] /= 1000

    def inflate(a):
        for r in a["h1"]["rotation"]:
            r["comm_defect"] *= 1e6

    def block(a):
        return a["h2"]["four"]["fixed"][0]["blocks"][2]

    def fake_block(a):
        target = block(a)
        target["exact"][0][1] = target["exact"][1][0] = "0"
        target["matrix"][0][1] = target["matrix"][1][0] = 0.
        a["h2"]["four"]["klt_det_n1_J3"] = [1,32]

    def fake_slope(a,value):
        row = a["h2"]["regge"]["rows"][0]
        row["local_slopes"][0] = value

    def bogus_gate(a):
        gate = a["h3"]["gate"]
        w = a["h3"]["wilson"]["values"]
        w["c_R2F2"] = "10000000"
        for row in gate["rungs"]:
            for unit in row["units"].values():
                unit["parameters"]["c_R2F2"] = "10000000"
                unit["failed_bounds"] = ["forged"]
                unit["min_margin"] = -1e6

    edit("h1_break_closed_form",lambda a:a["h1"]["rotation"][0].update(closed_form_defect=.01))
    edit("h1_scaled_fiction",h1_valid)
    edit("h1_finite_gate_failure",inflate)
    edit("klt_exact_only",lambda a:block(a)["exact"][0].__setitem__(0,"9/40"))
    edit("klt_self_consistent_false_block",fake_block)
    edit("klt_det_only",lambda a:a["h2"]["four"].update(klt_det_n1_J3=[1,73]))
    edit("regge_alpha_inconsistent",lambda a:a["h2"]["regge"]["rows"][0].update(alpha=1.29))
    edit("regge_interior_fiction",lambda a:fake_slope(a,-99.))
    edit("regge_overshoot",lambda a:fake_slope(a,2.0))
    edit("amd_claim_only",bogus_gate)
    edit("amd_fake_hash",lambda a:a["h3"]["gate"].update(bounds_sha256="0"*64))
    edit("amd_two_noncanonical_admitted_rungs_reject",lambda a:[
        u.update(status="REJECT_COUPLED_SDP") for r in a["h3"]["gate"]["rungs"][:3:2] for u in r["units"].values()])
    raw, ledger, buf = packet
    out["spark_payload_byte_changed"] = child(root,(raw+b" ",ledger,buf))
    out["spark_ledger_hash_changed"] = child(root,(raw,{**ledger,"sha256":"0"*64},buf))
    out["spark_transport_hash_changed"] = child(root,(raw,{**ledger,"transport_sha256":"0"*64},buf))
    out["spark_self_consistent_uuid_fiction"] = child(root,repack(packet,original,
        admission_change={"runId":"00000000-0000-4000-8000-000000000009","commit":"0"*40}))
    return out


def repairs(root, data):
    packet = read_source(root)
    original = json.loads(packet[0])
    out = {"F0":child(root,packet)}

    def h1(evidence, canonical=False, cross_solver=False):
        section = evidence["h1"]
        for row,new in zip(section["rotation"],data["rotation"]):
            for key in ("comm_defect","adapted_intertwiner_defect","cg_intertwiner_defect",
                        "leakage","k4_comm_defect","k4_cg_intertwiner_defect","k4_adapted_intertwiner_defect",
                        "closed_form_defect","k4_closed_form_defect"):
                row[key] = new[key]
        section["dense"] = data["cross" if cross_solver else "spark"]["rows"]
        for row, new in zip(section["page"],data["page"]):
            chosen = new["canonical" if canonical else "lapack"]
            for field in ("full","control","norm_error","hamiltonian_delta"):
                row[field] = chosen[field]

    def h2(evidence):
        section = evidence["h2"]
        for field in ("fixed","smeared","klt_det_n1_J3"):
            section["four"][field] = data["four"][field]
        if "five" in data:
            section["five"]["points"] = data["five"]["points"]
            section["five"]["checks"].update(data["five"]["checks"])
        if "regge" in data:
            lookup = {(r["sector"],r["form"],tuple(r["t"])):r for r in data["regge"]["rows"] if
                      r["width"]==2 and r["prescription"] in ("fixed","source_contour")}
            for row in section["regge"]["rows"]:
                measured = lookup[(row["sector"],row["form"],tuple(row["t"]))]
                row.update(local_slopes=measured["slopes"],alpha=measured["slopes"][-1])

    def h3(evidence):
        section = evidence["h3"]
        coeffs = data["eft"]
        section["wilson"]["values"] = {k:str(v)[:80] for k,v in coeffs["values"].items()}
        section["wilson"]["klt"].update(coeffs["coefficients"])
        section["gate"]["rungs"] = next(r["rungs"] for r in coeffs["gate"]["sweep"] if r["multiplier"]=="1")
        a = next(r for r in coeffs["a13"] if (r["calibration"],r["order"],r["threshold"])==("W411",128,1))
        e = section["a13"]["eikonal"]
        e["rows"] = a["rows"]
        e["boundary_alpha"] = a["boundary_alpha"]
        e["boundary_energy_over_mp"] = a["boundary_energy_over_mp"]
        section["a13"]["classification"] = a["classification"]

    for name, changes in (("F1",(h1,)),("F2",(h2,)),("F3",(h3,)),("F123",(h1,h2,h3)),
                          ("F1_canonical", (lambda e:h1(e,True),)),
                          ("F1_cross_driver", (lambda e:h1(e,cross_solver=True),))):
        patched = deepcopy(original)
        for change in changes:
            change(patched)
        out[name] = child(root,repack(packet,patched))
    return out


def spark(log, run, commit, archive_bytes):
    parts, meta = {}, None
    records = []
    for line in log.splitlines():
        if line.startswith(b"TRACK9_DATA "):
            _,index,part = line.split(b" ",2)
            idx = int(index)
            if idx in parts:
                raise ValueError("Duplicate chunk")
            parts[idx] = part
            records.append(line.decode())
        elif line.startswith(b"TRACK9_LEDGER "):
            if meta is not None:
                raise ValueError("Duplicate ledger")
            meta = json.loads(line.split(b" ",1)[1])
            records.append(line.decode())
    if meta is None or sorted(parts) != list(range(meta["chunks"])):
        raise ValueError("Incomplete Spark transport")
    decoder = zlib.decompressobj()
    raw = decoder.decompress(base64.b64decode(b"".join(parts[i] for i in sorted(parts)),validate=True),10**6)
    if not decoder.eof or decoder.unused_data or len(raw)!=meta["bytes"] or sha256(raw).hexdigest()!=meta["sha256"]:
        raise ValueError("Spark transport mismatched")
    if (meta["host"],meta["arch"]) != ("spark-0808","aarch64") or not 1 <= meta["workers"] <= 3:
        raise ValueError("Unexpected Spark host or worker count")
    if (set(meta["thread_limits"]) != {"OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"}
            or set(meta["thread_limits"].values()) != {2} or meta["mem_available_KiB"] < 4*1024**2
            or not 0 < 1024*meta["rss_peak_KiB"] <= 2_500_000_000
            or meta["spend_usd"] != 0 or not 0 < archive_bytes < 2_500_000):
        raise ValueError("Spark telemetry outside requested bounds")
    return {**meta,"run":run,"commit":commit,"archive_gzip_bytes":archive_bytes,
            "rows":json.loads(raw),"transport":records}


if __name__=="__main__":
    task = sys.argv[1]
    if task=="spark":
        output = spark(Path(sys.argv[2]).read_bytes(),sys.argv[3],sys.argv[4],int(sys.argv[5]))
    else:
        source = Path(sys.argv[2]).resolve()
        if task=="tamper":
            output = attacks(source)
        else:
            inputs = {name:json.loads((HERE/"results"/(file+".json")).read_bytes())
                      for name,file in (("rotation","rotation"),("page","page"),("four","four"),
                                        ("eft","eft"),("spark","spark_ledger"),("cross","spark_cross_solver"),("five","five"),("regge","regge"))
                      if (HERE/"results"/(file+".json")).exists()}
            output = repairs(source,inputs)
    print(json.dumps(output,indent=2,sort_keys=True,allow_nan=False))
