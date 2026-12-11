"""Inventory public Roman commissioning objects using anonymous S3 listings."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import tempfile
from urllib.parse import urlencode
from urllib.request import HTTPRedirectHandler, build_opener
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE / "data/roman_s3_commissioning_snapshot.json"
TABLE_VALUES = HERE / "data/roman_s3_counts.tex"
ENDPOINT = "https://stpubdata.s3.amazonaws.com/"
PREFIX = "roman/public/"
PROGRAMS = {
    "1054": "CAR-910 Early GBTDS",
    "1062": "CAR-915 Early HLTDS",
    "1084": "CAR-917 PFAC Deep Field",
    "1086": "CAR-920 HLWAS Tiling",
}
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
FILTERS = re.compile(r"(?:^|_)(f\d{3}|prism|grism)(?=[_.]|$)", re.IGNORECASE)
MAX_RESPONSE = 2 * 1024 * 1024


def require(condition, message):
    if not condition:
        raise ValueError(message)


class NoRedirect(HTTPRedirectHandler):
    """Keep requests on the fixed S3 listing endpoint."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def list_pages(prefix, **options):
    params = {"list-type": 2, "prefix": prefix, "max-keys": 1000, **options}
    opener = build_opener(NoRedirect())
    tokens = set()
    while True:
        with opener.open(ENDPOINT + "?" + urlencode(params, safe="/"), timeout=30) as response:
            body = response.read(MAX_RESPONSE + 1)
        require(len(body) <= MAX_RESPONSE, "S3 listing exceeds the response cap")
        page = ElementTree.fromstring(body)
        require(page.tag == f"{{{NS['s3']}}}ListBucketResult", "Expected S3 listing XML")
        require(page.findtext("s3:Name", namespaces=NS) == "stpubdata", "Unexpected S3 bucket")
        require(page.findtext("s3:Prefix", namespaces=NS) == prefix, "Unexpected S3 prefix")
        entries = len(page.findall("s3:Contents", NS)) + len(page.findall("s3:CommonPrefixes", NS))
        require(entries == int(page.findtext("s3:KeyCount", namespaces=NS)), "S3 page count mismatch")
        more = page.findtext("s3:IsTruncated", namespaces=NS)
        require(more in {"false", "true"}, "Missing pagination status")
        yield page
        if more == "false":
            break
        token = page.findtext("s3:NextContinuationToken", namespaces=NS)
        require(token and token not in tokens, "Missing or repeated S3 continuation token")
        tokens.add(token)
        params["continuation-token"] = token


def object_kind(key):
    relative = key.removeprefix(PREFIX).split("/", 2)
    level = relative[1] if len(relative) == 3 and relative[1] in {"L2", "L3", "L4"} else "other"
    name = key.rsplit("/", 1)[-1]
    product = Path(name).suffix or "(none)"
    for suffix in ("_cal.asdf", "_cat.parquet", "_wcs.asdf", "_preview.png", "_thumb.png"):
        if name.endswith(suffix):
            product = suffix
            break
    return level, product


def key_filters(key):
    return sorted({match.upper() for match in FILTERS.findall(key.rsplit("/", 1)[-1])})


def inventory(program):
    prefix = PREFIX + program + "/"
    groups = {}
    pages = 0
    previous_key = ""
    for page in list_pages(prefix):
        pages += 1
        if pages % 25 == 0:
            print(f"{program}: {pages} listing pages read", flush=True)
        for entry in page.findall("s3:Contents", NS):
            key = entry.findtext("s3:Key", namespaces=NS)
            require(key.startswith(prefix) and key > previous_key, f"Unordered or foreign key: {key}")
            previous_key = key
            size = int(entry.findtext("s3:Size", namespaces=NS))
            modified = entry.findtext("s3:LastModified", namespaces=NS)
            group = groups.setdefault(object_kind(key), {
                "objects": 0, "listed_bytes": 0, "min_object_bytes": size,
                "max_object_bytes": size, "first_last_modified": modified,
                "last_last_modified": modified, "filter_counts": Counter(), "samples": [],
            })
            group["objects"] += 1
            group["listed_bytes"] += size
            group["min_object_bytes"] = min(group["min_object_bytes"], size)
            group["max_object_bytes"] = max(group["max_object_bytes"], size)
            group["first_last_modified"] = min(group["first_last_modified"], modified)
            group["last_last_modified"] = max(group["last_last_modified"], modified)
            group["filter_counts"].update(key_filters(key))
            if len(group["samples"]) < 2:
                group["samples"].append({"key": key, "bytes": size, "last_modified": modified})
    return {
        "id": program,
        "name": PROGRAMS[program],
        "listing_pages": pages,
        "objects": sum(group["objects"] for group in groups.values()),
        "listed_bytes": sum(group["listed_bytes"] for group in groups.values()),
        "groups": [{"level": level, "product": product, **group}
                   for (level, product), group in sorted(groups.items())],
    }


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def capture():
    start = utc_now()
    prefixes = set()
    for page in list_pages(PREFIX, delimiter="/"):
        prefixes.update(item.text for item in page.findall("s3:CommonPrefixes/s3:Prefix", NS))
    require(all(PREFIX + program + "/" in prefixes for program in PROGRAMS),
            "At least one commissioning prefix is missing")
    with ThreadPoolExecutor(max_workers=len(PROGRAMS)) as workers:
        programs = list(workers.map(inventory, PROGRAMS))
    return {
        "schema": 1,
        "listing_endpoint": ENDPOINT + "?list-type=2&prefix=" + PREFIX,
        "query_started_utc": start,
        "query_completed_utc": utc_now(),
        "access": "anonymous ListObjectsV2 over HTTPS",
        "object_body_bytes_read": 0,
        "programs": programs,
    }


def timestamp(raw):
    require(isinstance(raw, str) and raw.endswith("Z"), "Expected a UTC timestamp")
    return datetime.fromisoformat(raw)


def integer(value, minimum=0):
    return type(value) is int and value >= minimum


def validate(snapshot):
    require(type(snapshot["schema"]) is int and snapshot["schema"] == 1, "Unknown snapshot version")
    require(snapshot["listing_endpoint"] == ENDPOINT + "?list-type=2&prefix=" + PREFIX
            and snapshot["access"] == "anonymous ListObjectsV2 over HTTPS", "Unexpected access method")
    require(integer(snapshot["object_body_bytes_read"]) and snapshot["object_body_bytes_read"] == 0,
            "The inventory must use listing metadata only")
    start = timestamp(snapshot["query_started_utc"])
    end = timestamp(snapshot["query_completed_utc"])
    require(start <= end, "Reversed query interval")
    programs = snapshot["programs"]
    require([program["id"] for program in programs] == list(PROGRAMS), "Unexpected program IDs")
    requested_filters = {"F062", "F106", "F146", "F184"}
    all_filters = set()
    all_products = set()
    for program in programs:
        ident = program["id"]
        require(program["name"] == PROGRAMS[ident], f"Invalid name for {ident}")
        groups = program["groups"]
        counts = Counter()
        sizes = 0
        kinds = [(g["level"], g["product"]) for g in groups]
        require(kinds and kinds == sorted(set(kinds)), f"Repeated or unsorted groups in {ident}")
        for group, kind in zip(groups, kinds):
            n = group["objects"]
            low, high, size = (group[field] for field in
                               ("min_object_bytes", "max_object_bytes", "listed_bytes"))
            require(integer(n, 1) and all(integer(value) for value in (low, high, size))
                    and low <= high and low * n <= size <= high * n, f"Invalid sizes in {ident}")
            first = timestamp(group["first_last_modified"])
            last = timestamp(group["last_last_modified"])
            require(first <= last <= end, f"Invalid object timestamp in {ident}")
            counts[kind[0]] += n
            sizes += size
            filters = group["filter_counts"]
            require(all(key_filters("_" + name) == [name] and integer(count, 1) and count <= n
                        for name, count in filters.items()), f"Invalid filter counts in {ident}")
            all_filters.update(filters)
            all_products.add(kind)
            samples = group["samples"]
            keys = [sample["key"] for sample in samples]
            require(len(samples) == min(n, 2) and keys == sorted(set(keys)),
                    f"Invalid sample count or order in {ident}")
            sample_filters = Counter()
            for sample in samples:
                key = sample["key"]
                require(key.startswith(PREFIX + ident + "/") and object_kind(key) == kind,
                        f"Wrong sample key in {ident}")
                require(integer(sample["bytes"]) and low <= sample["bytes"] <= high,
                        f"Invalid sample bytes in {ident}")
                require(first <= timestamp(sample["last_modified"]) <= last,
                        f"Invalid sample timestamp in {ident}")
                sample_filters.update(key_filters(key))
            require(all(filters.get(name, 0) >= count for name, count in sample_filters.items()),
                    f"Missing sample filters in {ident}")
        require(integer(program["objects"], 1) and program["objects"] == counts.total()
                and integer(program["listed_bytes"]) and program["listed_bytes"] == sizes,
                f"Program totals mismatch in {ident}")
        require(integer(program["listing_pages"], 1) and program["listing_pages"] * 1000 >= counts.total(),
                f"Incomplete S3 pagination in {ident}")
    require(requested_filters <= all_filters, "Expected wide-field filters missing")
    require({("L2", "_cal.asdf"), ("L4", "_cat.parquet")} <= all_products
            and any(level == "L3" for level, _ in all_products), "Expected archival products missing")


def manuscript_values(snapshot):
    groups = [group for program in snapshot["programs"] for group in program["groups"]]
    counts = {
        "RomanPrograms": len(snapshot["programs"]),
        "RomanObjects": sum(group["objects"] for group in groups),
        "RomanCal": sum(g["objects"] for g in groups if (g["level"], g["product"]) == ("L2", "_cal.asdf")),
        "RomanMosaic": sum(g["objects"] for g in groups if g["level"] == "L3"),
        "RomanCatalog": sum(g["objects"] for g in groups if (g["level"], g["product"]) == ("L4", "_cat.parquet")),
    }
    return "".join(f"\\newcommand{{\\{name}}}{{{count:,}}}\n" for name, count in counts.items())


def replace_text(path, text):
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as file:
        temporary = Path(file.name)
        file.write(text)
    try:
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def check():
    snapshot = json.loads(SNAPSHOT.read_text(encoding="utf-8"))
    validate(snapshot)
    require(TABLE_VALUES.read_text(encoding="utf-8") == manuscript_values(snapshot),
            "Roman snapshot and manuscript counts differ")
    paper = (HERE / "paper5_ncqg.tex").read_text(encoding="utf-8")
    require(r"\input{data/roman_s3_counts.tex}" in paper, "Missing Roman snapshot input")
    for line in manuscript_values(snapshot).splitlines():
        macro = line.split("{", 1)[1].split("}", 1)[0]
        require(macro + "{}" in paper, f"Missing manuscript count {macro}")
    require(paper.count(r"\RomanPrograms{}") == 2, "Missing program count in the Roman table")
    return snapshot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--live", action="store_true", help="Refresh from anonymous listing metadata")
    mode.add_argument("--check", action="store_true", help="Check the frozen snapshot offline")
    if parser.parse_args().live:
        snapshot = capture()
        validate(snapshot)
        replace_text(SNAPSHOT, json.dumps(snapshot, indent=2, sort_keys=True) + "\n")
        replace_text(TABLE_VALUES, manuscript_values(snapshot))
    snapshot = check()
    for program in snapshot["programs"]:
        print(f"{program['id']}  {program['objects']:,} objects  {program['listed_bytes']:,} listed bytes")


if __name__ == "__main__":
    main()
