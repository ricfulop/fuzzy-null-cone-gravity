"""Read only the frozen PE group's dataset via authenticated HTTP byte ranges."""

import argparse
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen

import h5py
import numpy as np

URL = ("https://zenodo.org/api/records/20348006/files/"
       "IGWN-GWTC5p0-29ebe06b7_25-GW250114_082203-combined_PEDataRelease.hdf5/content")
SIZE = 1735932504
DATASET = "C00:IMRPhenomXPHM-SpinTaylor/posterior_samples"
FIELDS = ("final_mass_source", "final_mass", "final_spin")


class ByteRanges(io.RawIOBase):
    def __init__(self, root):
        self.root = root
        self.position = 0
        self.manifest = {}
        self.block = 2**21

    def seek(self, offset, whence=0):
        self.position = (0, self.position, SIZE)[whence] + offset
        return self.position

    def tell(self):
        return self.position

    def readinto(self, target):
        return self.read_into_memoryview(memoryview(target).cast("B"))

    def read_into_memoryview(self, target):
        length = min(len(target), SIZE - self.position)
        done = 0
        while done < length:
            start = self.position // self.block * self.block
            end = min(start + self.block, SIZE) - 1
            path = self.root / f"{start}-{end}.bin"
            url = f"{URL}?pe19e_start={start}"
            if not path.exists():
                request = Request(url, headers={"Range": f"bytes={start}-{end}"})
                with urlopen(request, timeout=45) as response:
                    expected = f"bytes {start}-{end}/{SIZE}"
                    if response.status != 206 or response.headers["Content-Range"] != expected:
                        raise OSError(f"Unexpected range response to {expected}")
                    data = response.read()
                    if len(data) != end - start + 1:
                        raise OSError("Truncated range")
                    path.write_bytes(data)
            data = path.read_bytes()
            key = path.name
            if key not in self.manifest:
                self.manifest[key] = {"url": url, "range": [start, end],
                                      "sha256": hashlib.sha256(data).hexdigest()}
            source = self.position - start
            count = min(length - done, len(data) - source)
            target[done:done+count] = data[source:source+count]
            done += count
            self.position += count
        return done


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inspect", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    cache = root / "downloads/gw250114/ranges"
    cache.mkdir(parents=True, exist_ok=True)
    with ByteRanges(cache) as ranges, h5py.File(ranges, "r") as file:
        dataset = file[DATASET]
        if args.inspect:
            print(dataset.shape, dataset.chunks, dataset.compression,
                  dataset.id.get_offset(), dataset.dtype.names)
            return
        table = dataset.fields(FIELDS)[:]
        columns = np.column_stack([table[field] for field in FIELDS]).astype("<f8")
        if not np.isfinite(columns).all():
            raise ValueError("Nonfinite posterior field")
        percentiles = np.quantile(columns, [0.05, 0.5, 0.95], axis=0)
        summary = {"url": URL, "dataset": DATASET, "count": len(table),
                   "quantiles": [0.05, 0.5, 0.95],
                   "fields": dict(zip(FIELDS, percentiles.T.tolist(), strict=True)),
                   "little_endian_f64_samples_sha256": hashlib.sha256(columns.tobytes()).hexdigest(),
                   "ranges": ranges.manifest}
        (root / "posterior_summary.json").write_text(
            json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    main()
