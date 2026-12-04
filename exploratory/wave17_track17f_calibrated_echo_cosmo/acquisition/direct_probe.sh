#!/bin/bash
# Route 3 of the brief: direct GWOSC bulk and event URLs (16-byte range probe, 30 s limit each).
# usage: direct_probe.sh <out.tsv>
set -u
OUT="$1"
printf "utc\turl\thttp_code\tbytes\tcurl_exit\tseconds\n" > "$OUT"
for u in \
  https://gwosc.org/archive/data/O3a_4KHZ_R1/1241513984/H-H1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5 \
  https://gwosc.org/archive/data/O3a_4KHZ_R1/1241513984/L-L1_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5 \
  https://gwosc.org/eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/H-H1_GWOSC_4KHZ_R1-1242313315-4096.hdf5 \
  https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5 \
  https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/L-L1_GWOSC_4KHZ_R1-1126257415-4096.hdf5 \
  https://www.gw-openscience.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126257415-4096.hdf5 \
  https://gwosc.org/archive/data/O1/1125122048/H-H1_LOSC_4_V1-1126256640-4096.hdf5 \
  https://gwosc.org/api/v2/event-versions/GW150914-v3 \
  ; do
  t0=$(date +%s)
  r=$(curl -sS -L -r 0-15 --max-time 30 -o /dev/null -w "%{http_code}\t%{size_download}" "$u" 2>/dev/null); rc=$?
  printf "%s\t%s\t%s\t%s\t%s\n" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$u" "$r" "$rc" "$(( $(date +%s) - t0 ))" >> "$OUT"
done
