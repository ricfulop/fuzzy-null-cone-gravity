#!/bin/bash
# Query the Wayback CDX index for exact URLs (GW190519_153544 long strain candidates).
set -u
OUT="$1"
: > "$OUT"
for det in H-H1 L-L1; do
  for host in https://gwosc.org https://www.gwosc.org https://www.gw-openscience.org https://gw-openscience.org http://www.gw-openscience.org; do
    for path in \
      "eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/${det}_GWOSC_4KHZ_R1-1242313315-4096.hdf5" \
      "eventapi/json/GWTC-2.1-confident/GW190519_153544/v1/${det}_GWOSC_4KHZ_R1-1242313315-4096.hdf5" \
      "eventapi/json/GWTC-2/GW190519_153544/v1/${det}_GWOSC_4KHZ_R1-1242313315-4096.hdf5" \
      "eventapi/json/GWTC-2/GW190519_153544/v2/${det}_GWOSC_4KHZ_R1-1242313315-4096.hdf5" \
      "eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/${det}_GWOSC_4KHZ_R1-1242313315-4096.gwf" \
      "eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/${det}_GWOSC_16KHZ_R1-1242313315-4096.hdf5" \
      "eventapi/json/GWTC-2.1-confident/GW190519_153544/v2/${det}_GWOSC_4KHZ_R1-1242313315-4096.txt.gz" \
      "archive/data/O3a_4KHZ_R1/1241513984/${det}_GWOSC_O3a_4KHZ_R1-1242312704-4096.hdf5" \
      "archive/data/O3a_4KHZ_R1/1241513984/${det}_GWOSC_O3a_4KHZ_R1-1242308608-4096.hdf5" \
      "archive/data/O3a_4KHZ_R1/1241513984/${det}_GWOSC_O3a_4KHZ_R1-1242316800-4096.hdf5" \
      ; do
      u="$host/$path"
      r=$(curl -sS --max-time 40 "http://web.archive.org/cdx/search/cdx?url=$u&fl=timestamp,original,statuscode,length,digest&limit=5" 2>&1)
      if [ -n "$r" ]; then echo "HIT $u :: $r" >> "$OUT"; else echo "miss $u" >> "$OUT"; fi
    done
  done
done
echo DONE >> "$OUT"
