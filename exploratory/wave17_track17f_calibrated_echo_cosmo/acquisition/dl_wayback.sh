#!/bin/bash
# Download one archived GWOSC file from the Internet Archive (Wayback id_ raw payload).
# usage: dl_wayback.sh <outdir> <timestamp> <original_url> <logfile>
set -u
OUT="$1"; TS="$2"; URL="$3"; LOG="$4"
mkdir -p "$OUT"
FN=$(basename "$URL")
WB="https://web.archive.org/web/${TS}id_/${URL}"
for attempt in 1 2 3 4 5 6 7 8; do
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) attempt=$attempt start url=$WB" >> "$LOG"
  curl -sS -L -C - --retry 3 --retry-delay 10 --max-time 3600 -o "$OUT/$FN" -w "code=%{http_code} size=%{size_download} time=%{time_total}\n" "$WB" >> "$LOG" 2>&1
  rc=$?
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) attempt=$attempt curl_exit=$rc bytes=$(stat -f %z "$OUT/$FN" 2>/dev/null)" >> "$LOG"
  if [ $rc -eq 0 ]; then
    echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) DONE file=$OUT/$FN sha256=$(shasum -a 256 "$OUT/$FN" | cut -d' ' -f1) sha1=$(shasum -a 1 "$OUT/$FN" | cut -d' ' -f1)" >> "$LOG"
    exit 0
  fi
  sleep 20
done
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) FAILED url=$WB" >> "$LOG"
exit 1
