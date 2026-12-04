#!/bin/bash
# Download one GWOSC bulk file from an OSDF cache (resumable), logging every attempt.
# usage: dl_osdf.sh <outdir> <url> <logfile>
set -u
OUT="$1"; URL="$2"; LOG="$3"
mkdir -p "$OUT"
FN=$(basename "$URL")
for attempt in 1 2 3 4 5 6; do
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) attempt=$attempt start url=$URL" >> "$LOG"
  curl -sS -C - --retry 3 --retry-delay 10 --max-time 3600 -o "$OUT/$FN" -w "code=%{http_code} size=%{size_download} time=%{time_total}\n" "$URL" >> "$LOG" 2>&1
  rc=$?
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) attempt=$attempt curl_exit=$rc bytes=$(stat -f %z "$OUT/$FN" 2>/dev/null)" >> "$LOG"
  if [ $rc -eq 0 ]; then
    echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) DONE file=$OUT/$FN sha256=$(shasum -a 256 "$OUT/$FN" | cut -d' ' -f1)" >> "$LOG"
    exit 0
  fi
  sleep 15
done
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) FAILED url=$URL" >> "$LOG"
exit 1
