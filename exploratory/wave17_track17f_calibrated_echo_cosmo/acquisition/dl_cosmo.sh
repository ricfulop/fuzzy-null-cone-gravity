#!/bin/bash
# Download public cosmology likelihood data (each into its own new directory), logging URL, size and sha256.
# usage: dl_cosmo.sh <downloads root> <log>
set -u
R="$1"; LOG="$2"
get() {  # name url
  local name="$1" url="$2"
  mkdir -p "$R/$name"
  local fn="$R/$name/$(basename "${url%%\?*}")"
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) start name=$name url=$url" >> "$LOG"
  curl -sS -L --retry 3 --retry-delay 10 --max-time 7200 -o "$fn" -w "code=%{http_code} size=%{size_download}\n" "$url" >> "$LOG" 2>&1
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) exit=$? file=$fn sha256=$(shasum -a 256 "$fn" | cut -d' ' -f1)" >> "$LOG"
}
get pr4_lensing_src https://codeload.github.com/carronj/planck_PR4_lensing/zip/e08f1dc256f0c442662a708eb22e2cb488408fee
get sn_union3 https://codeload.github.com/CobayaSampler/sn_data/zip/61d96434cafc2770928322c38e5a750e686368ae
get act_dr6_lenslike_src https://codeload.github.com/ACTCollaboration/act_dr6_lenslike/zip/5d54308ec60acbf545fd4e46a10091cc6f8a2237
get act_dr6_lite_src https://codeload.github.com/ACTCollaboration/DR6-ACT-lite/zip/627aeafb88ae5ad1aa66b406bea2d65cfa66a27d
get cobaya_src https://codeload.github.com/CobayaSampler/cobaya/zip/b76b6fed2a6c8c5594c6f92d5058bef10079746a
get camspec_npipe https://github.com/CobayaSampler/planck_native_data/releases/download/v1/CamSpec_NPIPE.zip
get act_dr6_lensing_data https://lambda.gsfc.nasa.gov/data/suborbital/ACT/ACT_dr6/likelihood/data/ACT_dr6_likelihood_v1.2.tgz
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) ALL DONE" >> "$LOG"
