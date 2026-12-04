#!/usr/bin/env bash
# fetch_urls.sh — resumable, checksummed download of a URL manifest.
#   fetch_urls.sh <manifest.tsv> <dest_root> [parallel=4]
# manifest columns (tab, header required): name  url  subdir  source_note
# Writes <dest_root>/<subdir>/<name>; appends provenance to <dest_root>/DOWNLOAD_LOG.tsv
# (utc, name, url, bytes, sha256, source_note). Never overwrites a completed file whose
# sha256 is already logged; partial files are resumed (curl -C -). Honours ~/.curlrc (e.g., a rate limit).
set -euo pipefail
man="$1"; root="$2"; par="${3:-4}"
[ -f "$man" ] || { echo "no manifest $man" >&2; exit 1; }
mkdir -p "$root"; log="$root/DOWNLOAD_LOG.tsv"
[ -f "$log" ] || printf 'utc\tname\turl\tbytes\tsha256\tsource_note\n' > "$log"
one() {
  local name="$1" url="$2" sub="$3" note="$4" root="$5" log="$6"
  local out="$root/$sub/$name"; mkdir -p "$root/$sub"
  if [ -f "$out.done" ]; then echo "SKIP (done) $name"; return 0; fi
  local try
  for try in 1 2 3 4 5; do
    if curl -sS -L --fail --retry 5 --retry-delay 10 -C - -o "$out" "$url"; then break; fi
    echo "retry $try $name" >&2; sleep 15
  done
  [ -s "$out" ] || { echo "FAIL $name" >&2; return 1; }
  local sha bytes; sha=$(sha256sum "$out" | cut -d' ' -f1); bytes=$(stat -c %s "$out")
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$sub/$name" "$url" "$bytes" "$sha" "$note" >> "$log"
  echo "$sha" > "$out.done"; echo "OK $name $bytes"
}
export -f one
tail -n +2 "$man" | command grep -v '^#' | awk -F'\t' 'NF>=3' | \
  while IFS=$'\t' read -r n u s note; do printf '%s\0%s\0%s\0%s\0' "$n" "$u" "$s" "${note:--}"; done | \
  xargs -0 -n4 -P "$par" bash -c 'one "$0" "$1" "$2" "$3" "'"$root"'" "'"$log"'"'
