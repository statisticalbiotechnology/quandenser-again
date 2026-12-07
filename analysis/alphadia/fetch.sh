#!/bin/bash
# Fetch the six timsTOF Pro diaPASEF HYE runs of PXD028735 (Van Puyvelde et al.
# 2022, Sci Data 9:126): conditions A and B, first injection of each of the three
# master batches (Alpha, Beta, Gamma). Manifest lines: name size url short_name.
# PRIDE lists no checksum for these files; verify by size and by testing the zip,
# then extract into d/<short>.d. Optional $1: only lines matching this pattern.
T=/home/lukask/data/PXD028735/dia
pat=${1:-.}
grep -E "$pat" $T/manifest.txt | while read name size url short; do
  out=$T/zip/$name
  for i in $(seq 1 30); do
    [ "$(stat -c %s $out 2>/dev/null || echo 0)" = "$size" ] && break
    curl -sS -C - --retry 3 --retry-all-errors -o $out "$url" 2>/dev/null
  done
  if [ "$(stat -c %s $out)" = "$size" ] && python3 -I -c "import zipfile,sys; sys.exit(0 if zipfile.ZipFile(sys.argv[1]).testzip() is None else 1)" $out; then
    echo "OK $name $size $(date '+%d %H:%M')"
  else
    echo "FAILED $name $(date '+%d %H:%M')"; continue
  fi
  [ -d $T/d/$short.d ] && continue
  # Untrusted archive: refuse absolute or parent paths, extract into its own
  # empty directory, then move the single .d folder into place.
  tmp=$T/d/.tmp_$short; rm -rf $tmp; mkdir -p $tmp
  python3 -I -c "
import zipfile, sys
z = zipfile.ZipFile(sys.argv[1])
bad = [n for n in z.namelist() if n.startswith('/') or '..' in n.split('/')]
if bad: sys.exit('unsafe member names: %s' % bad[:3])
z.extractall(sys.argv[2])" $out $tmp || { echo "EXTRACT_FAILED $name"; continue; }
  inner=$(find $tmp -maxdepth 2 -type d -name '*.d' | head -1)
  if [ -n "$inner" ] && [ -f "$inner/analysis.tdf" ]; then
    mv "$inner" $T/d/$short.d && rm -rf $tmp && echo "EXTRACTED $short $(date '+%d %H:%M')"
  else
    echo "EXTRACT_FAILED $name (no .d with analysis.tdf)"
  fi
done
echo FETCH_DONE
