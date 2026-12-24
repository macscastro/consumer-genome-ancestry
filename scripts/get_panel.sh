#!/usr/bin/env bash
# Download one chromosome of the public 1000 Genomes panel: get_panel.sh URL MD5 OUT
# An interrupted download resumes. A finished one that does not match the published md5 was
# damaged on the way, so it is deleted and fetched again. A good file already there is kept.
set -euo pipefail
url=$1; md5=$2; out=$3
mkdir -p "$(dirname "$out")"

md5_ok() { echo "$md5  $out" | md5sum -c --quiet - >/dev/null 2>&1; }
for attempt in 1 2 3 4 5; do
    if [ -f "$out" ] && [ ! -f "$out.aria2" ]; then
        md5_ok && exit 0
        # Without its .aria2 file, a partial download cannot be told from a damaged one.
        rm -f "$out"
    fi
    echo "Downloading $(basename "$url"), attempt $attempt" >&2
    # Four connections: this server is slow on one.
    aria2c -q -x4 -s4 -c --file-allocation=none --auto-file-renaming=false \
        -d "$(dirname "$out")" -o "$(basename "$out")" "$url" || { sleep 10; continue; }
    md5_ok && exit 0
    echo "The download does not match its md5, so it will be repeated" >&2
    rm -f "$out"
done
echo "Could not download $url. Run the same command again." >&2
exit 1
