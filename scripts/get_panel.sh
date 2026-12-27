#!/usr/bin/env bash
# Download one chromosome of the public 1000 Genomes panel: get_panel.sh URL MD5 OUT
# An interrupted download resumes. If a finished one does not match the published md5, it was
# damaged on the way: only its damaged blocks are fetched again, or the whole file if that does
# not work. A good file already there is kept.
set -euo pipefail
url=$1; md5=$2; out=$3
here=$(dirname "${BASH_SOURCE[0]}")
mkdir -p "$(dirname "$out")"

md5_ok() { echo "$md5  $out" | md5sum -c --quiet - >/dev/null 2>&1; }
good_or_repaired() {
    md5_ok && return 0
    for _ in 1 2 3; do
        echo "$(basename "$out") does not match its md5. Looking for the damaged blocks" >&2
        python "$here/repair_download.py" "$out" "$url" || return 1
        md5_ok && { echo "$(basename "$out") is repaired" >&2; return 0; }
    done
    return 1
}
for attempt in 1 2 3 4 5; do
    if [ -f "$out" ] && [ ! -f "$out.aria2" ]; then
        good_or_repaired && exit 0
        # Without its .aria2 file, a partial download cannot be told from a damaged one.
        rm -f "$out"
    fi
    echo "Downloading $(basename "$url"), attempt $attempt" >&2
    # Four connections: this server is slow on one.
    aria2c -q -x4 -s4 -c --file-allocation=none --auto-file-renaming=false \
        -d "$(dirname "$out")" -o "$(basename "$out")" "$url" || { sleep 10; continue; }
    good_or_repaired && exit 0
    echo "It could not be repaired, so it will be downloaded again" >&2
    rm -f "$out"
done
echo "Could not download $url. Run the same command again." >&2
exit 1
