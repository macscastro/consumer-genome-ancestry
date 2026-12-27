#!/usr/bin/env python3
"""Repair a damaged download of a bgzip file: repair_download.py FILE URL

A bgzip file is a chain of small blocks (64 kB or less), each with its own checksum. This finds the
blocks that fail theirs and downloads only those byte ranges again. It exits with an error if the
file cannot be repaired this way, and then it has to be downloaded whole. The caller must still
check the md5 of the whole file.
"""
import os
import sys
import time
import urllib.request
import zlib

# The first 16 bytes of every block that bgzip writes. The next two hold the block's length.
MAGIC = bytes.fromhex("1f8b08040000000000ff060042430200")
MAX_DAMAGE = 0.25  # above this share, a new download is simpler
TRIES = 5


def block_length(data, start):
    """Length of the intact block at this place in data, or 0."""
    if data[start:start + 16] != MAGIC:
        return 0
    length = int.from_bytes(data[start + 16:start + 18], "little") + 1
    block = data[start:start + length]
    if len(block) != length or length < 26:
        return 0
    inflate = zlib.decompressobj(-15)
    try:
        content = inflate.decompress(block[18:-8])
    except zlib.error:
        return 0
    good = (inflate.eof and not inflate.unused_data
            and zlib.crc32(content) == int.from_bytes(block[-8:-4], "little")
            and len(content) == int.from_bytes(block[-4:], "little"))
    return length if good else 0


def damaged_ranges(path):
    """Return [(start, end), ...]: the stretches of the file that are not intact blocks."""
    size = os.path.getsize(path)
    bad, pos = [], 0
    with open(path, "rb") as fh:
        while pos < size:
            fh.seek(pos)
            data = fh.read(1 << 24)
            last = pos + len(data) == size
            i = 0
            # A block near the end of the buffer may be cut, so it is left for the next one.
            while i < len(data) and (last or i + 65536 <= len(data)):
                length = block_length(data, i)
                if length:
                    i += length
                    continue
                start = i
                i = data.find(MAGIC, i + 1)
                while i >= 0 and not block_length(data, i) and (last or i + 65536 <= len(data)):
                    i = data.find(MAGIC, i + 1)
                if i < 0:  # no more blocks here; the start of one may be in the last 15 bytes
                    i = len(data) if last else len(data) - 15
                if bad and bad[-1][1] == pos + start:
                    bad[-1] = (bad[-1][0], pos + i)
                else:
                    bad.append((pos + start, pos + i))
            pos += i
    return bad


def fetch(url, start, end, size):
    """Bytes start to end (not included) of the published file."""
    request = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end - 1}"})
    for attempt in range(TRIES):
        if attempt:
            time.sleep(5 * attempt)
        try:
            with urllib.request.urlopen(request, timeout=60) as reply:
                if reply.status != 206:
                    raise SystemExit("The server does not send parts of files.")
                if int(reply.headers["Content-Range"].split("/")[1]) != size:
                    raise SystemExit("The file does not have the published size.")
                data = reply.read()
            if len(data) == end - start:
                return data
        except OSError as error:
            print(f"Attempt {attempt + 1} failed: {error}", file=sys.stderr)
    raise SystemExit("Could not download the damaged parts.")


def main():
    path, url = sys.argv[1:]
    size = os.path.getsize(path)
    bad = damaged_ranges(path)
    total = sum(end - start for start, end in bad)
    print(f"{len(bad)} damaged stretches, {total:,} of {size:,} bytes", file=sys.stderr)
    if not bad or total > MAX_DAMAGE * size:
        raise SystemExit("This cannot be repaired in parts.")
    with open(path, "r+b") as fh:
        for start, end in bad:
            data = fetch(url, start, end, size)
            fh.seek(start)
            fh.write(data)


if __name__ == "__main__":
    main()
