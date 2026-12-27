"""Fast tests of the download repair, with a made-up file and a local server."""
import os
import re
import struct
import subprocess
import sys
import tempfile
import threading
import unittest
import zlib
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
from repair_download import MAGIC, damaged_ranges  # noqa: E402


def block(content):
    """One bgzip block."""
    deflate = zlib.compressobj(wbits=-15)
    body = deflate.compress(content) + deflate.flush()
    return MAGIC + struct.pack("<H", len(body) + 25) + body + struct.pack("<II", zlib.crc32(content), len(content))


BLOCKS = [block(os.urandom(30000)) for _ in range(700)] + [block(b"")]  # 21 MB, more than one read
GOOD = b"".join(BLOCKS)
STARTS = [0]
for b in BLOCKS:
    STARTS.append(STARTS[-1] + len(b))


class Server(BaseHTTPRequestHandler):
    asked = []

    def do_GET(self):
        start, end = map(int, re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers["Range"]).groups())
        self.asked.append((start, end + 1))
        self.send_response(206)
        self.send_header("Content-Range", f"bytes {start}-{end}/{len(GOOD)}")
        self.end_headers()
        self.wfile.write(GOOD[start:end + 1])

    def log_message(self, *args):
        pass


class TestRepair(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "panel.vcf.gz"
        self.server = HTTPServer(("127.0.0.1", 0), Server)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(self.server.shutdown)
        Server.asked.clear()

    def repair(self, data):
        self.path.write_bytes(data)
        url = f"http://127.0.0.1:{self.server.server_port}/panel.vcf.gz"
        return subprocess.run([sys.executable, SCRIPTS / "repair_download.py", self.path, url],
                              capture_output=True, text=True, env={**os.environ, "no_proxy": "127.0.0.1"})

    def test_good_file_has_no_damage(self):
        self.path.write_bytes(GOOD)
        self.assertEqual(damaged_ranges(self.path), [])

    def test_only_damaged_blocks_are_fetched(self):
        data = bytearray(GOOD)
        data[5] ^= 1  # the first header
        data[STARTS[10] + 500] ^= 1  # inside a block
        data[STARTS[20] + 100:STARTS[23] + 100] = bytes(STARTS[23] - STARTS[20])  # over four blocks
        edge = next(i for i, s in enumerate(STARTS) if s > 1 << 24) - 1
        data[(1 << 24) - 5:(1 << 24) + 5] = bytes(10)  # where one read ends and the next starts
        data[-3] ^= 1  # the empty last block
        done = self.repair(data)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertEqual(self.path.read_bytes(), GOOD)
        self.assertEqual(Server.asked, [(STARTS[a], STARTS[b]) for a, b in
                                        ((0, 1), (10, 11), (20, 24), (edge, edge + 1), (700, 701))])

    def test_a_very_damaged_file_is_not_repaired(self):
        self.assertNotEqual(self.repair(GOOD[:1000] + bytes(len(GOOD) - 1000)).returncode, 0)
        self.assertEqual(Server.asked, [])

    def test_a_short_file_is_not_repaired(self):
        self.assertNotEqual(self.repair(GOOD[:STARTS[600] + 50]).returncode, 0)


if __name__ == "__main__":
    unittest.main()
