"""Local live server for the v1.3 page: serves site/ plus live JSON endpoints
generated on-the-fly from the running sector-screen CSV.

  python -m scripts.v13_live_server            # http://127.0.0.1:8765/v13.html
  python -m scripts.v13_live_server --port 8766 --csv /path/to/screen.csv

Endpoints (JSON contains only tic/period/S/counts — no paths or hostnames):
  /live/screen.json   rank-1 screen rows so far: [{tic, period, S}, ...]
  /live/status.json   {stars_done, stars_total, updated_at}
Everything else is served statically from site/. Binds 127.0.0.1 by default;
the CSV is re-read only when its mtime changes, and a torn last line (the
writer appends concurrently) is dropped instead of failing the request.
GitHub Pages cannot run this — there the page falls back to the static
snapshot in data/v13_*.json.
"""
from __future__ import annotations

import argparse
import json
import threading
from datetime import datetime, timezone
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pandas as pd

_cache = {"mtime": None, "screen": b"[]", "status": b"{}"}
_lock = threading.Lock()


def _payloads(csv_path: Path, total: int):
    mtime = csv_path.stat().st_mtime if csv_path.exists() else None
    with _lock:
        if mtime == _cache["mtime"] and mtime is not None:
            return _cache["screen"], _cache["status"]
        try:
            df = pd.read_csv(csv_path, usecols=["tic", "rank", "period", "S"], on_bad_lines="skip")
            df = df[(df["rank"] == 1) & df["period"].notna() & df["S"].notna()]
            screen = json.dumps([dict(tic=int(r.tic), period=float(r.period), S=float(r.S))
                                 for r in df.itertuples()]).encode()
            status = json.dumps(dict(stars_done=int(len(df)), stars_total=int(total),
                                     updated_at=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))).encode()
        except Exception:
            screen, status = _cache["screen"], _cache["status"]  # keep last good payload
        _cache.update(mtime=mtime, screen=screen, status=status)
        return screen, status


def make_handler(site_dir: Path, csv_path: Path, total: int):
    class Handler(SimpleHTTPRequestHandler):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, directory=str(site_dir), **kwargs)

        def do_GET(self):  # noqa: N802 (stdlib name)
            if self.path.rstrip("/").endswith("live/screen.json"):
                body, _ = _payloads(csv_path, total)
                self._send(body, "application/json")
            elif self.path.rstrip("/").endswith("live/status.json"):
                _, body = _payloads(csv_path, total)
                self._send(body, "application/json")
            else:
                super().do_GET()

        def _send(self, body: bytes, ctype: str):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, fmt, *args):  # keep the terminal quiet
            pass

    return Handler


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--site", default=str(Path(__file__).resolve().parents[1] / "site"))
    ap.add_argument("--csv", default="/tmp/opencode/v13/sector0070_usp_screen.csv")
    ap.add_argument("--total", type=int, default=12797)
    a = ap.parse_args()
    srv = ThreadingHTTPServer((a.host, a.port), make_handler(Path(a.site), Path(a.csv), a.total))
    print(f"v13 live server: http://{a.host}:{a.port}/v13.html  (screen CSV: {a.csv})", flush=True)
    srv.serve_forever()


if __name__ == "__main__":
    main()
