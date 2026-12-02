#!/usr/bin/env python3
"""
viewer.py - local visual front end for minispice.

Serves index.html and a small JSON API backed by minispice.simulate().
Python 3 standard library only.

    python3 viewer.py                 # opens http://127.0.0.1:8766/
    python3 viewer.py --no-browser --port 8800
"""
import argparse
import json
import os
import threading
import time
import webbrowser
from functools import lru_cache
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

import minispice as ms

HERE = os.path.dirname(os.path.abspath(__file__))

# name -> (min, max). Anything outside is rejected rather than simulated.
LIMITS = dict(VCC=(0.5, 30), R1=(10, 1e7), R2=(10, 1e7), RC=(10, 1e6), RE=(1, 1e6),
              RL=(10, 1e8), vin_pp=(1e-5, 4), freq=(1, 1e5))


def sig(v, n=6):
    return float(f"{v:.{n}g}")


@lru_cache(maxsize=64)
def run(VCC, R1, R2, RC, RE, RL, reversed_, vin_pp, freq):
    cfg = dict(VCC=VCC, R1=R1, R2=R2, RC=RC, RE=RE, RL=RL, reversed=reversed_)
    t0 = time.time()
    r = ms.simulate(cfg, vin_pp=vin_pp, freq=freq)
    rows = r.pop("rows")
    cols = ms.Circuit.TRAN_COLS
    tran = {name: [sig(row[i]) for row in rows] for i, name in enumerate(cols)}
    out = {k: (sig(v) if isinstance(v, float) else v) for k, v in r.items() if k != "sweep"}
    out["sweep"] = {"f": [sig(f) for f, _ in r["sweep"]], "av": [sig(a) for _, a in r["sweep"]]}
    out["tran"] = tran
    out["cfg"] = cfg
    out["vin_pp_set"], out["freq"] = vin_pp, freq
    out["elapsed_s"] = round(time.time() - t0, 3)
    return json.dumps(out).encode()


def presets():
    return {
        "presets": [{"key": c["key"], "name": c["name"],
                     "cfg": {k: c[k] for k in ("VCC", "R1", "R2", "RC", "RE", "RL", "reversed")}}
                    for c in ms.CONFIGS],
        "measured": ms.MEAS,
        "defaults": {"vin_pp": ms.VIN_PP, "freq": ms.F_TEST, "preset": "plan"},
        "model": ms.BJT,
        "temp_C": round(ms.T_K - 273.15, 2),
    }


class Handler(BaseHTTPRequestHandler):
    server_version = "suffice/1"

    def log_message(self, fmt, *args):
        pass

    def send(self, code, body, ctype="application/json; charset=utf-8"):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def err(self, code, msg):
        self.send(code, json.dumps({"error": msg}).encode())

    def do_GET(self):
        url = urlparse(self.path)
        if url.path in ("/", "/index.html"):
            with open(os.path.join(HERE, "index.html"), "rb") as fh:
                return self.send(200, fh.read(), "text/html; charset=utf-8")
        if url.path == "/api/presets":
            return self.send(200, json.dumps(presets()).encode())
        if url.path == "/api/simulate":
            q = {k: v[-1] for k, v in parse_qs(url.query).items()}
            vals = {}
            for name, (lo, hi) in LIMITS.items():
                try:
                    vals[name] = float(q[name])
                except (KeyError, ValueError):
                    return self.err(400, f"missing or bad parameter: {name}")
                if not lo <= vals[name] <= hi:
                    return self.err(400, f"{name} must be between {lo:g} and {hi:g}")
            rev = q.get("reversed", "0") in ("1", "true", "on")
            t0 = time.time()
            try:
                body = run(vals["VCC"], vals["R1"], vals["R2"], vals["RC"], vals["RE"],
                           vals["RL"], rev, vals["vin_pp"], vals["freq"])
            except (RuntimeError, ZeroDivisionError, OverflowError) as e:
                return self.err(422, f"simulation did not converge ({e})")
            print(f"simulate {'reversed ' if rev else ''}"
                  + " ".join(f"{k}={v:g}" for k, v in vals.items())
                  + f"  {time.time() - t0:.2f} s")
            return self.send(200, body)
        self.err(404, "not found")


def main():
    ap = argparse.ArgumentParser(description="Visual front end for minispice")
    ap.add_argument("--port", type=int, default=8766)
    ap.add_argument("--no-browser", action="store_true")
    args = ap.parse_args()
    server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    url = f"http://127.0.0.1:{args.port}/"
    print(f"suffice viewer on {url}  (Ctrl+C to stop)")
    if not args.no_browser:
        threading.Timer(0.3, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    main()
