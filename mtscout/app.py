"""Point-and-click version: a page served only to this computer."""
import http.server
import json
import os
import secrets
import subprocess
import sys
import threading
import time
import urllib.parse
import webbrowser

from .pipeline import discover, read_sheet, run

STATE = dict(running=False, log=[], report=None, error=None)
TOKEN = secrets.token_urlsafe(16)
REPORTS = {}


def choose(kind):
    """Native file dialog. The browser itself cannot reveal file paths."""
    if sys.platform == "darwin":
        what = {"folder": 'choose folder with prompt "Folder with sequence files"',
                "file": 'choose file with prompt "Choose a file"'}[kind]
        r = subprocess.run(["osascript", "-e", "activate", "-e", f"POSIX path of ({what})"], capture_output=True, text=True)
        return r.stdout.strip()
    code = ("import tkinter as t,tkinter.filedialog as f;r=t.Tk();r.withdraw();r.attributes('-topmost',1);"
            f"print(f.{'askdirectory' if kind == 'folder' else 'askopenfilename'}())")
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True).stdout.strip()


def job(q):
    STATE.update(running=True, log=[], report=None, error=None)
    try:
        s = [dict(id=x["id"].strip(), r1=x["r1"], r2=x.get("r2", ""), group=x.get("group", "").strip()) for x in q["samples"]]
        path, _ = run(s, q["out"], q["species"], q.get("reference") or None, q.get("control") or None, None, q.get("extra") or None,
                      log=lambda m: STATE["log"].append(m), assay=q["assay"], platform=q["platform"], min_het=float(q["min_het"]) / 100)
        k = secrets.token_urlsafe(8)
        REPORTS[k] = path
        STATE["report"], STATE["folder"] = f"/report/{k}", os.path.dirname(path)
    except Exception as e:
        STATE["error"] = str(e)
    STATE["running"] = False


class Handler(http.server.BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def send(self, body, kind="application/json", code=200):
        b = body if isinstance(body, bytes) else (body if isinstance(body, str) else json.dumps(body)).encode()
        self.send_response(code)
        self.send_header("Content-Type", kind + "; charset=utf-8")
        self.send_header("Content-Length", str(len(b)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(b)

    def local(self):  # refuse other sites that point a hostname at this port
        return self.headers.get("Host", "").rsplit(":", 1)[0] in ("127.0.0.1", "localhost")

    def do_GET(self):
        p = urllib.parse.urlparse(self.path)
        if not self.local():
            return self.send("refused", "text/plain", 403)
        if p.path == "/" and urllib.parse.parse_qs(p.query).get("k") == [TOKEN]:
            t = open(os.path.join(os.path.dirname(__file__), "app.html"), encoding="utf-8").read()
            return self.send(t.replace("__TOKEN__", TOKEN), "text/html")
        if p.path.startswith("/report/") and p.path[8:] in REPORTS:
            return self.send(open(REPORTS[p.path[8:]], "rb").read(), "text/html")
        self.send("Open the address printed in the terminal window.", "text/plain", 404)

    def do_POST(self):
        if not self.local() or self.headers.get("X-Token") != TOKEN:
            return self.send(dict(error="refused"), code=403)
        q = json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))) or b"{}")
        try:
            if self.path == "/choose":
                return self.send(dict(path=choose(q["kind"])))
            if self.path == "/scan":
                p = os.path.expanduser(q["path"].strip().strip("'\""))
                if not os.path.exists(p):
                    raise ValueError(f"Not found: {p}")
                s = read_sheet(p) if p.lower().endswith((".csv", ".tsv", ".txt")) else discover([p])
                if not s:
                    raise ValueError("No FASTQ, BAM, CRAM or FASTA files in that location.")
                d = p if os.path.isdir(p) else os.path.dirname(os.path.abspath(p))
                return self.send(dict(path=p, samples=s, out=os.path.join(d, "mtscout_results_" + time.strftime("%Y%m%d_%H%M"))))
            if self.path == "/run":
                if STATE["running"]:
                    raise ValueError("An analysis is already running.")
                STATE["running"] = True
                threading.Thread(target=job, args=(q,), daemon=True).start()
                return self.send(dict(ok=True))
            if self.path == "/status":
                return self.send(STATE)
        except Exception as e:
            return self.send(dict(error=str(e)), code=400)
        self.send(dict(error="unknown"), code=404)


def serve(port=0, browser=True):
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{srv.server_address[1]}/?k={TOKEN}"
    print(f"mtScout is running at {url}\nKeep this window open while you use it. Press Ctrl+C to stop.", flush=True)
    if browser:
        webbrowser.open(url)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
