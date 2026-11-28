"""Local web GUI:  python -m pyclade.server  ->  http://127.0.0.1:8050"""
import argparse
import io
import json
import os
import tempfile
import threading
import traceback
import uuid
import webbrowser
import zipfile
from dataclasses import fields

from flask import Flask, jsonify, request, send_from_directory, send_file, abort

from . import pipeline

HERE = os.path.dirname(os.path.abspath(__file__))
EXAMPLES = os.path.join(os.path.dirname(HERE), "examples")
WORK = os.environ.get("PYCLADE_WORKDIR", os.path.join(tempfile.gettempdir(), "pyclade_jobs"))
os.makedirs(WORK, exist_ok=True)

app = Flask(__name__, static_folder=os.path.join(HERE, "static"), static_url_path="/static")
JOBS = {}
LOCK = threading.Lock()


def _params_from(d):
    p = pipeline.Params()
    names = {f.name: f.type for f in fields(pipeline.Params)}
    for k, v in (d or {}).items():
        if k not in names or v in ("", None):
            continue
        cur = getattr(p, k)
        if isinstance(cur, bool):
            v = v if isinstance(v, bool) else str(v).lower() in ("1", "true", "on", "yes")
        elif isinstance(cur, int):
            v = int(float(v))
        elif isinstance(cur, float):
            v = float(v)
        elif isinstance(cur, dict) and isinstance(v, str):
            v = json.loads(v) if v.strip() else {}
        setattr(p, k, v)
    return p


def _worker(job_id, cif_path, outdir, params):
    job = JOBS[job_id]

    def cb(line, frac):
        with LOCK:
            job["log"].append(line)
            if frac is not None:
                job["progress"] = frac
    try:
        summary = pipeline.run(cif_path, outdir, params, pipeline.Progress(cb))
        with LOCK:
            job["summary"] = summary
            job["status"] = "done"
            job["progress"] = 1.0
    except Exception as e:  # report to the GUI
        with LOCK:
            job["status"] = "error"
            job["error"] = str(e)
            job["log"].append("ERROR: " + str(e))
            job["trace"] = traceback.format_exc()


@app.route("/")
def index():
    return send_from_directory(app.static_folder, "index.html")


@app.route("/api/examples")
def examples():
    lst = sorted(f for f in os.listdir(EXAMPLES) if f.endswith(".cif")) if os.path.isdir(EXAMPLES) else []
    return jsonify(lst)


@app.route("/api/defaults")
def defaults():
    from dataclasses import asdict
    return jsonify(asdict(pipeline.Params()))


@app.route("/api/run", methods=["POST"])
def run():
    job_id = uuid.uuid4().hex[:10]
    jobdir = os.path.join(WORK, job_id)
    os.makedirs(jobdir)
    params = _params_from(json.loads(request.form.get("params", "{}")))
    if "cif" in request.files and request.files["cif"].filename:
        f = request.files["cif"]
        name = os.path.basename(f.filename)
        if not name.lower().endswith(".cif"):
            name += ".cif"
        cif_path = os.path.join(jobdir, name)
        f.save(cif_path)
    elif request.form.get("example"):
        name = os.path.basename(request.form["example"])
        src = os.path.join(EXAMPLES, name)
        if not os.path.isfile(src):
            abort(404)
        cif_path = os.path.join(jobdir, name)
        with open(src, "rb") as a, open(cif_path, "wb") as b:
            b.write(a.read())
    else:
        return jsonify(error="no CIF supplied"), 400
    outdir = os.path.join(jobdir, "out")
    JOBS[job_id] = dict(status="running", progress=0.0, log=[], summary=None, error=None,
                        outdir=outdir, name=name)
    threading.Thread(target=_worker, args=(job_id, cif_path, outdir, params), daemon=True).start()
    return jsonify(job=job_id)


@app.route("/api/job/<job_id>")
def job(job_id):
    j = JOBS.get(job_id)
    if not j:
        abort(404)
    with LOCK:
        return jsonify({k: v for k, v in j.items() if k not in ("outdir",)})


@app.route("/api/job/<job_id>/file/<path:name>")
def job_file(job_id, name):
    j = JOBS.get(job_id)
    if not j:
        abort(404)
    return send_from_directory(j["outdir"], name, as_attachment=request.args.get("dl") == "1")


@app.route("/api/job/<job_id>/zip")
def job_zip(job_id):
    j = JOBS.get(job_id)
    if not j or j["status"] != "done":
        abort(404)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(os.listdir(j["outdir"])):
            z.write(os.path.join(j["outdir"], f), f)
    buf.seek(0)
    stem = os.path.splitext(j["name"])[0]
    tag = j["summary"]["sg_tag"] if j.get("summary") else ""
    return send_file(buf, mimetype="application/zip", as_attachment=True,
                     download_name=f"{stem}_{tag}_pyclade.zip")


def warmup():
    """Compile the numba kernels in the background so the first run is fast."""
    def _w():
        try:
            ex = os.path.join(EXAMPLES, "toy_pcu.cif")
            if os.path.isfile(ex):
                pipeline.run(ex, os.path.join(WORK, "_warmup"), pipeline.Params(previews=False))
        except Exception:
            pass
    threading.Thread(target=_w, daemon=True).start()


def main():
    ap = argparse.ArgumentParser(description="Clade web GUI")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8050)
    ap.add_argument("--no-browser", action="store_true")
    a = ap.parse_args()
    warmup()
    url = f"http://{a.host}:{a.port}"
    print(f"Clade GUI running at {url}  (Ctrl+C to stop)")
    if not a.no_browser:
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    app.run(host=a.host, port=a.port, debug=False, threaded=True)


if __name__ == "__main__":
    main()
