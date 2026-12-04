#!/usr/bin/env python
"""worker.py — executor side of the genome-wf online task platform

Deploy on a Linux server with the conda environments (genome_wf etc., 5 in total); pulls cloud tasks and runs them automatically.

Usage:
  python worker.py --server http://<platform-host>:8800 --token <worker_token> \
      --repo /path/to/genome-wf-repo --workdir /data/wf_jobs --worker-id server-01

Notes:
  --token comes from the platform server's data/worker_token.txt
  --repo points to the repository root containing genome_wf.py
  --once processes a single task and then exits (for debugging)
"""
import argparse
import json
import os
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import requests


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def build_cmd(repo: Path, task: dict, input_dir: Path, run_dir: Path) -> list[str]:
    p = task["params"]
    cmd = [sys.executable, str(repo / "genome_wf.py"),
           "-i", str(input_dir),
           "-o", str(run_dir / "results"),
           "-t", str(p.get("threads", 8))]
    if p.get("only_step"):
        # single-step mode: genome_wf auto-fills missing prerequisites (e.g. runs Prodigal first)
        cmd += ["--only", str(p["only_step"])]
    elif p.get("stop_at"):
        cmd += ["--stop-at", str(p["stop_at"])]
    if p.get("skip_eggnog"):
        cmd.append("--skip-eggnog")
    if p.get("skip_rgi"):
        cmd.append("--skip-rgi")
    if p.get("skip_antismash"):
        cmd.append("--skip-antismash")
    if p.get("run_analysis") and not p.get("only_step"):
        cmd.append("--run-analysis")
    if p.get("outgroup"):
        cmd += ["--outgroup", p["outgroup"]]
    if p.get("has_calibration"):
        cmd += ["--calibration-file", str(input_dir / "calibration.tsv")]
    if p.get("has_metadata"):
        cmd += ["--metadata", str(input_dir / "metadata.csv")]
    return cmd


def zip_results(results_dir: Path, zip_path: Path) -> None:
    if not results_dir.is_dir():
        raise RuntimeError(f"results directory does not exist: {results_dir}")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for root, _, files in os.walk(results_dir):
            for f in files:
                fp = Path(root) / f
                zf.write(fp, fp.relative_to(results_dir.parent))


def download_files(server: str, token: str, task_id: str, filenames: list[str], dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    for name in filenames:
        url = f"{server}/api/tasks/{task_id}/files/{name}"
        r = requests.get(url, headers={"X-Worker-Token": token}, timeout=600)
        r.raise_for_status()
        (dest / Path(name).name).write_bytes(r.content)
        log(f"  downloading {name} ({len(r.content)} bytes)")


def run_task(args, task_id: str, params: dict, files: list[str]) -> None:
    server, token = args.server.rstrip("/"), args.token
    base = {"X-Worker-Token": token}
    # absolute paths: the subprocess cwd switches into the run dir, relative paths would stack incorrectly
    work = (Path(args.workdir).resolve()) / task_id
    input_dir = work / "input"
    run_dir = work / "run"
    run_dir.mkdir(parents=True, exist_ok=True)

    log(f"task {task_id} started, {len(files)} input file(s)")
    download_files(server, token, task_id, files, input_dir)

    if args.mock:
        # platform mechanism dry-run: no real pipeline, only simulate output and result artifacts
        mock_code = (
            "import sys,time,os\n"
            "d=os.environ['WF_MOCK_RUN']\n"
            "os.makedirs(os.path.join(d,'results'),exist_ok=True)\n"
            "for i in range(5):\n"
            "    print('[mock] step %d done' % (i+1), flush=True); time.sleep(1)\n"
            "with open(os.path.join(d,'results','summary.txt'),'w') as f:\n"
            "    f.write('mock ok\\n')\n"
            "print('[mock] all done', flush=True)\n"
        )
        proc = subprocess.Popen(
            [sys.executable, "-c", mock_code], cwd=str(run_dir),
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            encoding="utf-8", errors="replace", bufsize=1,
            env={**os.environ, "WF_MOCK_RUN": str(run_dir)},
        )
    else:
        cmd = build_cmd(Path(args.repo), {"params": params}, input_dir, run_dir)
        log("executing: " + " ".join(cmd))
        proc = subprocess.Popen(
            cmd, cwd=str(run_dir), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding="utf-8", errors="replace", bufsize=1,
        )

    buf: list[str] = []
    tail: list[str] = []
    last_send = time.time()

    def flush_log():
        nonlocal buf
        if buf:
            try:
                # one form field per line; the server parses it as list[str]
                requests.post(f"{server}/api/worker/tasks/{task_id}/log",
                              headers=base, data=[("lines", l) for l in buf], timeout=30)
            except Exception as e:
                log(f"log upload failed (kept locally): {e}")
            buf = []

    # notes: the server log endpoint splits a whole text block into lines; here we upload line by line in a loop for compatibility
    while True:
        line = proc.stdout.readline()
        if line:
            line = line.rstrip("\n")
            buf.append(line)
            tail.append(line)
            tail = tail[-40:]
            if time.time() - last_send >= 5 or len(buf) >= 200:
                flush_log()
                last_send = time.time()
        else:
            if proc.poll() is not None:
                break
            # keep the heartbeat alive even without output
            if time.time() - last_send >= 60:
                flush_log()
                try:
                    requests.post(f"{server}/api/worker/tasks/{task_id}/log",
                                  headers=base, data=[("lines", "[fallback heartbeat]")], timeout=30)
                except Exception:
                    pass
                last_send = time.time()
            time.sleep(0.5)
    flush_log()

    rc = proc.returncode
    if rc == 0:
        zip_path = work / "results.zip"
        log("zipping results…")
        zip_results(run_dir / "results", zip_path)
        data = {"status": "succeeded", "error": ""}
        with zip_path.open("rb") as f:
            resp = requests.post(f"{server}/api/worker/tasks/{task_id}/finish",
                                 headers=base, data=data,
                                 files={"results": (zip_path.name, f, "application/zip")},
                                 timeout=1800)
        resp.raise_for_status()
        log(f"task {task_id} finished successfully")
    else:
        err = " | ".join(tail[-10:])[-1500:] or f"exit code {rc}"
        resp = requests.post(f"{server}/api/worker/tasks/{task_id}/finish",
                             headers=base, data={"status": "failed", "error": err}, timeout=60)
        resp.raise_for_status()
        log(f"task {task_id} failed (exit {rc}): {err[:200]}")


def main() -> None:
    ap = argparse.ArgumentParser(description="genome-wf platform worker")
    ap.add_argument("--server", required=True, help="platform URL, e.g. http://1.2.3.4:8800")
    ap.add_argument("--token", required=True, help="worker token (server data/worker_token.txt)")
    ap.add_argument("--repo", required=True, help="repository root containing genome_wf.py")
    ap.add_argument("--workdir", default="./wf_jobs", help="working directory for tasks")
    ap.add_argument("--worker-id", default=os.uname().nodename if hasattr(os, "uname") else "worker")
    ap.add_argument("--interval", type=int, default=15, help="polling interval in seconds")
    ap.add_argument("--once", action="store_true", help="process one task and then exit")
    ap.add_argument("--mock", action="store_true",
                    help="dry-run mode: no real pipeline is executed; only simulate output and result artifacts")
    args = ap.parse_args()
    if not (Path(args.repo) / "genome_wf.py").exists():
        sys.exit(f"genome_wf.py not found under --repo: {args.repo}")

    log(f"worker {args.worker_id} started, server {args.server}, poll interval {args.interval}s")
    while True:
        claimed = False
        try:
            r = requests.post(f"{args.server.rstrip('/')}/api/worker/claim",
                              headers={"X-Worker-Token": args.token},
                              data={"worker_id": args.worker_id}, timeout=60)
            if r.status_code == 200:
                body = r.json()
                claimed = True
                run_task(args, body["task_id"], body["params"], body.get("files", []))
                if args.once:
                    break
            elif r.status_code == 204:
                pass
            elif r.status_code == 401:
                sys.exit("invalid worker token; check --token")
            else:
                log(f"claim error: HTTP {r.status_code}")
        except requests.RequestException as e:
            log(f"network error: {e}")
        except Exception as e:
            log(f"task execution framework error: {e}")
            # framework-level errors must also mark the task failed so it never sticks in running
            if claimed:
                try:
                    requests.post(
                        f"{args.server.rstrip('/')}/api/worker/tasks/{body['task_id']}/finish",
                        headers={"X-Worker-Token": args.token},
                        data={"status": "failed", "error": f"worker framework error: {e}"}, timeout=60)
                except Exception:
                    pass
        if not claimed and args.once:
            log("no pending task")
            break
        time.sleep(args.interval if not (claimed and args.once) else 0)


if __name__ == "__main__":
    main()
