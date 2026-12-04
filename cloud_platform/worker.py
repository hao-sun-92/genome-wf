#!/usr/bin/env python
"""worker.py — genome-wf 在线任务平台执行端

部署在有 conda 环境（genome_wf 等 5 个）的 Linux 服务器上，自动拉取云端任务并执行。

用法：
  python worker.py --server http://<平台地址>:8800 --token <worker_token> \
      --repo /path/to/genome-wf-repo --workdir /data/wf_jobs --worker-id server-01

说明：
  --token 从平台服务器 data/worker_token.txt 获取
  --repo 指向包含 genome_wf.py 的仓库根目录
  --once 只处理一个任务后退出（调试用）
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
        # 单步模式：genome_wf 自动补齐前置依赖（如先跑 Prodigal）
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
        raise RuntimeError(f"结果目录不存在: {results_dir}")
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
        log(f"  下载 {name} ({len(r.content)} bytes)")


def run_task(args, task_id: str, params: dict, files: list[str]) -> None:
    server, token = args.server.rstrip("/"), args.token
    base = {"X-Worker-Token": token}
    # 绝对路径：子进程 cwd 会切进 run 目录，相对路径会叠加错位
    work = (Path(args.workdir).resolve()) / task_id
    input_dir = work / "input"
    run_dir = work / "run"
    run_dir.mkdir(parents=True, exist_ok=True)

    log(f"任务 {task_id} 开始，{len(files)} 个输入文件")
    download_files(server, token, task_id, files, input_dir)

    if args.mock:
        # 平台机制联调：不跑真实流水线，只模拟输出与结果产物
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
        log("执行: " + " ".join(cmd))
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
                # 每个 line 一个表单项，服务端按 list[str] 解析
                requests.post(f"{server}/api/worker/tasks/{task_id}/log",
                              headers=base, data=[("lines", l) for l in buf], timeout=30)
            except Exception as e:
                log(f"日志上传失败（本地仍保留）: {e}")
            buf = []

    # notes: server 端 log 接口按整块文本拆行；这里改为单行循环上传以保持兼容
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
            # 无输出时也保持心跳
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
        log("打包结果…")
        zip_results(run_dir / "results", zip_path)
        data = {"status": "succeeded", "error": ""}
        with zip_path.open("rb") as f:
            resp = requests.post(f"{server}/api/worker/tasks/{task_id}/finish",
                                 headers=base, data=data,
                                 files={"results": (zip_path.name, f, "application/zip")},
                                 timeout=1800)
        resp.raise_for_status()
        log(f"任务 {task_id} 成功完成")
    else:
        err = " | ".join(tail[-10:])[-1500:] or f"exit code {rc}"
        resp = requests.post(f"{server}/api/worker/tasks/{task_id}/finish",
                             headers=base, data={"status": "failed", "error": err}, timeout=60)
        resp.raise_for_status()
        log(f"任务 {task_id} 失败 (exit {rc}): {err[:200]}")


def main() -> None:
    ap = argparse.ArgumentParser(description="genome-wf 平台 worker")
    ap.add_argument("--server", required=True, help="平台地址，如 http://1.2.3.4:8800")
    ap.add_argument("--token", required=True, help="worker token（服务器 data/worker_token.txt）")
    ap.add_argument("--repo", required=True, help="genome_wf.py 所在仓库根目录")
    ap.add_argument("--workdir", default="./wf_jobs", help="任务工作目录")
    ap.add_argument("--worker-id", default=os.uname().nodename if hasattr(os, "uname") else "worker")
    ap.add_argument("--interval", type=int, default=15, help="轮询间隔秒数")
    ap.add_argument("--once", action="store_true", help="只处理一个任务后退出")
    ap.add_argument("--mock", action="store_true",
                    help="联调模式：不执行真实流水线，仅模拟输出与结果产物")
    args = ap.parse_args()
    if not (Path(args.repo) / "genome_wf.py").exists():
        sys.exit(f"--repo 路径下找不到 genome_wf.py: {args.repo}")

    log(f"worker {args.worker_id} 启动，服务端 {args.server}，轮询间隔 {args.interval}s")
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
                sys.exit("worker token 无效，请核对 --token")
            else:
                log(f"claim 异常: HTTP {r.status_code}")
        except requests.RequestException as e:
            log(f"网络异常: {e}")
        except Exception as e:
            log(f"任务执行框架异常: {e}")
            # 框架级异常也要把任务标记失败，避免永远卡在 running
            if claimed:
                try:
                    requests.post(
                        f"{args.server.rstrip('/')}/api/worker/tasks/{body['task_id']}/finish",
                        headers={"X-Worker-Token": args.token},
                        data={"status": "failed", "error": f"worker 框架异常: {e}"}, timeout=60)
                except Exception:
                    pass
        if not claimed and args.once:
            log("无待处理任务")
            break
        time.sleep(args.interval if not (claimed and args.once) else 0)


if __name__ == "__main__":
    main()
