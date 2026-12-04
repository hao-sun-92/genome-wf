#!/usr/bin/env python
"""server.py — genome-wf 在线任务平台后端（单机版，可平移上云）

职责：
  1. 用户注册/登录（邮箱 + PBKDF2 密码，HMAC 签名 token）
  2. 任务队列：创建任务、上传基因组、领取（原子）、日志追加、结果回传
  3. Worker 认证（共享 token，见 data/worker_token.txt）
  4. 托管 static/ 前端

运行:  python server.py [--port 8800] [--host 0.0.0.0]
数据:  data/app.db (SQLite) + data/tasks/<task_id>/ (输入/日志/结果)
"""
import argparse
import base64
import hashlib
import hmac
import json
import os
import secrets
import shutil
import sqlite3
import threading
import time
import uuid
import zipfile
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import uvicorn
from fastapi import Depends, FastAPI, File, Form, Header, HTTPException, UploadFile
from fastapi.responses import FileResponse, JSONResponse, PlainTextResponse
from fastapi.staticfiles import StaticFiles

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
TASKS_DIR = DATA_DIR / "tasks"
DB_PATH = DATA_DIR / "app.db"
SECRET_PATH = DATA_DIR / "secret_key.txt"
WORKER_TOKEN_PATH = DATA_DIR / "worker_token.txt"

TOKEN_TTL = 7 * 24 * 3600          # 登录态 7 天
HEARTBEAT_TIMEOUT = 30 * 60        # worker 失联判定
MAX_FILE_BYTES = 200 * 1024 * 1024  # 单文件 200MB
MAX_FILES = 100
GENOME_EXTS = {".fa", ".fna", ".fasta", ".faa", ".fas"}
LOG_TAIL_BYTES = 512 * 1024

app = FastAPI(title="genome-wf platform")


# ---------------------------------------------------------------- 基础设施
def utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def db() -> sqlite3.Connection:
    conn = sqlite3.connect(DB_PATH, timeout=30)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    return conn


@contextmanager
def tx():
    """原子事务（任务领取等需要互斥的操作）"""
    conn = db()
    try:
        conn.execute("BEGIN IMMEDIATE")
        yield conn
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


def _load_or_create_secret() -> bytes:
    DATA_DIR.mkdir(exist_ok=True)
    if SECRET_PATH.exists():
        return SECRET_PATH.read_text().strip().encode()
    key = secrets.token_urlsafe(48)
    SECRET_PATH.write_text(key)
    return key.encode()


SECRET_KEY = _load_or_create_secret()


def _load_or_create_worker_token() -> str:
    DATA_DIR.mkdir(exist_ok=True)
    if WORKER_TOKEN_PATH.exists():
        return WORKER_TOKEN_PATH.read_text().strip()
    token = secrets.token_urlsafe(32)
    WORKER_TOKEN_PATH.write_text(token)
    return token


def init_db() -> None:
    DATA_DIR.mkdir(exist_ok=True)
    TASKS_DIR.mkdir(exist_ok=True)
    with db() as conn:
        conn.executescript(
            """
            CREATE TABLE IF NOT EXISTS users (
                id         INTEGER PRIMARY KEY AUTOINCREMENT,
                email      TEXT UNIQUE NOT NULL,
                pw_hash    TEXT NOT NULL,
                salt       TEXT NOT NULL,
                created_at TEXT NOT NULL
            );
            CREATE TABLE IF NOT EXISTS tasks (
                id           TEXT PRIMARY KEY,
                user_id      INTEGER NOT NULL REFERENCES users(id),
                name         TEXT NOT NULL,
                params       TEXT NOT NULL DEFAULT '{}',
                status       TEXT NOT NULL DEFAULT 'draft',
                error        TEXT,
                worker       TEXT,
                created_at   TEXT NOT NULL,
                started_at   TEXT,
                finished_at  TEXT,
                heartbeat_at TEXT
            );
            CREATE TABLE IF NOT EXISTS task_files (
                id         INTEGER PRIMARY KEY AUTOINCREMENT,
                task_id    TEXT NOT NULL REFERENCES tasks(id) ON DELETE CASCADE,
                filename   TEXT NOT NULL,
                size       INTEGER NOT NULL,
                kind       TEXT NOT NULL DEFAULT 'genome'
            );
            CREATE INDEX IF NOT EXISTS idx_tasks_user ON tasks(user_id, status);
            CREATE INDEX IF NOT EXISTS idx_tasks_status ON tasks(status);
            """
        )


# ---------------------------------------------------------------- 密码与 token
def hash_password(password: str, salt: str) -> str:
    return hashlib.pbkdf2_hmac(
        "sha256", password.encode(), salt.encode(), 200_000
    ).hex()


def sign(payload: str) -> str:
    mac = hmac.new(SECRET_KEY, payload.encode(), hashlib.sha256).digest()
    return base64.urlsafe_b64encode(mac).decode().rstrip("=")


def make_token(user_id: int, email: str) -> str:
    exp = int(time.time()) + TOKEN_TTL
    payload = base64.urlsafe_b64encode(
        json.dumps({"uid": user_id, "email": email, "exp": exp}).encode()
    ).decode().rstrip("=")
    return f"{payload}.{sign(payload)}"


def parse_token(token: str) -> dict | None:
    try:
        payload, sig = token.rsplit(".", 1)
        if sign(payload) != sig:
            return None
        pad = "=" * (-len(payload) % 4)
        data = json.loads(base64.urlsafe_b64decode(payload + pad))
        if data.get("exp", 0) < time.time():
            return None
        return data
    except Exception:
        return None


def current_user(authorization: str = Header(default="")) -> dict:
    if not authorization.startswith("Bearer "):
        raise HTTPException(401, "未登录")
    data = parse_token(authorization[7:])
    if not data:
        raise HTTPException(401, "登录已过期，请重新登录")
    return {"uid": data["uid"], "email": data["email"]}


def require_worker(x_worker_token: str = Header(default="")) -> None:
    if not x_worker_token or x_worker_token != _load_or_create_worker_token():
        raise HTTPException(401, "worker token 无效")


def task_dir(task_id: str) -> Path:
    d = TASKS_DIR / task_id
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_task_checked(task_id: str, user: dict) -> sqlite3.Row:
    with db() as conn:
        row = conn.execute(
            "SELECT * FROM tasks WHERE id=? AND user_id=?", (task_id, user["uid"])
        ).fetchone()
    if not row:
        raise HTTPException(404, "任务不存在")
    return row


# ---------------------------------------------------------------- 用户接口
@app.post("/api/auth/register")
def register(email: str = Form(...), password: str = Form(...)):
    email = email.strip().lower()
    if "@" not in email or len(email) > 254:
        raise HTTPException(400, "邮箱格式不正确")
    if len(password) < 8:
        raise HTTPException(400, "密码至少 8 位")
    salt = secrets.token_hex(16)
    pw_hash = hash_password(password, salt)
    try:
        with db() as conn:
            conn.execute(
                "INSERT INTO users(email, pw_hash, salt, created_at) VALUES(?,?,?,?)",
                (email, pw_hash, salt, utcnow()),
            )
    except sqlite3.IntegrityError:
        raise HTTPException(409, "该邮箱已注册")
    with db() as conn:
        row = conn.execute("SELECT id FROM users WHERE email=?", (email,)).fetchone()
    return {"token": make_token(row["id"], email), "email": email}


@app.post("/api/auth/login")
def login(email: str = Form(...), password: str = Form(...)):
    email = email.strip().lower()
    with db() as conn:
        row = conn.execute("SELECT * FROM users WHERE email=?", (email,)).fetchone()
    if not row or hash_password(password, row["salt"]) != row["pw_hash"]:
        raise HTTPException(401, "邮箱或密码错误")
    return {"token": make_token(row["id"], email), "email": email}


@app.get("/api/me")
def me(user: dict = Depends(current_user)):
    return {"uid": user["uid"], "email": user["email"]}


# ---------------------------------------------------------------- 任务接口（用户）
@app.post("/api/tasks")
def create_task(
    name: str = Form(...),
    threads: int = Form(8),
    stop_at: int = Form(0),
    only_step: int = Form(0),
    skip_eggnog: bool = Form(False),
    skip_rgi: bool = Form(False),
    skip_antismash: bool = Form(False),
    run_analysis: bool = Form(False),
    outgroup: str = Form(""),
    calibration: UploadFile | None = File(None),
    metadata: UploadFile | None = File(None),
    genomes: list[UploadFile] = File(...),
    user: dict = Depends(current_user),
):
    name = name.strip()[:100] or "未命名任务"
    if not 1 <= threads <= 128:
        raise HTTPException(400, "线程数须在 1-128 之间")
    if not 0 <= stop_at <= 11:
        raise HTTPException(400, "stop_at 须在 0-11 之间")
    # 单步模式：与 genome_wf.py --only 支持的步骤保持一致
    ONLY_STEPS = {1, 2, 3, 4, 5, 6, 7, 8, 12, 41, 42, 43, 44, 55, 65, 91, 92, 93}
    if only_step and only_step not in ONLY_STEPS:
        raise HTTPException(400, f"不支持的单步编号 {only_step}，可选: {sorted(ONLY_STEPS)}")
    if len(genomes) > MAX_FILES:
        raise HTTPException(400, f"基因组文件最多 {MAX_FILES} 个")

    task_id = uuid.uuid4().hex[:12]
    tdir = task_dir(task_id)
    input_dir = tdir / "input"
    input_dir.mkdir(exist_ok=True)

    saved = 0
    for f in genomes:
        fname = Path(f.filename or "").name
        ext = Path(fname).suffix.lower()
        if ext not in GENOME_EXTS:
            raise HTTPException(400, f"不支持的文件类型: {fname}（仅支持 fasta）")
        dest = input_dir / fname
        size = 0
        with dest.open("wb") as out:
            while chunk := f.file.read(1024 * 1024):
                size += len(chunk)
                if size > MAX_FILE_BYTES:
                    out.close()
                    dest.unlink()
                    raise HTTPException(400, f"文件超过 {MAX_FILE_BYTES // (1024**2)}MB: {fname}")
                out.write(chunk)
        if size == 0:
            dest.unlink()
            raise HTTPException(400, f"空文件: {fname}")
        saved += 1

    if calibration is not None and calibration.filename:
        cal_dest = input_dir / "calibration.tsv"
        size = 0
        with cal_dest.open("wb") as out:
            while chunk := calibration.file.read(1024 * 1024):
                size += len(chunk)
                if size > 5 * 1024 * 1024:
                    raise HTTPException(400, "校准文件超过 5MB")
                out.write(chunk)
        if not size:
            cal_dest.unlink()

    if metadata is not None and metadata.filename:
        meta_dest = input_dir / "metadata.csv"
        size = 0
        with meta_dest.open("wb") as out:
            while chunk := metadata.file.read(1024 * 1024):
                size += len(chunk)
                if size > 5 * 1024 * 1024:
                    raise HTTPException(400, "metadata 文件超过 5MB")
                out.write(chunk)
        if not size:
            meta_dest.unlink()

    params = {
        "threads": threads,
        "stop_at": 0 if only_step else stop_at,
        "only_step": only_step,
        "skip_eggnog": skip_eggnog,
        "skip_rgi": skip_rgi,
        "skip_antismash": skip_antismash,
        "run_analysis": run_analysis,
        "outgroup": outgroup.strip(),
        "has_calibration": bool((input_dir / "calibration.tsv").exists()),
        "has_metadata": bool((input_dir / "metadata.csv").exists()),
        "genome_count": saved,
    }
    with db() as conn:
        conn.execute(
            "INSERT INTO tasks(id, user_id, name, params, status, created_at) "
            "VALUES(?,?,?,?, 'pending', ?)",
            (task_id, user["uid"], name, json.dumps(params, ensure_ascii=False), utcnow()),
        )
        for f in genomes:
            conn.execute(
                "INSERT INTO task_files(task_id, filename, size) VALUES(?,?,?)",
                (task_id, Path(f.filename or "").name, (input_dir / Path(f.filename or "").name).stat().st_size),
            )
    return {"task_id": task_id, "genome_count": saved}


@app.get("/api/tasks")
def list_tasks(user: dict = Depends(current_user)):
    with db() as conn:
        rows = conn.execute(
            "SELECT id, name, status, params, error, created_at, started_at, finished_at "
            "FROM tasks WHERE user_id=? ORDER BY created_at DESC LIMIT 200",
            (user["uid"],),
        ).fetchall()
    return [dict(r) for r in rows]


@app.get("/api/tasks/{task_id}")
def task_detail(task_id: str, user: dict = Depends(current_user)):
    row = get_task_checked(task_id, user)
    out = dict(row)
    out["params"] = json.loads(row["params"])
    log_file = task_dir(task_id) / "run.log"
    if log_file.exists():
        data = log_file.read_bytes()[-LOG_TAIL_BYTES:]
        out["log"] = data.decode("utf-8", errors="replace")
        out["log_truncated"] = log_file.stat().st_size > LOG_TAIL_BYTES
    else:
        out["log"] = ""
        out["log_truncated"] = False
    out["has_results"] = (task_dir(task_id) / "results.zip").exists()
    with db() as conn:
        files = conn.execute(
            "SELECT filename, size FROM task_files WHERE task_id=?", (task_id,)
        ).fetchall()
    out["files"] = [dict(f) for f in files]
    return out


@app.get("/api/tasks/{task_id}/results")
def download_results(task_id: str, user: dict = Depends(current_user)):
    get_task_checked(task_id, user)
    zip_path = task_dir(task_id) / "results.zip"
    if not zip_path.exists():
        raise HTTPException(404, "结果尚未生成")
    return FileResponse(zip_path, filename=f"genome_wf_{task_id}.zip")


@app.delete("/api/tasks/{task_id}")
def delete_task(task_id: str, user: dict = Depends(current_user)):
    row = get_task_checked(task_id, user)
    if row["status"] == "running":
        raise HTTPException(400, "任务运行中，无法删除")
    with db() as conn:
        conn.execute("DELETE FROM tasks WHERE id=?", (task_id,))
    shutil.rmtree(task_dir(task_id), ignore_errors=True)
    return {"ok": True}


# ---------------------------------------------------------------- Worker 接口
@app.post("/api/worker/claim", status_code=200)
def worker_claim(worker: None = Depends(require_worker), worker_id: str = Form("anon")):
    """原子领取一个 pending 任务；无任务返回 204"""
    with tx() as conn:
        row = conn.execute(
            "SELECT id, params FROM tasks WHERE status='pending' "
            "ORDER BY created_at LIMIT 1"
        ).fetchone()
        if not row:
            return JSONResponse(status_code=204, content=None)
        conn.execute(
            "UPDATE tasks SET status='running', worker=?, started_at=?, heartbeat_at=? "
            "WHERE id=?",
            (worker_id, utcnow(), utcnow(), row["id"]),
        )
        files = [r["filename"] for r in conn.execute(
            "SELECT filename FROM task_files WHERE task_id=?", (row["id"],)
        ).fetchall()]
    return {"task_id": row["id"], "params": json.loads(row["params"]), "files": files}


def _worker_task_exists(task_id: str) -> bool:
    with db() as conn:
        return conn.execute("SELECT 1 FROM tasks WHERE id=?", (task_id,)).fetchone() is not None


@app.post("/api/worker/tasks/{task_id}/log")
def worker_log(
    task_id: str,
    lines: list[str] = Form(...),
    worker: None = Depends(require_worker),
):
    if not _worker_task_exists(task_id):
        raise HTTPException(404, "任务不存在")
    log_file = task_dir(task_id) / "run.log"
    with log_file.open("a", encoding="utf-8") as f:
        for line in lines:
            f.write(line + "\n")
    with db() as conn:
        conn.execute("UPDATE tasks SET heartbeat_at=? WHERE id=?", (utcnow(), task_id))
    return {"ok": True, "received": len(lines)}


@app.post("/api/worker/tasks/{task_id}/finish")
def worker_finish(
    task_id: str,
    status: str = Form(...),
    error: str = Form(""),
    results: UploadFile | None = File(None),
    worker: None = Depends(require_worker),
):
    if status not in ("succeeded", "failed"):
        raise HTTPException(400, "status 须为 succeeded/failed")
    if not _worker_task_exists(task_id):
        raise HTTPException(404, "任务不存在")
    if results is not None and status == "succeeded":
        dest = task_dir(task_id) / "results.zip"
        with dest.open("wb") as out:
            while chunk := results.file.read(1024 * 1024):
                out.write(chunk)
    with db() as conn:
        conn.execute(
            "UPDATE tasks SET status=?, error=?, finished_at=?, heartbeat_at=? WHERE id=?",
            (status, error[:2000] or None, utcnow(), utcnow(), task_id),
        )
    return {"ok": True}


@app.get("/api/tasks/{task_id}/files/{filename}")
def download_input(
    task_id: str,
    filename: str,
    x_worker_token: str = Header(default=""),
    authorization: str = Header(default=""),
):
    """下载输入文件：worker token 或任务所有者均可"""
    is_worker = x_worker_token and x_worker_token == _load_or_create_worker_token()
    if is_worker:
        if not _worker_task_exists(task_id):
            raise HTTPException(404, "任务不存在")
    else:
        if not authorization.startswith("Bearer "):
            raise HTTPException(401, "未授权")
        data = parse_token(authorization[7:])
        if not data:
            raise HTTPException(401, "登录已过期")
        get_task_checked(task_id, {"uid": data["uid"]})
    safe = Path(filename).name
    path = task_dir(task_id) / "input" / safe
    if not path.exists():
        raise HTTPException(404, "文件不存在")
    return FileResponse(path, filename=safe)


# ---------------------------------------------------------------- 看护线程
def sweeper():
    """将 worker 失联的 running 任务标记为 failed"""
    while True:
        time.sleep(120)
        try:
            cutoff = datetime.now(timezone.utc).timestamp() - HEARTBEAT_TIMEOUT
            cutoff_iso = datetime.fromtimestamp(cutoff, timezone.utc).isoformat(timespec="seconds")
            with tx() as conn:
                stale = conn.execute(
                    "SELECT id FROM tasks WHERE status='running' AND "
                    "(heartbeat_at IS NULL OR heartbeat_at < ?)",
                    (cutoff_iso,),
                ).fetchall()
                for r in stale:
                    conn.execute(
                        "UPDATE tasks SET status='failed', error='worker 失联超时', "
                        "finished_at=? WHERE id=?",
                        (utcnow(), r["id"]),
                    )
        except Exception:
            pass


@app.on_event("startup")
def on_startup():
    init_db()
    threading.Thread(target=sweeper, daemon=True).start()


# ---------------------------------------------------------------- 静态前端
@app.get("/healthz")
def healthz():
    return {"ok": True}


static_dir = BASE_DIR / "static"
if static_dir.exists():
    app.mount("/", StaticFiles(directory=str(static_dir), html=True), name="static")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8800)
    args = parser.parse_args()
    init_db()
    print(f"worker token: {_load_or_create_worker_token()}")
    print(f"  (也保存在 {WORKER_TOKEN_PATH})")
    uvicorn.run(app, host=args.host, port=args.port)
