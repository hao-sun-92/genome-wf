#!/usr/bin/env python
"""server.py — genome-wf online task platform backend (single-machine edition, cloud-portable)

Responsibilities:
  1. User registration/login (email + PBKDF2 password, HMAC-signed token)
  2. Task queue: create tasks, upload genomes, claim (atomic), append logs, upload results
  3. Worker authentication (shared token, see data/worker_token.txt)
  4. Serve the static/ front end

Run:   python server.py [--port 8800] [--host 0.0.0.0]
Data:  data/app.db (SQLite) + data/tasks/<task_id>/ (inputs/logs/results)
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

TOKEN_TTL = 7 * 24 * 3600          # login session lasts 7 days
HEARTBEAT_TIMEOUT = 30 * 60        # worker lost-contact threshold
MAX_FILE_BYTES = 200 * 1024 * 1024  # 200MB per file
MAX_FILES = 100
GENOME_EXTS = {".fa", ".fna", ".fasta", ".faa", ".fas"}
LOG_TAIL_BYTES = 512 * 1024

app = FastAPI(title="genome-wf platform")


# ---------------------------------------------------------------- infrastructure
def utcnow() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def db() -> sqlite3.Connection:
    conn = sqlite3.connect(DB_PATH, timeout=30)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    return conn


@contextmanager
def tx():
    """Atomic transaction (for mutually exclusive operations such as task claiming)"""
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


# ---------------------------------------------------------------- password & token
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
        raise HTTPException(401, "not logged in")
    data = parse_token(authorization[7:])
    if not data:
        raise HTTPException(401, "session expired, please log in again")
    return {"uid": data["uid"], "email": data["email"]}


def require_worker(x_worker_token: str = Header(default="")) -> None:
    if not x_worker_token or x_worker_token != _load_or_create_worker_token():
        raise HTTPException(401, "invalid worker token")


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
        raise HTTPException(404, "task not found")
    return row


# ---------------------------------------------------------------- user endpoints
@app.post("/api/auth/register")
def register(email: str = Form(...), password: str = Form(...)):
    email = email.strip().lower()
    if "@" not in email or len(email) > 254:
        raise HTTPException(400, "invalid email format")
    if len(password) < 8:
        raise HTTPException(400, "password must be at least 8 characters")
    salt = secrets.token_hex(16)
    pw_hash = hash_password(password, salt)
    try:
        with db() as conn:
            conn.execute(
                "INSERT INTO users(email, pw_hash, salt, created_at) VALUES(?,?,?,?)",
                (email, pw_hash, salt, utcnow()),
            )
    except sqlite3.IntegrityError:
        raise HTTPException(409, "This email is already registered")
    with db() as conn:
        row = conn.execute("SELECT id FROM users WHERE email=?", (email,)).fetchone()
    return {"token": make_token(row["id"], email), "email": email}


@app.post("/api/auth/login")
def login(email: str = Form(...), password: str = Form(...)):
    email = email.strip().lower()
    with db() as conn:
        row = conn.execute("SELECT * FROM users WHERE email=?", (email,)).fetchone()
    if not row or hash_password(password, row["salt"]) != row["pw_hash"]:
        raise HTTPException(401, "invalid email or password")
    return {"token": make_token(row["id"], email), "email": email}


@app.get("/api/me")
def me(user: dict = Depends(current_user)):
    return {"uid": user["uid"], "email": user["email"]}


# ---------------------------------------------------------------- task endpoints (user)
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
    name = name.strip()[:100] or "Untitled task"
    if not 1 <= threads <= 128:
        raise HTTPException(400, "threads must be between 1 and 128")
    if not 0 <= stop_at <= 11:
        raise HTTPException(400, "stop_at must be between 0 and 11")
    # single-step mode: keep in sync with the steps supported by genome_wf.py --only
    ONLY_STEPS = {1, 2, 3, 4, 5, 6, 7, 8, 12, 41, 42, 43, 44, 55, 65, 91, 92, 93}
    if only_step and only_step not in ONLY_STEPS:
        raise HTTPException(400, f"unsupported single-step number {only_step}; choices: {sorted(ONLY_STEPS)}")
    if len(genomes) > MAX_FILES:
        raise HTTPException(400, f"at most {MAX_FILES} genome files")

    task_id = uuid.uuid4().hex[:12]
    tdir = task_dir(task_id)
    input_dir = tdir / "input"
    input_dir.mkdir(exist_ok=True)

    saved = 0
    for f in genomes:
        fname = Path(f.filename or "").name
        ext = Path(fname).suffix.lower()
        if ext not in GENOME_EXTS:
            raise HTTPException(400, f"unsupported file type: {fname} (fasta only)")
        dest = input_dir / fname
        size = 0
        with dest.open("wb") as out:
            while chunk := f.file.read(1024 * 1024):
                size += len(chunk)
                if size > MAX_FILE_BYTES:
                    out.close()
                    dest.unlink()
                    raise HTTPException(400, f"file exceeds {MAX_FILE_BYTES // (1024**2)}MB: {fname}")
                out.write(chunk)
        if size == 0:
            dest.unlink()
            raise HTTPException(400, f"empty file: {fname}")
        saved += 1

    if calibration is not None and calibration.filename:
        cal_dest = input_dir / "calibration.tsv"
        size = 0
        with cal_dest.open("wb") as out:
            while chunk := calibration.file.read(1024 * 1024):
                size += len(chunk)
                if size > 5 * 1024 * 1024:
                    raise HTTPException(400, "calibration file exceeds 5MB")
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
                    raise HTTPException(400, "metadata file exceeds 5MB")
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
        raise HTTPException(404, "results not generated yet")
    return FileResponse(zip_path, filename=f"genome_wf_{task_id}.zip")


@app.delete("/api/tasks/{task_id}")
def delete_task(task_id: str, user: dict = Depends(current_user)):
    row = get_task_checked(task_id, user)
    if row["status"] == "running":
        raise HTTPException(400, "task is running; cannot delete")
    with db() as conn:
        conn.execute("DELETE FROM tasks WHERE id=?", (task_id,))
    shutil.rmtree(task_dir(task_id), ignore_errors=True)
    return {"ok": True}


# ---------------------------------------------------------------- worker endpoints
@app.post("/api/worker/claim", status_code=200)
def worker_claim(worker: None = Depends(require_worker), worker_id: str = Form("anon")):
    """Atomically claim one pending task; returns 204 when no task is available"""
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
        raise HTTPException(404, "task not found")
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
        raise HTTPException(400, "status must be succeeded/failed")
    if not _worker_task_exists(task_id):
        raise HTTPException(404, "task not found")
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
    """Download an input file: worker token or task owner, both allowed"""
    is_worker = x_worker_token and x_worker_token == _load_or_create_worker_token()
    if is_worker:
        if not _worker_task_exists(task_id):
            raise HTTPException(404, "task not found")
    else:
        if not authorization.startswith("Bearer "):
            raise HTTPException(401, "unauthorized")
        data = parse_token(authorization[7:])
        if not data:
            raise HTTPException(401, "session expired")
        get_task_checked(task_id, {"uid": data["uid"]})
    safe = Path(filename).name
    path = task_dir(task_id) / "input" / safe
    if not path.exists():
        raise HTTPException(404, "file not found")
    return FileResponse(path, filename=safe)


# ---------------------------------------------------------------- watchdog thread
def sweeper():
    """Mark running tasks whose worker has lost contact as failed"""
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
                        "UPDATE tasks SET status='failed', error='worker heartbeat timeout', "
                        "finished_at=? WHERE id=?",
                        (utcnow(), r["id"]),
                    )
        except Exception:
            pass


@app.on_event("startup")
def on_startup():
    init_db()
    threading.Thread(target=sweeper, daemon=True).start()


# ---------------------------------------------------------------- static front end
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
    print(f"  (also saved at {WORKER_TOKEN_PATH})")
    uvicorn.run(app, host=args.host, port=args.port)
