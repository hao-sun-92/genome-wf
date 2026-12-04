"""e2e_test.py — platform end-to-end integration test script (works with worker --mock)"""
import io
import sys
import time
import zipfile
from pathlib import Path

import requests

BASE = "http://127.0.0.1:8800"


def make_fasta(name: str, n_genes: int = 20) -> bytes:
    lines = [f">{name} synthetic genome"]
    seq = ("ATGAAAGTTTTAGGAGG" * 200)[:6000]
    return ("\n".join([lines[0]] + [seq[i:i+70] for i in range(0, len(seq), 70)]),
            ).__getitem__(0).encode()


def ensure_user(email: str, password: str) -> str:
    """Register or log in, return the token (the test is rerunnable)"""
    r = requests.post(f"{BASE}/api/auth/register",
                      data={"email": email, "password": password})
    if r.status_code == 200:
        return r.json()["token"]
    r = requests.post(f"{BASE}/api/auth/login",
                      data={"email": email, "password": password})
    r.raise_for_status()
    return r.json()["token"]


def main() -> int:
    ok = fail = 0
    def check(name: str, cond: bool, detail: str = ""):
        nonlocal ok, fail
        print(("✔" if cond else "✖"), name, detail if not cond else "")
        ok, fail = ok + cond, fail + (not cond)

    # 1. register + duplicate registration should return 409
    r = requests.post(f"{BASE}/api/auth/register",
                      data={"email": "e2e@test.com", "password": "password123"})
    token_fresh = r.status_code == 200
    check("register", token_fresh or r.json().get("detail") == "This email is already registered", r.text)
    r2 = requests.post(f"{BASE}/api/auth/register",
                       data={"email": "e2e@test.com", "password": "password123"})
    check("duplicate registration returns 409", r2.status_code == 409, r2.text)

    # 2. login with wrong password should 401; correct password succeeds
    r = requests.post(f"{BASE}/api/auth/login",
                      data={"email": "e2e@test.com", "password": "wrongpass1"})
    check("wrong password 401", r.status_code == 401, r.text)
    token = ensure_user("e2e@test.com", "password123")
    auth = {"Authorization": "Bearer " + token}

    # 0. clean up leftover tasks from previous runs to keep the test deterministic
    for t in requests.get(f"{BASE}/api/tasks", headers=auth).json():
        if t["status"] != "running":
            requests.delete(f"{BASE}/api/tasks/{t['id']}", headers=auth)

    # 3. accessing the task list without login should 401
    r = requests.get(f"{BASE}/api/tasks")
    check("no login 401", r.status_code == 401, r.text)

    # 4. create task (2 genomes + calibration file)
    files = [("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain")),
             ("genomes", ("SYN2.fna", make_fasta("SYN2"), "text/plain"))]
    cal = b"#Type\tTargets\tCalibration\noutgroup\tSYN2\t\nroot\troot\t>1<60\n"
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "E2E integration", "threads": "4", "stop_at": "1",
                            "skip_eggnog": "true", "outgroup": "SYN2",
                            "run_analysis": "false"},
                      files=files + [("calibration", ("calibration.tsv", cal, "text/plain"))])
    check("create task", r.status_code == 200, r.text)
    task_id = r.json()["task_id"]

    # 5. the task appears in the list with status pending
    r = requests.get(f"{BASE}/api/tasks", headers=auth)
    row = next(t for t in r.json() if t["id"] == task_id)
    check("list contains new task pending", row["status"] == "pending", str(row))

    # 6. user A cannot see user B's tasks
    other_token = ensure_user("e2e-other@test.com", "password123")
    other_auth = {"Authorization": "Bearer " + other_token}
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=other_auth)
    check("cross-user isolation 404", r.status_code == 404, r.text)

    # 7. a wrong worker token should 401
    r = requests.post(f"{BASE}/api/worker/claim",
                      headers={"X-Worker-Token": "bad"}, data={"worker_id": "x"})
    check("worker bad token 401", r.status_code == 401, r.text)

    # 7.5 single-step mode + metadata upload
    meta_csv = b"Genome,Is_Rep\nSYN1,1\nSYN2,0\n"
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "Single-step test", "threads": "4", "stop_at": "0",
                            "only_step": "41"},
                      files=[("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain")),
                             ("metadata", ("metadata.csv", meta_csv, "text/plain"))])
    check("create single-step task", r.status_code == 200, r.text)
    only_task = r.json()["task_id"]
    r = requests.get(f"{BASE}/api/tasks/{only_task}", headers=auth)
    p = r.json()["params"]
    check("single-step params persisted", p["only_step"] == 41 and p["stop_at"] == 0
          and p["has_metadata"], str(p))
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "bad", "only_step": "99"},
                      files=[("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain"))])
    check("invalid single-step number 400", r.status_code == 400, r.text)

    # build_cmd unit check: --only and --metadata enter the command line correctly
    from worker import build_cmd
    cmd = build_cmd(Path(".") / "x", {"params": p}, Path("in"), Path("run"))
    check("build_cmd contains --only 41", "--only" in cmd and cmd[cmd.index("--only") + 1] == "41", str(cmd))
    check("build_cmd contains --metadata", str(Path("in") / "metadata.csv") in " ".join(cmd), str(cmd))
    requests.delete(f"{BASE}/api/tasks/{only_task}", headers=auth)

    print("-- launching mock worker (--once) --")
    import subprocess
    wt = open("data/worker_token.txt").read().strip()
    wr = subprocess.run(
        [sys.executable, "worker.py", "--server", BASE, "--token", wt,
         "--repo", "..", "--workdir", "./data/jobs_test", "--worker-id", "e2e",
         "--once", "--mock"],
        capture_output=True, text=True, timeout=300, encoding="utf-8", errors="replace")
    print(wr.stdout[-1500:] if wr.stdout else "", wr.stderr[-500:] if wr.stderr else "")

    # 8. the task becomes succeeded and has logs
    time.sleep(1)
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=auth)
    t = r.json()
    check("task succeeded", t["status"] == "succeeded", str(t["status"]) + " / " + str(t.get("error")))
    check("log uploaded", "[mock] all done" in t.get("log", ""), t.get("log", "")[-300:])
    check("results zip exists", t["has_results"], "")

    # 9. download the results zip and verify contents
    r = requests.get(f"{BASE}/api/tasks/{task_id}/results", headers=auth)
    check("download results 200", r.status_code == 200, str(r.status_code))
    with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
        names = zf.namelist()
    check("zip contains summary.txt", any(n.endswith("summary.txt") for n in names), str(names))

    # 10. delete the task
    r = requests.delete(f"{BASE}/api/tasks/{task_id}", headers=auth)
    check("delete task", r.status_code == 200, r.text)
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=auth)
    check("after delete 404", r.status_code == 404, r.text)

    print(f"\nResult: {ok} passed / {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
