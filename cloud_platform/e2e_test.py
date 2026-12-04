"""e2e_test.py — 平台端到端联调脚本（配合 worker --mock）"""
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
    """注册或登录，返回 token（测试可重复运行）"""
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

    # 1. 注册 + 重复注册应 409
    r = requests.post(f"{BASE}/api/auth/register",
                      data={"email": "e2e@test.com", "password": "password123"})
    token_fresh = r.status_code == 200
    check("注册", token_fresh or r.json().get("detail") == "该邮箱已注册", r.text)
    r2 = requests.post(f"{BASE}/api/auth/register",
                       data={"email": "e2e@test.com", "password": "password123"})
    check("重复注册返回 409", r2.status_code == 409, r2.text)

    # 2. 登录错误密码应 401；正确密码成功
    r = requests.post(f"{BASE}/api/auth/login",
                      data={"email": "e2e@test.com", "password": "wrongpass1"})
    check("错误密码 401", r.status_code == 401, r.text)
    token = ensure_user("e2e@test.com", "password123")
    auth = {"Authorization": "Bearer " + token}

    # 0. 清理历史残留任务，保证测试确定性
    for t in requests.get(f"{BASE}/api/tasks", headers=auth).json():
        if t["status"] != "running":
            requests.delete(f"{BASE}/api/tasks/{t['id']}", headers=auth)

    # 3. 未登录访问任务列表应 401
    r = requests.get(f"{BASE}/api/tasks")
    check("未登录 401", r.status_code == 401, r.text)

    # 4. 创建任务（2 个基因组 + 校准文件）
    files = [("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain")),
             ("genomes", ("SYN2.fna", make_fasta("SYN2"), "text/plain"))]
    cal = b"#Type\tTargets\tCalibration\noutgroup\tSYN2\t\nroot\troot\t>1<60\n"
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "E2E联调", "threads": "4", "stop_at": "1",
                            "skip_eggnog": "true", "outgroup": "SYN2",
                            "run_analysis": "false"},
                      files=files + [("calibration", ("calibration.tsv", cal, "text/plain"))])
    check("创建任务", r.status_code == 200, r.text)
    task_id = r.json()["task_id"]

    # 5. 任务出现在列表中且状态 pending
    r = requests.get(f"{BASE}/api/tasks", headers=auth)
    row = next(t for t in r.json() if t["id"] == task_id)
    check("列表含新任务 pending", row["status"] == "pending", str(row))

    # 6. 用户 A 看不到用户 B 的任务
    other_token = ensure_user("e2e-other@test.com", "password123")
    other_auth = {"Authorization": "Bearer " + other_token}
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=other_auth)
    check("跨用户隔离 404", r.status_code == 404, r.text)

    # 7. worker token 错误应 401
    r = requests.post(f"{BASE}/api/worker/claim",
                      headers={"X-Worker-Token": "bad"}, data={"worker_id": "x"})
    check("worker 错误 token 401", r.status_code == 401, r.text)

    # 7.5 单步模式 + metadata 上传
    meta_csv = b"Genome,Is_Rep\nSYN1,1\nSYN2,0\n"
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "单步联调", "threads": "4", "stop_at": "0",
                            "only_step": "41"},
                      files=[("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain")),
                             ("metadata", ("metadata.csv", meta_csv, "text/plain"))])
    check("创建单步任务", r.status_code == 200, r.text)
    only_task = r.json()["task_id"]
    r = requests.get(f"{BASE}/api/tasks/{only_task}", headers=auth)
    p = r.json()["params"]
    check("单步参数入库", p["only_step"] == 41 and p["stop_at"] == 0
          and p["has_metadata"], str(p))
    r = requests.post(f"{BASE}/api/tasks", headers=auth,
                      data={"name": "bad", "only_step": "99"},
                      files=[("genomes", ("SYN1.fna", make_fasta("SYN1"), "text/plain"))])
    check("非法单步编号 400", r.status_code == 400, r.text)

    # build_cmd 单元验证：--only 与 --metadata 正确进入命令行
    from worker import build_cmd
    cmd = build_cmd(Path(".") / "x", {"params": p}, Path("in"), Path("run"))
    check("build_cmd 含 --only 41", "--only" in cmd and cmd[cmd.index("--only") + 1] == "41", str(cmd))
    check("build_cmd 含 --metadata", str(Path("in") / "metadata.csv") in " ".join(cmd), str(cmd))
    requests.delete(f"{BASE}/api/tasks/{only_task}", headers=auth)

    print("-- 启动 mock worker（--once）--")
    import subprocess
    wt = open("data/worker_token.txt").read().strip()
    wr = subprocess.run(
        [sys.executable, "worker.py", "--server", BASE, "--token", wt,
         "--repo", "..", "--workdir", "./data/jobs_test", "--worker-id", "e2e",
         "--once", "--mock"],
        capture_output=True, text=True, timeout=300, encoding="utf-8", errors="replace")
    print(wr.stdout[-1500:] if wr.stdout else "", wr.stderr[-500:] if wr.stderr else "")

    # 8. 任务变为 succeeded 且有日志
    time.sleep(1)
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=auth)
    t = r.json()
    check("任务成功", t["status"] == "succeeded", str(t["status"]) + " / " + str(t.get("error")))
    check("日志已上传", "[mock] all done" in t.get("log", ""), t.get("log", "")[-300:])
    check("结果 zip 存在", t["has_results"], "")

    # 9. 下载结果 zip 并校验内容
    r = requests.get(f"{BASE}/api/tasks/{task_id}/results", headers=auth)
    check("下载结果 200", r.status_code == 200, str(r.status_code))
    with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
        names = zf.namelist()
    check("zip 含 summary.txt", any(n.endswith("summary.txt") for n in names), str(names))

    # 10. 删除任务
    r = requests.delete(f"{BASE}/api/tasks/{task_id}", headers=auth)
    check("删除任务", r.status_code == 200, r.text)
    r = requests.get(f"{BASE}/api/tasks/{task_id}", headers=auth)
    check("删除后 404", r.status_code == 404, r.text)

    print(f"\n结果: {ok} 通过 / {fail} 失败")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
