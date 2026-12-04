# -*- coding: utf-8 -*-
"""
app.py — 基因组流水线交互平台（本机版）

启动:  streamlit run webapp/app.py
三个页面:
  🚀 主流程   — 上传基因组 → genome_wf.py 全流程（质量评估/ANI/EggNOG/建树/分歧时间…）
  🔬 下游分析 — 选结果目录 → analysis_wf.py 模块化分析（论文附表/CAFE5/节点年龄/出图…）
  📁 结果浏览 — 浏览任意结果目录、预览表格、下载文件或整包 zip

定位: 本机单人使用，一个会话同时只运行一个任务。
"""
import os
import sys
import json
import time
import datetime

import streamlit as st
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wf_runner as W  # noqa: E402

# ---------------------------------------------------------------- 常量
HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
PY = sys.executable
JOBS_ROOT = os.path.join(HERE, "jobs")

st.set_page_config(page_title="基因组分析平台", page_icon="🧬",
                   layout="wide", initial_sidebar_state="expanded")

# ---------------------------------------------------------------- 会话状态默认值
_ss = st.session_state
_ss.setdefault("proc", None)          # 当前 Popen
_ss.setdefault("job_log", None)       # 当前日志路径
_ss.setdefault("job_meta", None)      # 当前任务元信息 dict
_ss.setdefault("results_dir", "")
_ss.setdefault("browse_dir", "")
_ss.setdefault("genus_defaults", {})

# ---------------------------------------------------------------- 侧边栏
with st.sidebar:
    st.title("🧬 基因组分析平台")
    page = st.radio("导航", ["🏠 首页", "🚀 主流程", "🔬 下游分析", "📁 结果浏览"],
                    label_visibility="collapsed")
    st.divider()
    scripts_dir = st.text_input("脚本目录", value=PROJECT, help="genome_wf.py / analysis_wf.py 所在目录")
    st.caption(f"Python: `{PY}`")

    # 当前任务状态
    proc = _ss.proc
    if proc is not None:
        alive = proc.poll() is None
        st.divider()
        meta = _ss.job_meta or {}
        st.markdown(f"**当前任务**: {meta.get('title', '?')}")
        st.markdown(f"状态: {'🟢 运行中' if alive else ('✅ 已完成' if proc.returncode == 0 else '❌ 失败 (' + str(proc.returncode) + ')')}")
        if st.button("清空当前任务记录", disabled=alive):
            _ss.proc = None
            _ss.job_meta = None
            st.rerun()

# ---------------------------------------------------------------- 工具函数

def new_job_dir(prefix):
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    d = os.path.join(JOBS_ROOT, f"{prefix}_{ts}")
    os.makedirs(d, exist_ok=True)
    return d


def save_uploads(files, dest_dir):
    """把上传的基因组/校准文件写入 dest_dir，返回保存的路径列表。"""
    os.makedirs(dest_dir, exist_ok=True)
    saved = []
    for f in files or []:
        p = os.path.join(dest_dir, f.name)
        with open(p, "wb") as fh:
            fh.write(f.getbuffer())
        saved.append(p)
    return saved


def check_environment():
    """首页环境体检：conda / Rscript / 关键 python 包。"""
    import shutil
    rows = []
    rows.append(("conda / mamba", "conda" if shutil.which("conda") or shutil.which("mamba") else "未找到（主流程各步骤需要）"))
    rows.append(("Rscript", "有" if shutil.which("Rscript") else "未找到（出图/节点年龄模块需要）"))
    for pkg in ("pandas", "openpyxl", "streamlit"):
        try:
            mod = __import__(pkg)
            rows.append((f"python 包 {pkg}", getattr(mod, "__version__", "已安装")))
        except ImportError:
            rows.append((f"python 包 {pkg}", "缺失"))
    return rows


def live_log_panel():
    """运行中的任务：实时滚动显示日志；结束后展示结果与下载。"""
    proc, log = _ss.proc, _ss.job_log
    meta = _ss.job_meta or {}
    if proc is None:
        return
    alive = proc.poll() is None
    st.subheader(f"任务: {meta.get('title', '')}")
    c1, c2, c3 = st.columns([2, 2, 2])
    c1.markdown(f"**状态**: {'🟢 运行中' if alive else ('✅ 成功' if proc.returncode == 0 else '❌ 失败')}")
    c2.markdown(f"**输出目录**: `{meta.get('out', '')}`")
    c3.markdown(f"**启动时间**: {meta.get('started', '')}")

    box = st.container(height=420)
    with box:
        st.code(W.tail_file(log, 80) or "（等待输出…）", language="text")

    if alive:
        time.sleep(1.5)
        st.rerun()

    # 结束后
    rc = proc.returncode
    if rc == 0:
        st.success("任务完成 ✔")
    else:
        st.error(f"任务失败（退出码 {rc}），请查看上方日志末尾定位报错。")
    out = meta.get("out", "")
    if out and os.path.isdir(out):
        st.divider()
        dl1, dl2 = st.columns(2)
        with dl1:
            if st.button("📦 打包整个输出目录为 zip"):
                zp = os.path.join(JOBS_ROOT, f"{meta.get('title','job')}_{int(time.time())}.zip")
                with st.spinner("打包中…"):
                    W.zip_dir(out, zp)
                with open(zp, "rb") as f:
                    st.download_button("下载 zip", f.read(),
                                       file_name=os.path.basename(zp),
                                       key=f"zip_{int(time.time())}")
        with dl2:
            recent = W.find_recent_outputs(out, hours=6, limit=40)
            if recent:
                pick = st.selectbox("最近生成的输出文件", ["（选择查看…）"] + recent,
                                    key=f"recent_{meta.get('started')}")
                if pick and pick != "（选择查看…）":
                    kind, payload = W.preview_file(pick)
                    if kind == "table":
                        st.dataframe(payload, height=300)
                    elif kind == "text":
                        st.code(payload[:60000], language="text")
                    else:
                        st.info("二进制文件，请用打包下载获取。")


def run_command(cmd, cwd, title, out):
    """启动子进程并登记任务。日志写入 webapp/jobs 工作区，绝不污染结果目录。"""
    log_dir = new_job_dir("log")
    log_path = os.path.join(log_dir, "run.log")
    _ss.proc = W.launch(cmd, cwd, log_path)
    _ss.job_log = log_path
    _ss.job_meta = {"title": title, "out": out,
                    "started": datetime.datetime.now().strftime("%H:%M:%S"),
                    "cmd": " ".join(cmd)}
    st.rerun()


def subprocess_run_capture(cmd, timeout=300):
    """前台运行命令并捕获输出（用于 --list 等短命令）。"""
    import subprocess as sp
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    try:
        r = sp.run(cmd, capture_output=True, text=True, encoding="utf-8",
                   errors="replace", timeout=timeout, env=env)
        return {"out": (r.stdout or "") + (r.stderr or ""), "rc": r.returncode}
    except Exception as e:
        return {"out": f"运行失败: {e}", "rc": -1}

# ================================================================ 首页
if page.startswith("🏠"):
    st.title("🏠 平台概览")
    st.markdown(
        "本平台把 **genome_wf.py（主流程）** 与 **analysis_wf.py（下游分析总成）** 封装为网页表单。"
        "定位是本机单人使用的交互前端，任务通过子进程调用 CLI 运行，"
        "所有参数与命令行版本一一对应。")
    st.divider()
    st.markdown("### 环境体检")
    for name, status in check_environment():
        icon = "✅" if status not in ("未找到（主流程各步骤需要）", "未找到（出图/节点年龄模块需要）", "缺失") else "⚠️"
        st.markdown(f"- {icon} **{name}**: {status}")
    st.info("提示: 主流程的质量评估/注释/建树等步骤依赖 conda 环境（genome_wf/genome_ov/genome_egg/"
            "genome_rgi/genome_antismash），请在已按 install.sh 建好环境的机器上运行主流程；"
            "下游分析的部分 python 模块与结果浏览不依赖 conda，可在任意机器使用。")

# ================================================================ 主流程
elif page.startswith("🚀"):
    st.title("🚀 主流程运行 (genome_wf.py)")
    st.markdown("上传基因组 FASTA（或填写本地输入目录），配置参数后一键运行全流程。")

    with st.expander("① 输入基因组", expanded=True):
        src_mode = st.radio("输入方式", ["上传文件", "本地目录"], horizontal=True)
        input_dir = None
        job_dir_holder = st.empty()
        if src_mode == "上传文件":
            ups = st.file_uploader("选择基因组 FASTA（.fna/.fasta/.fa，可多选）",
                                   type=["fna", "fasta", "fa"], accept_multiple_files=True)
            cal = st.file_uploader("（可选）化石校准文件 TSV", type=["tsv", "txt"])
            meta_f = st.file_uploader("（可选）metadata 表（csv/tsv）", type=["csv", "tsv"])
            if ups:
                jd = new_job_dir("input")
                saved = save_uploads(ups, os.path.join(jd, "input"))
                input_dir = os.path.join(jd, "input")
                if cal is not None:
                    cal_saved = save_uploads([cal], jd)
                    _ss["calibration_file"] = cal_saved[0]
                if meta_f is not None:
                    m_saved = save_uploads([meta_f], jd)
                    _ss["metadata"] = m_saved[0]
                st.success(f"已保存 {len(saved)} 个基因组 → `{input_dir}`")
            else:
                st.caption("尚未上传文件。")
        else:
            input_dir = st.text_input("本地基因组目录（包含 .fna 等文件）",
                                      value=_ss.get("wf_input_dir", ""))

    with st.expander("② 输出与基础参数", expanded=True):
        c1, c2 = st.columns(2)
        out_root = st.text_input("输出目录（留空自动创建 webapp/jobs/wf_时间戳/output）")
        threads = st.number_input("线程数", 1, 128, value=max(1, (os.cpu_count() or 8) // 2))

    with st.expander("③ 步骤开关与高级参数"):
        c1, c2, c3 = st.columns(3)
        skip_quality = c1.checkbox("跳过质量评估 (Step 1)")
        skip_ani = c1.checkbox("跳过 ANI/AAI (Step 3)")
        skip_eggnog = c2.checkbox("跳过 EggNOG (Step 4)")
        skip_rgi = c2.checkbox("跳过 RGI")
        skip_antismash = c3.checkbox("跳过 antiSMASH")
        force = st.checkbox("强制重跑 (--force)")
        run_analysis = st.checkbox("完成后自动运行下游分析 (--run-analysis)")
        c1, c2 = st.columns(2)
        outgroup = c1.text_input("外群基因组名（逗号分隔，留空自动识别）",
                                 value=_ss.get("outgroup", ""))
        stop_at = c2.number_input("止步于第几步（0=全部）", 0, 99, 0)
        c1, c2, c3 = st.columns(3)
        eggnog_db_dir = c1.text_input("EggNOG 数据库目录（可选）")
        rgi_db_dir = c2.text_input("RGI 数据库目录（可选，或设 RGI_DB_DIR）")
        aa_ratefile = c3.text_input("aaRatefile（可选，默认自动探测）")
        antismash_taxon = st.selectbox("antiSMASH 分类", ["bacteria", "eukaryota", "fungi"])

    if st.button("▶️ 启动主流程", type="primary", use_container_width=True):
        if not input_dir or not os.path.isdir(input_dir):
            st.error("请先提供有效的基因组输入目录（上传文件或填写本地目录）。")
        else:
            out = out_root.strip() or os.path.join(new_job_dir("wf"), "output")
            os.makedirs(out, exist_ok=True)
            opt = dict(threads=int(threads), skip_quality=skip_quality,
                       skip_ani=skip_ani, skip_eggnog=skip_eggnog,
                       skip_rgi=skip_rgi, skip_antismash=skip_antismash,
                       force=force, run_analysis=run_analysis,
                       outgroup=outgroup, eggnog_db_dir=eggnog_db_dir,
                       rgi_db_dir=rgi_db_dir, aa_ratefile=aa_ratefile,
                       antismash_taxon=antismash_taxon,
                       calibration_file=_ss.get("calibration_file", ""),
                       metadata=_ss.get("metadata", ""),
                       stop_at=int(stop_at) if stop_at else None)
            cmd = W.build_genome_wf_cmd(PY, scripts_dir, input_dir, out, opt)
            _ss["wf_input_dir"] = input_dir if src_mode == "本地目录" else _ss.get("wf_input_dir", "")
            st.code(" ".join(cmd), language="bash")
            run_command(cmd, out, "主流程 genome_wf", out)

    live_log_panel()

# ================================================================ 下游分析
elif page.startswith("🔬"):
    st.title("🔬 下游分析 (analysis_wf.py)")
    rd = st.text_input("结果目录（genome_wf 的 -o 输出目录）",
                       value=_ss.results_dir, placeholder=r"例: E:\...\results 或 /home/.../results")
    _ss.results_dir = rd

    c1, c2 = st.columns([1, 3])
    check = c1.button("🔍 检查模块可用性")
    c2.caption("检查会运行 analysis_wf --list，只读不跑分析。")

    module_rows = []
    if check:
        if not rd or not os.path.isdir(rd):
            st.error("结果目录不存在。")
        else:
            cmd = W.build_analysis_wf_cmd(PY, scripts_dir, rd, {"list_only": True})
            r = subprocess_run_capture(cmd)
            mods = W.parse_module_list(r.get("out", ""))
            _ss["last_modules"] = mods
            _ss["last_results_for_modules"] = rd
            if not mods:
                st.warning("未解析到模块列表，原始输出如下：")
                st.code(r.get("out", "")[-3000:], language="text")

    mods = _ss.get("last_modules", [])
    if mods and _ss.get("last_results_for_modules") == rd:
        st.markdown("### 模块可用性")
        df = pd.DataFrame([{"状态": {"✔": "✔ 可运行", "✖": "✖ 缺前置", "⊘": "⊘ 待迁移"}[m["mark"]],
                            "模块": m["id"], "说明": m["info"]} for m in mods])
        st.dataframe(df, width="stretch", height=320)
        ready_ids = [m["id"] for m in mods if m["mark"] == "✔"]

        mode = st.radio("运行方式", ["全部可运行模块 (--all)", "自选模块"], horizontal=True,
                        key="run_mode")
        chosen = []
        if mode.startswith("自选"):
            chosen = st.multiselect("选择模块（可运行）", ready_ids,
                                    default=_ss.get("chosen_modules", ready_ids[:1]))

        with st.form("run_form"):
            c1, c2, c3 = st.columns(3)
            name = c1.text_input("项目/属名 (--name)", value=os.path.basename(rd) or "")
            outgroup = c2.text_input("外群正则 (--outgroup)", placeholder="^Shewanella |^Vibrio ")
            mags = c3.text_input("MAG 列表 (--mags)", placeholder="MAG1,MAG2")
            pairs = st.text_input("多属合并 (--pairs)", placeholder="属A=路径A,属B=路径B")
            meta_path = st.text_input("metadata 路径 (--meta，留空自动发现)")
            submitted = st.form_submit_button("▶️ 运行所选分析", type="primary")
            if submitted:
                if mode.startswith("全部") and not ready_ids:
                    st.error("没有可运行模块。")
                elif mode.startswith("自选") and not chosen:
                    st.error("请至少选择一个模块。")
                else:
                    opt = dict(all=mode.startswith("全部"), modules=chosen, name=name,
                               outgroup=outgroup, mags=mags, pairs=pairs,
                               meta=meta_path)
                    _ss["chosen_modules"] = chosen
                    cmd = W.build_analysis_wf_cmd(PY, scripts_dir, rd, opt)
                    st.code(" ".join(cmd), language="bash")
                    run_command(cmd, rd, "下游分析 analysis_wf", rd)
        st.caption("注意: 运行中会阻塞页面刷新；任务结束后可在下方“最近输出”直接查看表格。")

    live_log_panel()

# ================================================================ 结果浏览
else:
    st.title("📁 结果浏览")
    bd = st.text_input("浏览目录", value=_ss.browse_dir, placeholder=r"例: E:\...\results\90_analysis")
    _ss.browse_dir = bd
    if not bd or not os.path.isdir(bd):
        st.info("请输入要浏览的目录。")
        st.stop()

    files, truncated = W.list_files(bd)
    if truncated:
        st.warning(f"文件过多，仅列出前 {len(files)} 个。")
    c1, c2 = st.columns([3, 1])
    pick = c1.selectbox("选择文件", files if files else ["（目录为空）"])
    with c2:
        if st.button("📦 打包下载整目录", use_container_width=True):
            zp = os.path.join(JOBS_ROOT, f"browse_{int(time.time())}.zip")
            with st.spinner("打包中…"):
                W.zip_dir(bd, zp)
            with open(zp, "rb") as f:
                st.download_button("下载 zip", f.read(),
                                   file_name=os.path.basename(bd) + ".zip",
                                   key=f"bz_{int(time.time())}")
    if pick and pick != "（目录为空）":
        fp = os.path.join(bd, pick)
        st.caption(f"`{fp}`  ·  {os.path.getsize(fp)/1024:.1f} KB")
        kind, payload = W.preview_file(fp)
        if kind == "table":
            st.dataframe(payload, height=480)
            csv_bytes = payload.to_csv(index=False).encode("utf-8")
            st.download_button("下载此表 (csv)", csv_bytes, file_name=os.path.basename(pick) + ".csv")
        elif kind == "text":
            st.code(payload[:100000], language="text")
            st.download_button("下载此文件", open(fp, "rb").read(), file_name=os.path.basename(pick))
        else:
            st.info("二进制/超大文件不提供预览，请用打包下载或单文件下载。")
            st.download_button("下载原文件", open(fp, "rb").read(), file_name=os.path.basename(pick))
