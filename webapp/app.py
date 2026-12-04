# -*- coding: utf-8 -*-
"""
app.py — Genome pipeline interactive platform (local edition)

Launch:  streamlit run webapp/app.py
Three pages:
  🚀 Main pipeline   — upload genomes → genome_wf.py full workflow (QC/ANI/EggNOG/tree/divergence time…)
  🔬 Downstream      — pick a results dir → analysis_wf.py modular analyses (paper tables/CAFE5/node ages/plots…)
  📁 Result browser  — browse any results dir, preview tables, download files or a whole zip

Positioning: single-user local use; one session runs one job at a time.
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

# ---------------------------------------------------------------- constants
HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
PY = sys.executable
JOBS_ROOT = os.path.join(HERE, "jobs")

st.set_page_config(page_title="Genome Analysis Platform", page_icon="🧬",
                   layout="wide", initial_sidebar_state="expanded")

# ---------------------------------------------------------------- session state defaults
_ss = st.session_state
_ss.setdefault("proc", None)          # current Popen
_ss.setdefault("job_log", None)       # current log path
_ss.setdefault("job_meta", None)      # current job metadata dict
_ss.setdefault("results_dir", "")
_ss.setdefault("browse_dir", "")
_ss.setdefault("genus_defaults", {})

# ---------------------------------------------------------------- sidebar
with st.sidebar:
    st.title("🧬 Genome Analysis Platform")
    page = st.radio("Navigation", ["🏠 Home", "🚀 Main pipeline", "🔬 Downstream analysis", "📁 Browse results"],
                    label_visibility="collapsed")
    st.divider()
    scripts_dir = st.text_input("Scripts directory", value=PROJECT, help="directory containing genome_wf.py / analysis_wf.py")
    st.caption(f"Python: `{PY}`")

    # current job status
    proc = _ss.proc
    if proc is not None:
        alive = proc.poll() is None
        st.divider()
        meta = _ss.job_meta or {}
        st.markdown(f"**Current job**: {meta.get('title', '?')}")
        st.markdown(f"Status: {'🟢 running' if alive else ('✅ done' if proc.returncode == 0 else '❌ failed (' + str(proc.returncode) + ')')}")
        if st.button("Clear current job record", disabled=alive):
            _ss.proc = None
            _ss.job_meta = None
            st.rerun()

# ---------------------------------------------------------------- helpers

def new_job_dir(prefix):
    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    d = os.path.join(JOBS_ROOT, f"{prefix}_{ts}")
    os.makedirs(d, exist_ok=True)
    return d


def save_uploads(files, dest_dir):
    """Write the uploaded genome/calibration files into dest_dir; return the list of saved paths."""
    os.makedirs(dest_dir, exist_ok=True)
    saved = []
    for f in files or []:
        p = os.path.join(dest_dir, f.name)
        with open(p, "wb") as fh:
            fh.write(f.getbuffer())
        saved.append(p)
    return saved


def check_environment():
    """Homepage environment check: conda / Rscript / key python packages."""
    import shutil
    rows = []
    rows.append(("conda / mamba", "conda" if shutil.which("conda") or shutil.which("mamba") else "未找到（主流程各步骤需要）"))  # NOTE: Chinese kept (functional string)
    rows.append(("Rscript", "found" if shutil.which("Rscript") else "未找到（出图/节点年龄模块需要）"))  # NOTE: Chinese kept (functional string)
    for pkg in ("pandas", "openpyxl", "streamlit"):
        try:
            mod = __import__(pkg)
            rows.append((f"python package {pkg}", getattr(mod, "__version__", "installed")))
        except ImportError:
            rows.append((f"python package {pkg}", "缺失"))  # NOTE: Chinese kept (functional string)
    return rows


def live_log_panel():
    """Running job: live scrolling log; shows results and downloads when finished."""
    proc, log = _ss.proc, _ss.job_log
    meta = _ss.job_meta or {}
    if proc is None:
        return
    alive = proc.poll() is None
    st.subheader(f"Job: {meta.get('title', '')}")
    c1, c2, c3 = st.columns([2, 2, 2])
    c1.markdown(f"**Status**: {'🟢 running' if alive else ('✅ success' if proc.returncode == 0 else '❌ failed')}")
    c2.markdown(f"**Output dir**: `{meta.get('out', '')}`")
    c3.markdown(f"**Started**: {meta.get('started', '')}")

    box = st.container(height=420)
    with box:
        st.code(W.tail_file(log, 80) or "(waiting for output…)", language="text")

    if alive:
        time.sleep(1.5)
        st.rerun()

    # after finish
    rc = proc.returncode
    if rc == 0:
        st.success("Job finished ✔")
    else:
        st.error(f"Job failed (exit code {rc}); check the end of the log above to locate the error.")
    out = meta.get("out", "")
    if out and os.path.isdir(out):
        st.divider()
        dl1, dl2 = st.columns(2)
        with dl1:
            if st.button("📦 Zip the whole output directory"):
                zp = os.path.join(JOBS_ROOT, f"{meta.get('title','job')}_{int(time.time())}.zip")
                with st.spinner("Zipping…"):
                    W.zip_dir(out, zp)
                with open(zp, "rb") as f:
                    st.download_button("Download zip", f.read(),
                                       file_name=os.path.basename(zp),
                                       key=f"zip_{int(time.time())}")
        with dl2:
            recent = W.find_recent_outputs(out, hours=6, limit=40)
            if recent:
                pick = st.selectbox("Recent output files", ["（选择查看…）"] + recent,  # NOTE: Chinese kept (functional string)
                                    key=f"recent_{meta.get('started')}")
                if pick and pick != "（选择查看…）":  # NOTE: Chinese kept (functional string)
                    kind, payload = W.preview_file(pick)
                    if kind == "table":
                        st.dataframe(payload, height=300)
                    elif kind == "text":
                        st.code(payload[:60000], language="text")
                    else:
                        st.info("Binary file; use the zip download to get it.")


def run_command(cmd, cwd, title, out):
    """Launch the subprocess and register the job. Logs go to the webapp/jobs workspace, never polluting the results dir."""
    log_dir = new_job_dir("log")
    log_path = os.path.join(log_dir, "run.log")
    _ss.proc = W.launch(cmd, cwd, log_path)
    _ss.job_log = log_path
    _ss.job_meta = {"title": title, "out": out,
                    "started": datetime.datetime.now().strftime("%H:%M:%S"),
                    "cmd": " ".join(cmd)}
    st.rerun()


def subprocess_run_capture(cmd, timeout=300):
    """Run a command in the foreground and capture output (for short commands like --list)."""
    import subprocess as sp
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    try:
        r = sp.run(cmd, capture_output=True, text=True, encoding="utf-8",
                   errors="replace", timeout=timeout, env=env)
        return {"out": (r.stdout or "") + (r.stderr or ""), "rc": r.returncode}
    except Exception as e:
        return {"out": f"run failed: {e}", "rc": -1}

# ================================================================ home
if page.startswith("🏠"):
    st.title("🏠 Platform overview")
    st.markdown(
        "This platform wraps **genome_wf.py (main pipeline)** and **analysis_wf.py (downstream suite)** into web forms. "
        "It is a single-user local interactive front end; jobs run through subprocess CLI calls, "
        "with all parameters mapped one-to-one to the command-line version.")
    st.divider()
    st.markdown("### Environment check")
    for name, status in check_environment():
        icon = "✅" if status not in ("未找到（主流程各步骤需要）", "未找到（出图/节点年龄模块需要）", "缺失") else "⚠️"  # NOTE: Chinese kept (functional string)
        st.markdown(f"- {icon} **{name}**: {status}")
    st.info("Note: main-pipeline steps such as QC/annotation/tree building depend on conda environments (genome_wf/genome_ov/genome_egg/"
            "genome_rgi/genome_antismash); run the main pipeline on a machine whose environments were built per install.sh; "
            "some downstream python modules and the result browser do not depend on conda and work on any machine.")

# ================================================================ main pipeline
elif page.startswith("🚀"):
    st.title("🚀 Run main pipeline (genome_wf.py)")
    st.markdown("Upload genome FASTA files (or fill in a local input directory), configure parameters, and run the full workflow in one click.")

    with st.expander("① Input genomes", expanded=True):
        src_mode = st.radio("Input mode", ["上传文件", "本地目录"], horizontal=True)  # NOTE: Chinese kept (functional string)
        input_dir = None
        job_dir_holder = st.empty()
        if src_mode == "上传文件":  # NOTE: Chinese kept (functional string)
            ups = st.file_uploader("Select genome FASTA files (.fna/.fasta/.fa, multiple allowed)",
                                   type=["fna", "fasta", "fa"], accept_multiple_files=True)
            cal = st.file_uploader("(optional) fossil calibration TSV file", type=["tsv", "txt"])
            meta_f = st.file_uploader("(optional) metadata table (csv/tsv)", type=["csv", "tsv"])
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
                st.success(f"Saved {len(saved)} genomes → `{input_dir}`")
            else:
                st.caption("No files uploaded yet.")
        else:
            input_dir = st.text_input("Local genome directory (containing .fna etc. files)",
                                      value=_ss.get("wf_input_dir", ""))

    with st.expander("② Output & basic parameters", expanded=True):
        c1, c2 = st.columns(2)
        out_root = st.text_input("Output directory (leave empty to auto-create webapp/jobs/wf_<timestamp>/output)")
        threads = st.number_input("Threads", 1, 128, value=max(1, (os.cpu_count() or 8) // 2))

    with st.expander("③ Step switches & advanced parameters"):
        c1, c2, c3 = st.columns(3)
        skip_quality = c1.checkbox("Skip QC (Step 1)")
        skip_ani = c1.checkbox("Skip ANI/AAI (Step 3)")
        skip_eggnog = c2.checkbox("Skip EggNOG (Step 4)")
        skip_rgi = c2.checkbox("Skip RGI")
        skip_antismash = c3.checkbox("Skip antiSMASH")
        force = st.checkbox("Force rerun (--force)")
        run_analysis = st.checkbox("Auto-run downstream analysis when done (--run-analysis)")
        c1, c2 = st.columns(2)
        outgroup = c1.text_input("Outgroup genome name(s) (comma-separated; leave empty to auto-detect)",
                                 value=_ss.get("outgroup", ""))
        stop_at = c2.number_input("Stop at step (0=all)", 0, 99, 0)
        c1, c2, c3 = st.columns(3)
        eggnog_db_dir = c1.text_input("EggNOG database directory (optional)")
        rgi_db_dir = c2.text_input("RGI database directory (optional, or set RGI_DB_DIR)")
        aa_ratefile = c3.text_input("aaRatefile (optional, auto-detected by default)")
        antismash_taxon = st.selectbox("antiSMASH taxon", ["bacteria", "eukaryota", "fungi"])

    if st.button("▶️ Launch main pipeline", type="primary", use_container_width=True):
        if not input_dir or not os.path.isdir(input_dir):
            st.error("Please provide a valid genome input directory first (upload files or fill in a local directory).")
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
            _ss["wf_input_dir"] = input_dir if src_mode == "本地目录" else _ss.get("wf_input_dir", "")  # NOTE: Chinese kept (functional string)
            st.code(" ".join(cmd), language="bash")
            run_command(cmd, out, "Main pipeline genome_wf", out)

    live_log_panel()

# ================================================================ downstream analysis
elif page.startswith("🔬"):
    st.title("🔬 Downstream analysis (analysis_wf.py)")
    rd = st.text_input("Results directory (the -o output dir of genome_wf)",
                       value=_ss.results_dir, placeholder=r"e.g. E:\...\results or /home/.../results")
    _ss.results_dir = rd

    c1, c2 = st.columns([1, 3])
    check = c1.button("🔍 Check module availability")
    c2.caption("The check runs analysis_wf --list; read-only, no analysis is executed.")

    module_rows = []
    if check:
        if not rd or not os.path.isdir(rd):
            st.error("Results directory does not exist.")
        else:
            cmd = W.build_analysis_wf_cmd(PY, scripts_dir, rd, {"list_only": True})
            r = subprocess_run_capture(cmd)
            mods = W.parse_module_list(r.get("out", ""))
            _ss["last_modules"] = mods
            _ss["last_results_for_modules"] = rd
            if not mods:
                st.warning("No module list parsed; raw output below:")
                st.code(r.get("out", "")[-3000:], language="text")

    mods = _ss.get("last_modules", [])
    if mods and _ss.get("last_results_for_modules") == rd:
        st.markdown("### Module availability")
        df = pd.DataFrame([{"Status": {"✔": "✔ runnable", "✖": "✖ missing prereq", "⊘": "⊘ pending migration"}[m["mark"]],
                            "Module": m["id"], "Info": m["info"]} for m in mods])
        st.dataframe(df, width="stretch", height=320)
        ready_ids = [m["id"] for m in mods if m["mark"] == "✔"]

        mode = st.radio("Run mode", ["全部可运行模块 (--all)", "自选模块"], horizontal=True,  # NOTE: Chinese kept (functional string)
                        key="run_mode")
        chosen = []
        if mode.startswith("自选"):  # NOTE: Chinese kept (functional string)
            chosen = st.multiselect("Select modules (runnable)", ready_ids,
                                    default=_ss.get("chosen_modules", ready_ids[:1]))

        with st.form("run_form"):
            c1, c2, c3 = st.columns(3)
            name = c1.text_input("Project/genus name (--name)", value=os.path.basename(rd) or "")
            outgroup = c2.text_input("Outgroup regex (--outgroup)", placeholder="^Shewanella |^Vibrio ")
            mags = c3.text_input("MAG list (--mags)", placeholder="MAG1,MAG2")
            pairs = st.text_input("Multi-genus merge (--pairs)", placeholder="genusA=pathA,genusB=pathB")
            meta_path = st.text_input("metadata path (--meta; leave empty to auto-discover)")
            submitted = st.form_submit_button("▶️ Run selected analyses", type="primary")
            if submitted:
                if mode.startswith("全部") and not ready_ids:  # NOTE: Chinese kept (functional string)
                    st.error("No runnable modules.")
                elif mode.startswith("自选") and not chosen:  # NOTE: Chinese kept (functional string)
                    st.error("Select at least one module.")
                else:
                    opt = dict(all=mode.startswith("全部"), modules=chosen, name=name,  # NOTE: Chinese kept (functional string)
                               outgroup=outgroup, mags=mags, pairs=pairs,
                               meta=meta_path)
                    _ss["chosen_modules"] = chosen
                    cmd = W.build_analysis_wf_cmd(PY, scripts_dir, rd, opt)
                    st.code(" ".join(cmd), language="bash")
                    run_command(cmd, rd, "Downstream analysis analysis_wf", rd)
        st.caption("Note: running blocks page refreshes; after the job ends, tables can be viewed directly in the recent-output selector below.")

    live_log_panel()

# ================================================================ result browser
else:
    st.title("📁 Browse results")
    bd = st.text_input("Directory to browse", value=_ss.browse_dir, placeholder=r"e.g. E:\...\results\90_analysis")
    _ss.browse_dir = bd
    if not bd or not os.path.isdir(bd):
        st.info("Enter a directory to browse.")
        st.stop()

    files, truncated = W.list_files(bd)
    if truncated:
        st.warning(f"Too many files; showing only the first {len(files)}.")
    c1, c2 = st.columns([3, 1])
    pick = c1.selectbox("Select file", files if files else ["（目录为空）"])  # NOTE: Chinese kept (functional string)
    with c2:
        if st.button("📦 Zip & download whole directory", use_container_width=True):
            zp = os.path.join(JOBS_ROOT, f"browse_{int(time.time())}.zip")
            with st.spinner("Zipping…"):
                W.zip_dir(bd, zp)
            with open(zp, "rb") as f:
                st.download_button("Download zip", f.read(),
                                   file_name=os.path.basename(bd) + ".zip",
                                   key=f"bz_{int(time.time())}")
    if pick and pick != "（目录为空）":  # NOTE: Chinese kept (functional string)
        fp = os.path.join(bd, pick)
        st.caption(f"`{fp}`  ·  {os.path.getsize(fp)/1024:.1f} KB")
        kind, payload = W.preview_file(fp)
        if kind == "table":
            st.dataframe(payload, height=480)
            csv_bytes = payload.to_csv(index=False).encode("utf-8")
            st.download_button("Download this table (csv)", csv_bytes, file_name=os.path.basename(pick) + ".csv")
        elif kind == "text":
            st.code(payload[:100000], language="text")
            st.download_button("Download this file", open(fp, "rb").read(), file_name=os.path.basename(pick))
        else:
            st.info("No preview for binary/oversized files; use the zip or single-file download.")
            st.download_button("Download raw file", open(fp, "rb").read(), file_name=os.path.basename(pick))
