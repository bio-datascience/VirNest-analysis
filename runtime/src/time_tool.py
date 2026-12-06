"""Time vConTACT2 or vConTACT3, without reference genomes, on one contig FASTA.

    python src/time_tool.py --tool vcontact2 --contigs X.fasta --work-dir W --results-json R
        [--env-bin /usr/local/envs/vcontact2/bin] [--c1-jar cluster_one-1.0.jar]
    python src/time_tool.py --tool vcontact3 --contigs X.fasta --work-dir W --results-json R
        [--env-bin /usr/local/envs/vcontact3/bin] [--vc3-args "..."]

Each command is a timed step. For every step it records wall-clock seconds and the peak
resident memory (RSS) of the whole process tree, sampled every SAMPLE_EVERY_S seconds,
and writes the tool's output to <work-dir>/<step>.log with the elapsed seconds in front
of every line: these are the intermediate times of the steps the tool runs internally.
With --progress-jsonl every step is appended there the moment it finishes.

vConTACT2: prodigal (-p meta) -> vcontact2_gene2genome -> vcontact2 --db None
           (Diamond, MCL, ClusterONE), the settings of the benchmark run, no references.
vConTACT3: vcontact3 run --nucleotide with --vc3-args. vConTACT3 is run as it is, with its
           own reference database, unless it has an option to leave references out; the
           notebook sets --vc3-args and --references to say which (recorded in the result).
"""
import argparse
import json
import os
import shlex
import shutil
import subprocess
import threading
import time
from pathlib import Path

import psutil

SAMPLE_EVERY_S = 0.5
PROGRESS = {"path": None, "tool": None}   # set in main(): every finished step is appended at once


def append_progress(path, record):
    """Append one finished step to the progress file (JSON lines), at once."""
    if not path:
        return
    import datetime
    line = dict(record, finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
    with open(path, "a") as fh:
        fh.write(json.dumps(line) + "\n")


def tree_rss(proc):
    total = 0
    try:
        procs = [proc] + proc.children(recursive=True)
    except psutil.NoSuchProcess:
        return 0
    for p in procs:
        try:
            total += p.memory_info().rss
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    return total


def timed(name, cmd, log_path, env=None):
    """Run cmd; return {step, wall_s, peak_rss_gb}; stream timestamped output to log_path."""
    start = time.perf_counter()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                            bufsize=1, env=env, stdin=subprocess.DEVNULL)
    ps, peak, done = psutil.Process(proc.pid), [0], threading.Event()

    def sample():
        while not done.wait(SAMPLE_EVERY_S):
            peak[0] = max(peak[0], tree_rss(ps))
    threading.Thread(target=sample, daemon=True).start()

    with open(log_path, "w") as log:
        log.write("CMD " + " ".join(shlex.quote(c) for c in cmd) + "\n")
        for line in proc.stdout:
            stamped = f"[{time.perf_counter() - start:9.1f}s] {line}"
            log.write(stamped)
            print(stamped, end="", flush=True)
    rc = proc.wait()
    done.set()
    wall = time.perf_counter() - start
    print(f"[time_tool] {name}: {wall:.1f} s, peak {peak[0] / 1e9:.2f} GB", flush=True)
    record = {"step": name, "wall_s": round(wall, 2), "peak_rss_gb": round(peak[0] / 1e9, 3)}
    append_progress(PROGRESS["path"], dict(record, tool=PROGRESS["tool"], exit_code=rc))
    if rc != 0:
        raise RuntimeError(f"{name} exited {rc}; see {log_path}")
    return record


def count_fasta(path):
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))


def run_vcontact2(a, work):
    b = Path(a.env_bin)
    env = dict(os.environ, PATH=f"{b}:{os.environ['PATH']}", PYTHONUNBUFFERED="1",
               JDK_JAVA_OPTIONS="-Xlog:disable")
    if not shutil.which("diamond", path=env["PATH"]):
        raise RuntimeError("diamond is not on the PATH given to vConTACT2 (it would hang)")
    faa, out = work / "proteins.faa", work / "out_vc2"
    steps = [timed("prodigal", [str(b / "prodigal"), "-i", a.contigs, "-a", str(faa), "-p", "meta",
                                "-f", "gff", "-o", str(work / "genes.gff"), "-q"], work / "prodigal.log", env),
             timed("gene2genome", [str(b / "vcontact2_gene2genome"), "-p", str(faa), "-o",
                                   str(work / "g2g.csv"), "-s", "Prodigal-FAA"], work / "gene2genome.log", env),
             timed("vcontact2", [str(b / "vcontact2"), "--raw-proteins", str(faa), "--proteins-fp",
                                 str(work / "g2g.csv"), "--rel-mode", "Diamond", "--db", "None",
                                 "--pcs-mode", "MCL", "--vcs-mode", "ClusterONE", "--c1-bin", a.c1_jar,
                                 "--output-dir", str(out), "--threads", str(os.cpu_count() or 4)],
                   work / "vcontact2.log", env)]
    return steps, {"n_proteins": count_fasta(faa)}


def run_vcontact3(a, work):
    b = Path(a.env_bin)
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONUNBUFFERED="1")
    out = work / "out_vc3"
    cmd = [str(b / "vcontact3"), "run", "--nucleotide", a.contigs, "--output", str(out),
           "--mmseqs-bin", str(b / "mmseqs"), "-t", str(os.cpu_count() or 4)] + shlex.split(a.vc3_args)
    steps = [timed("vcontact3", cmd, work / "vcontact3.log", env)]
    # vConTACT3 predicts genes itself and also writes files that merge the study proteins
    # with its database's (e.g. HMMprofile.*.merged.faa). Which file holds the study proteins
    # alone is not documented, so every .faa is listed with its count; the study protein
    # count per size is taken from VirNest's Prodigal step on the same contigs.
    counts = {"n_proteins": None,
              "faa_counts": {str(f.relative_to(work)): count_fasta(f) for f in sorted(out.rglob("*.faa"))}}
    return steps, counts


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tool", choices=("vcontact2", "vcontact3"), required=True)
    p.add_argument("--contigs", required=True)
    p.add_argument("--work-dir", required=True)
    p.add_argument("--results-json", required=True)
    p.add_argument("--env-bin", default=None)
    p.add_argument("--c1-jar", default="/content/cluster_one-1.0.jar")
    p.add_argument("--vc3-args", default="")
    p.add_argument("--progress-jsonl", default=None, help="append each finished step here (e.g. on Drive)")
    p.add_argument("--references", default="none", help="what reference data the tool used, for the record")
    a = p.parse_args()
    PROGRESS.update(path=a.progress_jsonl, tool=a.tool)
    a.env_bin = a.env_bin or f"/usr/local/envs/{a.tool}/bin"
    work = Path(a.work_dir)
    if work.exists():
        shutil.rmtree(work)                     # stale partial output corrupts vConTACT2
    work.mkdir(parents=True)
    steps, counts = (run_vcontact2 if a.tool == "vcontact2" else run_vcontact3)(a, work)
    result = {"tool": a.tool, "contigs_file": Path(a.contigs).name, "references": a.references,
              "steps": steps, **counts}
    Path(a.results_json).parent.mkdir(parents=True, exist_ok=True)
    Path(a.results_json).write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
