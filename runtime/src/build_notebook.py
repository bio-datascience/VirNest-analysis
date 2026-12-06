"""Write notebooks/runtime_noref.ipynb: vConTACT2, vConTACT3, VirNest and VirNest-MG,
without reference genomes, at every contig count, in ONE Colab session (one machine).

Run from runtime_noref/:  python src/build_notebook.py
"""
import json
from pathlib import Path

INTRO = """# Runtime without reference genomes: vConTACT2, vConTACT3, VirNest, VirNest-MG

One session, one machine: every tool at every contig count. vConTACT2, VirNest and VirNest-MG run **without reference genomes**; vConTACT3 runs as it is, with its own reference database (v230, as in the benchmark), unless Cell 5 shows an option to leave references out. Sizes are nested random subsets (seed 42) of CAMISIM + IBD + CRC (4,769 + 4,769 + 2,891 = 12,429 contigs), smallest first. VirNest and VirNest-MG share one protein nSBM fit (the package fits the same one for both); each method's time includes it once.

Recorded: the machine **at the start** (saved to Drive before anything runs); for every tool and size, wall-clock time and peak memory of every step, the number of proteins, and each vConTACT log with the elapsed seconds on every line (the steps inside vConTACT2 and vConTACT3). Every finished step is appended at once to `<tool>_progress.jsonl` on Drive, each tool's result and outputs (cluster and vOTU tables; not the bulky intermediates) are saved when it finishes, and re-running the run cell skips what is already on Drive.

**Run**: upload the whole `runtime_noref/` folder to `MyDrive/virnest_runtime_noref/`. Runtime > Change runtime type > **High-RAM**. Run Cell 0 (the kernel restarts), then the rest in order: Cell 6 is a 1,000-contig smoke test of every tool; only then Cell 7, the full run. Written by `src/build_notebook.py`."""

C0 = """# CELL 0 - bootstrap conda (once per session; the kernel restarts automatically)
import subprocess
subprocess.run(['pip', 'install', '-q', 'condacolab'], check=True)
import condacolab
condacolab.install()"""

C1 = """# CELL 1 - configuration
SIZES       = [2500, 5000, 7500, 10000, 12429]          # smallest first
SMOKE       = 1000
TOOLS       = ['vcontact2', 'vcontact3', 'virnest']     # 'virnest' writes VirNest and VirNest-MG
DRIVE_ROOT  = '/content/drive/MyDrive/virnest_runtime_noref'
LOCAL_ROOT  = '/content/runtime_noref'
RANDOM_SEED = 42
# vConTACT3 is run as it is, with its own database (v230, as in the benchmark run). If the
# help printed by Cell 5 shows an option to leave the references out, put it in VC3_ARGS
# instead and set VC3_REFERENCES = 'none'.
VC3_DB         = '/content/vc3_db'
VC3_ARGS       = f'--db-domain prokaryotes --db-version 230 --db-path {VC3_DB}'
VC3_REFERENCES = 'vConTACT3 database v230 (prokaryotes)'"""

C2 = """# CELL 2 - mount Drive and record the machine FIRST (saved to Drive before anything runs)
from google.colab import drive
drive.mount('/content/drive')
import datetime, json, platform, shutil, subprocess
from pathlib import Path
subprocess.run(['pip', 'install', '-q', 'psutil'], check=True)
import psutil

def cpu_model():
    for line in open('/proc/cpuinfo'):
        if line.startswith('model name'):
            return line.split(':', 1)[1].strip()
    return platform.processor()

ram_gb = psutil.virtual_memory().total / 1e9
machine = {
    'session_started_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),
    'cpu_model': cpu_model(),
    'cpu_logical_cores': psutil.cpu_count(logical=True),
    'cpu_physical_cores': psutil.cpu_count(logical=False),
    'ram_total_gb': round(ram_gb, 1),
    'ram_available_at_start_gb': round(psutil.virtual_memory().available / 1e9, 1),
    'gpu': 'none' if shutil.which('nvidia-smi') is None else subprocess.run(
        ['nvidia-smi', '--query-gpu=name', '--format=csv,noheader'], capture_output=True, text=True).stdout.strip(),
    'disk_free_gb': round(shutil.disk_usage('/content').free / 1e9, 1),
    'os': platform.platform(),
    'colab_runtime_guess': 'High-RAM' if ram_gb > 40 else 'standard',
}
RESULTS = Path(DRIVE_ROOT) / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)
stamp = machine['session_started_utc'].replace(':', '').replace('-', '')
(RESULTS / f'machine_{stamp}.json').write_text(json.dumps(machine, indent=2))
print(json.dumps(machine, indent=2))"""

C3 = """# CELL 3 - the three environments (~30-40 min); versions added to the machine record
MAMBA = shutil.which('mamba') or '/usr/local/bin/mamba'
def create(prefix, pkgs):
    subprocess.run([MAMBA, 'env', 'remove', '-y', '-p', prefix], capture_output=True)
    subprocess.run([MAMBA, 'create', '-y', '-q', '-p', prefix, '-c', 'conda-forge', '-c', 'bioconda'] + pkgs, check=True)

create('/usr/local/envs/virnest', ['python=3.10', 'numpy<2', 'scipy<1.14', 'graph-tool=2.67', 'unifrac=1.3',
    'prodigal=2.6.3', 'mmseqs2', 'pandas', 'scikit-learn', 'matplotlib', 'seaborn', 'networkx', 'biopython',
    'biom-format', 'scikit-bio', 'toytree', 'psutil', 'typer', 'click', 'rich', 'pyyaml', 'tqdm', 'joblib',
    'requests', 'lxml', 'openpyxl', 'h5py', 'cython', 'pip', 'setuptools<82'])
create('/usr/local/envs/vcontact2', ['python=3.7', 'vcontact2=0.11.3', 'prodigal', 'diamond', 'mcl', 'blast', 'openjdk'])
create('/usr/local/envs/vcontact3', ['python=3.10', 'vcontact3', 'mmseqs2'])
GT_PYTHON = '/usr/local/envs/virnest/bin/python'
subprocess.run([GT_PYTHON, '-m', 'pip', 'install', '--no-cache-dir', '--quiet', 'setuptools<82'], check=True)

jar = '/content/cluster_one-1.0.jar'   # ClusterONE for vConTACT2 (never glob /content: Drive is under it)
if not Path(jar).exists():
    subprocess.run(['wget', '-q', '--no-check-certificate',
                    'https://paccanarolab.org/static_content/clusterone/cluster_one-1.0.jar', '-O', jar], check=True)
assert Path(jar).stat().st_size > 100000, 'ClusterONE download failed'

if '--db-path' in VC3_ARGS and not (Path(VC3_DB).is_dir() and any(Path(VC3_DB).iterdir())):
    subprocess.run(['/usr/local/envs/vcontact3/bin/vcontact3', 'prepare_databases', '--get-version', '230',
                    '--set-location', VC3_DB], check=True)   # not timed: a one-off download

def last_line(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    text = (r.stdout + r.stderr).strip()
    return text.splitlines()[-1] if text else ''
versions = {
    'graph_tool': last_line([GT_PYTHON, '-c', 'import graph_tool; print(graph_tool.__version__.split()[0])']),
    'unifrac': last_line([GT_PYTHON, '-c', 'from importlib.metadata import version; print(version("unifrac"))']),
    'prodigal_virnest': last_line(['/usr/local/envs/virnest/bin/prodigal', '-v']),
    'mmseqs2_virnest': last_line(['/usr/local/envs/virnest/bin/mmseqs', 'version']),
    'vcontact2': last_line(['/usr/local/envs/vcontact2/bin/vcontact2', '--version']),
    'diamond': last_line(['/usr/local/envs/vcontact2/bin/diamond', 'version']),
    'vcontact3': last_line(['/usr/local/envs/vcontact3/bin/vcontact3', '--version']),
    'mmseqs2_vcontact3': last_line(['/usr/local/envs/vcontact3/bin/mmseqs', 'version']),
    'virnest': '0.1.0',
}
assert versions['graph_tool'].startswith('2.67') and versions['unifrac'].startswith('1.3'), versions
machine['versions'] = versions
(RESULTS / f'machine_{stamp}.json').write_text(json.dumps(machine, indent=2))
print(json.dumps(versions, indent=2))"""

C4 = """# CELL 4 - verify every input against MANIFEST.sha256, copy to local disk, install VirNest
import hashlib
def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()

manifest = {}
for line in Path(f'{DRIVE_ROOT}/MANIFEST.sha256').read_text().splitlines():
    digest, rel = line.split(None, 1)
    manifest[rel.strip()] = digest
needed = [f'inputs/contigs_{n}.fasta' for n in [SMOKE] + SIZES] + [
    'src/time_tool.py', 'src/time_virnest.py', 'package/virnest-0.1.0-py3-none-any.whl']
local = Path(LOCAL_ROOT)
local.mkdir(parents=True, exist_ok=True)
provenance = {}
for rel in needed:
    dst = local / rel
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(Path(DRIVE_ROOT) / rel, dst)
    if sha256(dst) != manifest.get(rel):
        raise RuntimeError(f'{rel}: checksum does not match MANIFEST.sha256')
    provenance[rel] = manifest[rel]
    print('OK ', rel)
(RESULTS / f'provenance_{stamp}.json').write_text(json.dumps(provenance, indent=2))
subprocess.run([GT_PYTHON, '-m', 'pip', 'install', '--quiet', str(local / 'package/virnest-0.1.0-py3-none-any.whl')], check=True)
subprocess.run([GT_PYTHON, '-m', 'pip', 'install', '--quiet', 'numpy<2'], check=True)
print('VirNest 0.1.0 installed')"""

C5 = """# CELL 5 - vConTACT3: is there an option to leave the reference genomes out?
# If the help below shows one, set VC3_ARGS to it and VC3_REFERENCES = 'none' in Cell 1 and
# re-run Cell 1. Otherwise leave Cell 1 as it is: vConTACT3 runs with its database.
print(subprocess.run(['/usr/local/envs/vcontact3/bin/vcontact3', 'run', '--help'],
                     capture_output=True, text=True).stdout)"""

RUNNER = """import os, sys
env = dict(os.environ, MPLBACKEND='Agg')

def stream(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1, env=env)
    for line in p.stdout:
        print(line, end='', flush=True)
    if p.wait() != 0:
        raise RuntimeError(f'failed (exit {p.returncode}): {" ".join(cmd[:4])}')

OUTPUT_CAP_MB = 200   # copy each run's outputs to Drive, except files larger than this

def save_outputs(work, dst):
    # the run's own outputs (cluster / vOTU tables, trees), not the bulky intermediates
    for f in sorted(p for p in work.rglob('*') if p.is_file()):
        rel = f.relative_to(work)
        if 'intermediate' in rel.parts or f.stat().st_size > OUTPUT_CAP_MB * 1e6:
            continue
        target = dst / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, target)
    print('outputs saved to', dst, flush=True)

def finish(res_json, dst, n, logs=()):
    # stamp the machine on the result and copy it (and the logs) to Drive at once
    r = json.loads(Path(res_json).read_text())
    r.update(contigs=n, cpu_model=machine['cpu_model'], session_started_utc=machine['session_started_utc'])
    dst.mkdir(parents=True, exist_ok=True)
    (dst / Path(res_json).name).write_text(json.dumps(r, indent=2))
    for log in logs:
        shutil.copy2(log, dst / f'{Path(res_json).stem}_{Path(log).name}')
    print('saved', dst / Path(res_json).name, flush=True)

def run_size(n, dst):
    contigs = str(local / f'inputs/contigs_{n}.fasta')
    for tool in TOOLS:
        names = ['VirNest.json', 'VirNest-MG.json'] if tool == 'virnest' else [f'{tool}.json']
        if all((dst / f).exists() for f in names):
            print(f'skip {n} {tool}: already on Drive'); continue
        print(f"\\n{'=' * 70}\\n{tool}  ({n:,} contigs)\\n{'=' * 70}", flush=True)
        work, res = local / 'work' / f'{n}_{tool}', local / 'res' / f'{n}_{tool}'
        dst.mkdir(parents=True, exist_ok=True)
        progress = str(dst / f'{tool}_progress.jsonl')   # on Drive: every finished step lands here at once
        if tool == 'virnest':
            stream([GT_PYTHON, str(local / 'src/time_virnest.py'), '--contigs', contigs, '--output-dir', str(work),
                    '--results-dir', str(res), '--random-seed', str(RANDOM_SEED), '--progress-jsonl', progress])
            for name in names:
                finish(res / name, dst, n)
        else:
            stream([sys.executable, str(local / 'src/time_tool.py'), '--tool', tool, '--contigs', contigs,
                    '--work-dir', str(work), '--results-json', str(res / f'{tool}.json'), '--vc3-args', VC3_ARGS,
                    '--progress-jsonl', progress,
                    '--references', VC3_REFERENCES if tool == 'vcontact3' else 'none'])
            finish(res / f'{tool}.json', dst, n, sorted(work.glob('*.log')))
        save_outputs(work, dst / 'outputs' / tool)
        shutil.rmtree(work, ignore_errors=True)   # free the disk; times and logs are on Drive"""

C6 = """# CELL 6 - smoke test: every tool on 1,000 contigs. Fix anything that fails before Cell 7.
""" + RUNNER + """

run_size(SMOKE, RESULTS / 'smoke')
print('SMOKE TEST PASSED: every tool ran on', SMOKE, 'contigs')"""

C7 = """# CELL 7 - the full run: every size, smallest first; each result saved to Drive at once.
# Re-running this cell (also in a new session) skips what is already on Drive.
for n in SIZES:
    run_size(n, RESULTS / f'{n}_contigs')
print('ALL DONE')"""

C8 = """# CELL 8 - tables (every step; total per tool) and the runtime figure, from what is on Drive
import pandas as pd
import matplotlib.pyplot as plt
steps, tools = [], []
for f in sorted(RESULTS.glob('*_contigs/*.json')):
    r = json.loads(f.read_text())
    for s in r['steps']:
        steps.append({'contigs': r['contigs'], 'tool': f.stem, **s})
    tools.append({'contigs': r['contigs'], 'tool': f.stem, 'cpu_model': r['cpu_model'],
                  'n_proteins': r.get('n_proteins'), 'n_filtered_hits': r.get('n_filtered_hits'),
                  'total_min': round(sum(s['wall_s'] for s in r['steps']) / 60, 2),
                  'peak_gb': max(s['peak_rss_gb'] for s in r['steps']),
                  'slowest_step': max(r['steps'], key=lambda s: s['wall_s'])['step']})
steps_df, tools_df = pd.DataFrame(steps), pd.DataFrame(tools).sort_values(['tool', 'contigs'])
steps_df.to_csv(RESULTS / 'steps.tsv', sep='\\t', index=False)
tools_df.to_csv(RESULTS / 'tools.tsv', sep='\\t', index=False)
print('machines in these results:', tools_df['cpu_model'].unique())
fig, ax = plt.subplots(figsize=(5, 3.5))
for tool, d in tools_df.groupby('tool'):
    ax.plot(d['contigs'], d['total_min'], marker='o', label=tool)
ax.set_xlabel('Contigs'); ax.set_ylabel('Wall-clock time (min)'); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(RESULTS / 'runtime_noref.pdf'); fig.savefig(RESULTS / 'runtime_noref.png', dpi=200)
display(tools_df); display(steps_df)"""


def notebook():
    cells = [{"cell_type": "markdown", "metadata": {}, "source": INTRO.splitlines(True)}]
    for code in (C0, C1, C2, C3, C4, C5, C6, C7, C8):
        cells.append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [],
                      "source": code.splitlines(True)})
    return {"cells": cells, "nbformat": 4, "nbformat_minor": 5,
            "metadata": {"kernelspec": {"display_name": "Python 3", "name": "python3"},
                         "language_info": {"name": "python"}, "colab": {"provenance": []}}}


if __name__ == "__main__":
    path = Path("notebooks") / "runtime_noref.ipynb"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(notebook(), indent=1))
    print("wrote", path)
