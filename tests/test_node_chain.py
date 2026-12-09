"""scripts/node_chain.sh against stand-ins for SLURM, pixi and Snakemake."""

import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import pytest

CHAIN = Path(__file__).resolve().parents[1] / "scripts" / "node_chain.sh"

STAND_INS = {
    "sbatch": '#!/bin/sh\nprintf "%s\\n" "$@" > "$CALLS/sbatch"\necho 4242\n',
    "scancel": '#!/bin/sh\nprintf "%s\\n" "$@" > "$CALLS/scancel"\n',
    "nvidia-smi": "#!/bin/sh\necho GPU 0\necho GPU 1\n",
    "pixi": "#!/bin/sh\n",
    # Snakemake with one running job: both stop on SIGINT and say so.
    "snakemake": """#!/usr/bin/env python3
import os, subprocess, sys, time
open(os.environ["CALLS"] + "/snakemake", "w").write("\\n".join(sys.argv[1:]) + "\\n")
if os.environ.get("SNAKEMAKE_RUNS_UNTIL_SIGINT"):
    job = subprocess.Popen([sys.executable, "-c", '''
import os, time
try:
    time.sleep(60)
except KeyboardInterrupt:
    open(os.environ["CALLS"] + "/job_interrupted", "w")
'''])
    open(os.environ["CALLS"] + "/started", "w")
    try:
        time.sleep(60)
    except KeyboardInterrupt:
        job.wait()
        open(os.environ["CALLS"] + "/driver_interrupted", "w")
        sys.exit(1)
""",
}


def shells():
    """Yield each POSIX shell of this host, with bash under the name `sh`."""
    found = []
    if shutil.which("dash"):
        found.append("dash")
    if shutil.which("bash"):
        found.append("bash-as-sh")
    return found


@pytest.fixture(params=shells())
def chain(request, tmp_path):
    """Return a launcher of the chain script in a sandbox, and its call records."""
    bin_dir = tmp_path / "bin"
    calls = tmp_path / "calls"
    bin_dir.mkdir()
    calls.mkdir()
    for name, body in STAND_INS.items():
        (bin_dir / name).write_text(body)
        (bin_dir / name).chmod(0o755)
    shell = shutil.which("dash")
    if request.param == "bash-as-sh":
        shell = str(bin_dir / "sh")
        os.symlink(shutil.which("bash"), shell)
    env = {
        "PATH": f"{bin_dir}:{os.environ['PATH']}",
        "HOME": os.environ["HOME"],
        "CALLS": str(calls),
    }

    def launch(arguments, **extra_env):
        return subprocess.Popen(
            [shell, str(CHAIN), *arguments],
            cwd=tmp_path,
            env={**env, **extra_env},
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )

    return launch, calls


def recorded(calls, name):
    return (calls / name).read_text().splitlines()


JOB = {
    "SLURM_JOB_ID": "17",
    "SLURM_JOB_NAME": "chain-test",
    "SLURM_CPUS_PER_TASK": "64",
    "CHAIN_SBATCH_OPTIONS": "-p\ngpu\n--gres=gpu:2",
}


def test_first_call_submits_itself(chain):
    launch, calls = chain
    process = launch(
        ["-p", "gpu", "--gres=gpu:2", "--", "train", "--configfile", "a b.yaml"]
    )
    assert process.wait(timeout=30) == 0
    assert recorded(calls, "sbatch") == [
        "-p",
        "gpu",
        "--gres=gpu:2",
        "--job-name=node-chain",
        "--output=logs/chain/%x.%j.out",
        "--signal=B:INT@300",
        str(CHAIN),
        "train",
        "--configfile",
        "a b.yaml",
    ]


def test_finished_run_cancels_its_successor(chain, tmp_path):
    launch, calls = chain
    process = launch(
        ["train", "--configfile", "a b.yaml"],
        SLURM_SUBMIT_DIR=str(tmp_path),
        CHAIN_SCRIPT=str(CHAIN),
        **JOB,
    )
    output, _ = process.communicate(timeout=30)
    assert process.returncode == 0, output
    assert recorded(calls, "sbatch") == [
        "-p",
        "gpu",
        "--gres=gpu:2",
        "--parsable",
        "--dependency=afterany:17",
        "--job-name=chain-test",
        "--output=logs/chain/%x.%j.out",
        "--signal=B:INT@300",
        str(CHAIN),
        "train",
        "--configfile",
        "a b.yaml",
    ]
    assert recorded(calls, "snakemake") == [
        "train",
        "--configfile",
        "a b.yaml",
        "--profile",
        "profiles/local",
        "--resources",
        "gpu=2",
        "--cores",
        "64",
    ]
    assert recorded(calls, "scancel") == ["4242"]


def test_sigint_stops_snakemake_and_keeps_the_successor(chain, tmp_path):
    launch, calls = chain
    process = launch(
        ["train"],
        SLURM_SUBMIT_DIR=str(tmp_path),
        CHAIN_SCRIPT=str(CHAIN),
        SNAKEMAKE_RUNS_UNTIL_SIGINT="1",
        **JOB,
    )
    deadline = time.time() + 30
    while not (calls / "started").exists():
        assert time.time() < deadline, "the Snakemake stand-in never started"
        time.sleep(0.05)
    time.sleep(0.5)
    # SLURM's --signal=B:INT reaches the batch shell only.
    process.send_signal(signal.SIGINT)
    output, _ = process.communicate(timeout=30)
    assert process.returncode == 1, output
    assert (calls / "driver_interrupted").exists(), output
    assert (calls / "job_interrupted").exists(), output
    assert not (calls / "scancel").exists(), output
