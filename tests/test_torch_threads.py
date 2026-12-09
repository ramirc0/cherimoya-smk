"""tangermeme's numba kernels must not resize PyTorch's CPU thread pool."""

import os
import subprocess
import sys

import pytest

PROBE = """
import torch
torch.set_num_threads(2)
from tangermeme.utils import one_hot_encode
one_hot_encode("ACGT" * 2**18, n_jobs=-1)
print(torch.get_num_threads())
"""


@pytest.mark.skipif(
    len(os.sched_getaffinity(0)) <= 3, reason="needs over 3 CPUs to show a resize"
)
def test_numba_keeps_torch_threads():
    env = {
        k: v
        for k, v in os.environ.items()
        if k not in ("OMP_NUM_THREADS", "NUMBA_NUM_THREADS")
    }
    # numba prefers TBB where the host has libtbb, and TBB leaves OpenMP alone.
    env["NUMBA_THREADING_LAYER"] = "omp"
    result = subprocess.run(
        [sys.executable, "-c", PROBE],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert int(result.stdout.split()[-1]) == 2
