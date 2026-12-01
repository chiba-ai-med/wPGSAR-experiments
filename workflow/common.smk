# Settings shared by every workflow/NN_*.smk (included, never run on its own).
#
# Every rule that computes something runs inside a container image through
# Singularity (`snakemake --use-singularity`), referenced by the digest pinned
# in config/pins.env.
import subprocess
from snakemake.utils import min_version

min_version("8.10.0")


def read_pins(path="config/pins.env"):
    pins = {}
    for line in open(path):
        line = line.strip()
        if line and not line.startswith("#"):
            key, value = line.split("=", 1)
            pins[key] = value
    return pins


def git(*args):
    try:
        return subprocess.run(("git",) + args, capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return ""


PINS = read_pins()
R_IMAGE = f"{PINS['WPGSAR_EXP_R_IMAGE']}@{PINS['WPGSAR_EXP_R_IMAGE_DIGEST']}"
R_CONTAINER = f"docker://{R_IMAGE}"

# One thread per process unless overridden with `--config threads=N`.
THREADS = int(config.get("threads", 1))

# State of this repository's code when the workflow starts. results/ is
# excluded so that regenerating results does not make the code look modified.
EXP_COMMIT = git("rev-parse", "HEAD")
EXP_DIRTY = bool(git("status", "--porcelain", "--", ".", ":(exclude)results"))

ENV = {
    "WPGSAR_EXP_ROOT": "$PWD",
    "WPGSAR_EXP_COMMIT": EXP_COMMIT,
    "WPGSAR_EXP_DIRTY": str(int(EXP_DIRTY)),
    "WPGSAR_EXP_R_IMAGE": PINS["WPGSAR_EXP_R_IMAGE"],
    "WPGSAR_EXP_R_IMAGE_DIGEST": PINS["WPGSAR_EXP_R_IMAGE_DIGEST"],
    "OMP_NUM_THREADS": THREADS,
    "OPENBLAS_NUM_THREADS": THREADS,
    "MKL_NUM_THREADS": THREADS,
    # keep the run independent of the user's own R configuration
    "R_PROFILE_USER": "/dev/null",
    "R_ENVIRON_USER": "/dev/null",
    "R_LIBS_USER": "/nonexistent",
    "LC_ALL": "C.UTF-8",
    "TZ": "UTC",
}
shell.prefix("set -euo pipefail; export " + " ".join(f'{k}="{v}"' for k, v in ENV.items()) + "; ")
