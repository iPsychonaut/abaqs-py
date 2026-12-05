#!/usr/bin/env bash
#
# One-time setup for ABAQS parity testing. ONE conda env holds everything.
#   * apt:   JDK + Maven, builds the upstream Java jar at the pinned commit.
#   * mamba: a single env ('abaqs' by default) with Python 3.12, compleasm,
#            biopython, and the editable-installed Python port.
#
# The Java side is pinned: abaqs-py claims parity with upstream commit
# $ABAQS_JAVA_COMMIT only. The script clones upstream when $ABAQS_JAVA_DIR
# does not exist, checks out the pinned commit (detached), builds the jar and
# writes the build record (commit, java and mvn versions, jar sha256) to
# $ABAQS_JAVA_DIR/target/abaqs-build-provenance.txt.
#
# Usage:
#   bash setup_env.sh
#   ABAQS_ENV=myenv bash setup_env.sh     # install into a different/existing env
#   SKIP_APT=1 bash setup_env.sh          # JDK and Maven are already installed
#   JAVA_ONLY=1 bash setup_env.sh         # build the pinned jar and stop
#
set -euo pipefail

ABAQS_JAVA_DIR="${ABAQS_JAVA_DIR:-/mnt/c/Users/theda/Desktop/abaqs-java}"
ABAQS_JAVA_REPO="${ABAQS_JAVA_REPO:-https://github.com/mycocosm-lbl/abaqs}"
ABAQS_JAVA_COMMIT="${ABAQS_JAVA_COMMIT:-3059a8040aebb99c9bdaa0d5f2f1353057a4301d}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ABAQS_PY_DIR="${ABAQS_PY_DIR:-$(cd "$SCRIPT_DIR/../.." && pwd)}"
ABAQS_ENV="${ABAQS_ENV:-abaqs}"

if [ -z "${SKIP_APT:-}" ]; then
  echo "==> Installing the JDK + Maven (apt) to build the Java jar..."
  sudo apt-get update
  sudo apt-get install -y openjdk-21-jdk maven git tar gzip findutils gawk curl
fi

echo
echo "==> Checking out upstream ABAQS at $ABAQS_JAVA_COMMIT..."
if [ ! -d "$ABAQS_JAVA_DIR/.git" ]; then
  git clone "$ABAQS_JAVA_REPO" "$ABAQS_JAVA_DIR"
fi
if ! git -C "$ABAQS_JAVA_DIR" cat-file -e "$ABAQS_JAVA_COMMIT^{commit}" 2>/dev/null; then
  git -C "$ABAQS_JAVA_DIR" fetch origin
fi
if [ -n "$(git -C "$ABAQS_JAVA_DIR" status --porcelain --untracked-files=no)" ]; then
  echo "    ERROR: $ABAQS_JAVA_DIR has local changes; the parity jar must be built from a clean checkout." >&2
  exit 1
fi
git -C "$ABAQS_JAVA_DIR" checkout --quiet --detach "$ABAQS_JAVA_COMMIT"
HEAD_COMMIT="$(git -C "$ABAQS_JAVA_DIR" rev-parse HEAD)"
[ "$HEAD_COMMIT" = "$ABAQS_JAVA_COMMIT" ] || { echo "    ERROR: HEAD is $HEAD_COMMIT" >&2; exit 1; }

echo
echo "==> Building the Java jar..."
( cd "$ABAQS_JAVA_DIR" && mvn -q -B clean package )
JAR="$ABAQS_JAVA_DIR/target/abaqs-jar-with-dependencies.jar"
[ -f "$JAR" ] && echo "    OK: $JAR" || { echo "    ERROR: jar not built" >&2; exit 1; }

PROVENANCE="$ABAQS_JAVA_DIR/target/abaqs-build-provenance.txt"
{
  echo "upstream: $ABAQS_JAVA_REPO"
  echo "commit: $HEAD_COMMIT"
  echo "jar sha256: $(sha256sum "$JAR" | awk '{print $1}')"
  echo "java -version:"
  java -version 2>&1
  echo "mvn -version:"
  mvn -version 2>&1
} > "$PROVENANCE"
echo "==> Build record ($PROVENANCE):"
sed 's/^/    /' "$PROVENANCE"

if [ -n "${JAVA_ONLY:-}" ]; then
  exit 0
fi

echo
command -v mamba >/dev/null 2>&1 || { echo "ERROR: mamba not on PATH." >&2; exit 1; }
# bioconda's `compleasm` recipe drags in sepp->pasta->dendropy, whose pins are
# self-contradictory and won't solve; and compleasm isn't on PyPI. But compleasm
# is a single self-contained script whose only external tool is miniprot. So we
# get miniprot + pandas from conda (trivial solve) and drop compleasm.py into the
# env's bin below. --override-channels avoids the Anaconda 'defaults' TOS channel.
CHANNELS=(--override-channels -c conda-forge -c bioconda)
if conda env list | awk '{print $1}' | grep -qx "$ABAQS_ENV"; then
  echo "==> Env '$ABAQS_ENV' exists. Adding miniprot + pandas + biopython..."
  mamba install -y -n "$ABAQS_ENV" "${CHANNELS[@]}" miniprot pandas biopython
else
  echo "==> Creating env '$ABAQS_ENV' (python 3.12 + miniprot + pandas + biopython)..."
  mamba create -y -n "$ABAQS_ENV" "${CHANNELS[@]}" python=3.12 miniprot pandas biopython pip
fi

echo
echo "==> Installing the Python port (editable) into '$ABAQS_ENV'..."
conda run -n "$ABAQS_ENV" python -m pip install -e "$ABAQS_PY_DIR"

echo
echo "==> Installing the standalone compleasm script into the env's bin..."
CL_VER="${COMPLEASM_VERSION:-0.2.6}"
ENV_BIN="$(conda info --base)/envs/$ABAQS_ENV/bin"
curl -fsSL "https://raw.githubusercontent.com/huangnengCSU/compleasm/v${CL_VER}/compleasm.py" \
     -o "$ENV_BIN/compleasm" \
  || curl -fsSL "https://raw.githubusercontent.com/huangnengCSU/compleasm/main/compleasm.py" \
     -o "$ENV_BIN/compleasm"
chmod +x "$ENV_BIN/compleasm"

echo
echo "==> Verifying:"
conda run -n "$ABAQS_ENV" python --version
conda run -n "$ABAQS_ENV" abaqs --version
conda run -n "$ABAQS_ENV" compleasm --version 2>/dev/null || true

echo
echo "==> Setup complete. Everything (abaqs + compleasm) lives in env '$ABAQS_ENV'."
echo "    Run all three tests with:"
echo "        conda activate $ABAQS_ENV"
echo "        RAW_DIR=/mnt/c/Users/theda/Downloads bash run_all_tests.sh"
