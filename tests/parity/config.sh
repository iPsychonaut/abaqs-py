# Shared, overridable paths and the pinned Java reference revision.
ABAQS_PARITY_DIR="${ABAQS_PARITY_DIR:-$HOME/abaqs-parity}"
ABAQS_JAVA_REPO="${ABAQS_JAVA_REPO:-https://github.com/mycocosm-lbl/abaqs.git}"
ABAQS_JAVA_REV="${ABAQS_JAVA_REV:-3059a8040aebb99c9bdaa0d5f2f1353057a4301d}"
ABAQS_JAVA_DIR="${ABAQS_JAVA_DIR:-$ABAQS_PARITY_DIR/abaqs-java}"
JAR="${JAR:-$ABAQS_JAVA_DIR/target/abaqs-jar-with-dependencies.jar}"
ABAQS_PY_DIR="${ABAQS_PY_DIR:-$(cd "$SCRIPT_DIR/../.." && pwd)}"

# Print the full HEAD revision, marking any working-tree changes explicitly.
parity_revision() {
  local dir="$1" fallback="$2" rev status
  if rev="$(git -C "$dir" rev-parse HEAD 2>/dev/null)"; then
    if ! status="$(git -C "$dir" status --porcelain 2>/dev/null)"; then
      rev+="+status-unknown"
    elif [[ -n "$status" ]]; then
      rev+="+dirty"
    fi
    printf '%s\n' "$rev"
  else
    printf '%s\n' "$fallback"
  fi
}
