#!/usr/bin/env bash
# User-space installer for SEXmer v2.0.0

set -euo pipefail

BIN_DIR="${HOME}/.cargo/bin"
PORTABLE=0
CN_MIRROR=0
CLEAN=0

usage() {
    cat <<'EOF'
Usage: ./install.sh [OPTIONS]

Optionals:
  --portable         Omit -C target-cpu=native for heterogeneous HPC clusters
  --cn               Use Mainland China Rust/crates.io mirror (rsproxy.cn)
  --bin-dir DIR      Install destination directory                              [default: ~/.cargo/bin]
  --clean            Run cargo clean after install to save disk space
  -h, --help         Show this help message and exit
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --portable) PORTABLE=1; shift ;;
        --cn)       CN_MIRROR=1; shift ;;
        --bin-dir)  BIN_DIR="$2"; shift 2 ;;
        --clean)    CLEAN=1; shift ;;
        -h|--help)  usage; exit 0 ;;
        *)          echo "[ERROR] Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd -P)"
cd "$SCRIPT_DIR"

if [[ "$CN_MIRROR" -eq 1 ]]; then
    export RUSTUP_DIST_SERVER="${RUSTUP_DIST_SERVER:-https://rsproxy.cn}"
    export RUSTUP_UPDATE_ROOT="${RUSTUP_UPDATE_ROOT:-https://rsproxy.cn/rustup}"
    export CARGO_REGISTRIES_CRATES_IO_PROTOCOL="sparse"
    export CARGO_SOURCE_CRATES_IO_REPLACE_WITH="rsproxy-sparse"
    export CARGO_SOURCE_RSPROXY_SPARSE_REGISTRY="sparse+https://rsproxy.cn/index/"
fi

if ! command -v cargo &>/dev/null; then
    echo "[INFO] Rust toolchain not found; installing user-space rustup..." >&2
    if [[ "$CN_MIRROR" -eq 1 ]]; then
        curl --proto '=https' --tlsv1.2 -sSf https://rsproxy.cn/rustup-init.sh | sh -s -- -y --no-modify-path
    else
        curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path
    fi
    export PATH="${HOME}/.cargo/bin:${PATH}"
fi

if [[ "$PORTABLE" -eq 0 ]]; then
    export RUSTFLAGS="${RUSTFLAGS:-} -C target-cpu=native"
    echo "[INFO] Building SEXmer (release, native SIMD target-cpu=native)..." >&2
else
    echo "[INFO] Building SEXmer (release, portable CPU target)..." >&2
fi

if [[ -f Cargo.lock ]]; then
    cargo build --release --locked --bin SEXmer
else
    cargo build --release --bin SEXmer
fi

mkdir -p "$BIN_DIR"
TARGET_BIN="${BIN_DIR}/SEXmer"
TMP_BIN="${TARGET_BIN}.tmp.$$"
cp "target/release/SEXmer" "$TMP_BIN"
chmod 0755 "$TMP_BIN"
mv -f "$TMP_BIN" "$TARGET_BIN"

# Also place a local backup binary right in the repository root so users can always run
# ./SEXmer (or /full/path/to/SEXmer) even if PATH is not yet reloaded in the current shell.
LOCAL_BIN="${SCRIPT_DIR}/SEXmer"
LOCAL_TMP="${LOCAL_BIN}.tmp.$$"
cp "target/release/SEXmer" "$LOCAL_TMP"
chmod 0755 "$LOCAL_TMP"
mv -f "$LOCAL_TMP" "$LOCAL_BIN"

echo "[INFO] Installed SEXmer to: ${TARGET_BIN}" >&2
echo "[INFO] Local backup binary: ${LOCAL_BIN}" >&2

if [[ ":$PATH:" != *":${BIN_DIR}:"* ]]; then
    SHELL_RC="${HOME}/.bashrc"
    [[ "${SHELL:-}" == *zsh ]] && SHELL_RC="${HOME}/.zshrc"
    EXPORT_LINE="export PATH=\"${BIN_DIR}:\$PATH\""
    if [[ ! -f "$SHELL_RC" ]] || ! grep -Fq "$EXPORT_LINE" "$SHELL_RC"; then
        printf '\n# SEXmer binary path\n%s\n' "$EXPORT_LINE" >> "$SHELL_RC"
        echo "[INFO] Added ${BIN_DIR} to PATH in ${SHELL_RC}" >&2
    fi
    echo "[INFO] To use 'SEXmer' immediately in this shell, run:" >&2
    echo "       source ${SHELL_RC}" >&2
    echo "       (or run directly now: ${LOCAL_BIN} -h)" >&2
fi

if [[ "$CLEAN" -eq 1 ]]; then
    cargo clean
fi

"${TARGET_BIN}" -v
