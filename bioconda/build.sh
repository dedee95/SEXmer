#!/usr/bin/env bash
set -xeo pipefail

# Portable Bioconda build (do NOT set target-cpu=native so binaries run on all cluster nodes)
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

RUST_BACKTRACE=1 cargo install \
  --verbose \
  --locked \
  --no-track \
  --root "${PREFIX}" \
  --path crates/sexmer-cli
