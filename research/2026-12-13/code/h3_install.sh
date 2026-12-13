#!/usr/bin/env bash
# Fetch pinned upstream Linux x86-64 assets locally, never from an array task.
set -euo pipefail
mkdir -p "${H3_BIN:-.h3-bin}"
cd "${H3_BIN:-.h3-bin}"
release=https://github.com/Theoretical-Chemistry-Group-UCLouvain/std2/releases/download/v1.6.3
fetch() {
    curl --retry 3 -fsSL "$1" -o "$2"
    printf '%s  %s\n' "$3" "$2" | sha256sum -c -
}
fetch "$release/stda_v1.6.3" stda 9701f1d08e79dd560f44fbae61d126eaacd944eb8f67fca0820621b90033af80
fetch "$release/xtb4stda" x4 aa5ba03321607dccc0bd01196876a16c5825100672c0acc0ac06631eb40b7d8e
fetch https://github.com/grimme-lab/xtb/releases/download/v6.7.1/xtb-6.7.1-linux-x86_64.tar.xz \
    xtb.tar.xz 62a8d18778286e815292ee53d76ce447daf460a4dea3782c0f25cbac7019b5df
fetch https://codeload.github.com/grimme-lab/xtb4stda/tar.gz/refs/tags/v1.0 \
    xtb4stda.tar.gz 7bf5f1cfb2f5c4b5896a5d2c5d303f0fc892e92f9798ea5835fe14e76cca7a46
tar xJf xtb.tar.xz
tar xzf xtb4stda.tar.gz
chmod +x x4 stda xtb-dist/bin/xtb
