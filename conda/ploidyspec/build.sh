#!/bin/bash
set -xe

# the Rust binary: the crate is in rust/ (the repository root is its workspace)
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
cargo install --verbose --locked --no-track --root "${PREFIX}" --path rust

# ploidyspec-plots and ploidyspec-py
${PYTHON} -m pip install . --no-deps --no-build-isolation -vvv
