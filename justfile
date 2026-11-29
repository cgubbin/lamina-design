set shell := ["bash", "-eu", "-o", "pipefail", "-c"]

# -----------------------
# Version (read-only)
# -----------------------

version:
    cargo metadata --format-version 1 \
        | jq -r '.packages[] | select(.name=="lamina-design") | .version'

# -----------------------
# Core workflow
# -----------------------

default:
    @just --list

preflight:
    git diff --quiet || (echo "Working tree not clean" && exit 1)
    git diff --cached --quiet || (echo "Staged changes exist" && exit 1)

    just flake-check
    cargo check
    cargo build --release
    cargo publish --dry-run

test:
    cargo test --all

lint:
    cargo fmt --all -- --check
    cargo clippy --all-targets --all-features -- -D warnings

ci:
    just lint
    just test
    just docs
    just flake-check

# -----------------------
# Docs
# -----------------------

readme:
    cargo readme > README.md
    git diff --exit-code README.md

docs:
    cargo doc --no-deps

# -----------------------
# Coverage (llvm-cov)
# -----------------------

coverage:
    cargo llvm-cov \
        --workspace \
        --all-features \
        --doc \
        --no-report

coverage-ci:
    cargo llvm-cov \
        --workspace \
        --all-features \
        --doc \
        --lcov \
        --output-path lcov.info

# -----------------------
# Dev
# -----------------------

run *args:
    cargo run --example bragg_design -- {{args}}

slab:
    cargo run --example slab_design

watch:
    cargo watch -x check -x test

check:
    cargo watch -x check 

bench:
    cargo bench

nix-build:
    nix build

flake-check:
    nix flake check

clean:
    cargo clean

# -----------------------
# Release
# -----------------------

release type:
    just preflight
    just test
    just docs
    just lint
    just readme

    bash .scripts/release.sh {{type}}
