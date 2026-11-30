#!/usr/bin/env bash
# Exercise the archive from outside the sibling tree before obtaining a publish token.
set -euo pipefail
root=$(pwd)
checker="$root/.scripts/release_metadata.py"
name=$(python3 -c 'import tomllib; print(tomllib.load(open("Cargo.toml","rb"))["package"]["name"])')
cargo package -p "$name" --locked
archive=$(python3 - <<'PY'
import json, pathlib, subprocess, tomllib
root=pathlib.Path.cwd()
p=tomllib.loads((root/'Cargo.toml').read_text())['package']
meta=json.loads(subprocess.check_output(['cargo','metadata','--no-deps','--format-version','1','--locked']))
print(pathlib.Path(meta['target_directory'])/'package'/f'{p["name"]}-{p["version"]}.crate')
PY
)
probe=$(mktemp -d)
trap 'rm -rf "$probe"' EXIT
python3 - "$archive" "$probe" <<'PY'
import pathlib, sys, tarfile
archive, destination=map(pathlib.Path,sys.argv[1:])
with tarfile.open(archive) as tf:
    for m in tf.getmembers():
        path=pathlib.Path(m.name)
        if path.is_absolute() or '..' in path.parts or m.issym() or m.islnk():
            raise ValueError('invalid archive member')
    tf.extractall(destination, filter='data')
PY
# No sibling path configuration or patches are passed into this directory.
cd "$probe/$(basename "$archive" .crate)"
# Manifest-directory constants in cached test binaries must point at this extraction.
export CARGO_TARGET_DIR="$probe/target"
cargo metadata --locked --format-version 1 | python3 "$checker" registry
profile=$(python3 -c 'import tomllib; p=tomllib.load(open("Cargo.toml","rb")); print("release-test" if "release-test" in p.get("profile", {}) else "release")')
cargo test --locked --profile "$profile" --all-targets --all-features
