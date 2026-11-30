# Releasing

Versions and dependency minimums are changed in reviewed PRs before tagging.
Package versions are independent; release-dependencies.json pins the sibling
source/version tuple. Update pins when a dependency release/version changes.

Use Bash, Git and Python 3.11+ to promote an explicit version already on clean,
synchronised main:

```
just release X.Y.Z
```

This creates/pushes only vX.Y.Z. It does not bump versions, commit source or
publish locally. GitHub Actions is the single crates.io publisher. Existing
local/remote tags, dirty/stale/non-main trees and version mismatch are refused.
A failed push can leave the intended local tag for deliberate inspection; the
helper never deletes or force-updates tags. LAMINA_RELEASE_REMOTE selects the
remote if it is not origin. No --tags push or local cargo publish is performed.

CI validates pinned source/version checkouts, runs source tests and then tests
the packaged archive outside sibling trees with registry-only dependencies.
Existing unpublished APIs must be released upstream and declared with an adequate
minimum version before downstream publication. Wait for successful registry
availability between dependency tag promotions.

Release provenance, input pins, lockfiles, test logs and artifact hashes are
uploaded as workflow artifacts. Archive this evidence into the programme record
before its GitHub Actions retention expires. A run validates only its target;
MSRV/other platforms require their own executed evidence. Publisher/environment
configuration is external: adding a workflow does not itself register a trusted
publisher. No release should be triggered until that activation is verified.

## First release bootstrap

Crates.io requires an API-token-authenticated first publication before a trusted
publisher can be configured. For 0.1.0 only, run the same source and isolated
archive checks on the final clean release commit, publish with the existing local
Cargo credential, then register cgubbin/lamina-design, release.yml, environment
crates-io as the trusted publisher. Never put the credential in logs or source.

Push the version tag after registry identity and publisher registration are
verified. The tagged job still runs all checks and compares the packaged archive
checksum with crates.io. It skips duplicate publication only for the exact same
archive; a checksum mismatch or registry error fails closed. Subsequent new
versions use the normal CI OIDC publisher.

Design retains Rust 1.85 for its solver-independent runtime library. Its modal
examples and full development suite require the current mode toolchain (Rust
1.94+). Verify the runtime library separately on 1.85; do not infer that solver
dev dependencies share that minimum. Bootstrap uses the same official Rust
1.100.1 toolchain as the hosted release build for exact archive reproduction.
