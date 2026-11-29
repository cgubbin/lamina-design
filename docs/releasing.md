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
