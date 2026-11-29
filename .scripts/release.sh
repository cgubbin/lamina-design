#!/usr/bin/env bash
# Promote one reviewed version tag. GitHub Actions is the only publisher.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo 'usage: release.sh VERSION [rust|python] (version must already be merged)' >&2
  exit 2
fi
version=$1
channel=${2:-rust}
if [[ ! $version =~ ^[0-9]+\.[0-9]+\.[0-9]+([.-][0-9A-Za-z.-]+)?$ ]]; then
  echo 'invalid explicit version' >&2; exit 2
fi
root=$(git rev-parse --show-toplevel)
cd "$root"
if [[ -n $(git status --porcelain --untracked-files=normal) ]]; then
  echo 'release requires a clean source tree' >&2; exit 1
fi
if [[ $(git branch --show-current) != main ]]; then
  echo 'release requires the reviewed main branch' >&2; exit 1
fi
case "$channel" in
  rust) tag="v$version" ;;
  python) tag="lamina-py-v$version" ;;
  *) echo 'channel must be rust or python' >&2; exit 2 ;;
esac
python3 .scripts/release_metadata.py tag --channel "$channel" --tag "$tag"
remote=${LAMINA_RELEASE_REMOTE:-origin}
git fetch "$remote" "refs/heads/main:refs/remotes/$remote/main"
head=$(git rev-parse HEAD)
if [[ $head != "$(git rev-parse "$remote/main")" ]]; then
  echo 'local main differs from remote main' >&2; exit 1
fi
if git show-ref --verify --quiet "refs/tags/$tag"; then
  echo 'release tag already exists locally' >&2; exit 1
fi
set +e
git ls-remote --exit-code --tags "$remote" "refs/tags/$tag" >/dev/null
remote_status=$?
set -e
if [[ $remote_status -eq 0 ]]; then
  echo 'release tag already exists remotely' >&2; exit 1
elif [[ $remote_status -ne 2 ]]; then
  echo 'could not establish remote tag state' >&2; exit "$remote_status"
fi
git tag -a "$tag" -m "Release $tag" "$head"
git push "$remote" "refs/tags/$tag:refs/tags/$tag"
printf 'Pushed %s; follow the GitHub Actions publishing job.\n' "$tag"
