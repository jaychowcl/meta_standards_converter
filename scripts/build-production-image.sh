#!/usr/bin/env bash
# =============================================================================
# Authors
#
# Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
# https://github.com/jaychowcl
# https://saezlab.org
# https://www.ebi.ac.uk/about/teams/functional-genomics/
# =============================================================================
# Export a local, revision-stamped Docker archive for the frontend/deployment handoff.
set -euo pipefail
repo=$(git rev-parse --show-toplevel)
revision=$(git -C "$repo" rev-parse HEAD)
short_rev=$(git -C "$repo" rev-parse --short=12 "$revision")
version=$(git -C "$repo" show "$revision:pyproject.toml" | python3 -c 'import sys,tomllib; print(tomllib.loads(sys.stdin.read())["project"]["version"])')
tag="msc-production:$version-$short_rev"
destination=${1:-"$repo/docker"}
mkdir -p "$destination"
scratch=$(mktemp -d "$destination/.msc-build.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
archive="msc-production-$version-$short_rev-linux-amd64.tar"
git -C "$repo" archive "$revision" -- Dockerfile .dockerignore packaging/production src pyproject.toml README.md LICENSE |
    docker build --platform linux/amd64 --target production --build-arg "VCS_REF=$revision" \
        --build-arg "MSC_VERSION=$version" -t "$tag" -
docker save "$tag" -o "$scratch/$archive"
(cd "$scratch" && sha256sum "$archive" > "$archive.sha256")
mv "$scratch/$archive" "$scratch/$archive.sha256" "$destination/"
printf '%s\n' "$tag" "$destination/$archive" "$destination/$archive.sha256"
