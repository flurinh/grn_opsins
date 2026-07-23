#!/usr/bin/env bash
set -euo pipefail

usage() {
    echo "Usage: $0 VERSION [--push]" >&2
    echo "Example: $0 1.1.0" >&2
}

version="${1:-}"
mode="${2:-}"
if [[ -z "$version" || ( -n "$mode" && "$mode" != "--push" ) || $# -gt 2 ]]; then
    usage
    exit 2
fi
if [[ ! "$version" =~ ^[0-9A-Za-z][0-9A-Za-z._-]*$ ]]; then
    echo "Invalid container tag: $version" >&2
    exit 2
fi

repo_root="$(git rev-parse --show-toplevel)"
cd "$repo_root"

if [[ -n "$(git status --porcelain)" ]]; then
    echo "Refusing to release a dirty checkout. Commit or stash changes first." >&2
    exit 1
fi

submodule_state="$(git submodule status -- protos)"
if [[ "$submodule_state" != " "* ]]; then
    echo "The protos submodule is missing, conflicted, or not at the recorded revision:" >&2
    echo "$submodule_state" >&2
    exit 1
fi

source_rev="$(git rev-parse HEAD)"
short_rev="$(git rev-parse --short=12 HEAD)"
refresh_token="${ZENODO_REFRESH_TOKEN:-$(date -u +%Y%m%dT%H%M%SZ)}"
platform="${RHODO_PLATFORM:-linux/amd64}"

backend_repo="${BACKEND_REPO:-gitea.psi.ch/hidber_f/mogrn/backend}"
frontend_repo="${FRONTEND_REPO:-gitea.psi.ch/hidber_f/mogrn/frontend}"
backend_image="${backend_repo}:${version}"
frontend_image="${frontend_repo}:${version}"
backend_revision_image="${backend_repo}:sha-${short_rev}"
frontend_revision_image="${frontend_repo}:sha-${short_rev}"

echo "Building Rhodo ${version} from ${source_rev} for ${platform}"
echo "Zenodo refresh token: ${refresh_token}"

docker buildx build --load --pull --platform "$platform" \
    --build-arg "ZENODO_REFRESH_TOKEN=${refresh_token}" \
    --build-arg "SOURCE_REV=${source_rev}" \
    --tag "$backend_image" \
    --tag "$backend_revision_image" \
    --file backend/Dockerfile .

docker buildx build --load --pull --platform "$platform" \
    --build-arg "REACT_APP_API_URL=/api" \
    --build-arg "SOURCE_REV=${source_rev}" \
    --tag "$frontend_image" \
    --tag "$frontend_revision_image" \
    --file frontend/Dockerfile frontend

docker run --rm "$backend_image" python -c \
    'import main; counts = main.GROUNDTRUTH["counts"]; assert counts["structure_files"] == 130; assert counts["grn_reference_rows"] == 130; assert counts["function_cards"] == 84; print(counts)'
docker run --rm "$frontend_image" nginx -t

echo "Validated $backend_image"
echo "Validated $frontend_image"

if [[ "$mode" == "--push" ]]; then
    docker push "$backend_image"
    docker push "$backend_revision_image"
    docker push "$frontend_image"
    docker push "$frontend_revision_image"
    echo "Pushed version and source-revision tags to gitea.psi.ch"
else
    echo "Images were built locally only. Re-run with --push after docker login gitea.psi.ch."
fi
