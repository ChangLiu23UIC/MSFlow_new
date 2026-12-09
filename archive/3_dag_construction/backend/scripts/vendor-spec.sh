#!/usr/bin/env bash
# Rebuild the vendored msflow-spec wheel from the sibling spec-engine checkout.
#
# The wheel is vendored rather than referenced by path because a path source outside
# the Docker build context cannot be resolved inside the image. That means this is a
# BUILD ARTEFACT: after changing the spec engine, run this or the container keeps
# running the old code.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BACKEND="$(dirname "$HERE")"
SPEC_REPO="${MSFLOW_SPEC_REPO:-$BACKEND/../../yaml_workflow_gen}"

if [ ! -f "$SPEC_REPO/pyproject.toml" ]; then
    echo "spec engine not found at $SPEC_REPO" >&2
    echo "set MSFLOW_SPEC_REPO to its checkout" >&2
    exit 1
fi

echo "building wheel from $SPEC_REPO"
(cd "$SPEC_REPO" && uv build --wheel)

rm -f "$BACKEND"/vendor/msflow_spec-*.whl
mkdir -p "$BACKEND/vendor"
cp "$SPEC_REPO"/dist/msflow_spec-*.whl "$BACKEND/vendor/"

echo "vendored: $(ls "$BACKEND"/vendor/msflow_spec-*.whl)"
# Same version, new bytes: a plain `uv lock` keeps the old hash and `uv sync` then fails.
echo "now run: uv lock --upgrade-package msflow-spec && uv sync --reinstall-package msflow-spec"
