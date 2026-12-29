#!/usr/bin/env bash
#
# Prebuild script to synchronize compile-time version macros in stress.h
# with $STRESS_VERSION, script argument, or git tags.
#
# Priority:
#   1. Script argument:       ./scripts/update_version.sh 1.2.3
#   2. Environment variable:  export STRESS_VERSION=1.2.3
#   3. Git tag:               git describe --tags --abbrev=0
#
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HEADER_FILE="${ROOT_DIR}/stress.h"
DOXYFILE="${ROOT_DIR}/Doxyfile"

# 1. Determine version: argument > STRESS_VERSION env > git tag
VERSION=""
if [ -n "${1:-}" ]; then
    VERSION="$1"
elif [ -n "${STRESS_VERSION:-}" ]; then
    VERSION="${STRESS_VERSION}"
elif [ -d "${ROOT_DIR}/.git" ] || command -v git &>/dev/null; then
    VERSION="$(git -C "${ROOT_DIR}" describe --tags --abbrev=0 2>/dev/null || true)"
fi

if [ -z "${VERSION}" ]; then
    echo "warning: no version argument, STRESS_VERSION env var, or git tag found; leaving ${HEADER_FILE} unchanged" >&2
    exit 0
fi

# Strip leading 'v' if present (e.g. v1.2.3 -> 1.2.3)
VERSION="${VERSION#v}"

# Validate X.Y.Z (with optional pre-release tag, e.g. 1.2.3-rc1)
if ! printf '%s' "${VERSION}" | grep -qE '^[0-9]+\.[0-9]+\.[0-9]+'; then
    echo "error: version '${VERSION}' is not a valid semver (must start with X.Y.Z)" >&2
    exit 1
fi

IFS='.' read -r MAJOR MINOR REST <<< "${VERSION}"
PATCH="${REST%%-*}" # Strip pre-release suffix for integer calculation

MAJOR="${MAJOR:-0}"
MINOR="${MINOR:-0}"
PATCH="${PATCH:-0}"

VERSION_INT=$(( MAJOR * 10000 + MINOR * 100 + PATCH ))
VERSION_STR="${MAJOR}.${MINOR}.${PATCH}"

# 2. Check if update is needed (idempotent)
CURRENT_STR="$(grep -E '^#define STRESS_VERSION ' "${HEADER_FILE}" | awk -F'"' '{print $2}' || true)"
CURRENT_DOXY_STR=""
if [ -f "${DOXYFILE}" ]; then
    CURRENT_DOXY_STR="$(grep -E '^PROJECT_NUMBER[[:space:]]*=' "${DOXYFILE}" | sed -E 's/^PROJECT_NUMBER[[:space:]]*=[[:space:]]*//' | tr -d '"' || true)"
fi

if [ "${CURRENT_STR}" = "${VERSION_STR}" ] && { [ ! -f "${DOXYFILE}" ] || [ "${CURRENT_DOXY_STR}" = "${VERSION_STR}" ]; }; then
    echo "stress.h version is already up to date (${VERSION_STR})."
    exit 0
fi

# 3. Update stress.h and Doxyfile
if [ "${CURRENT_STR}" != "${VERSION_STR}" ]; then
    sed -i -E \
      -e "s/^#define STRESS_VERSION_MAJOR .*/#define STRESS_VERSION_MAJOR ${MAJOR}/" \
      -e "s/^#define STRESS_VERSION_MINOR .*/#define STRESS_VERSION_MINOR ${MINOR}/" \
      -e "s/^#define STRESS_VERSION_PATCH .*/#define STRESS_VERSION_PATCH ${PATCH}/" \
      -e "s/^#define STRESS_VERSION_INT .*/#define STRESS_VERSION_INT ${VERSION_INT}/" \
      -e "s/^#define STRESS_VERSION .*/#define STRESS_VERSION \"${VERSION_STR}\"/" \
      "${HEADER_FILE}"
    echo "Updated ${HEADER_FILE} to version ${VERSION_STR} (INT: ${VERSION_INT})"
fi

if [ -f "${DOXYFILE}" ] && [ "${CURRENT_DOXY_STR}" != "${VERSION_STR}" ]; then
    sed -i -E \
      -e "s/^PROJECT_NUMBER[[:space:]]*=.*/PROJECT_NUMBER         = ${VERSION_STR}/" \
      "${DOXYFILE}"
    echo "Updated ${DOXYFILE} to version ${VERSION_STR}"
fi
