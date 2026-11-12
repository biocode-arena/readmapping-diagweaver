#!/usr/bin/env bash
set -euo pipefail
TASK_MAPPER_DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$TASK_MAPPER_DIR/mapper" ]; then "$TASK_MAPPER_DIR/build.sh"; fi
exec python3 "$TASK_MAPPER_DIR/stream.py" "$@"
