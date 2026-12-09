#!/bin/bash
set -eu
cd "$(dirname "$0")"
exec "${FDS_DOCS_PYTHON:-python3}" preview/build_online_docs.py "$@"
