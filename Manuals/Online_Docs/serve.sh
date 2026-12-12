#!/bin/bash
set -eu
exec "${FDS_DOCS_PYTHON:-python3}" -m http.server 8767 --bind 127.0.0.1 --directory "${FDS_CI_STATE_DIR:-$HOME/.firebot}/online-docs"
