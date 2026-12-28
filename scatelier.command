#!/bin/bash
set -eu
unset PYTHONPATH PYTHONHOME CDPATH
launcher="${BASH_SOURCE[0]}"
if [[ -L "$launcher" ]]; then
    launcher="$(/usr/bin/readlink "$launcher")"
fi
cd "$(/usr/bin/dirname "$launcher")"
if [[ "$(/usr/bin/uname -s)" != Darwin ]]; then
    echo "This launcher is for macOS. See README.md for Linux testing."
    exit 1
fi

for python in "${SCATELIER_PYTHON:-}" "$(command -v python3.13 || true)" \
    /Library/Frameworks/Python.framework/Versions/3.13/bin/python3.13 \
    /opt/homebrew/bin/python3.13 /opt/homebrew/opt/python@3.13/bin/python3.13 \
    /usr/local/bin/python3.13 "$HOME/miniconda3/bin/python3.13"; do
    if [[ "$python" == /* && -x "$python" ]] && "$python" -I -c \
        'import platform, sys; sys.exit(not (sys.version_info[:2] == (3, 13) and platform.machine() == "arm64"))'; then
        exec "$python" -I scripts/mac_setup.py "$@"
    fi
done
echo "需要 Apple Silicon Mac 和原生 Python 3.13。请安装后重新双击。"
echo "Install Python 3.13 for Apple Silicon, then double-click again:"
echo "https://www.python.org/downloads/macos/"
exit 1
