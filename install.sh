#!/bin/bash
# Creates a private "mtscout" conda environment, so nothing in your other environments changes.
set -e
cd "$(dirname "$0")"
CONDA=""
for c in "$(command -v conda || true)" "$HOME"/{opt/,}{anaconda3,miniconda3,miniforge3,mambaforge}/bin/conda /opt/{anaconda3,miniconda3,homebrew/Caskroom/miniforge/base,homebrew/Caskroom/miniconda/base}/bin/conda; do
  if [ -x "$c" ]; then CONDA="$c"; break; fi
done
if [ -n "$CONDA" ]; then
  echo "Using $CONDA"
  if "$CONDA" env list | awk '{print $1}' | grep -qx mtscout; then
    "$CONDA" env update -n mtscout -f environment.yml
  else
    "$CONDA" env create -f environment.yml
  fi
  "$CONDA" run -n mtscout python -m pip install --no-deps --force-reinstall .
  PY="$("$CONDA" run -n mtscout python -c 'import sys; print(sys.executable)')"
else
  echo "No conda found; using Python's own environment tool."
  python3 -c 'import sys; sys.exit(sys.version_info < (3, 10))' || { echo "Python 3.10 or newer is needed. Install Miniforge from conda-forge.org and run this again."; exit 1; }
  python3 -m venv .venv
  .venv/bin/python -m pip install .
  PY="$PWD/.venv/bin/python"
fi
printf '#!/bin/bash\nexec "%s" -m mtscout app\n' "$PY" > "Start mtScout.command"
printf '#!/bin/bash\nexec "%s" -m mtscout "$@"\n' "$PY" > mtscout-cli
chmod +x "Start mtScout.command" mtscout-cli
"$PY" -m mtscout --version > /dev/null
echo
echo "Installed. Double-click 'Start mtScout.command' in this folder to open it."
