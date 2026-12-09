#!/usr/bin/env bash
# Help install UCSF ChimeraX (only needed for the "chimerax" step: the panel b
# and h sessions). Everything else in the pipeline runs without it.
#
#   ./install_chimerax.sh
#
# ChimeraX is not on conda or pip, and UCSF requires every user to accept its
# licence (free for academic / non-commercial use) on the download page, so
# this script does not download it silently. It checks for an existing install,
# opens the download page for your system, and tells you how to finish.
set -euo pipefail

find_chimerax() {
  command -v ChimeraX 2>/dev/null || command -v chimerax 2>/dev/null ||
    ls -d /Applications/ChimeraX*.app/Contents/bin/ChimeraX 2>/dev/null | tail -1 ||
    ls -d "$HOME"/Applications/ChimeraX*.app/Contents/bin/ChimeraX 2>/dev/null | tail -1 ||
    true
}

found=$(find_chimerax)
if [ -n "$found" ]; then
  echo "ChimeraX already installed: $found"
  "$found" --nogui --exit --cmd "version" 2>/dev/null | grep -i version || true
  echo "run_pipeline.sh will find it automatically."
  exit 0
fi

URL="https://www.cgl.ucsf.edu/chimerax/download.html"
case "$(uname -s)" in
  Darwin)
    arch=$(uname -m)
    pick=$([ "$arch" = "arm64" ] && echo "macOS ARM64 (Apple silicon)" || echo "macOS Intel")
    how="Open the downloaded .dmg and drag ChimeraX into Applications." ;;
  Linux)
    pick="the package for your distribution (e.g. Ubuntu .deb, Rocky/RHEL .rpm)"
    how="Install it, e.g.  sudo apt install ./ucsf-chimerax_*.deb  (Ubuntu/Debian)
     or  sudo dnf install ./ucsf-chimerax-*.rpm  (RHEL/Rocky/Fedora)" ;;
  *)
    pick="the Windows installer"
    how="Run the installer, then set CHIMERAX to the ChimeraX-console.exe path." ;;
esac

cat <<EOF
ChimeraX was not found.

1. On the download page, accept the UCSF ChimeraX licence and choose:
     $pick
     ($URL)
2. $how
3. Check with:  ./install_chimerax.sh
   If it is installed somewhere unusual, point the pipeline to it:
     CHIMERAX=/path/to/ChimeraX ./run_pipeline.sh chimerax figure
EOF

if command -v open >/dev/null 2>&1 && [ "$(uname -s)" = "Darwin" ]; then
  open "$URL"
elif command -v xdg-open >/dev/null 2>&1; then
  xdg-open "$URL" >/dev/null 2>&1 || true
fi
