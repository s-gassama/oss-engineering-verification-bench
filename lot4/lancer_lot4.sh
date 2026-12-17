#!/usr/bin/env bash
# Lanceur du lot 4 dans WSL Ubuntu 24.04, a appeler depuis PowerShell (le collage y fonctionne) :
#   wsl -d Ubuntu-24.04 -- bash /mnt/c/<path-to-repo>/lot4/lancer_lot4.sh
# Echoue bruyamment a la premiere etape manquante ; ecrit les resultats a cote de ce script.
set -euo pipefail
ICI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONDA_SH="$HOME/miniforge3/etc/profile.d/conda.sh"
[ -f "$CONDA_SH" ] || { echo "ECHEC : $CONDA_SH introuvable (Miniforge absent ?)"; exit 3; }
# shellcheck disable=SC1090
source "$CONDA_SH"
[ -f "$HOME/.fusion_env" ] && source "$HOME/.fusion_env"
set +u; conda activate fusion-nuc; set -u
if [ -z "${OPENMC_CROSS_SECTIONS:-}" ] || [ ! -f "$OPENMC_CROSS_SECTIONS" ]; then
  echo "ECHEC : OPENMC_CROSS_SECTIONS absent ou invalide : '${OPENMC_CROSS_SECTIONS:-}'"; exit 4
fi
echo "OPENMC_CROSS_SECTIONS = $OPENMC_CROSS_SECTIONS"
cd "$ICI"
SORTIE="$(date +%F)_ING_banc-outils-libres-lot4-resultats_v01.txt"
[ -e "$SORTIE" ] && SORTIE="$(date +%F_%H%M)_ING_banc-outils-libres-lot4-resultats_v01.txt"
set +e
python3 lot4_wsl.py 2>&1 | tee "$SORTIE"
code=${PIPESTATUS[0]}
set -e
echo "Resultats : $ICI/$SORTIE (code $code)"
exit "$code"
