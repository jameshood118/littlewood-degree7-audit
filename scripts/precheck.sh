#!/usr/bin/env bash
set -euo pipefail

echo "[precheck] Checking for forbidden sidecars / secrets / databases..."
if find . -maxdepth 4 \( -name "*:Zone.Identifier" -o -name ".env*" -o -name "*.sqlite" -o -name "*.db" \) -not -path "./.git/*" | grep -q .; then
  echo "[precheck] FAIL: Forbidden file detected." >&2
  exit 1
fi

echo "[precheck] Validating *_context.xml files..."
python3 - <<'PY'
import glob, xml.etree.ElementTree as ET
files = glob.glob("*_context.xml")
if not files:
    raise SystemExit("No *_context.xml found")
for f in files:
    ET.parse(f)
    print(f"  XML_OK: {f}")
PY

echo "[precheck] PASS"
