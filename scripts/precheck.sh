#!/usr/bin/env bash
set -euo pipefail

echo "[precheck] Checking for forbidden sidecars / secrets / databases..."
if find . -maxdepth 4 \( -name "*:Zone.Identifier" -o -name ".env*" -o -name "*.sqlite" -o -name "*.db" \) -not -path "./.git/*" | grep -q .; then
  echo "[precheck] FAIL: Forbidden file detected." >&2
  exit 1
fi

echo "[precheck] Validating *_context.xml files..."
python3 - <<'PYXML'
import glob, xml.etree.ElementTree as ET
files = glob.glob("*_context.xml")
if not files:
    raise SystemExit("No *_context.xml found")
for f in files:
    ET.parse(f)
    print(f"  XML_OK: {f}")
PYXML

if [ -x ".venv/bin/ruff" ]; then
  RUFF=".venv/bin/ruff"
elif command -v ruff >/dev/null 2>&1; then
  RUFF="$(command -v ruff)"
else
  RUFF=""
fi

if [ -n "$RUFF" ]; then
  echo "[precheck] Running ruff check and ruff format --check..."
  "$RUFF" check --exclude audit/raw .
  "$RUFF" format --check --exclude audit/raw .
else
  echo "[precheck] WARN: ruff not installed; skipping Python lint/format check." >&2
fi

echo "[precheck] PASS"
