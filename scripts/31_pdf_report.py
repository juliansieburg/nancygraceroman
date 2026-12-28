#!/usr/bin/env python3
"""entdeckungen.md als PDF mit eingebetteten Bildern (lesbar auch auf dem Telefon).

Braucht das Paket markdown und ein Chromium (Pfad ueber CHROMIUM aenderbar).
Ergebnis: entdeckungen.pdf
"""
import base64
import os
import re
import subprocess
import tempfile
from pathlib import Path

import markdown

ROOT = Path(__file__).resolve().parents[1]
STYLE = """
@page { size: A4; margin: 14mm; }
body { font-family: sans-serif; font-size: 11pt; line-height: 1.35; color: #111; }
h1 { font-size: 18pt; } h2 { font-size: 14pt; break-before: page; }
h2:first-of-type { break-before: auto; }
h3 { font-size: 12.5pt; break-after: avoid; margin-top: 18px; }
table { border-collapse: collapse; width: 100%; font-size: 10pt; }
th, td { border: 1px solid #bbb; padding: 3px 6px; text-align: left; }
tr, img { break-inside: avoid; }
img { max-width: 100%; max-height: 70mm; display: block; margin: 6px 0; }
.source { break-inside: avoid; }
"""


def embed(match: re.Match) -> str:
    data = base64.b64encode((ROOT / match.group(1)).read_bytes()).decode()
    return f'src="data:image/png;base64,{data}"'


def main() -> None:
    html = markdown.markdown((ROOT / "entdeckungen.md").read_text(), extensions=["tables"])
    html = re.sub(r'src="([^"]+\.png)"', embed, html)
    # je Quelle Ueberschrift, Text, Werte und Bild auf einer Seite halten
    html = re.sub(r"(<h3>.*?</h3>.*?<img [^>]*>\s*</p>)", r'<div class="source">\1</div>', html, flags=re.S)
    with tempfile.TemporaryDirectory() as folder:
        page = Path(folder) / "report.html"
        page.write_text(f"<!DOCTYPE html><meta charset='utf-8'><style>{STYLE}</style>{html}")
        subprocess.run([os.environ.get("CHROMIUM", "/opt/pw-browsers/chromium"), "--headless", "--no-sandbox",
                        "--no-pdf-header-footer", f"--print-to-pdf={ROOT / 'entdeckungen.pdf'}", page.as_uri()],
                       check=True, capture_output=True)


if __name__ == "__main__":
    main()
