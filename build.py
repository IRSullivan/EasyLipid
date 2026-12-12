"""Rebuild the portable calculator with Python 3, using only the standard library."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def build():
    html = (ROOT / "template.html").read_text(encoding="utf-8")
    for name, file in [("STYLE", "style.css"), ("RULES", "rules.json"), ("ENGINE", "engine.js"), ("EAD", "ead.js"), ("APP", "app.js")]:
        raw = (ROOT / file).read_text(encoding="utf-8")
        if name == "RULES":
            raw = json.dumps(json.loads(raw), ensure_ascii=False).replace("<", r"\u003c")
        token = "/* " + name + " */"
        assert html.count(token) == 1
        html = html.replace(token, raw)
    (ROOT / "LipidMS.html").write_text(html, encoding="utf-8")

if __name__ == "__main__":
    build()
