"""Rebuild the portable calculator with Python 3, using only the standard library."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def render_mzml_review():
    html = (ROOT / "mzml.html").read_text(encoding="utf-8").replace("<body>", "<body data-offline-review>", 1)
    for name in ("pathway-export.js", "mzml-ui.js"):
        script = (ROOT / name).read_text(encoding="utf-8")
        tag = f'<script src="/{name}" defer></script>'
        if html.count(tag) != 1:
            raise ValueError(f"mzml.html must reference {name} exactly once")
        html = html.replace(tag, f"<script>{script}</script>")
    return html


def render():
    html = (ROOT / "index.html").read_text(encoding="utf-8")
    rules_tag = '<script id="rules" type="application/json"'
    assets = [
        ("style.css", '<link rel="stylesheet" href="style.css">', "<style>{}</style>"),
        ("rules.json", f'{rules_tag} data-src="rules.json"></script>', f'{rules_tag}>{{}}</script>'),
        *((file, f'<script src="{file}"></script>', "<script>{}</script>") for file in ("engine.js", "ead.js", "app.js")),
    ]
    for file, tag, inline in assets:
        if html.count(tag) != 1:
            raise ValueError(f"index.html must reference {file} exactly once")
        content = (ROOT / file).read_text(encoding="utf-8")
        if file == "rules.json":
            content = json.dumps(json.loads(content), ensure_ascii=False).replace("<", r"\u003c")
        html = html.replace(tag, inline.format(content))
    review = json.dumps(render_mzml_review(), ensure_ascii=False).replace("<", r"\u003c")
    slot = '<script id="offlineMzml" type="application/json"></script>'
    if html.count(slot) != 1:
        raise ValueError("index.html must define the offline mzML review slot exactly once")
    return html.replace(slot,f'<script id="offlineMzml" type="application/json">{review}</script>')


def build():
    (ROOT / "Easylipid.html").write_text(render(), encoding="utf-8", newline="\n")

if __name__ == "__main__":
    build()
