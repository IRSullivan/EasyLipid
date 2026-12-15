"""The portable calculator must be a self-contained build of the online source."""
from html.parser import HTMLParser
import json
import re

from build import ROOT, render


class CalculatorMarkup(HTMLParser):
    def __init__(self, html):
        super().__init__()
        self.ids = set()
        self.names = set()
        self.resources = []
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        if "name" in attrs:
            self.names.add(attrs["name"])
        if tag == "script":
            self.resources.extend(attrs[key] for key in ("src", "data-src") if key in attrs)
        if tag == "link" and attrs.get("rel") == "stylesheet":
            self.resources.append(attrs["href"])


def test_portable_calculator_is_built_from_index():
    source = CalculatorMarkup((ROOT / "index.html").read_text(encoding="utf-8"))
    offline = (ROOT / "Easylipid.html").read_text(encoding="utf-8")
    assert offline == render()
    portable = CalculatorMarkup(offline)
    assert source.resources == ["style.css", "rules.json", "engine.js", "ead.js", "app.js"]
    assert not portable.resources
    assert (portable.ids, portable.names) == (source.ids, source.names)



def test_portable_mzml_review_uses_same_result_ui():
    page = (ROOT / "Easylipid.html").read_text(encoding="utf-8")
    match = re.search(r'<script id="offlineMzml" type="application/json">(.*?)</script>', page, re.S)
    review = json.loads(match[1])
    online = (ROOT / "mzml.html").read_text(encoding="utf-8")
    reviewer = CalculatorMarkup(review)
    assert reviewer.ids == CalculatorMarkup(online).ids
    assert {"peakPickingMode", "showRtOutliers", "rtFeature", "reviewFile"} <= reviewer.ids
    assert not reviewer.resources
    assert (ROOT / "mzml-ui.js").read_text(encoding="utf-8") in review
