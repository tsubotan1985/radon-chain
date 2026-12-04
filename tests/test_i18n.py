"""i18n catalogue and usage tests.

English is the default language; Japanese must stay a complete, switchable
alternative. These tests keep the two catalogues aligned and stop hard-coded
Japanese from creeping back into the markup or the front-end script.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

BASE = Path(__file__).resolve().parents[1]
I18N_DIR = BASE / "static" / "i18n"
LOCALES = ["en", "ja"]
CJK = re.compile(r"[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff]")


def load(locale: str) -> dict:
    return json.loads((I18N_DIR / f"{locale}.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def catalogues() -> dict:
    return {code: load(code) for code in LOCALES}


def test_catalogue_key_sets_match(catalogues):
    en, ja = set(catalogues["en"]), set(catalogues["ja"])
    assert en == ja, f"missing in ja: {sorted(en - ja)} / extra in ja: {sorted(ja - en)}"


def test_no_empty_values(catalogues):
    for code, cat in catalogues.items():
        empty = [k for k, v in cat.items() if not str(v).strip()]
        assert not empty, f"{code} has empty values: {empty}"


def test_placeholders_match(catalogues):
    placeholder = re.compile(r"\{(\w+)\}")
    en, ja = catalogues["en"], catalogues["ja"]
    for key in en:
        assert set(placeholder.findall(en[key])) == set(placeholder.findall(ja[key])), (
            f"placeholder mismatch for {key}: {en[key]!r} vs {ja[key]!r}"
        )


def test_html_attributes_resolve(catalogues):
    html = (BASE / "static" / "index.html").read_text(encoding="utf-8")
    attrs = re.findall(r'data-i18n(?:-[a-z]+)?="([^"]+)"', html)
    assert attrs, "no data-i18n attributes found in index.html"
    for key in attrs:
        for code in LOCALES:
            assert key in catalogues[code], f"{key} (index.html) missing from {code}.json"


def test_js_literal_keys_resolve(catalogues):
    js = (BASE / "static" / "app.js").read_text(encoding="utf-8")
    js += (BASE / "static" / "i18n.js").read_text(encoding="utf-8")
    keys = set(re.findall(r"\bt\(\s*'([A-Za-z0-9_.]+)'", js))
    keys |= set(re.findall(r'\bt\(\s*"([A-Za-z0-9_.]+)"', js))
    assert keys, "no literal t() keys found"
    for key in keys:
        for code in LOCALES:
            assert key in catalogues[code], f"{key} (t() in JS) missing from {code}.json"


def test_dynamic_key_families_resolve(catalogues):
    """Keys built by template literals in app.js must exist for every variant."""
    dynamic = {
        "decayMode": ["alpha", "beta", "mixed", "stable"],
        "spec.title": ["alpha", "beta", "gamma"],
        "hint.supply": ["none", "constant", "decay_feed"],
        "chart.sub.supply": ["constant", "decay_feed"],
        "det": ["si", "nai", "none", "custom", "hpge.alpha", "hpge.gamma"],
        "unit": ["year", "day", "hour", "minute", "second"],
        "tail": ["distance_mm", "radius_mm", "layer_thickness_um", "lambda_um", "density_gcc", "thickness_um"],
        "rntn.warn": ["low_count_rate", "short_span", "high_correlation", "wide_ratio_ci",
                      "negative_clipped", "not_detected", "background_fitted", "poor_fit",
                      "background_large"],
    }
    for prefix, suffixes in dynamic.items():
        for suffix in suffixes:
            key = f"{prefix}.{suffix}"
            for code in LOCALES:
                assert key in catalogues[code], f"{key} missing from {code}.json"


def _strip_js_comments(src: str) -> str:
    src = re.sub(r"/\*.*?\*/", "", src, flags=re.S)
    return re.sub(r"//[^\n]*", "", src)


def test_no_hardcoded_japanese_in_frontend():
    html = (BASE / "static" / "index.html").read_text(encoding="utf-8")
    # Comments are documentation, not UI text; the language switch keeps its native name 日本語.
    html_wo_comments = re.sub(r"/\*.*?\*/", "", html, flags=re.S)
    html_wo_comments = re.sub(r"<!--.*?-->", "", html_wo_comments, flags=re.S)
    html_wo_switch = re.sub(r'<button data-lang="ja".*?</button>', "", html_wo_comments, flags=re.S)
    hit = CJK.search(html_wo_switch)
    assert hit is None, (
        "Japanese literal left in index.html: "
        f"{html_wo_switch[max(0, hit.start() - 60):hit.start() + 20]!r}"
    )

    js = _strip_js_comments((BASE / "static" / "app.js").read_text(encoding="utf-8"))
    match = CJK.search(js)
    assert not match, (
        "Japanese literal left in app.js: "
        f"{js[max(0, match.start() - 60):match.start() + 20]!r}"
    )


def test_html_lang_and_default_language():
    html = (BASE / "static" / "index.html").read_text(encoding="utf-8")
    assert re.search(r'<html lang="en">', html), "html lang must default to en"
    assert 'data-lang="en" class="on"' in html or 'class="on" data-lang="en"' in html, (
        "EN must be the pre-selected language button"
    )


def test_data_chains_have_english_labels():
    data = json.loads((BASE / "data" / "nuclides.json").read_text(encoding="utf-8"))
    for key, chain in data["chains"].items():
        assert chain.get("label_en"), f"chain {key} has no label_en"
        assert not CJK.search(chain["label_en"]), f"label_en of {key} is not English"


def test_detector_labels_are_not_japanese():
    """Detector labels reach exported figures, which are English-only."""
    from app import physics

    data = physics.load_data()
    sys_ = physics.ChainSystem("rn222")
    acts = sys_.activities(sys_.solve([3600.0], mode="pure", A0=1000.0)["atoms"])
    acts = {sym: float(arr[0]) for sym, arr in acts.items()}
    for radiation, det in [("alpha", "si"), ("alpha", "custom"), ("gamma", "hpge"), ("beta", "none")]:
        if radiation == "alpha":
            det_payload = {"type": det, "fwhm_kev": 20.0, "e_ref_kev": 5500.0}
        elif radiation == "gamma":
            det_payload = {"type": det}
        else:
            det_payload = {"type": det}
        label = physics.spectrum(sys_, acts, radiation, det_payload)["detector"]["label"]
        assert not CJK.search(label), f"{radiation}/{det} label is not English: {label}"
    assert data["chains"]["rn222"]["label_en"]
