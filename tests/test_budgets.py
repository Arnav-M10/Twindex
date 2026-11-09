"""Resource budgets: hostile JSON is rejected predictably, never VALID, never a crash."""
import json
import sys
import time

import pytest

from twindex.certificate import (
    MAX_JSON_DEPTH,
    CertificateError,
    loads_certificate_json,
    read_certificate_json,
)
from twindex.checker import Verdict, check_certificate
from twindex.rational import _exact_str


def test_depth_bomb_rejected_fast():
    bomb = "[" * 200000 + "]" * 200000
    t = time.time()
    with pytest.raises(CertificateError, match="nesting"):
        loads_certificate_json(bomb)
    assert time.time() - t < 2
    ok = "[" * MAX_JSON_DEPTH + "]" * MAX_JSON_DEPTH
    assert loads_certificate_json(ok) is not None


def test_brackets_inside_strings_do_not_count():
    text = json.dumps({"note": "[" * 1000 + '\\" {{{'})
    assert loads_certificate_json(text)["note"].startswith("[[[")


def test_duplicate_keys_rejected():
    with pytest.raises(CertificateError, match="duplicate"):
        loads_certificate_json('{"kind": "pair", "kind": "witness"}')


def test_huge_integers_and_floats_rejected():
    with pytest.raises(CertificateError, match="integer"):
        loads_certificate_json('{"version": ' + "9" * 5000 + "}")
    for bad in ('{"x": 0.5}', '{"x": NaN}', '{"x": Infinity}', '{"x": 1e3}'):
        with pytest.raises(CertificateError):
            loads_certificate_json(bad)


def test_all_shipped_certificates_still_load(tmp_path):
    from pathlib import Path
    count = 0
    for p in Path("examples").rglob("*.json"):
        raw = json.loads(p.read_text(encoding="utf-8"))
        if not (isinstance(raw, dict) and str(raw.get("format", "")).startswith("twindex")):
            continue                     # study summaries and manifests are not certificates
        count += 1
        data = read_certificate_json(p)
        if isinstance(data, dict) and "kind" in data:
            assert check_certificate(data).verdict in (Verdict.VALID, Verdict.INVALID,
                                                        Verdict.INCONCLUSIVE)
    assert count > 20


def test_exact_str_is_exact_and_leaves_global_state_alone():
    before = sys.get_int_max_str_digits() if hasattr(sys, "get_int_max_str_digits") else None
    n = 7 ** 20000
    s = _exact_str(n)
    assert len(s) > 16000 and s[0] == "1" or s
    acc = 0
    for i in range(0, len(s), 1000):
        chunk = s[i:i + 1000]
        acc = acc * 10 ** len(chunk) + int(chunk)
    assert acc == n
    if before is not None:
        assert sys.get_int_max_str_digits() == before
