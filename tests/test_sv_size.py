"""Regression tests for sub-50-bp calls and downstream breakpoint filtering."""
from collections import Counter
from types import SimpleNamespace

import numpy as np
import pytest

from mtscout import sample as S
from mtscout.annotate import Databases
from mtscout.reference import load


@pytest.fixture(scope="module")
def mouse():
    return load("mouse")


def event(size=50, kind="inversion", start=100, filters=None):
    return dict(type=kind, start=start, end=start+size-1, size=size, af=.1,
                reads=6, filter=list(filters or []), hom=0, insert="", note="", detail="")


def small_call(pos=101, af=.1):
    return dict(pos=pos, af=af, filter=[])


@pytest.mark.parametrize("kind", sorted(S.SIZED_SV_TYPES))
@pytest.mark.parametrize("size,expected", [(49, False), (50, True)])
def test_all_resolved_types_obey_49_50_boundary(kind, size, expected):
    s = event(size, kind)
    S.filter_sv_candidate(s, S.DEFAULTS)
    assert (not s["filter"]) == expected
    assert S.size_qualified_sv(s) == expected
    if not expected:
        assert s["filter"] == ["BelowMinSVSize"]


def inversion_evidence(ref, size):
    a, b = 5999, 5999 + size
    ev = S.Evidence(ref.L)
    ev.juncs[(a, 1, b, -1)] = {0, 1, 2}
    ev.juncs[(a+1, -1, b+1, 1)] = {3, 4, 5}
    ev.start.update({i: (100 + 100*i, 1) for i in range(6)})
    ev.finish()
    return ev


@pytest.mark.parametrize("size,passed", [(23, False), (49, False), (50, True), (60, True)])
def test_actual_junction_pairing_retains_short_candidates_as_filtered(mouse, size, passed):
    calls = S.call_sv(inversion_evidence(mouse, size), mouse, dict(S.DEFAULTS, platform_used="short"),
                      SimpleNamespace(extra=None))
    assert len(calls) == 1 and calls[0]["type"] == "inversion" and calls[0]["size"] == size
    assert (not calls[0]["filter"]) == passed
    assert ("BelowMinSVSize" in calls[0]["filter"]) == (not passed)


def test_filtered_short_sv_is_rejected_in_final_outputs(mouse):
    ev = inversion_evidence(mouse, 23)
    opt = dict(S.DEFAULTS, platform_used="short")
    calls = S.call_sv(ev, mouse, opt, SimpleNamespace(extra=None))
    r = S.finish(dict(id="test", r1="test.fastq"), mouse, Databases(mouse), opt,
                 ev, [], calls, Counter(reads=6, mapped=6), {})
    assert r["svs"][0]["pass"] is False
    assert r["svs"][0]["filter"] == "BelowMinSVSize"


def test_real_short_hotspot_no_longer_suppresses_nearby_snp():
    s = event(23, start=9965)
    c = small_call(9967, .04)
    assert S.circ(c["pos"], s["start"], 16299) <= 8  # old condition would reject this SNP
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert c["filter"] == []


@pytest.mark.parametrize("size,expected", [(49, False), (50, True)])
def test_nearby_snp_filter_requires_size_qualified_event(size, expected):
    s, c = event(size), small_call()
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert ("NearBreakpoint" in c["filter"]) == expected


def test_failed_large_event_cannot_mask_small_call():
    s, c = event(100, filters=["LowFraction"]), small_call()
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert c["filter"] == []


@pytest.mark.parametrize("kind,size", [("foreign_insertion", 0), ("foreign_junction", 100),
                                       ("inverted_junction", 100)])
def test_unknown_size_or_junction_only_observation_cannot_mask_snp(kind, size):
    s, c = event(size, kind), small_call()
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert c["filter"] == []


def test_unknown_foreign_size_is_not_misrepresented_as_zero_length():
    s = event(0, "foreign_insertion")
    S.filter_sv_candidate(s, S.DEFAULTS)
    assert s["filter"] == [] and not S.size_qualified_sv(s)


def test_zero_length_resolved_event_is_rejected():
    s = event(0)
    S.filter_sv_candidate(s, S.DEFAULTS)
    assert s["filter"] == ["BelowMinSVSize"]


@pytest.mark.parametrize("offset,af,expected", [(8, .1, True), (9, .1, False),
                                               (1, .9, False), (1, .899, True)])
def test_existing_distance_and_high_af_exemptions_preserved(offset, af, expected):
    s, c = event(100, start=100), small_call(100-offset, af)
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert ("NearBreakpoint" in c["filter"]) == expected


def test_credible_large_event_still_masks_across_circular_origin():
    s, c = event(100, start=16296), small_call(2)
    s["end"] = 97
    S.filter_near_sv_breakpoints([c], [s], 16299)
    assert c["filter"] == ["NearBreakpoint"]


def test_filters_are_idempotent():
    s = event(23)
    S.filter_sv_candidate(s, S.DEFAULTS)
    S.filter_sv_candidate(s, S.DEFAULTS)
    assert s["filter"] == ["BelowMinSVSize"]
    c = small_call()
    large = event(100)
    S.filter_near_sv_breakpoints([c], [large], 16299)
    S.filter_near_sv_breakpoints([c], [large], 16299)
    assert c["filter"] == ["NearBreakpoint"]


@pytest.mark.parametrize("size,foreign_retained", [(23, True), (50, False)])
def test_short_sv_does_not_hide_nearby_foreign_junction(mouse, monkeypatch, size, foreign_retained):
    foreign = event(0, "foreign_junction", start=6001, filters=["SingleSided"])
    foreign["end"] = foreign["start"]
    monkeypatch.setattr(S, "foreign", lambda *a: [foreign])
    calls = S.call_sv(inversion_evidence(mouse, size), mouse, dict(S.DEFAULTS, platform_used="short"),
                      SimpleNamespace(extra=None))
    assert any(s["type"] == "foreign_junction" for s in calls) == foreign_retained


def test_low_fraction_structural_candidate_is_not_eligible():
    s = event(100)
    S.filter_sv_candidate(s, dict(S.DEFAULTS, min_sv_frac=.2))
    assert s["filter"] == ["LowFraction"]
    assert S.structural_breakpoints([s]) == []
