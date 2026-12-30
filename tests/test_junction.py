"""Exhaustive controls, temporary loss, orientation and policy boundaries."""

import math
import runpy
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from bubbleblower.graph import records_to_tocumg
from bubbleblower.junction import _arms, junction_beam
from bubbleblower.routes import route_beam

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"

pytestmark = pytest.mark.mandatory


def test_ten_arms_are_five_pairs_not_ten_dangling_copies():
    left = {f"L{i}": i + 1 for i in range(5)}
    right = {f"R{i}": i + 1 for i in range(5)}
    routes = route_beam(left, right, width=120)
    assert len(routes) == math.factorial(5)
    assert routes[0].loss == 0
    assert len({r.groups for r in routes}) == 120
    for route in routes:
        assert all(len(group) == 2 for group in route.groups)
        assert sorted(sum(route.groups, ())) == sorted([*left, *right])


def test_unequal_sides_match_independent_exhaustive_enumeration():
    left = {"a": 2, "b": 3, "c": 5}
    right = {"w": 1, "x": 4, "y": 2, "z": 3}
    routes = route_beam(right, left, width=81)
    losses = []
    for choices in product(left, repeat=4):
        if len(set(choices)) != len(left):
            continue
        sums = {key: sum(v for a, v in zip(choices, right.values()) if a == key) for key in left}
        losses.append(sum(((left[k] - sums[k]) / 10) ** 2 for k in left))
    assert len(routes) == 36
    assert [r.loss for r in routes] == pytest.approx(sorted(losses))
    left, right = {"a": 2, "b": 3}, {"c": 2, "d": 2, "e": 3}
    assert route_beam(left, right, width=1)[0].loss > route_beam(left, right, width=4)[0].loss


@pytest.mark.parametrize("value", [-1, float("inf"), float("nan")])
def test_invalid_coverage_or_reused_id_rejected(value):
    with pytest.raises(ValueError):
        route_beam({"a": value, "b": 1}, {"c": 2, "d": 3})
    with pytest.raises(ValueError):
        route_beam({"a": 1, "b": 1}, {"a": 2, "d": 3})


def test_reverse_records_stay_together_and_only_one_arm_per_neighbour():
    links = [(a, b, ori) for a, b in ["LS", "RS", "SA", "SB"]
             for a, b, ori in [(a, b, "++"), (b, a, "--")]]
    g = records_to_tocumg(
        graph_id="twins", colors=[],
        nodes=[dict(id=k, sequence="ACGT", coverage=10, colors=[]) for k in "LRSAB"],
        links=[dict(id=a + b, source=a, target=b, orientation=s, coverage=5, colors=[])
               for a, b, s in links],
    )
    uid = g.unitig_id_for_member("S")
    assert list(map(len, _arms(g, uid))) == [2, 2]
    result = junction_beam(g, uid, width=2)
    assert [t["branch_gain"] for t in result.trace] == [2, 2, -2]
    assert result.trace[-1]["veto"] == "no_branch_reduction"
    assert len(g.cdbg.links) == 8
    with pytest.raises(ValueError, match="max_instances"):
        junction_beam(g, uid, max_instances=5)
    with pytest.raises(ValueError, match="neighbours"):
        junction_beam(g, g.unitig_id_for_member("A"))


def test_later_crossing_is_strand_invariant_and_requires_both_flanks():
    audit = runpy.run_path(str(SCRIPTS / "audit_junctions.py"))
    _ends, _witnesses = audit["_ends"], audit["_witnesses"]
    # k=2, C + AAG + T. The left neighbour is stored in reverse orientation.
    g = SimpleNamespace(
        sequences={"l": "TTG", "x": "AAG", "r": "AGT"},
        edges=[dict(source="l", target="x", orientation="-+"),
               dict(source="x", target="l", orientation="-+"),
               dict(source="x", target="r", orientation="++")])
    sides, blocked = _ends(g)
    assert not blocked
    for seq in ("CAAGT", "ACTTG"):
        later = SimpleNamespace(sequences={"a": seq})
        assert _witnesses(g, later, {"x": sides["x"]}, 2)["x"] == {frozenset(("l", "r"))}
    for seq in ("AAGT", "CAAG", "TAAGT"):
        assert not _witnesses(g, SimpleNamespace(sequences={"a": seq}), {"x": sides["x"]}, 2)


def test_policy_chooses_by_features_and_is_indifferent_to_constant_reward():
    policy = runpy.run_path(str(SCRIPTS / "route_policy.py"))
    choose, train = policy["choose"], policy["train"]
    features = np.eye(4, 5).tolist()
    row = dict(features=features, observed=1, rewards=[0, 0, 1, 0])
    weights = train([row])
    assert choose(features, weights) == 2
    assert np.all(train([dict(row, rewards=[1] * 4)]) == 0)
