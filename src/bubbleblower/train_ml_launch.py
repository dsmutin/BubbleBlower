"""Reproducible training of the CGT launch GCN (#287).

Run ``python -m bubbleblower.train_ml_launch`` or
``python scripts/train_launch_gcn.py``. The run is deterministic for a fixed
seed and writes ``src/bubbleblower/data/launch_gcn_v1.json`` (checkpoint) and
``src/bubbleblower/data/launch_gcn_v1_metrics.json`` (metrics report).

Dataset
-------
Every graph is a BubbleBlower synthetic bubble graph from
``generate.generate_bubble_benchmark`` (disjoint error and strain bubbles with
Poisson coverage). The following variants are built per seed:

* ``as_generated``: sample colours as generated.
* ``composition_like``: colours come from k-means clusters of k-mer
  composition. Each bubble then gets one shared colour on all branches, as on
  the MetaMetro benches built with composition colouring.
* ``neutral``: the graph has no colours and every branch of a bubble has the
  same coverage, so no bubble carries error or strain evidence.
* ``balanced_coverage``: colours stay as generated, but every branch of a
  bubble gets the same coverage, so coverage gives no error or strain
  evidence.
* ``short_sequences``: ``as_generated`` with every unitig sequence cut to a
  seeded length in ``SHORT_LENGTHS`` (fixture-sized unitigs).
* ``short_neutral`` and ``short_balanced_coverage``: the ``neutral`` and
  ``balanced_coverage`` variants with the same short sequences.
* ``overlapping_colours``: every branch gets its own composition cluster plus
  one cluster shared by the whole bubble, so branch colours differ but are
  neither equal nor disjoint (as on MetaMetro benches that keep several
  colour layers). ``short_overlapping_colours`` adds the short sequences.

Offline labels (training targets only, never model inputs)
---------------------------------------------------------
The generator's ground-truth table gives each bubble's type. An error bubble
gets ``merge``. A strain bubble gets ``split`` when its branches carry
disjoint colours and ``none`` otherwise (same colours, no colours, or
overlapping colours: a split needs disjoint branch colours). Every bubble of a neutral or balanced-coverage graph
gets ``none``, because coverage there separates neither errors nor strains.
Branch unitigs take their bubble's label; all other unitigs are ``none``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import shlex
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from bubbleblower import __version__ as bb_version
from bubbleblower.detect import Bubble, detect_bubbles
from bubbleblower.features import extract_features
from bubbleblower.generate import generate_bubble_benchmark
from bubbleblower.graph import AssemblyGraph
from bubbleblower.ml_launch import (
    ACTION_TO_LABEL,
    CLASS_NAMES,
    LaunchGcnModel,
    build_launch_cgt,
    classification_metrics,
    classify_bubbles_gcn,
    dumps_launch_gcn,
    train_launch_gcn,
)

DEFAULT_SEED = 0
DEFAULT_EPOCHS = 1500
DEFAULT_LEARNING_RATE = 0.5
TRAIN_SEEDS: tuple[int, ...] = tuple(range(100, 112))
HELDOUT_SEEDS: tuple[int, ...] = tuple(range(900, 906))
VARIANTS: tuple[str, ...] = (
    "as_generated",
    "composition_like",
    "neutral",
    "balanced_coverage",
    "short_sequences",
    "short_neutral",
    "short_balanced_coverage",
    "overlapping_colours",
    "short_overlapping_colours",
)
SHORT_LENGTHS: tuple[int, int] = (5, 8)
GENERATOR_KWARGS: dict[str, Any] = {
    "n_strains": 3,
    "n_bubbles": 50,
    "n_error_bubbles": 25,
}


@dataclass
class LaunchSample:
    """One labelled training or evaluation graph."""

    name: str
    variant: str
    seed: int
    graph: AssemblyGraph
    bubbles: list[Bubble]
    bubble_labels: dict[str, str]
    node_labels: dict[str, int]


def _recolour_composition_like(graph: AssemblyGraph, rng: random.Random) -> AssemblyGraph:
    """Give every bubble one shared colour, drawn per bubble like composition clusters."""
    out = graph.copy()
    bubbles = detect_bubbles(out)
    colour_of: dict[str, int] = {}
    n_clusters = 4
    for bubble in bubbles:
        colour = rng.randrange(n_clusters)
        for uid in (bubble.source, bubble.sink):
            colour_of.setdefault(uid, colour)
        for branch in bubble.branches:
            for uid in branch.path:
                colour_of[uid] = colour
    out.cdbg.colors = [
        {"color_id": str(index), "namespace": "composition", "value": f"cluster_{index}"}
        for index in range(n_clusters)
    ]
    for unitig in out.cdbg.unitigs:
        unitig.color_ids = [colour_of[unitig.unitig_id]] if unitig.unitig_id in colour_of else []
    for link in out.cdbg.links:
        cid = colour_of.get(link.source)
        link.color_ids = [cid] if cid is not None else []
    _sync_mapping_colours(out)
    out.colour_weights = {}
    return out


def _recolour_overlapping(graph: AssemblyGraph, rng: random.Random) -> AssemblyGraph:
    """Give each branch its own cluster plus one cluster shared by its bubble."""
    out = graph.copy()
    bubbles = detect_bubbles(out)
    colours_of: dict[str, set[int]] = {}
    n_shared, n_branch = 4, 4
    for bubble in bubbles:
        shared = rng.randrange(n_shared)
        ends = {shared}
        owns = rng.sample(range(n_branch), min(len(bubble.branches), n_branch))
        for branch_index, branch in enumerate(bubble.branches):
            own = n_shared + owns[branch_index % len(owns)]
            for uid in branch.path:
                colours_of[uid] = {shared, own}
            ends.add(own)
        for uid in (bubble.source, bubble.sink):
            colours_of.setdefault(uid, set()).update(ends)
    out.cdbg.colors = [
        {"color_id": str(index), "namespace": "composition", "value": f"cluster_{index}"}
        for index in range(n_shared)
    ] + [
        {
            "color_id": str(n_shared + index),
            "namespace": "decaying",
            "value": f"cluster_{index}",
        }
        for index in range(n_branch)
    ]
    for unitig in out.cdbg.unitigs:
        unitig.color_ids = sorted(colours_of.get(unitig.unitig_id, set()))
    branch_units = {
        uid for bubble in bubbles for branch in bubble.branches for uid in branch.path
    }
    for link in out.cdbg.links:
        # A branch link carries its branch unitig's colours, not the union on the ends.
        owner = link.target if link.target in branch_units else link.source
        link.color_ids = sorted(colours_of.get(owner, set()))
    _sync_mapping_colours(out)
    out.colour_weights = {}
    return out


def _balance_coverage(graph: AssemblyGraph) -> AssemblyGraph:
    """Give every branch of a bubble the same coverage; keep colours."""
    out = graph.copy()
    for bubble in detect_bubbles(out):
        coverages = [out.node_coverage[uid] for branch in bubble.branches for uid in branch.path]
        if not coverages:
            continue
        level = float(np.mean(coverages))
        for branch in bubble.branches:
            for uid in branch.path:
                out.node_coverage[uid] = level
            for lid in branch.links:
                if lid in out.link_coverage:
                    out.link_coverage[lid] = level
    return out


def _shorten_sequences(graph: AssemblyGraph, rng: random.Random) -> AssemblyGraph:
    out = graph.copy()
    low, high = SHORT_LENGTHS
    for unitig in out.cdbg.unitigs:
        length = rng.randint(low, high)
        seq = unitig.sequence
        while len(seq) < length:
            seq += seq
        unitig.sequence = seq[:length]
    by_member = {member: unitig for unitig in out.cdbg.unitigs for member in unitig.members}
    for row in out.cdbg.mapping:
        unitig = by_member.get(row.cfa_node_id)
        if unitig is not None and len(unitig.members) == 1:
            row.length = len(unitig.sequence)
    return out


def _neutralise(graph: AssemblyGraph) -> AssemblyGraph:
    """Drop all colours and give every branch of a bubble the same coverage."""
    out = graph.copy()
    bubbles = detect_bubbles(out)
    out.cdbg.colors = []
    for unitig in out.cdbg.unitigs:
        unitig.color_ids = []
    for link in out.cdbg.links:
        link.color_ids = []
    _sync_mapping_colours(out)
    out.colour_weights = {}
    for bubble in bubbles:
        coverages = [
            out.node_coverage[uid] for branch in bubble.branches for uid in branch.path
        ]
        if not coverages:
            continue
        level = float(np.mean(coverages))
        for branch in bubble.branches:
            for uid in branch.path:
                out.node_coverage[uid] = level
            for lid in branch.links:
                if lid in out.link_coverage:
                    out.link_coverage[lid] = level
    return out


def _sync_mapping_colours(graph: AssemblyGraph) -> None:
    """Set each CFA member row to its unitig colours (one CFA node per unitig here)."""
    by_member = {member: unitig for unitig in graph.cdbg.unitigs for member in unitig.members}
    for row in graph.cdbg.mapping:
        unitig = by_member.get(row.cfa_node_id)
        if unitig is not None:
            row.color_ids = list(unitig.color_ids)


def label_bubbles(
    graph: AssemblyGraph,
    bubbles: Sequence[Bubble],
    truth: Sequence[dict[str, str]],
    variant: str,
) -> dict[str, str]:
    """Offline launch labels per detected bubble from the generator ground truth."""
    truth_by_ends = {(row["source_id"], row["sink_id"]): row for row in truth}
    labels: dict[str, str] = {}
    for bubble in bubbles:
        row = truth_by_ends.get((bubble.source, bubble.sink))
        if row is None:
            continue
        if variant in {"neutral", "balanced_coverage", "short_neutral", "short_balanced_coverage"}:
            labels[bubble.bubble_id] = "none"
            continue
        feats = extract_features(graph, bubble)
        is_error = row["type"] == "error" or row["expected_action"] == "pop"
        if feats.colours_disjoint:
            labels[bubble.bubble_id] = "merge" if is_error else "split"
        else:
            labels[bubble.bubble_id] = "merge" if is_error else "none"
    return labels


def node_labels_for(
    graph: AssemblyGraph, bubbles: Sequence[Bubble], bubble_labels: dict[str, str]
) -> dict[str, int]:
    labels = {unitig.unitig_id: 0 for unitig in graph.cdbg.unitigs}
    for bubble in bubbles:
        action = bubble_labels.get(bubble.bubble_id)
        if action is None:
            continue
        nodes = [uid for branch in bubble.branches for uid in branch.path] or [bubble.source]
        for uid in nodes:
            if uid in labels:
                labels[uid] = ACTION_TO_LABEL[action]
    return labels


def make_sample(seed: int, variant: str) -> LaunchSample:
    graph, truth = generate_bubble_benchmark(seed=seed, **GENERATOR_KWARGS)
    if variant == "composition_like":
        graph = _recolour_composition_like(graph, random.Random(seed * 7919 + 1))
    elif variant == "neutral":
        graph = _neutralise(graph)
    elif variant == "balanced_coverage":
        graph = _balance_coverage(graph)
    elif variant == "short_sequences":
        graph = _shorten_sequences(graph, random.Random(seed * 104729 + 3))
    elif variant == "short_neutral":
        graph = _shorten_sequences(_neutralise(graph), random.Random(seed * 104729 + 3))
    elif variant == "short_balanced_coverage":
        graph = _shorten_sequences(_balance_coverage(graph), random.Random(seed * 104729 + 3))
    elif variant == "overlapping_colours":
        graph = _recolour_overlapping(graph, random.Random(seed * 7919 + 2))
    elif variant == "short_overlapping_colours":
        graph = _shorten_sequences(
            _recolour_overlapping(graph, random.Random(seed * 7919 + 2)),
            random.Random(seed * 104729 + 3),
        )
    elif variant != "as_generated":
        raise ValueError(f"unknown variant: {variant}")
    bubbles = detect_bubbles(graph)
    bubble_labels = label_bubbles(graph, bubbles, truth, variant)
    return LaunchSample(
        name=f"generate_bubble_benchmark(seed={seed})/{variant}",
        variant=variant,
        seed=seed,
        graph=graph,
        bubbles=bubbles,
        bubble_labels=bubble_labels,
        node_labels=node_labels_for(graph, bubbles, bubble_labels),
    )


def build_dataset(
    train_seeds: Sequence[int] = TRAIN_SEEDS,
    heldout_seeds: Sequence[int] = HELDOUT_SEEDS,
) -> tuple[list[LaunchSample], list[LaunchSample]]:
    """Train and held-out samples, split by generator seed (no shared graph)."""
    overlap = set(train_seeds) & set(heldout_seeds)
    if overlap:
        raise ValueError(f"train and held-out seeds overlap: {sorted(overlap)}")
    train = [make_sample(seed, variant) for seed in train_seeds for variant in VARIANTS]
    heldout = [make_sample(seed, variant) for seed in heldout_seeds for variant in VARIANTS]
    return train, heldout


def _graph_fingerprint(graph: AssemblyGraph) -> str:
    parts = sorted((u.unitig_id, u.sequence) for u in graph.cdbg.unitigs)
    cov = sorted((k, round(float(v), 6)) for k, v in graph.node_coverage.items())
    return hashlib.sha256(json.dumps([parts, cov]).encode()).hexdigest()


def _training_pairs(samples: Sequence[LaunchSample]) -> list[tuple[Any, dict[str, int]]]:
    pairs = []
    for sample in samples:
        cgt, _ = build_launch_cgt(sample.graph, sample.bubbles, node_labels=None)
        pairs.append((cgt, sample.node_labels))
    return pairs


def evaluate_nodes(model: LaunchGcnModel, samples: Sequence[LaunchSample]) -> dict[str, Any]:
    """Node-level metrics on branch nodes' graphs, using frozen weights."""
    from bubbleblower.ml_launch import infer_launch_gcn

    truth_all, pred_all = [], []
    for sample in samples:
        cgt, _ = build_launch_cgt(sample.graph, sample.bubbles, node_labels=None)
        assert cgt.node_labels is None
        pred, _ = infer_launch_gcn(model, cgt)
        ids = [row["source_id"] for row in cgt.mapping]
        truth_all.append(np.asarray([sample.node_labels[uid] for uid in ids]))
        pred_all.append(pred)
    metrics = classification_metrics(np.concatenate(truth_all), np.concatenate(pred_all))
    metrics["graphs"] = len(samples)
    return metrics


def evaluate_bubbles(model: LaunchGcnModel, samples: Sequence[LaunchSample]) -> dict[str, Any]:
    """Bubble-level launch-action metrics through ``classify_bubbles_gcn`` (the search path)."""
    truth_all: list[int] = []
    pred_all: list[int] = []
    per_variant: dict[str, list[int]] = {}
    for sample in samples:
        _, decisions = classify_bubbles_gcn(
            sample.graph, sample.bubbles, backend=model.backend, model=model
        )
        for bubble in sample.bubbles:
            if bubble.bubble_id not in sample.bubble_labels:
                continue
            t = ACTION_TO_LABEL[sample.bubble_labels[bubble.bubble_id]]
            p = ACTION_TO_LABEL[decisions[bubble.bubble_id].action]
            truth_all.append(t)
            pred_all.append(p)
            per_variant.setdefault(sample.variant, []).extend([int(t == p)])
    metrics = classification_metrics(np.asarray(truth_all), np.asarray(pred_all))
    metrics["graphs"] = len(samples)
    metrics["bubbles"] = len(truth_all)
    metrics["accuracy_by_variant"] = {
        key: float(np.mean(values)) for key, values in sorted(per_variant.items())
    }
    metrics["label_counts"] = {
        name: int(sum(1 for t in truth_all if t == k)) for k, name in enumerate(CLASS_NAMES)
    }
    return metrics


def _metametro_version() -> str:
    import metametro

    return str(getattr(metametro, "__version__", "unknown"))


def train_default(
    *,
    seed: int = DEFAULT_SEED,
    epochs: int = DEFAULT_EPOCHS,
    learning_rate: float = DEFAULT_LEARNING_RATE,
    backend: str = "numpy",
    command: str = "python -m bubbleblower.train_ml_launch",
) -> tuple[LaunchGcnModel, dict[str, Any]]:
    train, heldout = build_dataset()
    train_fp = {_graph_fingerprint(s.graph) for s in train}
    heldout_fp = {_graph_fingerprint(s.graph) for s in heldout}
    if train_fp & heldout_fp:
        raise RuntimeError("train and held-out graphs overlap")
    metadata = {
        "dataset": "bubbleblower.generate.generate_bubble_benchmark with variants "
        + ", ".join(VARIANTS),
        "generator_kwargs": dict(GENERATOR_KWARGS),
        "train_seeds": list(TRAIN_SEEDS),
        "heldout_seeds": list(HELDOUT_SEEDS),
        "label_source": "generator ground-truth bubble type, offline training target only",
    }
    model, _ = train_launch_gcn(
        _training_pairs(train),
        backend=backend,
        epochs=epochs,
        seed=seed,
        learning_rate=learning_rate,
        training_metadata=metadata,
    )
    report = {
        "task": "#287 ML launch criterion on CGT",
        "command": command,
        "seed": seed,
        "epochs": epochs,
        "learning_rate": learning_rate,
        "backend": backend,
        "bubbleblower_version": bb_version,
        "metametro_version": _metametro_version(),
        "numpy_version": np.__version__,
        "dataset": metadata,
        "split": {
            "unit": "graph (generator seed)",
            "train_graphs": len(train),
            "heldout_graphs": len(heldout),
            "graph_overlap": 0,
        },
        "train_node_level": evaluate_nodes(model, train),
        "heldout_node_level": evaluate_nodes(model, heldout),
        "train_bubble_level": evaluate_bubbles(model, train),
        "heldout_bubble_level": evaluate_bubbles(model, heldout),
    }
    if backend == "pyg":
        from importlib.metadata import version

        report.update(torch_version=version("torch"), torch_geometric_version=version("torch-geometric"))
    model.training_metadata = {
        **metadata,
        "seed": seed,
        "heldout_bubble_accuracy": report["heldout_bubble_level"]["accuracy"],
        "heldout_bubble_macro_f1": report["heldout_bubble_level"]["macro_f1"],
    }
    return model, report


def dumps_report(report: dict[str, Any]) -> str:
    return json.dumps(report, indent=1, sort_keys=True, allow_nan=False) + "\n"


def default_data_dir() -> Path:
    return Path(__file__).resolve().parent / "data"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Train the CGT launch GCN (#287).")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--epochs", type=int, default=DEFAULT_EPOCHS)
    parser.add_argument("--learning-rate", type=float, default=DEFAULT_LEARNING_RATE)
    parser.add_argument("--backend", choices=("numpy", "pyg"), default="numpy")
    parser.add_argument("--out-dir", type=Path, help="default: bubbleblower/data for NumPy, out/pyg for PyG")
    parser.add_argument("--prefix")
    supplied = list(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(supplied)
    args.prefix = args.prefix or ("launch_gcn_pyg" if args.backend == "pyg" else "launch_gcn_v1")
    out_dir = args.out_dir or (Path("out/pyg") if args.backend == "pyg" else default_data_dir())
    out_dir.mkdir(parents=True, exist_ok=True)
    command = shlex.join(["python", "-m", "bubbleblower.train_ml_launch", *supplied])
    model, report = train_default(
        seed=args.seed,
        epochs=args.epochs,
        learning_rate=args.learning_rate,
        backend=args.backend,
        command=command,
    )
    (out_dir / f"{args.prefix}.json").write_text(dumps_launch_gcn(model), encoding="utf-8")
    (out_dir / f"{args.prefix}_metrics.json").write_text(dumps_report(report), encoding="utf-8")
    held = report["heldout_bubble_level"]
    print(
        f"wrote {out_dir / (args.prefix + '.json')}; held-out bubble accuracy "
        f"{held['accuracy']:.4f}, macro-F1 {held['macro_f1']:.4f}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
