"""Command-line entry for bubbleblower."""

from __future__ import annotations

import argparse
import json

from bubbleblower import __version__


def _require_coverage(graph, cdbg: str) -> None:
    missing_nodes = len(graph.cdbg.unitigs) - len(graph.node_coverage)
    missing_links = len(graph.cdbg.links) - len(graph.link_coverage)
    if missing_nodes:
        raise ValueError(
            f"CDBG at {cdbg} is missing node coverage for {missing_nodes} unitigs; provide node_coverage.tsv"
        )
    if missing_links:
        raise ValueError(
            f"CDBG at {cdbg} is missing link coverage for {missing_links} links; provide link_coverage.tsv"
        )


def _resolve_cli(cdbg: str | None, out_dir: str | None, search: str, route_by: str | None = None) -> dict:
    """Resolve one graph and optionally write the contracted tables."""
    from bubbleblower.fixtures import strain_bubble
    from bubbleblower.pipeline import load_assembly
    from bubbleblower.report import write_result
    from bubbleblower.search import beam_search, greedy_search, mcmc_search

    if cdbg:
        graph = load_assembly(cdbg)
        _require_coverage(graph, cdbg)
    else:
        graph = strain_bubble()
    if search == "beam":
        found = beam_search(graph)
    elif search == "mcmc":
        found = mcmc_search(graph)
    else:
        ranking = search if search in {"component", "balanced", "continuity"} else "global"
        found = greedy_search(graph, ranking=ranking, route_by=route_by)
    if out_dir:
        write_result(found, out_dir)
    before = found.scores[0].total
    after = found.scores[-1].total
    return {
        "status": "resolved",
        "ok": after + 1e-9 >= before,
        "input_path": cdbg,
        "search": "greedy" if search == "none" else search,
        "score_before": before,
        "score_after": after,
        "n_edits": len(found.edits),
        "n_bubbles": len(found.bubbles),
        "out_dir": out_dir,
    }


def _bootstrap_cli(
    cdbg: str | None,
    out_dir: str | None,
    search: str,
    replicates: int,
    axes_raw: str | None,
    seed: int,
    workers: int,
    fastq_paths: list[str],
) -> dict:
    """Run ``replicates`` bootstrap debubbling passes and optionally write ``bootstrap/``."""
    from bubbleblower.bootstrap import run_bootstrap, write_bootstrap
    from bubbleblower.fixtures import strain_bubble
    from bubbleblower.pipeline import load_assembly

    if cdbg:
        graph = load_assembly(cdbg)
        _require_coverage(graph, cdbg)
    else:
        graph = strain_bubble()
    normalized_search = "greedy" if search == "none" else search
    if axes_raw:
        axes = tuple(part.strip() for part in axes_raw.split(",") if part.strip())
    else:
        axes = ("seed",) if normalized_search == "mcmc" else ("reads",)
    result = run_bootstrap(
        graph,
        replicates=replicates,
        axes=axes,
        search=normalized_search,
        seed=seed,
        workers=workers,
        fastq_paths=fastq_paths,
    )
    bootstrap_dir = None
    if out_dir:
        bootstrap_dir = str(write_bootstrap(result, out_dir))
    return {
        "status": "bootstrapped",
        "ok": True,
        "input_path": cdbg,
        "search": result.search,
        "replicates": result.replicates,
        "axes": list(result.axes),
        "seed": result.base_seed,
        "n_edit_keys": len(result.edit_rows),
        "n_link_keys": len(result.link_rows),
        "n_contig_keys": len(result.contig_rows),
        "bootstrap_dir": bootstrap_dir,
    }


def main(argv: list[str] | None = None) -> int:
    """Parse CLI arguments and resolve a graph, or classify the built-in strain bubble."""
    parser = argparse.ArgumentParser(prog="bubbleblower", description="Iterative debubbling of totally coloured assembly graphs")
    parser.add_argument("--version", action="store_true", help="print version and exit")
    parser.add_argument("-o", "--output", default="-", help="JSON output path or - for stdout")
    parser.add_argument("--cdbg", default=None, help="MetaMetro CDBG directory to resolve")
    parser.add_argument("--out-dir", default=None, help="directory for resolved graph and TSV tables")
    parser.add_argument(
        "--search",
        choices=("greedy", "component", "balanced", "continuity", "beam", "mcmc", "none"),
        default="greedy",
        help="search applied when --cdbg or --out-dir is set (default: greedy; none is a deprecated alias for greedy)",
    )
    parser.add_argument("--route-by", help="pair incident links by one observed namespace in balanced or continuity search")
    parser.add_argument("--bootstrap", type=int, default=None, help="run B bootstrap replicates and write bootstrap/ tables")
    parser.add_argument(
        "--bootstrap-axes",
        default=None,
        help="comma-separated resampling axes: seed, namespaces, reads (default: seed for mcmc, reads otherwise)",
    )
    parser.add_argument("--bootstrap-seed", type=int, default=42, help="base random seed for bootstrap replicates")
    parser.add_argument("--bootstrap-workers", type=int, default=1, help="worker processes for bootstrap replicates")
    parser.add_argument("--fastq", action="append", default=[], help="FASTQ file(s) for reads-axis bootstrap resampling")
    args = parser.parse_args(argv)
    if args.version:
        print(__version__)
        return 0
    from bubbleblower.pipeline import run_demo

    if args.route_by and (
        args.search not in {"balanced", "continuity"} or args.bootstrap is not None or not (args.out_dir or args.cdbg)
    ):
        parser.error("--route-by requires --search balanced or continuity with --cdbg or --out-dir and no bootstrap")
    if args.bootstrap is not None:
        result = _bootstrap_cli(
            args.cdbg,
            args.out_dir,
            args.search,
            args.bootstrap,
            args.bootstrap_axes,
            args.bootstrap_seed,
            args.bootstrap_workers,
            args.fastq,
        )
    elif args.cdbg or args.out_dir:
        result = _resolve_cli(args.cdbg, args.out_dir, args.search, args.route_by)
    else:
        result = run_demo()
    text = json.dumps(result, indent=2)
    if args.output in {"", "-"}:
        print(text)
    else:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
