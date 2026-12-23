"""Run MPBoot, IQ-TREE's parsimony starting tree and TNT on the benchmark datasets.

Each tool runs single-threaded on alignment.phy (TNT: alignment.tnt) of every
dataset folder. The tree it returns is scored with our own Sankoff code, so all
programs are compared on the same score; the score the tool reports itself is
kept in a second column as a check. Output: one CSV row per run, a Markdown
summary that also lists our own search modes, and all trees and logs.

Run it on Linux (on Windows: inside WSL), after
  conda env create -f benchmarks/environment-competitors.yml
  conda activate phylosearch-bench

Example:
  python benchmarks/run_external.py --tools mpboot iqtree --pattern "sim_t20_*_seed1"
  python benchmarks/run_external.py --tools tnt --tnt ~/tnt/TNT-bin/tnt --append
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import resource
import shutil
import statistics
import subprocess
import tempfile
import time
from datetime import datetime
from pathlib import Path

from phylosearch.alignment import read_phylip
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import dumps_newick, loads_newick, read_newick, tnt_to_newick
from phylosearch.parsimony import DNA_COST, sankoff_score

FIELDS = ["dataset", "taxa", "sites", "tool", "version", "seed", "settings",
          "true_tree_score", "reported_score", "final_score", "rf_to_true", "rf_normalized",
          "wall_seconds", "cpu_seconds"]
TOOLS = ("mpboot", "iqtree", "tnt")


def tnt_script(seed: int, hits: int, level: int) -> str:
    """TNT commands: read data.tnt, driven search, save the best tree with taxon names."""
    return "\n".join([
        "log tnt.log;", "mxram 500;", "taxname=;", "proc data.tnt;", "hold 1000;", f"rseed {seed};",
        f"xmult=hits {hits} level {level};", "best;",
        "tsave *best.tre;", "save 0;", "tsave/;", "quit;", ""])


def taxon_count(folder: Path) -> int:
    with (folder / "alignment.phy").open(encoding="utf-8") as handle:
        return int(handle.readline().split()[0])


def build(tool: str, args, seed: int, data: Path, work: Path):
    """Return (command, settings text, tree file, function reading the tree file)."""
    if tool == "mpboot":
        options = ["-seed", str(seed)]
        return ([args.mpboot, "-s", "data.phy", "-pre", "out", *options],
                "defaults", work / "out.treefile", str)
    if tool == "iqtree":
        # -te PARS keeps the parsimony starting tree fixed, so no likelihood tree search runs.
        options = ["-te", "PARS", "-m", "JC", "-T", "1"]
        return ([args.iqtree, "-s", "data.phy", "--prefix", "out", "--seed", str(seed), *options],
                " ".join(options), work / "out.parstree", str)
    shutil.copy(data / "alignment.tnt", work / "data.tnt")
    script = tnt_script(seed, args.tnt_hits, args.tnt_level)
    (work / "search.run").write_text(script, encoding="ascii")
    return ([args.tnt, "bground", "proc", "search.run,"],
            f"xmult hits {args.tnt_hits} level {args.tnt_level}", work / "best.tre", tnt_to_newick)


def version_of(tool: str, log: str) -> str:
    pattern = {"mpboot": r"MPBoot version (\S+)", "iqtree": r"IQ-TREE version (\S+)"}[tool]
    match = re.search(pattern, log)
    return match.group(1) if match else "unknown"


def reported_score(tool: str, log: str) -> str:
    pattern = {"mpboot": r"BEST SCORE FOUND : (\d+)", "iqtree": r"parsimony score: (\d+)",
               "tnt": r"[Bb]est score(?: \([^)\n]*\))?:\s*(\d+)"}[tool]
    matches = re.findall(pattern, log)
    return matches[-1] if matches else ""


def run_tool(tool: str, args, seed: int, data: Path, keep: Path) -> dict:
    """Run one tool in a temporary Linux folder and copy its log and tree to `keep`."""
    with tempfile.TemporaryDirectory() as temporary:
        work = Path(temporary)
        shutil.copy(data / "alignment.phy", work / "data.phy")
        command, settings, tree_file, convert = build(tool, args, seed, data, work)
        environment = {**os.environ, "OMP_NUM_THREADS": "1"}
        cpu_before = resource.getrusage(resource.RUSAGE_CHILDREN)
        started = time.perf_counter()
        try:
            process = subprocess.run(
                command, cwd=work, env=environment, stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=args.timeout)
        except FileNotFoundError:
            raise SystemExit(f"{tool}: program '{command[0]}' not found "
                             f"(set its path with --{tool}).") from None
        except subprocess.TimeoutExpired as exc:
            raise SystemExit(f"{tool}: no result after {args.timeout} s. Output so far:\n"
                             + (exc.stdout or b"").decode(errors="replace")[-2000:]) from None
        wall = time.perf_counter() - started
        cpu_after = resource.getrusage(resource.RUSAGE_CHILDREN)
        log = process.stdout.decode(errors="replace")
        if (work / "tnt.log").is_file():  # in background mode TNT writes only to its log file
            log += (work / "tnt.log").read_text(encoding="utf-8", errors="replace")
        stem = f"{data.name}_{tool}_s{seed}"
        (keep / f"{stem}.log").write_text(log, encoding="utf-8")
        if not tree_file.is_file():
            raise SystemExit(f"{tool}: exit code {process.returncode}, no tree file written. "
                             f"See {keep / (stem + '.log')}. Last lines:\n{log[-2000:]}")
        tree = loads_newick(convert(tree_file.read_text(encoding="utf-8")), resolve=True)
        (keep / f"{stem}.nwk").write_text(dumps_newick(tree) + "\n", encoding="utf-8")
    version = args.tnt_version if tool == "tnt" else version_of(tool, log)
    return {"tool": tool, "version": version, "seed": seed, "settings": settings,
            "reported_score": reported_score(tool, log), "tree": tree,
            "wall_seconds": round(wall, 3),
            "cpu_seconds": round(cpu_after.ru_utime + cpu_after.ru_stime
                                 - cpu_before.ru_utime - cpu_before.ru_stime, 3)}


def rf_to_best(runs: list[tuple], best: dict[str, float]) -> dict[Path, float]:
    """RF distance of each tree to the nearest best-scoring MPBoot or TNT tree.

    Used where no true tree is known. There can be many equally good trees, so
    the nearest one counts; a run is not compared with its own tree.
    """
    trees = {run[5]: read_newick(str(run[5])) for run in runs if run[5].is_file()}
    distances = {}
    for run in runs:
        others = [r[5] for r in runs if r[0] == run[0] and r[1] in ("mpboot", "tnt")
                  and r[2] == best[r[0]] and r[5] != run[5] and r[5] in trees]
        if run[5] in trees and others:
            distances[run[5]] = min(robinson_foulds(trees[run[5]], trees[o]) for o in others)
    return distances


def summarise(rows: list[dict], ours: list[dict], keep: Path, our_trees: Path) -> str:
    """Compact Markdown tables: one per question, one column per program."""
    labels = {"mpboot": "MPBoot", "tnt": "TNT", "iqtree": "IQ-TREE start",
              "hill": "Our hill (1 descent)", "hill-restarts": "Our hill (restarts)",
              "annealing": "Our annealing", "great-deluge": "Our deluge"}
    datasets = {row["dataset"] for row in rows}
    runs = [(r["dataset"], r["tool"], float(r["final_score"]), r["rf_to_true"],
             float(r["wall_seconds"]), keep / f"{r['dataset']}_{r['tool']}_s{r['seed']}.nwk")
            for r in rows]
    runs += [(r["dataset"], r["mode"], float(r["final_score"]), r["rf_to_true"],
              float(r["total_seconds"]),
              our_trees / f"{r['dataset']}_{r['mode']}_r{r['restart']}.nwk")
             for r in ours if r["dataset"] in datasets]
    labels |= {run[1]: run[1] for run in runs if run[1] not in labels}  # show unknown modes too
    programs = [p for p in labels if any(run[1] == p for run in runs)]
    best = {d: min(run[2] for run in runs if run[0] == d) for d in datasets}

    near = rf_to_best([run for run in runs if run[3] == ""], best)

    def family(dataset: str) -> str:  # data seeds of the same simulation setting
        return re.sub(r"_seed\d+$", "", dataset)

    def order(name: str) -> tuple:  # numbers by value, so t20 comes before t100
        return tuple((0, int(part), "") if part.isdigit() else (1, 0, part)
                     for part in re.split(r"(\d+)", name) if part)

    def hits(group: list[tuple]) -> str:
        return f"{sum(run[2] == best[run[0]] for run in group)}/{len(group)}"

    def extra(group: list[tuple]) -> str:
        return f"+{statistics.mean(run[2] - best[run[0]] for run in group):.1f}"

    def rf(group: list[tuple]) -> str:
        values = [float(run[3]) for run in group if run[3] != ""]
        return f"{statistics.mean(values):.1f}" if values else "-"

    def rf_near(group: list[tuple]) -> str:
        values = [near[run[5]] for run in group if run[5] in near]
        return f"{statistics.mean(values):.1f}" if values else "-"

    def seconds(group: list[tuple]) -> str:
        return f"{statistics.mean(run[4] for run in group):.2f}"

    def table(cell, key=family, left=lambda name: [name], head=("Dataset",)) -> str:
        lines = [[*head, *(labels[p] for p in programs)]]
        lines.append(["---"] * len(lines[0]))
        for name in sorted({key(d) for d in datasets}, key=order):
            groups = [[run for run in runs if key(run[0]) == name and run[1] == p]
                      for p in programs]
            lines.append([*left(name), *(cell(g) if g else "-" for g in groups)])
        return "\n".join("| " + " | ".join(line) + " |" for line in lines)

    known_truth = any(run[3] != "" for run in runs)
    rf_sections = [
        "## How close is the tree to the true tree?\n\nMean Robinson-Foulds distance to the "
        "generating tree. 0 means identical, '-' means that no true tree is known.",
        table(rf)] if known_truth else []
    if near:
        rf_sections += [
            "## How close is the tree to the best trees of MPBoot and TNT?\n\nNo true tree is "
            "known for real data. Mean Robinson-Foulds distance to the nearest best-scoring "
            "tree of MPBoot or TNT, not counting the run itself. 0 means that another run "
            "found the same tree.",
            table(rf_near)]
    return "\n\n".join([
        "## How often is the best score found?\n\nRuns that reach the best score known for "
        "their dataset (found by any program here, not proven optimal). Higher is better.",
        table(hits),
        "## How far off is a run on average?\n\nMean parsimony steps above that best score. "
        "0 is best.",
        table(extra),
        *rf_sections,
        "## How long does a run take?\n\nMean seconds per run. Our times are only comparable "
        "if run_datasets.py ran in the same environment as the other programs.",
        table(seconds),
        "## Every dataset\n\nEach cell: mean steps above the best score (runs that reached it).",
        table(lambda g: f"{extra(g)} ({hits(g)})", key=str,
              left=lambda name: [name, f"{best[name]:.0f}"], head=("Dataset", "Best score"))])


def run_all(args, output: Path) -> None:
    """Run the chosen tools on the chosen datasets and write the CSV."""
    folders = sorted((d for d in Path(args.data).glob(args.pattern)
                      if (d / "alignment.phy").is_file()), key=lambda d: (taxon_count(d), d.name))
    if not folders:
        raise SystemExit(f"No dataset folder matches {args.pattern!r} in {args.data}.")
    keep = output.with_name(output.stem + "_runs")
    keep.mkdir(parents=True, exist_ok=True)
    append = args.append and output.is_file()
    with output.open("a" if append else "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if not append:
            writer.writeheader()
        for folder in folders:
            alignment = read_phylip(folder / "alignment.phy")
            n_taxa = len(alignment.taxa)
            truth_file = folder / "true_tree.nwk"  # real data has none
            truth = read_newick(str(truth_file)) if truth_file.is_file() else None
            for tool in args.tools:
                for seed in args.seeds:
                    row = run_tool(tool, args, seed, folder, keep)
                    tree = row.pop("tree")
                    score = sankoff_score(tree, alignment, DNA_COST)
                    rf = robinson_foulds(tree, truth) if truth else ""
                    row |= {"dataset": folder.name, "taxa": n_taxa, "sites": alignment.n_sites,
                            "final_score": score, "rf_to_true": rf,
                            "true_tree_score": sankoff_score(truth, alignment, DNA_COST)
                            if truth else "",
                            "rf_normalized": round(rf / (2 * (n_taxa - 3)), 4) if truth else ""}
                    writer.writerow(row)
                    handle.flush()
                    reported = row["reported_score"]
                    note = "" if not reported or float(reported) == score \
                        else f"  NOTE: {tool} itself reports {reported}"
                    print(f"{folder.name} {tool:7s} seed {seed} score {score:.0f} "
                          f"RF {rf if truth else '-'} {row['wall_seconds']:.2f}s{note}", flush=True)


def main() -> None:
    here = Path(__file__).parent
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=str(here / "data"))
    parser.add_argument("--pattern", default="*", help="Glob for dataset folders")
    parser.add_argument("--tools", nargs="+", default=["mpboot", "iqtree"], choices=TOOLS)
    parser.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--mpboot", default="mpboot-avx", help="MPBoot program")
    parser.add_argument("--iqtree", default="iqtree", help="IQ-TREE program")
    parser.add_argument("--tnt", default="tnt", help="TNT program (Linux version)")
    parser.add_argument("--tnt-version", default="1.6",
                        help="Version to record; TNT does not write it to its log")
    parser.add_argument("--tnt-hits", type=int, default=3,
                        help="TNT stops after finding the best score this many times")
    parser.add_argument("--tnt-level", type=int, default=3, help="TNT search effort, 0 to 10")
    parser.add_argument("--timeout", type=float, default=600, help="Seconds per run")
    parser.add_argument("--output", default="results/external_benchmark.csv")
    parser.add_argument("--ours", default="results/datasets_benchmark.csv",
                        help="CSV of run_datasets.py for the summary")
    parser.add_argument("--append", action="store_true",
                        help="Add to an existing CSV instead of replacing it")
    parser.add_argument("--summary-only", action="store_true",
                        help="Only rebuild the Markdown summary from the existing CSV files")
    args = parser.parse_args()
    for tool in args.tools:  # the tools run in another folder, so make given paths absolute
        program = Path(getattr(args, tool)).expanduser()
        if program.is_file():
            setattr(args, tool, str(program.resolve()))

    output = Path(args.output)
    if not args.summary_only:
        run_all(args, output)

    def read_rows(path: Path) -> list[dict]:
        if not path.is_file():
            return []
        with path.open(newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle))

    ours = Path(args.ours)
    rows = read_rows(output)
    if not rows:
        raise SystemExit(f"No runs in {output}.")
    versions = sorted({f"{r['tool']} {r['version']} ({r['settings']})" for r in rows})
    summary = output.with_suffix(".md")
    summary.write_text(
        f"# Comparison with other parsimony programs\n\n"
        f"Written {datetime.now():%Y-%m-%d %H:%M}. Programs: {'; '.join(versions)}. "
        f"All scores are computed by our Sankoff code (unit costs) on the returned tree. "
        f"All single runs are in `{output.name}`, ours in `{ours.name}`.\n\n"
        + summarise(rows, read_rows(ours), output.with_name(output.stem + "_runs"),
                    ours.with_name(ours.stem + "_trees")) + "\n", encoding="utf-8")
    print(f"Wrote {summary}")


if __name__ == "__main__":
    main()
