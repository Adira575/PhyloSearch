"""Turn a published DNA alignment into a benchmark dataset folder.

Reads FASTA or PHYLIP from a file or an https address and writes the same files as
make_simulated_dataset.py, but without a true tree, because none is known:
  alignment.phy, alignment.fasta, alignment.tnt, params.json (source and statistics)

Two changes are made so that every program reads the same data:
- Characters in names other than letters, digits and "_" become "_".
- Taxa whose sequence is identical to an earlier one are left out. They never
  change the parsimony score, and some programs drop them on their own.

Example:
  python benchmarks/make_real_dataset.py https://host/alignment.fasta \
    --name real_mammals_t59 --source "TreeBASE M1809"
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from pathlib import Path
from urllib.request import urlopen

from phylosearch.alignment import Alignment, read_fasta, read_phylip

MAX_NAME = 32  # TNT's default limit


def load(source: str) -> Alignment:
    if source.startswith("https://"):
        with urlopen(source, timeout=60) as response:
            text = response.read().decode("utf-8")
    else:
        text = Path(source).read_text(encoding="utf-8")
    return read_fasta(text) if text.lstrip().startswith(">") else read_phylip(text)


def clean(alignment: Alignment) -> tuple[dict[str, str], dict[str, str]]:
    """Return the kept sequences and, for each dropped taxon, its identical twin."""
    kept: dict[str, str] = {}
    first_with: dict[str, str] = {}
    dropped: dict[str, str] = {}
    for original, sequence in alignment.sequences.items():
        name = re.sub(r"[^A-Za-z0-9_]", "_", original)
        if not name[0].isalpha():
            name = "t" + name
        sequence = sequence.upper().replace("U", "T")
        if len(name) > MAX_NAME or name in kept or name in dropped:
            raise SystemExit(f"Name {original!r} is too long or not unique after cleaning.")
        if sequence in first_with:
            dropped[name] = first_with[sequence]
            continue
        first_with[sequence] = name
        kept[name] = sequence
    return kept, dropped


def statistics(sequences: dict[str, str]) -> dict:
    columns = list(zip(*sequences.values()))
    counts = [Counter(base for base in column if base in "ACGT") for column in columns]
    total = len(columns) * len(sequences)
    unambiguous = sum(sum(count.values()) for count in counts)
    return {
        "n_taxa": len(sequences), "n_sites": len(columns),
        "variable_sites": sum(len(count) > 1 for count in counts),
        "parsimony_informative_sites":
            sum(sum(n > 1 for n in count.values()) > 1 for count in counts),
        "distinct_site_patterns": len(set(columns)),
        "gap_missing_or_ambiguous_fraction": round(1 - unambiguous / total, 4),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("alignment", help="FASTA or PHYLIP file, or its https address")
    parser.add_argument("--name", required=True, help="Folder name, e.g. real_mammals_t59")
    parser.add_argument("--source", required=True, help="Where the data was published")
    parser.add_argument("--outdir", default=str(Path(__file__).parent / "data"))
    args = parser.parse_args()

    alignment = load(args.alignment)
    sequences, dropped = clean(alignment)
    params = {"generator": "benchmarks/make_real_dataset.py", "source": args.source,
              "file": args.alignment, "taxa_in_file": len(alignment.taxa),
              "identical_taxa_left_out": dropped, **statistics(sequences)}
    folder = Path(args.outdir) / args.name
    folder.mkdir(parents=True, exist_ok=True)
    n_taxa, n_sites = params["n_taxa"], params["n_sites"]
    width = max(map(len, sequences)) + 2

    def write(name: str, text: str) -> None:
        with open(folder / name, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)

    write("alignment.phy", f"{n_taxa} {n_sites}\n"
          + "".join(f"{name.ljust(width)}{seq}\n" for name, seq in sequences.items()))
    write("alignment.fasta", "".join(
        f">{name}\n" + "".join(seq[i:i + 80] + "\n" for i in range(0, n_sites, 80))
        for name, seq in sequences.items()))
    title = re.sub(r"[^\w ,.()-]", " ", args.source)
    write("alignment.tnt", f"nstates dna;\nnstates nogaps;\nxread\n'{title}'\n{n_sites} {n_taxa}\n"
          + "".join(f"{name} {seq.replace('N', '?')}\n" for name, seq in sequences.items())
          + ";\nproc /;\n")
    write("params.json", json.dumps(params, indent=2) + "\n")
    print(f"Wrote {folder}: {n_taxa} taxa, {n_sites} sites, {len(dropped)} identical taxa left out")


if __name__ == "__main__":
    main()
