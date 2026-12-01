"""Alignment data structures and lightweight FASTA/PHYLIP readers."""

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Alignment:
    """A named, equal-length sequence alignment."""

    sequences: dict[str, str]

    def __post_init__(self) -> None:
        if len(self.sequences) < 2:
            raise ValueError("An alignment must contain at least two taxa.")
        if len(self.sequences) != len(set(self.sequences)):
            raise ValueError("Taxon names must be unique.")
        lengths = {len(sequence) for sequence in self.sequences.values()}
        if len(lengths) != 1:
            raise ValueError("All aligned sequences must have the same length.")
        if not lengths or next(iter(lengths)) == 0:
            raise ValueError("Sequences must not be empty.")

    @property
    def taxa(self) -> tuple[str, ...]:
        return tuple(self.sequences)

    @property
    def n_sites(self) -> int:
        return len(next(iter(self.sequences.values())))

    def column(self, index: int) -> dict[str, str]:
        if not 0 <= index < self.n_sites:
            raise IndexError(index)
        return {taxon: sequence[index].upper() for taxon, sequence in self.sequences.items()}


def read_fasta(source: str | Path) -> Alignment:
    """Read FASTA from a path or a string containing FASTA text."""
    text = _read_text(source)
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].strip().split()[0] if line[1:].strip() else ""
            if not name or name in sequences:
                raise ValueError(f"Invalid or duplicate FASTA header: {line!r}")
            sequences[name] = []
            current = name
        else:
            if current is None:
                raise ValueError("Sequence data found before the first FASTA header.")
            sequences[current].append("".join(line.split()).upper())
    return Alignment({name: "".join(parts) for name, parts in sequences.items()})


def read_phylip(source: str | Path) -> Alignment:
    """Read sequential PHYLIP: first line 'number_of_taxa number_of_sites'."""
    lines = [line.rstrip() for line in _read_text(source).splitlines() if line.strip()]
    if not lines:
        raise ValueError("Empty PHYLIP input.")
    try:
        n_taxa, n_sites = map(int, lines[0].split()[:2])
    except (ValueError, IndexError) as exc:
        raise ValueError("Invalid PHYLIP header.") from exc
    if len(lines) != n_taxa + 1:
        raise ValueError("Expected one sequence line per taxon (sequential PHYLIP).")
    sequences: dict[str, str] = {}
    for line in lines[1:]:
        fields = line.split()
        if len(fields) < 2:
            raise ValueError(f"Invalid PHYLIP sequence line: {line!r}")
        name, sequence = fields[0], "".join(fields[1:]).upper()
        if name in sequences:
            raise ValueError(f"Duplicate taxon name: {name}")
        sequences[name] = sequence
    alignment = Alignment(sequences)
    if alignment.n_sites != n_sites:
        raise ValueError(f"Header declares {n_sites} sites but sequences have {alignment.n_sites}.")
    return alignment


def _read_text(source: str | Path) -> str:
    if isinstance(source, Path):
        return source.read_text(encoding="utf-8")
    candidate = str(source)
    if "\n" not in candidate and Path(candidate).is_file():
        return Path(candidate).read_text(encoding="utf-8")
    return candidate
