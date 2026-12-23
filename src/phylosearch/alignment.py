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
    """Read relaxed PHYLIP (names end at the first whitespace, any length).

    The first line is 'number_of_taxa number_of_sites'. Three layouts work:
    one line per taxon, interleaved blocks (names in the first block only or
    repeated in every block), and sequences wrapped over several lines.
    """
    lines = [line.split() for line in _read_text(source).splitlines() if line.strip()]
    if not lines:
        raise ValueError("Empty PHYLIP input.")
    try:
        n_taxa, n_sites = map(int, lines[0][:2])
    except ValueError as exc:
        raise ValueError("Invalid PHYLIP header.") from exc
    body = lines[1:]
    if len(body) < n_taxa:
        raise ValueError(f"Header declares {n_taxa} taxa but only {len(body)} lines follow.")
    records = _phylip_interleaved(body, n_taxa)
    if records is None or any(len(sequence) != n_sites for _, sequence in records):
        records = _phylip_wrapped(body, n_sites) or records
    if records is None or len(records) != n_taxa:
        raise ValueError(f"Could not read {n_taxa} taxa with {n_sites} sites each.")
    sequences: dict[str, str] = {}
    for name, sequence in records:
        if name in sequences:
            raise ValueError(f"Duplicate taxon name: {name}")
        if len(sequence) != n_sites:
            raise ValueError(f"Header declares {n_sites} sites but {name} has {len(sequence)}.")
        sequences[name] = sequence.upper()
    return Alignment(sequences)


def _phylip_interleaved(body: list[list[str]], n_taxa: int) -> list[tuple[str, str]] | None:
    """Blocks of n_taxa lines; a file with one line per taxon is a single block."""
    if len(body) % n_taxa or any(len(fields) < 2 for fields in body[:n_taxa]):
        return None
    names = [fields[0] for fields in body[:n_taxa]]
    parts = [fields[1:] for fields in body[:n_taxa]]
    for start in range(n_taxa, len(body), n_taxa):
        block = body[start:start + n_taxa]
        repeated = all(len(fields) > 1 and fields[0] == name
                       for fields, name in zip(block, names))
        for part, fields in zip(parts, block):
            part.extend(fields[1:] if repeated else fields)
    return [(name, "".join(part)) for name, part in zip(names, parts)]


def _phylip_wrapped(body: list[list[str]], n_sites: int) -> list[tuple[str, str]] | None:
    """One taxon after the other; each sequence continues until it has n_sites characters."""
    records: list[tuple[str, str]] = []
    name, sequence = None, ""
    for fields in body:
        if name is None:
            name, fields = fields[0], fields[1:]
        sequence += "".join(fields)
        if len(sequence) > n_sites:
            return None
        if len(sequence) == n_sites:
            records.append((name, sequence))
            name, sequence = None, ""
    return records if name is None else None


def _read_text(source: str | Path) -> str:
    if isinstance(source, Path):
        return source.read_text(encoding="utf-8")
    candidate = str(source)
    if "\n" not in candidate and Path(candidate).is_file():
        return Path(candidate).read_text(encoding="utf-8")
    return candidate
