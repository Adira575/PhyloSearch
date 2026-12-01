"""Sankoff dynamic-programming score for a fixed unrooted tree."""

from collections.abc import Mapping

from .alignment import Alignment
from .tree import Node, Tree

DNA_STATES = ("A", "C", "G", "T")
DNA_COST = {a: {b: (0 if a == b else 1) for b in DNA_STATES} for a in DNA_STATES}
UNKNOWN = set("N?-X")


def sankoff_score(
    tree: Tree,
    alignment: Alignment,
    cost: Mapping[str, Mapping[str, float]] = DNA_COST,
) -> float:
    """Return the minimum Sankoff score over all sites.

    Each internal node is assigned one state per site. Missing/ambiguous leaf
    symbols are compatible with every state in the supplied cost matrix.
    """
    tree.validate()
    leaf_by_name = {label: node for node, label in tree.labels.items()}
    if set(leaf_by_name) != set(alignment.taxa):
        raise ValueError("Tree leaf labels must match alignment taxa exactly.")
    states = tuple(cost)
    if not states:
        raise ValueError("Cost matrix must contain at least one state.")
    for state in states:
        if set(cost[state]) != set(states):
            raise ValueError("Cost matrix must be square and cover all states.")
    root = next(node for node, neighbours in tree.adjacency.items() if len(neighbours) > 1)
    total = 0.0

    for site in range(alignment.n_sites):
        observed = {taxon: sequence[site].upper() for taxon, sequence in alignment.sequences.items()}
        scores: dict[Node, dict[str, float]] = {}

        def visit(node: Node, parent: Node | None) -> None:
            children = [child for child in tree.adjacency[node] if child != parent]
            for child in children:
                visit(child, node)
            if node in leaf_by_name.values():
                symbol = observed[tree.labels[node]]
                allowed = states if symbol in UNKNOWN or symbol not in states else (symbol,)
                scores[node] = {state: (0.0 if state in allowed else float("inf")) for state in states}
            else:
                scores[node] = {
                    state: sum(
                        min(cost[state][child_state] + scores[child][child_state]
                            for child_state in states)
                        for child in children
                    )
                    for state in states
                }

        visit(root, None)
        total += min(scores[root].values())
    return total


def fitch_score(tree: Tree, alignment: Alignment) -> int:
    """Unit-cost Fitch score, implemented as the Sankoff special case."""
    return int(sankoff_score(tree, alignment, DNA_COST))
