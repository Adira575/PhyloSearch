"""Unrooted tree graph data structure."""

from dataclasses import dataclass, field
from typing import Hashable

Node = Hashable


@dataclass
class Tree:
    """Undirected tree represented by adjacency sets; labels are assigned to leaves."""

    adjacency: dict[Node, set[Node]] = field(default_factory=dict)
    labels: dict[Node, str] = field(default_factory=dict)

    def add_node(self, node: Node, label: str | None = None) -> None:
        self.adjacency.setdefault(node, set())
        if label is not None:
            self.labels[node] = label

    def add_edge(self, left: Node, right: Node) -> None:
        if left == right:
            raise ValueError("Self-edges are not allowed.")
        self.add_node(left)
        self.add_node(right)
        self.adjacency[left].add(right)
        self.adjacency[right].add(left)

    def remove_edge(self, left: Node, right: Node) -> None:
        self.adjacency[left].remove(right)
        self.adjacency[right].remove(left)

    @property
    def leaves(self) -> tuple[Node, ...]:
        return tuple(node for node, neighbours in self.adjacency.items() if len(neighbours) == 1)

    def copy(self) -> "Tree":
        return Tree({node: set(neighbours) for node, neighbours in self.adjacency.items()},
                    dict(self.labels))

    def validate(self, *, binary: bool = True) -> None:
        if not self.adjacency:
            raise ValueError("Tree is empty.")
        if sum(map(len, self.adjacency.values())) % 2:
            raise ValueError("Undirected edge count is inconsistent.")
        edge_count = sum(map(len, self.adjacency.values())) // 2
        if edge_count != len(self.adjacency) - 1:
            raise ValueError("Graph is not a tree (edge count is inconsistent).")
        for node, neighbours in self.adjacency.items():
            for neighbour in neighbours:
                if node not in self.adjacency.get(neighbour, set()):
                    raise ValueError("Adjacency must be symmetric.")
            if binary and len(neighbours) not in (1, 3):
                raise ValueError("An unrooted binary tree must have degree 1 or 3.")
        start = next(iter(self.adjacency))
        visited, stack = set(), [start]
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            stack.extend(self.adjacency[node] - visited)
        if len(visited) != len(self.adjacency):
            raise ValueError("Tree must be connected.")
        if len(self.leaves) < 3:
            raise ValueError("An unrooted phylogenetic tree needs at least three leaves.")
        if any(leaf not in self.labels for leaf in self.leaves):
            raise ValueError("Every leaf must have a taxon label.")
        leaf_labels = [self.labels[leaf] for leaf in self.leaves]
        if len(set(leaf_labels)) != len(leaf_labels):
            raise ValueError("Every leaf must have a unique taxon label.")
