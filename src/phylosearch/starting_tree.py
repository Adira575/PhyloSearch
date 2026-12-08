"""Stepwise-addition and neighbour-joining starting trees."""

import random
from itertools import combinations

from .alignment import Alignment
from .parsimony import DNA_COST, cached_pattern_matrix, cost_array
from .tree import Tree


def _insert_taxon(tree: Tree, taxon: str, edge: tuple[object, object], serial: int) -> Tree:
    result = tree.copy()
    u, v = edge
    result.remove_edge(u, v)
    internal, leaf = f"step_internal_{serial}", f"taxon_{taxon}"
    result.add_node(internal)
    result.add_node(leaf, taxon)
    result.add_edge(u, internal)
    result.add_edge(v, internal)
    result.add_edge(internal, leaf)
    result.validate()
    return result


def stepwise_addition(alignment: Alignment, *, seed: int | None = None,
                      cost_matrix=DNA_COST) -> Tree:
    """Insert taxa in seeded random order, choosing a minimum-score insertion each time."""
    rng = random.Random(seed)
    order = list(alignment.taxa)
    rng.shuffle(order)
    if len(order) < 3:
        raise ValueError("Stepwise addition requires at least three taxa.")
    tree = Tree()
    tree.add_node("root3")
    for taxon in order[:3]:
        leaf = f"taxon_{taxon}"
        tree.add_node(leaf, taxon)
        tree.add_edge("root3", leaf)

    # Each insertion edge is scored from the two directional views across it
    # plus the new leaf (O(patterns) per edge) instead of a full Sankoff pass.
    from .views import DirectionalViews

    states, _ = cost_array(cost_matrix)
    patterns = cached_pattern_matrix(alignment, states)
    for serial, taxon in enumerate(order[3:], start=1):
        views = DirectionalViews(tree, alignment, cost_matrix, patterns=patterns)
        leaf_vector = patterns.leaf_cost(taxon)
        edges = [(u, v) for u, ns in tree.adjacency.items() for v in ns if str(u) < str(v)]
        scores = [views.insertion_score(u, v, leaf_vector) for u, v in edges]
        best_score = min(scores)
        edge = rng.choice([edge for edge, score in zip(edges, scores) if score == best_score])
        tree = _insert_taxon(tree, taxon, edge, serial)
    tree.validate()
    return tree


def neighbour_joining(alignment: Alignment) -> Tree:
    """Construct an unrooted neighbour-joining tree using pairwise p-distances."""
    taxa = list(alignment.taxa)
    if len(taxa) < 3:
        raise ValueError("Neighbour joining requires at least three taxa.")
    clusters = {frozenset([t]): f"taxon_{t}" for t in taxa}
    distances = {}
    tree = Tree()
    for taxon in taxa:
        tree.add_node(f"taxon_{taxon}", taxon)
    for a, b in combinations(taxa, 2):
        pairs = [(x, y) for x, y in zip(alignment.sequences[a], alignment.sequences[b])
                 if x not in "N?-X" and y not in "N?-X"]
        distances[_pair_key(frozenset([a]), frozenset([b]))] = (
            sum(x != y for x, y in pairs) / len(pairs) if pairs else 1.0
        )

    active = list(clusters)
    serial = 0

    def d(x, y):
        return distances[_pair_key(x, y)]

    while len(active) > 3:
        n = len(active)
        totals = {x: sum(d(x, y) for y in active if y != x) for x in active}
        x, y = min(combinations(active, 2), key=lambda xy: (
            (n - 2) * d(*xy) - totals[xy[0]] - totals[xy[1]],
            tuple(sorted(xy[0])), tuple(sorted(xy[1]))
        ))
        merged = frozenset(x | y)
        node = f"nj_internal_{serial}"
        serial += 1
        tree.add_node(node)
        tree.add_edge(node, clusters[x])
        tree.add_edge(node, clusters[y])
        for other in active:
            if other not in (x, y):
                distances[_pair_key(merged, other)] = max(
                    0.0, (d(x, other) + d(y, other) - d(x, y)) / 2.0
                )
        active = [item for item in active if item not in (x, y)] + [merged]
        clusters[merged] = node

    center = "nj_center"
    tree.add_node(center)
    for cluster in active:
        tree.add_edge(center, clusters[cluster])
    tree.validate()
    return tree


def _pair_key(x: frozenset[str], y: frozenset[str]):
    return frozenset((x, y))
