"""Newick reader and writer for unrooted trees."""

import re

from .tree import Tree


def loads_newick(text: str, *, resolve: bool = False) -> Tree:
    """Parse a Newick tree; branch lengths, comments and inner labels are ignored.

    Inner labels include the support values written by other programs, e.g.
    ``((A,B)95:0.1,C,D);``. With ``resolve=True`` a node with more than three
    neighbours is split into binary nodes (see ``resolve_polytomies``);
    otherwise such a tree is rejected.
    """
    source = text.strip()
    if not source.endswith(";"):
        raise ValueError("Newick input must end with ';'.")
    source = source[:-1]
    pos = 0
    tree = Tree()
    internal_count = 0

    def parse_subtree() -> object:
        nonlocal pos, internal_count
        if pos >= len(source):
            raise ValueError("Unexpected end of Newick input.")
        if source[pos] == "(":
            pos += 1
            node = f"I{internal_count}"
            internal_count += 1
            tree.add_node(node)
            child = parse_subtree()
            tree.add_edge(node, child)
            while pos < len(source) and source[pos] == ",":
                pos += 1
                child = parse_subtree()
                tree.add_edge(node, child)
            if pos >= len(source) or source[pos] != ")":
                raise ValueError("Expected ')' in Newick input.")
            pos += 1
            while pos < len(source) and source[pos] not in ",():[":
                pos += 1  # label or support value of the inner node
            _skip_suffix()
            return node
        start = pos
        while pos < len(source) and source[pos] not in ",():)":
            pos += 1
        token = source[start:pos].strip()
        if not token:
            raise ValueError("Missing leaf label in Newick input.")
        label = token.split("[", 1)[0].split(":", 1)[0].strip()
        if not label:
            raise ValueError("Missing leaf label in Newick input.")
        node = f"L{len(tree.labels)}"
        tree.add_node(node, label)
        _skip_suffix()
        return node

    def _skip_suffix() -> None:
        """Skip branch lengths (':0.1') and comments ('[...]') in any order."""
        nonlocal pos
        while pos < len(source) and source[pos] in ":[":
            if source[pos] == "[":
                end = source.find("]", pos)
                if end < 0:
                    raise ValueError("Unclosed Newick comment.")
                pos = end + 1
            else:
                pos += 1
                while pos < len(source) and source[pos] not in ",()[":
                    pos += 1

    root = parse_subtree()
    if pos != len(source):
        raise ValueError(f"Unexpected Newick content at position {pos}.")
    # Newick commonly represents an unrooted tree with a degree-two root.
    if len(tree.adjacency[root]) == 2:
        left, right = tuple(tree.adjacency[root])
        tree.remove_edge(root, left)
        tree.remove_edge(root, right)
        del tree.adjacency[root]
        tree.add_edge(left, right)
    if resolve:
        resolve_polytomies(tree)
    tree.validate()
    return tree


def resolve_polytomies(tree: Tree) -> int:
    """Split nodes with more than three neighbours in place; return the number of new nodes.

    The parsimony score of the binary tree is at most that of the polytomy,
    because the new edges can always carry the same state at both ends. The
    choice of split is arbitrary but always the same for the same input.
    """
    added = 0
    for node in list(tree.adjacency):
        while len(tree.adjacency[node]) > 3:
            moved = sorted(tree.adjacency[node], key=str)[:2]
            new = f"R{added}"
            added += 1
            for neighbour in moved:
                tree.remove_edge(node, neighbour)
                tree.add_edge(new, neighbour)
            tree.add_edge(node, new)
    return added


def tnt_to_newick(text: str) -> str:
    """First tree of a TNT tree file (tsave*): '(A (B C ))*' becomes '(A,(B,C));'."""
    match = re.search(r"tread\s*(?:'[^']*')?\s*(\([^;*]*\))", text)
    if not match:
        raise ValueError("No tree in parenthetical notation found in the TNT file.")
    tree = re.sub(r"\s+\)", ")", re.sub(r"=\S*?(?=[\s()])", "", match.group(1)))
    return re.sub(r"\s+|(?<=\))(?=\()|(?<=[^\s(),])(?=\()", ",", tree.replace("( ", "(")) + ";"


def dumps_newick(tree: Tree) -> str:
    """Serialize an unrooted tree using an internal node as an arbitrary root."""
    tree.validate()
    root = next(node for node, neighbours in tree.adjacency.items() if len(neighbours) > 1)

    def render(node: object, parent: object | None) -> str:
        children = [n for n in tree.adjacency[node] if n != parent]
        if not children:
            return tree.labels[node]
        body = ",".join(render(child, node) for child in sorted(children, key=str))
        return f"({body})"

    return render(root, None) + ";"


def read_newick(path: str) -> Tree:
    from pathlib import Path
    return loads_newick(Path(path).read_text(encoding="utf-8"))
