"""Newick reader and writer for unrooted trees."""

from .tree import Tree


def loads_newick(text: str) -> Tree:
    """Parse a basic Newick tree; branch lengths and comments are ignored."""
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
        nonlocal pos
        while pos < len(source) and source[pos] == ":":
            pos += 1
            while pos < len(source) and source[pos] not in ",()":
                pos += 1
        while pos < len(source) and source[pos] == "[":
            end = source.find("]", pos)
            if end < 0:
                raise ValueError("Unclosed Newick comment.")
            pos = end + 1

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
    tree.validate()
    return tree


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
