"""Reading files written by other programs: PHYLIP layouts and foreign Newick trees."""

import pytest

from phylosearch.alignment import read_phylip
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import loads_newick, tnt_to_newick
from phylosearch.parsimony import sankoff_score

EXPECTED = {"Homo": "AAGTCC", "Pan": "AATTCC", "Mus": "GATTGC", "Rattus": "GGTTGA"}


@pytest.mark.parametrize("text", [
    "4 6\nHomo AAGTCC\nPan AATTCC\nMus GATTGC\nRattus GGTTGA\n",
    "4 6\nHomo AAG\nPan AAT\nMus GAT\nRattus GGT\n\nTCC\nTCC\nTGC\nTGA\n",
    "4 6\nHomo AAG\nPan AAT\nMus GAT\nRattus GGT\n\nHomo TCC\nPan TCC\nMus TGC\nRattus TGA\n",
    "4 6\nHomo AAG\nTCC\nPan AAT\nTCC\nMus GAT\nTGC\nRattus GGT\nTGA\n",
    "4 6\nHomo\nAAG TCC\nPan\nAAT TCC\nMus\nGAT TGC\nRattus\nGGT TGA\n",
], ids=["sequential", "interleaved", "interleaved-names", "wrapped", "name-on-own-line"])
def test_phylip_layouts(text):
    assert read_phylip(text).sequences == EXPECTED


@pytest.mark.parametrize("text", [
    "4 7\nHomo AAGTCC\nPan AATTCC\nMus GATTGC\nRattus GGTTGA\n",
    "5 6\nHomo AAGTCC\nPan AATTCC\nMus GATTGC\nRattus GGTTGA\n",
    "4 6\nHomo AAGTCC\nHomo AATTCC\nMus GATTGC\nRattus GGTTGA\n",
    "4 6\nHomo AAGTCC\nPan AATTC\nMus GATTGC\nRattus GGTTGA\n",
], ids=["wrong-length", "missing-taxon", "duplicate-name", "short-sequence"])
def test_phylip_errors(text):
    with pytest.raises(ValueError):
        read_phylip(text)


@pytest.mark.parametrize("text", [
    "((A,B)95:0.3,(C,D)80,E);", "((A,B)95,(C,D),E)root;", "((A,B)0.9[x]:0.1,(C,D),E):0.0;",
])
def test_inner_labels_are_ignored(text):
    assert robinson_foulds(loads_newick(text), loads_newick("((A,B),(C,D),E);")) == 0


def test_polytomy_needs_resolve_and_score_does_not_rise():
    text = "((A,B),C,D,E,F);"
    with pytest.raises(ValueError):
        loads_newick(text)
    tree = loads_newick(text, resolve=True)
    assert {tree.labels[leaf] for leaf in tree.leaves} == set("ABCDEF")
    # The grouping that was in the file is still in the resolved tree.
    assert robinson_foulds(tree, loads_newick("((A,B),(C,D),(E,F));")) < 6
    alignment = read_phylip("6 2\nA GA\nB GA\nC AA\nD AC\nE AC\nF AA\n")
    # Star around {A,B}: one change for site 1, two for site 2.
    assert sankoff_score(tree, alignment) <= 3


@pytest.mark.parametrize("text, expected", [
    ("tread 'tree(s) from TNT'\n(A (B (C D ))(E F ))*\n(A (C (B D ))(E F ));\nproc-;\n",
     "(A,(B,(C,D)),(E,F));"),
    ("tread 'x'\n(A (B=12/3 C ) D );\nproc-;\n", "(A,(B,C),D);"),
], ids=["first-of-two", "branch-values"])
def test_tnt_tree_file(text, expected):
    assert tnt_to_newick(text) == expected


def test_tnt_file_without_tree():
    with pytest.raises(ValueError):
        tnt_to_newick("tread 'compact format'\n0 1 2 3;\nproc-;\n")
