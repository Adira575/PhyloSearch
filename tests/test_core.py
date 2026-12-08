from phylosearch.alignment import read_fasta
from phylosearch.newick import dumps_newick, loads_newick
from phylosearch.parsimony import fitch_score, sankoff_score
from phylosearch.patterns import compress_patterns


def example_alignment():
    return read_fasta(">A\nAAG\n>B\nAAT\n>C\nGAT\n>D\nGGT\n")


def example_tree():
    return loads_newick("((A,B),(C,D));")


def test_fasta_and_patterns():
    alignment = example_alignment()
    assert alignment.taxa == ("A", "B", "C", "D")
    assert alignment.n_sites == 3
    assert sum(pattern.weight for pattern in compress_patterns(alignment)) == 3


def test_newick_round_trip_preserves_taxa_and_binary_shape():
    tree = example_tree()
    reparsed = loads_newick(dumps_newick(tree))
    assert {tree.labels[n] for n in tree.leaves} == {
        reparsed.labels[n] for n in reparsed.leaves
    }
    reparsed.validate()


def test_sankoff_and_fitch_agree_for_unit_costs():
    tree = example_tree()
    alignment = example_alignment()
    assert sankoff_score(tree, alignment) == fitch_score(tree, alignment)
    assert fitch_score(tree, alignment) == 3


def test_phylip_reader():
    from phylosearch.alignment import read_phylip
    alignment = read_phylip("4 3\nA AAG\nB AAT\nC GAT\nD GGT\n")
    assert alignment.n_sites == 3


def test_cli_writes_parseable_newick_with_score(tmp_path):
    from phylosearch.cli import main

    output = tmp_path / "best.nwk"
    alignment = tmp_path / "input.fasta"
    alignment.write_text(">A\nAAG\n>B\nAAT\n>C\nGAT\n>D\nGGT\n", encoding="utf-8")
    assert main([str(alignment), "--restarts", "1", "--max-evaluations", "4",
                 "--seed", "2", "--output", str(output)]) == 0
    parsed = loads_newick(output.read_text(encoding="utf-8"))
    parsed.validate()


def test_pattern_matrix_shapes_weights_and_order():
    import numpy as np

    from phylosearch.patterns import pattern_matrix

    alignment = read_fasta(">A\nAAGA\n>B\nAATA\n>C\nGATG\n>D\nGGTG\n")
    pm = pattern_matrix(alignment)
    # columns: AAGG, AAAG, GTTT, AAGG -> 3 patterns, first one twice
    assert pm.n_patterns == 3 and pm.n_sites == 4
    assert pm.weights.tolist() == [2, 1, 1]
    assert pm.leaf_costs.shape == (4, 3, 4)
    assert pm.leaf_cost("C")[0].tolist() == [np.inf, np.inf, 0.0, np.inf]  # G
    assert pm.leaf_mask("C").tolist() == [0b0100, 0b0001, 0b1000]  # G, A, T
    assert [p.states for p in compress_patterns(alignment)] == [
        ("A", "A", "G", "G"), ("A", "A", "A", "G"), ("G", "T", "T", "T")]


def test_pattern_matrix_ambiguity_and_missing_data():
    import numpy as np

    from phylosearch.patterns import pattern_matrix

    alignment = read_fasta(">A\nRYU-N?\n>B\nACGTAC\n")
    pm = pattern_matrix(alignment)
    inf = np.inf
    assert pm.leaf_cost("A").tolist() == [
        [0.0, inf, 0.0, inf],   # R = A/G
        [inf, 0.0, inf, 0.0],   # Y = C/T
        [inf, inf, inf, 0.0],   # U read as T
        [0.0, 0.0, 0.0, 0.0],   # gap
        [0.0, 0.0, 0.0, 0.0],   # N
        [0.0, 0.0, 0.0, 0.0],   # ?
    ]
    assert pm.leaf_mask("A").tolist() == [0b0101, 0b1010, 0b1000, 0b1111, 0b1111, 0b1111]


def test_fitch_bitmask_matches_unit_sankoff_with_ambiguity():
    import random

    from phylosearch.alignment import Alignment
    from phylosearch.exhaustive import all_unrooted_binary_trees

    rng = random.Random(4)
    for _ in range(30):
        n_taxa, n_sites = rng.randint(3, 7), rng.randint(1, 30)
        alignment = Alignment({f"t{i}": "".join(rng.choice("ACGTRYN-") for _ in range(n_sites))
                               for i in range(n_taxa)})
        tree = rng.choice(list(all_unrooted_binary_trees(list(alignment.taxa))))
        assert fitch_score(tree, alignment) == sankoff_score(tree, alignment)


def test_views_insertion_score_matches_full_sankoff():
    from phylosearch.parsimony import DNA_COST, cached_pattern_matrix
    from phylosearch.starting_tree import _insert_taxon
    from phylosearch.views import DirectionalViews

    alignment = read_fasta(">A\nAACCGGTA\n>B\nAACCGTTA\n>C\nGGCCGTTC\n"
                           ">D\nGGTTGTAC\n>E\nAGTTATAC\n")
    tree = loads_newick("((A,B),(C,D));")
    patterns = cached_pattern_matrix(alignment, ("A", "C", "G", "T"))
    views = DirectionalViews(tree, alignment, DNA_COST, patterns=patterns)
    edges = [(u, v) for u, ns in tree.adjacency.items() for v in ns if str(u) < str(v)]
    for serial, (u, v) in enumerate(edges):
        fast = views.insertion_score(u, v, patterns.leaf_cost("E"))
        assert fast == sankoff_score(_insert_taxon(tree, "E", (u, v), serial), alignment)
