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
