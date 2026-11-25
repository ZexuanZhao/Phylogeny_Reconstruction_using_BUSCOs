import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from busco_io import read_fasta, write_fasta
from filter_missing import keep_sequences
from merge_gene_markers import collect_genes, gene_of, select_genes
from run_gblocks import block_sizes
from run_iqtree import is_usable


def run_gblocks(alignment, out, log, b5):
    subprocess.run([sys.executable, str(SCRIPTS / "run_gblocks.py"), "--input", str(alignment), "--out", str(out),
                    "--log", str(log), "--b1-fraction", "0.51", "--b2-fraction", "0.85", "--b3", "8", "--b4", "10",
                    "--b5", b5, "--b6", "y"], check=True, env={"PYTHONPATH": str(SCRIPTS), "PATH": _path()})
    return read_fasta(out)


def _path():
    import os
    return os.environ["PATH"]


def test_gene_of_reads_the_busco_gene_from_a_marker_name():
    assert gene_of("179655at7399_30213_0:001d8a") == "179655at7399"


def test_collect_genes_groups_proteins_by_gene():
    genes = collect_genes({"s1": {"1at7399_9_0:a": "MK"}, "s2": {"1at7399_8_0:b": "ML", "2at7399_8_0:c": "MV"}})
    assert genes == {"1at7399": {"s1": "MK", "s2": "ML"}, "2at7399": {"s2": "MV"}}


def test_collect_genes_rejects_two_markers_of_one_gene_in_a_sample():
    with pytest.raises(ValueError, match="more than one marker"):
        collect_genes({"s1": {"1at7399_9_0:a": "MK", "1at7399_8_0:b": "ML"}})


def test_select_genes_applies_the_minimum_and_numeric_order():
    genes = {"20at7": dict.fromkeys("abcd"), "3at7": dict.fromkeys("abcd"), "9at7": dict.fromkeys("abc")}
    assert select_genes(genes, 4, 0) == ["3at7", "20at7"]
    assert select_genes(genes, 4, 1) == ["3at7"]


def test_block_sizes_match_the_previous_run_and_gblocks_limits():
    assert block_sizes(61, 0.51, 0.85) == (32, 52)
    assert block_sizes(4, 0.51, 0.85) == (3, 3)


def test_missing_filter_counts_gaps_and_keeps_sequences_at_the_limit():
    kept = keep_sequences({"a": "--MK", "b": "---K", "c": ""}, 0.5)
    assert list(kept) == ["a"]


@pytest.mark.parametrize("sequences, usable", [
    ({}, False),
    ({name: "" for name in "abcd"}, False),
    ({name: "MK" for name in "abc"}, False),
    ({name: "MK" for name in "abcd"}, True),
])
def test_only_alignments_with_sites_and_enough_taxa_are_used(sequences, usable):
    assert is_usable(sequences, 4) is usable


@pytest.mark.skipif(shutil.which("Gblocks") is None, reason="Gblocks is not installed")
def test_gblocks_h_keeps_a_column_that_n_removes_and_the_filter_then_sees_the_gaps(tmp_path):
    random.seed(3)
    core = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(120))
    sequences = {f"s{i}": core for i in range(9)}
    sequences["fragment"] = core[:30] + "-" * 90
    alignment = tmp_path / "a.fasta"
    write_fasta(sequences, alignment)
    strict = run_gblocks(alignment, tmp_path / "n.fasta", tmp_path / "n.log", "n")
    relaxed = run_gblocks(alignment, tmp_path / "h.fasta", tmp_path / "h.log", "h")
    assert len(strict["s0"]) == 30
    assert len(relaxed["s0"]) == 120
    assert "fragment" in strict and "fragment" not in keep_sequences(relaxed, 0.5)


@pytest.mark.skipif(shutil.which("Gblocks") is None, reason="Gblocks is not installed")
def test_alignment_of_unrelated_sequences_is_trimmed_to_nothing_and_skipped(tmp_path):
    random.seed(7)
    sequences = {f"s{i}": "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(200)) for i in range(12)}
    alignment = tmp_path / "a.fasta"
    write_fasta(sequences, alignment)
    trimmed = run_gblocks(alignment, tmp_path / "t.fasta", tmp_path / "t.log", "h")
    assert not is_usable(keep_sequences(trimmed, 0.5), 4)
