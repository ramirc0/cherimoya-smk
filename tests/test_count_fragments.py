"""count_fragments.py sums the depth of every file in a pooled signal."""

import gzip

import count_fragments


def test_fragments_of_pooled_files_add_up(tmp_path):
    paths = []
    for name, n_fragments in (("lib1", 3), ("lib2", 5)):
        path = tmp_path / f"{name}.tsv.gz"
        with gzip.open(path, "wt") as handle:
            handle.write("# header\n" + "chr1\t0\t10\n" * n_fragments)
        paths.append(str(path))
    args = count_fragments.build_parser().parse_args(
        ["--fragments", "-i", *paths, "-o", "n.txt"]
    )
    assert count_fragments.count(args) == 8
