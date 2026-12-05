"""Static checks on the rule files."""

import re
from pathlib import Path

import pytest

RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules"


def _shell_blocks():
    for smk in sorted(RULES.glob("*.smk")):
        for name, body in re.findall(
            r"^rule (\w+):(.*?)(?=^rule |\Z)", smk.read_text(), re.DOTALL | re.MULTILINE
        ):
            block = re.search(r'shell:\s*r"""(.*?)"""', body, re.DOTALL)
            if block:
                yield name, block.group(1)


BLOCKS = list(_shell_blocks())


@pytest.mark.parametrize("name,shell", BLOCKS, ids=[n for n, _ in BLOCKS])
def test_command_does_not_end_on_a_params_only_line(name, shell):
    # Snakemake strips trailing whitespace from the command. If the last line
    # is a params list that renders empty, the command ends in a bare `\`,
    # which bash passes to the tool as a literal argument.
    last = [line.strip() for line in shell.splitlines() if line.strip()][-1]
    assert not re.fullmatch(r"(\{params\.\w+:q\}\s*)+", last), (
        f"rule {name} ends on {last!r}; move optional flags before required ones"
    )


def test_bare_config_reads_hold_for_the_whole_run():
    # A row's `overrides` reach a setting only through `config_of(sample)`. A
    # bare `config[...]` read ignores them, so it must name a run-level key.
    reads = set()
    for smk in [*RULES.glob("*.smk"), RULES.parent / "Snakefile"]:
        for section, key in re.findall(
            r'(?<![\w.])config\["(\w+)"\](?:\["(\w+)"\])?', smk.read_text()
        ):
            reads.add(f"{section}.{key}" if key else section)
    assert reads == {
        "outdir",
        "samples",
        "pixi_env",
        "folds",
        "genomes",
        "qc",
        "preprocess.unstranded",
        "annotate.motifs",
        "evaluate.split",
        "attribute",  # only to reject the removed `attribute.folds`
    }
