"""Dry runs on a toy workdir: which sheet rows a run takes, and how their tracks enter it."""

import re
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SNAKEMAKE = ROOT / ".pixi" / "envs" / "default" / "bin" / "snakemake"

pytestmark = pytest.mark.skipif(
    not SNAKEMAKE.exists(),
    reason="needs the launcher env (`pixi install` in the repo root)",
)


def _dry_run(
    tmp_path,
    *rows,
    stranded=True,
    genomes=None,
    extra=None,
    outputs=("performance.tsv",),
):
    """Dry-run `outputs` of fold 0 for sheet `rows`, and return the exit code and output.

    A row is sample `S` on genome `toy` unless it says otherwise. `genomes` maps
    each genome to extra keys of its config entry. `extra` adds top-level config.
    `outputs` are suffixes of each row's fold prefix, such as `summary.txt`.
    """
    rows = [{"sample_id": "S", "genome": "toy", **row} for row in rows]
    genomes = genomes or {"toy": {}}
    config = yaml.safe_load(
        (ROOT / "config" / "config.chipseq-tf.yaml.template").read_text()
    )
    config["samples"] = "samples.tsv"
    config["genomes"] = {
        g: {
            "fasta": f"{g}.fa",
            "fai": f"{g}.fa.fai",
            "chrom_sizes": f"{g}.chrom.sizes",
            "gsize": 1000,
            **keys,
        }
        for g, keys in genomes.items()
    }
    config["preprocess"]["unstranded"] = not stranded
    config.update(extra or {})
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "config.yaml").write_text(yaml.safe_dump(config))

    files = [p for entry in config["genomes"].values() for p in entry.values()]
    files.append(config["annotate"]["motifs"])
    for g in genomes:
        folds = tmp_path / "resources" / "folds" / g
        folds.mkdir(parents=True)
        (folds / "fold_0.json").write_text(
            '{"train": ["chr1"], "valid": ["chr2"], "test": ["chr3"]}'
        )
    cols = ["sample_id", "signal", "genome", "control", "peaks"]
    cols += sorted({c for row in rows for c in row} - set(cols))
    sheet = ["\t".join(cols)]
    for row in rows:
        sheet.append("\t".join(row.get(c, "") for c in cols))
        for c in ("signal", "control", "peaks"):
            files += row.get(c, "").split(",")
    (tmp_path / "samples.tsv").write_text("\n".join(sheet) + "\n")
    for name in files:
        if isinstance(name, str) and name.strip():
            path = tmp_path / name.strip()
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()

    targets = [
        f"results/default/{r['sample_id']}/fold_0/{r['sample_id']}.{output}"
        for r in rows
        for output in outputs
    ]
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-n",
            "-p",
            "--snakefile",
            ROOT / "workflow" / "Snakefile",
            "--directory",
            tmp_path,
            *targets,
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    return result.returncode, result.stdout + result.stderr


def _command(out, script, sample="S"):
    """Return the `script` command that a dry run printed for `sample`."""
    for block in out.split("\n\n"):
        if f"scripts/{script}" in block and f"/{sample}/fold_0/{sample}" in block:
            return block
    raise AssertionError(f"no {script} command for {sample}:\n{out}")


def _bam2bw(out, name):
    """Return the `figwig bam2bw` command that a dry run printed for track `name`."""
    for block in out.split("\n\n"):
        if "figwig bam2bw" in block and f"-n results/default/{name} " in block:
            return block
    raise AssertionError(f"no bam2bw command for {name}:\n{out}")


def test_stranded_run_takes_a_prebuilt_pair_in_order(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {
            "signal": "pos.bw,neg.bw",
            "control": "ctl_pos.bw, ctl_neg.bw",
            "peaks": "peaks.narrowPeak",
        },
    )
    assert code == 0, out
    assert "rule bam2bw" not in out
    fit = _command(out, "fit.py")
    assert "--stranded" in fit
    assert "-sig pos.bw neg.bw " in fit, fit
    assert "-c ctl_pos.bw ctl_neg.bw " in fit, fit


def test_stranded_run_takes_a_prebuilt_pair_without_control(tmp_path):
    code, out = _dry_run(
        tmp_path, {"signal": "pos.bw,neg.bw", "peaks": "peaks.narrowPeak"}
    )
    assert code == 0, out
    fit = _command(out, "fit.py")
    assert "-sig pos.bw neg.bw " in fit, fit
    assert not re.search(r"\s-c\s", fit), fit


@pytest.mark.parametrize(
    "stranded,signal",
    [
        (True, "x.bw"),  # one bigWig cannot be split into strands
        (True, "x.bam,neg.bw"),  # a pair must be two bigWigs
        (False, "pos.bw,neg.bw"),  # an unstranded run takes one track
        (False, "x.bam,y.bw"),  # bam2bw cannot pool a bigWig
    ],
)
def test_rejects_a_signal_the_run_cannot_take(tmp_path, stranded, signal):
    code, out = _dry_run(
        tmp_path, {"signal": signal, "peaks": "peaks.narrowPeak"}, stranded=stranded
    )
    assert code != 0
    assert "cannot take" in out, out


def test_a_cell_of_several_alignment_files_is_pooled(tmp_path):
    # An experiment's libraries stay separate BAMs. bam2bw sums them into one
    # track, and macs3 calls peaks on all of them.
    code, out = _dry_run(
        tmp_path, {"signal": "lib1.bam, lib2.bam", "control": "ctl1.bam,ctl2.bam"}
    )
    assert code == 0, out
    assert re.search(r"lib1\.bam lib2\.bam$", _bam2bw(out, "S/S")), out
    assert re.search(r"ctl1\.bam ctl2\.bam$", _bam2bw(out, "S/S.control")), out
    macs3 = next(block for block in out.split("\n\n") if "macs3 callpeak" in block)
    assert "-c ctl1.bam ctl2.bam " in macs3, macs3
    assert "-f BAM " in macs3, macs3
    assert re.search(r"-t lib1\.bam lib2\.bam$", macs3), macs3


def test_rna5_counts_one_position_per_read_pair(tmp_path):
    # In paired-end PRO-cap only one mate starts at the RNA's 5' end, so a
    # pair gives one count there instead of one per mate.
    code, out = _dry_run(
        tmp_path,
        {
            "sample_id": "A",
            "signal": "a.bam",
            "peaks": "a.bed",
            "overrides": "{preprocess.rna5: read2}",
        },
        {"sample_id": "B", "signal": "b.bam", "peaks": "b.bed"},
    )
    assert code == 0, out
    assert "-mp --rna5 read2 " in _bam2bw(out, "A/A"), out
    assert "-mp" not in _bam2bw(out, "B/B"), out


def test_bigwig_control_needs_peaks(tmp_path):
    # macs3 reads BAM/fragments only, so it cannot use a bigWig control.
    code, out = _dry_run(
        tmp_path, {"signal": "x.bam", "control": "ctl.bw"}, stranded=False
    )
    assert code != 0
    assert "no peaks" in out, out


def test_each_genome_excludes_its_own_blacklist(tmp_path):
    code, out = _dry_run(
        tmp_path,
        *(
            {
                "sample_id": g.upper(),
                "genome": g,
                "signal": f"{g}.bam",
                "peaks": f"{g}.bed",
            }
            for g in ("a", "b", "c")
        ),
        genomes={
            "a": {"blacklist": "a.bl.bed"},
            "b": {"blacklist": "b.bl.bed"},
            "c": {},
        },
    )
    assert code == 0, out
    for script in ("fit.py", "evaluate.py"):
        assert "--exclusion_lists a.bl.bed" in _command(out, script, "A")
        assert "--exclusion_lists b.bl.bed" in _command(out, script, "B")
        assert "--exclusion_lists" not in _command(out, script, "C")


def test_top_level_blacklist_is_rejected(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {"signal": "x.bam", "peaks": "peaks.narrowPeak"},
        extra={"references": {"blacklist": "bl.bed"}},
    )
    assert code != 0
    assert "genomes.<genome>.blacklist" in out, out


def test_sheet_overrides_replace_the_config_per_sample(tmp_path):
    # One sheet may mix fragments that an upstream pipeline already shifted
    # with raw ones, so a row carries its own settings.
    code, out = _dry_run(
        tmp_path,
        {
            "sample_id": "A",
            "signal": "a.bam",
            "control": "a_ctl.bam",
            "peaks": "a.narrowPeak",
            "overrides": "{preprocess.pos_shift: 4, preprocess.neg_shift: -4}",
        },
        {"sample_id": "B", "signal": "b.bam", "peaks": "b.narrowPeak"},
    )
    assert code == 0, out
    for name in ("A/A", "A/A.control"):
        command = _bam2bw(out, name)
        assert "-ps 4 " in command, command
        assert "-ns -4 " in command, command
    command = _bam2bw(out, "B/B")
    assert "-ps 0 " in command, command
    assert "-ns 0 " in command, command


def test_an_override_reaches_every_reader_of_its_key(tmp_path):
    # Evaluate, attribute, marginalize and model_summary inherit fit's window.
    code, out = _dry_run(
        tmp_path,
        {
            "sample_id": "A",
            "signal": "a.bam",
            "peaks": "a.narrowPeak",
            "overrides": "{fit.in_window: 1000}",
        },
        {"sample_id": "B", "signal": "b.bam", "peaks": "b.narrowPeak"},
        outputs=(
            "performance.tsv",
            "summary.txt",
            "attributions.attr.npz",
            "marginalize",
        ),
    )
    assert code == 0, out
    for script in (
        "fit.py",
        "evaluate.py",
        "model_summary.py",
        "attribute.py",
        "marginalize.py",
    ):
        overridden = _command(out, script, "A")
        assert re.search(r"--in_window 1000\b", overridden), overridden
        untouched = _command(out, script, "B")
        assert re.search(r"--in_window 2114\b", untouched), untouched


def test_overrides_keep_their_yaml_types(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {
            "signal": "x.bam",
            "peaks": "peaks.narrowPeak",
            "overrides": "{fit.loss_weights: [1.5, 0.25], fit.early_stopping: 7,"
            " fit.summits: true, fit.compile: false}",
        },
    )
    assert code == 0, out
    fit = _command(out, "fit.py")
    assert "--loss_weights 1.5 0.25 " in fit, fit
    assert "--early_stopping 7 " in fit, fit
    assert "--summits " in fit, fit
    assert "--no_compile " in fit, fit
    evaluate = _command(out, "evaluate.py")
    assert re.search(r"--summits\b", evaluate), evaluate


@pytest.mark.parametrize(
    "cell,reason",
    [
        ("4", "is not a mapping"),
        ("{preprocess.pos_shift", "is not a mapping"),
        ("{fit.n_filter: 64}", "is not a config key"),
        ("{fit: 64}", "is not a config key"),  # a section
        ("{folds: [0, 1]}", "holds for the whole run"),
        ("{qc.n_peaks: false}", "holds for the whole run"),
        ("{preprocess.unstranded: true}", "holds for the whole run"),
        ("{annotate.motifs: other.meme}", "holds for the whole run"),
        ("{fit.summits: 'false'}", "takes a bool"),
        ("{preprocess.pos_shift: four}", "takes a number"),
        ("{fit.n_filters: {a: 1}}", "takes a number"),
    ],
)
def test_rejects_overrides_the_run_cannot_take(tmp_path, cell, reason):
    code, out = _dry_run(
        tmp_path,
        {"signal": "x.bam", "peaks": "peaks.narrowPeak", "overrides": cell},
    )
    assert code != 0
    assert "`overrides`" in out, out
    assert reason in out, out


def _evaluate_on(split):
    """Return `extra` config that evaluates on `split` of each fold."""
    template = yaml.safe_load(
        (ROOT / "config" / "config.chipseq-tf.yaml.template").read_text()
    )
    return {"evaluate": {**template["evaluate"], "split": split}}


def test_evaluate_defaults_to_the_test_chroms(tmp_path):
    code, out = _dry_run(tmp_path, {"signal": "x.bam", "peaks": "p.narrowPeak"})
    assert code == 0, out
    evaluate = _command(out, "evaluate.py")
    assert re.search(r"--chroms chr3\b", evaluate), evaluate


def test_evaluate_split_valid_takes_the_validation_chroms(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {"signal": "x.bam", "peaks": "p.narrowPeak"},
        extra=_evaluate_on("valid"),
    )
    assert code == 0, out
    evaluate = _command(out, "evaluate.py")
    assert re.search(r"--chroms chr2\b", evaluate), evaluate
    assert "chr3" not in evaluate, evaluate


def test_evaluate_split_rejects_other_values(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {"signal": "x.bam", "peaks": "p.narrowPeak"},
        extra=_evaluate_on("train"),
    )
    assert code != 0
    assert "evaluate.split" in out, out


def test_evaluate_split_holds_for_the_whole_run(tmp_path):
    code, out = _dry_run(
        tmp_path,
        {
            "signal": "x.bam",
            "peaks": "p.narrowPeak",
            "overrides": "{evaluate.split: valid}",
        },
    )
    assert code != 0
    assert "holds for the whole run" in out, out
