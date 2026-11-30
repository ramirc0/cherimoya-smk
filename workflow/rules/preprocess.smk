# chrom.sizes are pre-generated per genome (config genomes.<g>.chrom_sizes,
# selected per sample by chrom_sizes_of); no chrom_sizes rule is needed.


# Decompress/copy a provided peak file to the canonical path.
rule prep_peaks:
    input:
        peaks=lambda wc: PEAKS_OF[wc.sample],
    output:
        peaks=f"{OUTDIR}/{{sample}}/{{sample}}.peaks.narrowPeak",
    log:
        f"{LOGDIR}/prep_peaks/{{sample}}.log",
    benchmark:
        f"{BENCHDIR}/prep_peaks/{{sample}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        if printf '%s' {input.peaks:q} | grep -q '\.gz$'; then
            gunzip -c {input.peaks:q} > {output.peaks:q}
        else
            cp {input.peaks:q} {output.peaks:q}
        fi

        sync {output:q}
        """


# Call peaks with macs3 when a sample provides no peak file.
rule macs3:
    input:
        signal=lambda wc: _paths(SIGNAL_OF[wc.sample]),
        control=macs3_control_input,
    output:
        peaks=f"{OUTDIR}/{{sample}}/{{sample}}_peaks.narrowPeak",
    params:
        fmt=macs3_format,
        gsize=lambda wc: gsize_of(wc.sample),
        q=lambda wc: config_of(wc.sample)["preprocess"]["callpeaks_q"],
        name=lambda wc: prefix(wc.sample),
        control=lambda wc, input: ["-c", *input.control] if input.control else [],
        max_count=lambda wc: (
            ["--max-count", "1"] if config_of(wc.sample)["preprocess"]["fragments"] else []
        ),
        extra=lambda wc: [str(a) for a in config_of(wc.sample)["preprocess"]["macs3_extra"]],
    log:
        f"{LOGDIR}/macs3/{{sample}}.log",
    benchmark:
        f"{BENCHDIR}/macs3/{{sample}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        macs3 callpeak \
            {params.control:q} \
            {params.max_count:q} \
            {params.extra:q} \
            -f {params.fmt:q} \
            -g {params.gsize:q} \
            -n {params.name:q} \
            -q {params.q:q} \
            --threads {threads} \
            -t {input.signal:q}

        sync {output:q}
        """


def _bam2bw_extra(sample):
    """Return the figwig bam2bw flags shared by the signal and control conversions.

    bam2bw emits `<name>.bw` with `-u`, else the `<name>.+.bw` and
    `<name>.-.bw` pair. So the same flags drive both the declared outputs and
    the tool.

    Parameters
    ----------
    sample : str
        Sample ID from the sheet.

    Returns
    -------
    list of str
        Flags `-u`, `-f` and `-r`, each when `preprocess.unstranded`,
        `preprocess.fragments` or `preprocess.read_depth` is set. Then
        `-mp --rna5 <mate>` when `preprocess.rna5` names a mate.
    """
    pp = config_of(sample)["preprocess"]
    flags = [
        flag
        for flag, on in [
            ("-u", pp["unstranded"]),
            ("-f", pp["fragments"]),
            ("-r", pp["read_depth"]),
        ]
        if on
    ]
    if pp["rna5"]:
        flags += ["-mp", "--rna5", pp["rna5"]]
    return flags


# Convert the signal BAM/fragments to a bigWig (stranded -> (+, -) pair).
rule bam2bw:
    input:
        signal=lambda wc: _paths(SIGNAL_OF[wc.sample]),
        sizes=lambda wc: chrom_sizes_of(wc.sample),
    output:
        bw=(
            [f"{OUTDIR}/{{sample}}/{{sample}}.+.bw",
             f"{OUTDIR}/{{sample}}/{{sample}}.-.bw"]
            if STRANDED else f"{OUTDIR}/{{sample}}/{{sample}}.bw"
        ),
    params:
        name=lambda wc: prefix(wc.sample),
        pos_shift=lambda wc: config_of(wc.sample)["preprocess"]["pos_shift"],
        neg_shift=lambda wc: config_of(wc.sample)["preprocess"]["neg_shift"],
        scale_factor=lambda wc: config_of(wc.sample)["preprocess"]["scale_factor"],
        extra=lambda wc: _bam2bw_extra(wc.sample),
    log:
        f"{LOGDIR}/bam2bw/{{sample}}.log",
    benchmark:
        f"{BENCHDIR}/bam2bw/{{sample}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        figwig bam2bw \
            -s {input.sizes:q} \
            -n {params.name:q} \
            -ps {params.pos_shift:q} \
            -ns {params.neg_shift:q} \
            -sf {params.scale_factor:q} \
            -p {threads} \
            {params.extra:q} \
            {input.signal:q}

        sync {output:q}
        """


# Convert the control BAM/fragments to a bigWig model track (stranded -> pair).
# Only built for samples with a control; no scale factor, matching cherimoya.
rule bam2bw_control:
    input:
        control=lambda wc: _paths(CONTROL_OF[wc.sample]),
        sizes=lambda wc: chrom_sizes_of(wc.sample),
    output:
        bw=(
            [f"{OUTDIR}/{{sample}}/{{sample}}.control.+.bw",
             f"{OUTDIR}/{{sample}}/{{sample}}.control.-.bw"]
            if STRANDED else f"{OUTDIR}/{{sample}}/{{sample}}.control.bw"
        ),
    params:
        name=lambda wc: f"{prefix(wc.sample)}.control",
        pos_shift=lambda wc: config_of(wc.sample)["preprocess"]["pos_shift"],
        neg_shift=lambda wc: config_of(wc.sample)["preprocess"]["neg_shift"],
        extra=lambda wc: _bam2bw_extra(wc.sample),
    log:
        f"{LOGDIR}/bam2bw_control/{{sample}}.log",
    benchmark:
        f"{BENCHDIR}/bam2bw_control/{{sample}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        figwig bam2bw \
            -s {input.sizes:q} \
            -n {params.name:q} \
            -ps {params.pos_shift:q} \
            -ns {params.neg_shift:q} \
            -p {threads} \
            {params.extra:q} \
            {input.control:q}

        sync {output:q}
        """


# Fragment count of the signal, the depth QC covariate (full scan).
rule count_fragments:
    input:
        signal=lambda wc: _paths(SIGNAL_OF[wc.sample]),
    output:
        n_fragments=f"{OUTDIR}/{{sample}}/{{sample}}.n_fragments.txt",
    params:
        fragments=lambda wc: (
            ["--fragments"] if config_of(wc.sample)["preprocess"]["fragments"] else []
        ),
        paired_end=lambda wc: (
            ["--paired_end"] if config_of(wc.sample)["preprocess"]["paired_end"] else []
        ),
    log:
        f"{LOGDIR}/count_fragments/{{sample}}.log",
    benchmark:
        f"{BENCHDIR}/count_fragments/{{sample}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/count_fragments.py \
            {params.fragments:q} \
            {params.paired_end:q} \
            -i {input.signal:q} \
            -o {output.n_fragments:q}

        sync {output:q}
        """
