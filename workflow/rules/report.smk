# Run-level QC plots. All read one tidy metrics table (gather_metrics) that joins
# every model's performance with its genome, depth, and peak count.

_ALL_PERFORMANCE = [f"{OUTDIR}/{s}/fold_{fold}/{s}.performance.tsv"
                    for s in SAMPLES for fold in FOLDS]


# Provenance: serialize the fully-resolved config (config.yaml + any --config
# overrides) so every run records exactly what it was run with.
rule config_snapshot:
    output:
        snapshot=f"{OUTDIR}/config.snapshot.json",
    params:
        config_json=lambda _: json.dumps(config, indent=2, default=str),
    log:
        f"{LOGDIR}/config_snapshot/all.log",
    benchmark:
        f"{BENCHDIR}/config_snapshot/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        printf '%s\n' {params.config_json:q} > {output.snapshot:q}

        sync {output:q}
        """


rule gather_metrics:
    input:
        performance=_ALL_PERFORMANCE,
        samples=config["samples"],
        n_fragments=[f for s in SAMPLES for f in n_fragments_file(s)],
    output:
        metrics=f"{OUTDIR}/report/metrics.tsv",
    params:
        results_dir=OUTDIR,
        covariates=COVARIATES,
    log:
        f"{LOGDIR}/gather_metrics/all.log",
    benchmark:
        f"{BENCHDIR}/gather_metrics/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/gather_metrics.py \
            -i {input.performance:q} \
            -s {input.samples:q} \
            -r {params.results_dir:q} \
            --covariates {params.covariates:q} \
            -o {output.metrics:q}

        sync {output:q}
        """


# count_pearson vs a per-model covariate (n_peaks | n_fragments).
rule perf_vs_covariate:
    input:
        metrics=f"{OUTDIR}/report/metrics.tsv",
    output:
        plot=f"{OUTDIR}/report/count_pearson_vs_{{covariate}}.svg",
        plot_png=f"{OUTDIR}/report/count_pearson_vs_{{covariate}}.png",
    wildcard_constraints:
        covariate="|".join(COVARIATES),
    log:
        f"{LOGDIR}/perf_vs_covariate/{{covariate}}.log",
    benchmark:
        f"{BENCHDIR}/perf_vs_covariate/{{covariate}}.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/plot_perf_vs_covariate.py \
            -i {input.metrics:q} \
            -o {output.plot:q} \
            -x {wildcards.covariate:q} \
            -y count_pearson

        sync {output:q}
        """


# Rank plot of models by count_pearson, highlighting the flagged outliers.
# The outlier flag itself is the `outlier` column of metrics.tsv (gather_metrics).
rule outliers:
    input:
        metrics=f"{OUTDIR}/report/metrics.tsv",
    output:
        plot=f"{OUTDIR}/report/outliers.svg",
        plot_png=f"{OUTDIR}/report/outliers.png",
    log:
        f"{LOGDIR}/outliers/all.log",
    benchmark:
        f"{BENCHDIR}/outliers/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/plot_outliers.py \
            -i {input.metrics:q} \
            -o {output.plot:q}

        sync {output:q}
        """


# Run-level plot: distribution of model performance, one PDF page per metric
# family. The page names match PAGES in plot_performance_dist.py.
rule performance_distribution:
    input:
        performance=_ALL_PERFORMANCE,
    output:
        plot=f"{OUTDIR}/report/performance_distribution.pdf",
        pages=[f"{OUTDIR}/report/performance_distribution.{page}.{ext}"
               for page in ("counts", "profile", "peak_vs_negative")
               for ext in ("svg", "png")],
    log:
        f"{LOGDIR}/performance_distribution/all.log",
    benchmark:
        f"{BENCHDIR}/performance_distribution/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/plot_performance_dist.py \
            -i {input.performance:q} \
            -o {output.plot:q}

        sync {output:q}
        """


# Run-level table: each metric's spread across models.
rule performance_table:
    input:
        performance=_ALL_PERFORMANCE,
    output:
        table=f"{OUTDIR}/report/performance_summary.html",
        table_png=f"{OUTDIR}/report/performance_summary.png",
    params:
        split=lambda wildcards: config["evaluate"]["split"],
    log:
        f"{LOGDIR}/performance_table/all.log",
    benchmark:
        f"{BENCHDIR}/performance_table/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/performance_table.py \
            -i {input.performance:q} \
            -o {output.table:q} \
            --split {params.split:q} \
            --png {output.table_png:q}

        sync {output:q}
        """


# Run-level heatmap of the top motifs across every model.
rule motif_heatmap:
    input:
        counts=[f"{OUTDIR}/{s}/fold_{fold}/{s}.motif_seqlet_count.tsv"
                for s in SAMPLES for fold in FOLDS],
    output:
        plot=f"{OUTDIR}/report/motif_heatmap.svg",
        plot_png=f"{OUTDIR}/report/motif_heatmap.png",
    log:
        f"{LOGDIR}/motif_heatmap/all.log",
    benchmark:
        f"{BENCHDIR}/motif_heatmap/all.tsv"
    software:
        SOFTWARE_ENV
    shell:
        r"""
        exec &> >(tee {log:q})

        python {workflow.basedir:q}/scripts/plot_motif_heatmap.py \
            -i {input.counts:q} \
            -o {output.plot:q}

        sync {output:q}
        """
