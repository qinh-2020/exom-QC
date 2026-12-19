from pathlib import Path

BASE = Path(config["BASE"]).resolve()

RUNS = sorted([
    p.name
    for p in BASE.iterdir()
    if p.is_dir() and (p / "blood-samples").exists()
])

rule all:
    input:
        expand(
            str(BASE / "{run}" / "blood-samples" / "{run}_qc_summary.tsv"),
            run=RUNS
        )

rule collect_qc:
    output:
        str(BASE / "{run}" / "blood-samples" / "{run}_qc_summary.tsv")
    params:
        workdir=lambda wc: BASE / wc.run / "blood-samples",
        script="/resources/scripts/drift_QC/collect_dragen_exom_qc_v0.2.py"
    shell:
        r"""
        cd {params.workdir}

        python {params.script}

        mv -f qc_summary.tsv {wildcards.run}_qc_summary.tsv
        """
