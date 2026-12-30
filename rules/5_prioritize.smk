"""
5. Prioritize the annotated sites (flags only, after eligibility), then join to the merged calls.

    snakemake -s rules/5_prioritize.smk --configfile config/config.yaml -j 1
"""

import glob

P = config["prioritize"]
OUT = "prioritize"
REP = "reports/prioritize"
ANN = "annotate"
SITES_CSV = f"{ANN}/sites.vep.oncokb.csv" if config.get("oncokb") else f"{ANN}/sites.vep.csv"
MERGED = "calls/merged.csv"

localrules: prioritize_all, functional, whitelist, join


rule prioritize_all:
    input:
        f"{OUT}/calls.annotated.csv",


rule functional:
    input:
        csv=SITES_CSV,
        genes=P["genes"],
        script="scripts/5a_functional.py",
    output:
        csv=f"{OUT}/sites.functional.csv",
        removed=f"{OUT}/sites_removed.csv",
        stats=f"{REP}/functional_stats.tsv",
    log:
        f"{OUT}/logs/functional.log",
    shell:
        r"""
        python {input.script} -i {input.csv} -g {input.genes} -o {output.csv} \
            --removed {output.removed} --stats {output.stats} > {log} 2>&1
        """


rule whitelist:
    input:
        csv=rules.functional.output.csv,
        hotspots=P["hotspots"],
        lists=sorted(glob.glob(f"{P['whitelist_dir']}/*_chip_*")),
        script="scripts/5b_whitelist.py",
    output:
        csv=f"{OUT}/sites.whitelist.csv",
        protected=f"{OUT}/sites_protected.csv",
        stats=f"{REP}/whitelist_stats.tsv",
    log:
        f"{OUT}/logs/whitelist.log",
    shell:
        r"""
        python {input.script} -i {input.csv} -o {output.csv} --protected {output.protected} \
            --stats {output.stats} --whitelist-dir {P[whitelist_dir]} --hotspots {input.hotspots} > {log} 2>&1
        """


rule join:
    input:
        calls=MERGED,
        sites=rules.whitelist.output.csv,
        removed_sites=rules.functional.output.removed,
        script="scripts/5_join.py",
    output:
        csv=f"{OUT}/calls.annotated.csv",
        removed=f"{OUT}/calls_removed.csv",
    log:
        f"{OUT}/logs/join.log",
    shell:
        r"""
        python {input.script} -c {input.calls} -s {input.sites} -r {input.removed_sites} \
            -o {output.csv} --removed {output.removed} > {log} 2>&1
        """
