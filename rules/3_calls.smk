import os
import re

C = config["calls"]
OUT = "calls"
REP = "reports/calls"
LABEL = "pon" if config["calls"]["pon"] else "no_pon"   # same as 2a_mutect2.smk
REF_FASTA = config["reference"]["fasta"]
TARGETS_BED = config["calls"]["targets_bed"]

RAW_VCF = {
    "mutect2": f"mutect2/calls/{LABEL}/{{sample}}/{{sample}}.{LABEL}.filtered.vcf.gz",
    "vardict": "vardict/calls/{sample}/{sample}.vcf.gz",
}
CALLERS = C["callers"]
_bad = set(CALLERS) - set(RAW_VCF)
if _bad:
    raise ValueError(f"calls.callers: unknown {sorted(_bad)}; choose from {list(RAW_VCF)}")
SV_TSV = f"{OUT}/vardict/sv_calls.tsv" if "vardict" in CALLERS else None

os.makedirs(f"{OUT}/logs", exist_ok=True)


def _load_sample_tsv(path):
    samples = {}
    if not os.path.exists(path):
        return samples
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                samples[parts[0].strip()] = parts[1].strip()
    return samples


SAMPLES = _load_sample_tsv(config["calls"]["cases_tsv"])
if not SAMPLES:
    raise ValueError(f"No samples found in {config['calls']['cases_tsv']}")

NORM = f"{OUT}/norm/{{caller}}/{{sample}}.norm.vcf.gz"

wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES),
    caller="|".join(re.escape(c) for c in CALLERS),

localrules: calls_all, merge_report, sequence_report


rule calls_all:
    input:
        f"{OUT}/merged.csv",
        [SV_TSV] if SV_TSV else [],


rule normalize:
    input:
        vcf=lambda w: RAW_VCF[w.caller].format(sample=w.sample)
    output:
        vcf=NORM,
        csi=NORM + ".csi"
    log:
        f"{OUT}/logs/{{caller}}.{{sample}}.normalize.log"
    shell:
        r"""
        exec > {log} 2>&1
        bcftools view -e 'ALT~"<"' {input.vcf} \
            | bcftools +fill-tags -- -t 'FORMAT/VAF,FORMAT/TOTAL_AD:1=int(smpl_sum(FORMAT/AD))' \
            | bcftools norm -m -any -f {REF_FASTA} \
            | bcftools annotate --set-id '%CHROM\_%POS\_%REF\_%ALT' -Oz -o {output.vcf}
        bcftools index -f {output.vcf}
        """


if SV_TSV:
    rule collect_sv_calls:
        input:
            expand(RAW_VCF["vardict"], sample=SAMPLES)
        output:
            SV_TSV
        log:
            f"{OUT}/logs/collect_sv_calls.log"
        shell:
            r"""
            exec 2> {log}
            {{
              echo -e "sample\tchrom\tpos\tend\talt\taf\tvd\tdp"
              for f in {input}; do
                s=$(basename "$f" .vcf.gz)
                bcftools query -i 'ALT~"<"' \
                  -f "$s\t%CHROM\t%POS\t%INFO/END\t%ALT\t%INFO/AF\t%INFO/VD\t%INFO/DP\n" "$f"
              done
            }} > {output}
            """


rule calls:
    input:
        vcfs=lambda w: expand(NORM, caller=w.caller, sample=SAMPLES),
        script="scripts/3_vcf_calls.py",
        parser="scripts/4_vep_vcf_parser.py"   # imported by 3_vcf_calls.py
    output:
        f"{OUT}/{{caller}}/calls.csv"
    params:
        ids=" ".join(SAMPLES)  # same order as the expand() above
    log:
        f"{OUT}/logs/{{caller}}.calls.log"
    shell:
        r"""
        (source $(conda info --base)/etc/profile.d/conda.sh
        conda activate vep_parser
        python {input.script} -o {output} --ids {params.ids} --vcfs {input.vcfs}) > {log} 2>&1
        """


rule sequence:
    input:
        csv=f"{OUT}/{{caller}}/calls.csv",
        script="scripts/3a_sequence.py",
    output:
        csv=f"{OUT}/{{caller}}/sequence.csv",
        removed=f"{OUT}/{{caller}}/sequence_removed.csv",
        stats=f"{REP}/sequence_stats.{{caller}}.tsv",
    log:
        f"{OUT}/logs/{{caller}}.sequence.log",
    shell:
        r"""
        python {input.script} -i {input.csv} -o {output.csv} --removed {output.removed} --stats {output.stats} \
            --targets-bed "{TARGETS_BED}" --min-dp {C[min_dp]} --max-len {C[max_len]} \
            --min-ad-snv {C[min_ad_snv]} --min-ad-indel {C[min_ad_indel]} --strand-min {C[strand_min]} > {log} 2>&1
        """


rule merge:
    input:
        csv=expand(f"{OUT}/{{caller}}/sequence.csv", caller=CALLERS),
        script="scripts/3b_merge.py",
    output:
        csv=f"{OUT}/merged.csv",
        removed=f"{OUT}/merged_removed.csv",
        stats=f"{REP}/merged_stats.tsv",
    log:
        f"{OUT}/logs/merge.log",
    params:
        callers=" ".join(f"--{c} {OUT}/{c}/sequence.csv" for c in CALLERS),
        ignore=",".join(C["mutect2_ignore_tags"]),
        both="--both" if C.get("both_callers") else "",
    resources:
        mem_mb=64000   # holds every call from both callers, ~2 KB each
    shell:
        r"""
        python {input.script} {params.callers} --mutect2-ignore "{params.ignore}" {params.both} \
            -o {output.csv} --removed {output.removed} --stats {output.stats} > {log} 2>&1
        """


rule sequence_report:
    input:
        csv=expand(f"{OUT}/{{caller}}/sequence.csv", caller=CALLERS),
        removed=expand(f"{OUT}/{{caller}}/sequence_removed.csv", caller=CALLERS),
        rmd="scripts/3a_sequence_report.Rmd",
    output:
        html=f"{REP}/sequence_report.html",
    log:
        f"{OUT}/logs/sequence_report.log",
    params:
        callers=",".join(CALLERS),
    shell:
        r"""
        Rscript -e 'rmarkdown::render("{input.rmd}", output_file = "'$PWD'/{output.html}",
            intermediates_dir = "'$PWD'/{REP}", knit_root_dir = "'$PWD'",
            params = list(dir = "'$PWD'/{OUT}", callers = "{params.callers}", min_ad_snv = {C[min_ad_snv]},
                          min_ad_indel = {C[min_ad_indel]}, strand_min = {C[strand_min]}))' > {log} 2>&1
        """


rule merge_report:
    input:
        merged=rules.merge.output.csv,
        removed=rules.merge.output.removed,
        rmd="scripts/3b_merge_report.Rmd",
    output:
        html=f"{REP}/merge_report.html",
        m2=f"{OUT}/merged_mutect2_only.csv",
        vd=f"{OUT}/merged_vardict_only.csv",
    log:
        f"{OUT}/logs/merge_report.log",
    shell:
        r"""
        Rscript -e 'rmarkdown::render("{input.rmd}", output_file = "'$PWD'/{output.html}",
            intermediates_dir = "'$PWD'/{REP}", knit_root_dir = "'$PWD'",
            params = list(merged = "'$PWD'/{input.merged}", removed = "'$PWD'/{input.removed}",
                          out_dir = "'$PWD'/{OUT}"))' > {log} 2>&1
        """
