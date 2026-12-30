"""
4. Annotate the unique sites of the merged calls: VEP -> parser -> OncoKB.

    snakemake -s rules/4_annotate.smk --configfile config/config.yaml --profile profiles/lsf
"""

import os

OUT = "annotate"
MERGED = "calls/merged.csv"
REF_FASTA = config["reference"]["fasta"]

VEP = config["vep"]
if not REF_FASTA.startswith(VEP["resources_dir"].rstrip("/") + "/"):
    raise ValueError("reference.fasta must be under vep.resources_dir (the folder bound into the VEP container)")
VEP_PLUGINS = " ".join(f"--plugin {k},{v}" if v else f"--plugin {k}" for k, v in VEP.get("plugins", {}).items())
VEP_CUSTOM = " ".join(f"--custom {v}" for v in VEP.get("custom", {}).values())

ONCOKB = config.get("oncokb") or {}
ONCOKB_CACHE = ONCOKB.get("cache", "oncokb/cache.GRCh38.tsv")
ONCOKB_TUMOR_TYPE_ARG = f"--tumor-type {ONCOKB['tumor_type']}" if ONCOKB.get("tumor_type") else ""
SITES_CSV = f"{OUT}/sites.vep.oncokb.csv" if ONCOKB else f"{OUT}/sites.vep.csv"

PWD_PREFIX = "" if os.path.isabs(OUT) else "$PWD/"
OUTDIR_BIND = f"--bind {OUT}:{OUT} \\\n            " if os.path.isabs(OUT) else ""

os.makedirs(f"{OUT}/logs", exist_ok=True)

localrules: annotate_all, sites, oncokb


rule annotate_all:
    input:
        SITES_CSV


rule sites:
    input:
        csv=MERGED,
        fai=REF_FASTA + ".fai"
    output:
        vcf=f"{OUT}/sites/sites.vcf.gz",
        csi=f"{OUT}/sites/sites.vcf.gz.csi"
    log:
        f"{OUT}/logs/sites.log"
    shell:
        r"""
        exec > {log} 2>&1
        SORT_TMP="$(dirname {output.vcf})/sort_tmp"
        mkdir -p "$SORT_TMP"
        {{
            printf '##fileformat=VCFv4.2\n'
            awk -F '\t' '{{printf "##contig=<ID=%s,length=%s>\n", $1, $2}}' {input.fai}
            printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
            python3 -c 'import csv,sys
for r in csv.DictReader(open(sys.argv[1])): print(r["Chr"], r["Start"], r["REF"], r["ALT"], sep="\t")' {input.csv} \
                | LC_ALL=C sort -u \
                | awk -F '\t' -v OFS='\t' '{{print $1, $2, $1"_"$2"_"$3"_"$4, $3, $4, ".", "PASS", "."}}'
        }} | bcftools sort -T "$SORT_TMP" -Oz -o {output.vcf}
        rm -rf "$SORT_TMP"
        bcftools index -f {output.vcf}
        echo "$(bcftools view -H {output.vcf} | wc -l) unique sites"
        """


rule vep_annotate:
    input:
        f"{OUT}/sites/sites.vcf.gz"
    output:
        f"{OUT}/vep/sites.vep.vcf"
    threads: 8
    resources:
        mem_mb=24000
    log:
        f"{OUT}/logs/vep.log"
    params:
        container=VEP["container"],
        vep_dir=VEP["vep_dir"],
        resources_dir=VEP["resources_dir"],
        fasta=REF_FASTA.replace(VEP["resources_dir"].rstrip("/"), "/opt/vep/resources", 1),
        cache_version=VEP["cache_version"],
        plugins_str=VEP_PLUGINS,
        custom_str=VEP_CUSTOM,
    shell:
        r"""
        exec > {log} 2>&1
        if [ -w /scratch ]; then SCR=/scratch/$(id -un); else SCR=${{TMPDIR:-/tmp}}/$(id -un); fi
        export SINGULARITY_TMPDIR=$SCR/sing_tmp SINGULARITY_CACHEDIR=$SCR/sing_cache
        export SINGULARITYENV_PERL5LIB=/opt/vep/.vep/Plugins APPTAINERENV_PERL5LIB=/opt/vep/.vep/Plugins
        mkdir -p $SINGULARITY_TMPDIR $SINGULARITY_CACHEDIR

        singularity run --pwd "$PWD" -B "$PWD":"$PWD" -H "$PWD":"$PWD" \
            {OUTDIR_BIND}--bind {params.resources_dir}:/opt/vep/resources \
            --bind {params.vep_dir}:/opt/vep/.vep \
            -e \
            {params.container} vep \
            --dir /opt/vep/.vep \
            -i {PWD_PREFIX}{input} \
            -o {PWD_PREFIX}{output} \
            --fork {threads} \
            --force_overwrite --offline --cache --cache_version {params.cache_version} \
            --format vcf --vcf --everything --canonical --mane --pick \
            --assembly GRCh38 --species homo_sapiens \
            --fasta {params.fasta} \
            --vcf_info_field ANN \
            {params.plugins_str} \
            {params.custom_str}
        """


rule parse_sites:
    input:
        vcf=f"{OUT}/vep/sites.vep.vcf",
        script="scripts/4_vep_vcf_parser.py"
    output:
        f"{OUT}/sites.vep.csv"
    log:
        f"{OUT}/logs/parse_sites.log"
    shell:
        r"""
        (source $(conda info --base)/etc/profile.d/conda.sh
        conda activate vep_parser
        python {input.script} -i {input.vcf} -o {output} -m no_sample) > {log} 2>&1
        """


rule oncokb:
    input:
        csv=f"{OUT}/sites.vep.csv",
        script="scripts/4_oncokb_annotate.py"
    output:
        f"{OUT}/sites.vep.oncokb.csv"
    log:
        f"{OUT}/logs/oncokb.log"
    shell:
        r"""
        (source $(conda info --base)/etc/profile.d/conda.sh
        conda activate vep_parser
        python {input.script} -i {input.csv} -o {output} --cache {ONCOKB_CACHE} {ONCOKB_TUMOR_TYPE_ARG}) > {log} 2>&1
        """
