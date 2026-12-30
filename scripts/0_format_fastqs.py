
import yaml
import glob
import re
import os
import argparse
import csv
import sys
from collections import defaultdict
from yaml.representer import Representer
yaml.add_representer(defaultdict, Representer.represent_dict)

def subset_R2_fastqs(FASTQS):
    r2=[]
    for file in FASTQS:
        if re.search(r'.*_R2\.fastq\.gz',os.path.basename(file)):
            r2.append(file)
    return r2

def make_info(r2):
    sample_data=defaultdict(dict)
    for fq2 in r2:
        basename=os.path.basename(fq2).removesuffix('_R2.fastq.gz')
        parts=basename.split('_')
        sample_name=parts[0]
        LB=parts[1]
        run,lane,index=parts[-3],parts[-2],parts[-1]
        fq1=fq2.replace('_R2.fastq.gz','_R1.fastq.gz')
        files=[fq1,fq2]
        sample_data[sample_name][basename]={'LB':LB,'run':run,'lane':lane,'index':index,'files':files}
    return sample_data

def flat_fastq_config(sample_data):
    """Collapse nested run entries to sample -> files (1_alignment.smk / project-utils shape)."""
    flat={}
    for sample,runs in sample_data.items():
        files=[]
        for entry in runs.values():
            files.extend(entry['files'])
        flat[sample]={'files':sorted(files)}
    return flat

def rename_samples(flat,key,col_from,col_to,batch=None):
    """Keep only samples in the key, renamed col_from -> col_to (blank/NA col_to = skipped)."""
    with open(key) as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    if batch:
        rows=[r for r in rows if r['batch']==batch]
    mapping={r[col_from]:r[col_to] for r in rows if r[col_to] not in ('','NA')}
    skipped=sorted(r[col_from] for r in rows if r[col_to] in ('','NA'))
    missing=sorted(set(mapping)-set(flat))
    if missing:
        sys.exit(f'ERROR: in key but no FASTQs: {",".join(missing)}')
    if len(set(mapping.values()))!=len(mapping):
        sys.exit('ERROR: duplicate new names in key')
    print(f'Key: {len(mapping)} renamed, {len(flat)-len(mapping)} FASTQ samples not in key dropped, '
          f'skipped (no new name): {",".join(skipped) or "none"}')
    return {mapping[s]:v for s,v in flat.items() if s in mapping}

def write_output(flat_config,yml,sample_list):
    for f in (yml,sample_list):
        os.makedirs(os.path.dirname(f) or '.',exist_ok=True)
    with open(yml,'w') as outfile:
        yaml.dump(flat_config,outfile,default_flow_style=False)
    with open(sample_list,'w') as file:
        for i in sorted(flat_config.keys()):
            file.write(f'{i}\n')
    print(f'Created: {yml}, {sample_list}')

def main(argv=None):
    p=argparse.ArgumentParser()
    p.add_argument('--dir',nargs='+',default=['FASTQ'],help='FASTQ dir(s); pass every batch dir to build one combined config')
    p.add_argument('--key',help='TSV w/ header mapping FASTQ sample name -> new name; keeps only key samples')
    p.add_argument('--key-from',default='raw_id')
    p.add_argument('--key-to',default='sample_id')
    p.add_argument('--key-batch',help="Only key rows with this 'batch' value")
    p.add_argument('--yml',default='config/1_fastq.yml')
    p.add_argument('--sample-list',default='input/sample.list')
    args=p.parse_args()

    all_fastqs=[]
    for d in args.dir:
        found=glob.glob(f'{d}/*.fastq.gz')
        print(f"{len(found)} found in {d}.")
        all_fastqs.extend(found)
    r2=subset_R2_fastqs(all_fastqs)
    sample_data=make_info(r2)

    validate=defaultdict(set)
    for sample_key,sample_vals in sample_data.items():
        for runid_key,runid_vals in sample_vals.items():
            validate[sample_key].add(runid_vals['LB'])

    for sample_key,LB in validate.items():
        if len(LB)!=1:
            print(f'WARNING! Multiple LB values for {sample_key}: {",".join(LB)}')

    flat=flat_fastq_config(sample_data)
    if args.key:
        flat=rename_samples(flat,args.key,args.key_from,args.key_to,args.key_batch)
    write_output(flat,args.yml,args.sample_list)

if __name__=='__main__':
    main()
