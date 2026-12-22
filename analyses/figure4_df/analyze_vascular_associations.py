#!/usr/bin/env python3
# Copyright (c) 2026 The Dura Matters authors
# SPDX-License-Identifier: CC-BY-4.0
#
# This file is part of the Dura Matters reproducibility package.
# If you reuse or adapt it, cite the associated Dura Matters manuscript,
# identify the reused material, and indicate whether changes were made.
#
# This software is provided "as is", without warranties or conditions of any
# kind. It is intended for research and reproducibility, not clinical or
# diagnostic use. Users are responsible for validating the code for their
# intended application.
# See the package-level LICENSE and README.md for full licensing and
# attribution information.

"""Calculate Figure 4d/f statistics and Supplementary Figure S6 summaries from donor inputs.

Run: python analyze_vascular_associations.py --output reproduced
Preserves the saved methods, tested families, missingness and deterministic CI seeds.
The input donor tables are the starting boundary; segmentation is not rerun here.
"""
from pathlib import Path
import argparse, csv, hashlib, itertools, json, math, re
from collections import defaultdict
import numpy as np
from scipy.stats import bootstrap, mannwhitneyu, rankdata

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--output', type=Path, required=True)
parser.add_argument('--inputs', type=Path, default=ROOT / 'inputs')
args = parser.parse_args()
if args.output.exists():
    raise SystemExit('Use a fresh output directory; existing results are preserved.')
args.output.mkdir(parents=True)
checks = []
def check(ok, message):
    checks.append({'check': message, 'pass': bool(ok)})
    if not ok:
        (args.output/'FAILED.json').write_text(json.dumps(checks, indent=2))
        raise AssertionError(message)
def read_csv(name):
    with (args.inputs/name).open(newline='') as f:
        return list(csv.DictReader(f))
def write_csv(name, rows):
    with (args.output/name).open('x', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def holm(rows, pkey, outkey):
    running = 0.0
    for i, r in enumerate(sorted(rows, key=lambda x:x[pkey])):
        running=max(running,min(1.0,(len(rows)-i)*r[pkey]));r[outkey]=running

donors=read_csv('Stricter_donor_values.csv')
saved_d=read_csv('Vascular_comparisons.csv')
matched=json.loads((args.inputs/'Matched_same_batch_inputs.json').read_text())
saved_f=read_csv('Correlation_comparisons.csv')
summary_settings=json.loads((args.inputs/'Median_summary_settings.json').read_text())
check(len({(r['marker'],r['region'],r['donor']) for r in donors})==len(donors), 'unique vascular donor keys')
check(len({r['donor'] for r in matched})==len(matched), 'unique matched donor keys')

# Complete vascular group-test table, including every original endpoint and region.
d_results=[];families=defaultdict(list)
for q in saved_d:
    key=(q['marker'],q['region'],q['endpoint'])
    rr=[r for r in donors if (r['marker'],r['region'])==key[:2]]
    vals={g:np.array([float(r[key[2]]) for r in rr if r['group']==g and r[key[2]] not in ('','nan')]) for g in ('MS','non-MS')}
    st=mannwhitneyu(vals['MS'],vals['non-MS'],alternative='two-sided',method=q['test_method'],use_continuity=True)
    r=dict(marker=key[0],region=key[1],endpoint=key[2],n_MS=len(vals['MS']),n_nonMS=len(vals['non-MS']),U_MS=float(st.statistic),P_raw=float(st.pvalue),method=q['test_method'])
    d_results.append(r);families[(key[0],key[2])].append(r)
for rows in families.values():holm(rows,'P_raw','P_regional_Holm')

# Eight displayed d bar summaries: same sorted donors, SHA seed and percentile CI.
summaries=[]
for q in summary_settings:
    marker,ep,g=q['marker'],q['endpoint'],q['group']
    rr=sorted([r for r in donors if r['marker']==marker and r['region']=='Midline' and r['group']==g],key=lambda r:r['donor'])
    v=np.array([float(r[ep]) for r in rr]);key=f'{marker}{ep}Midline{g}'
    seed=int(hashlib.sha256(key.encode()).hexdigest()[:8],16)
    boot=np.median(v[np.random.default_rng(seed).integers(0,len(v),(10000,len(v)))],axis=1)
    med=float(np.median(v));lo,hi=map(float,np.quantile(boot,[.025,.975]))
    summaries.append(dict(marker=marker,endpoint=ep,group=g,n=len(v),median=med,ci_low=lo,ci_high=hi,seed=seed,resamples=10000,donors=';'.join(r['donor'] for r in rr)))

# Supplementary Fig. S6 uses arithmetic means and BCa donor intervals.
mean_summaries = []
panel_ids = {
    ('CD31', 'Profile density'): 0,
    ('CD31', 'Positive tissue area'): 1,
    ('PDPN', 'Positive tissue area'): 2,
    ('PDPN', 'Profile density'): 3,
}
for reference in read_csv('Mean_summary_settings.csv'):
    marker, endpoint, group = (reference[key] for key in ('marker', 'endpoint', 'group'))
    panel = panel_ids[marker, endpoint]
    field = 'total_profile_density' if endpoint == 'Profile density' else 'profile_area_percent'
    records = [r for r in donors if (r['marker'], r['region'], r['group']) == (marker, 'Midline', group)]
    # The original CD31 density script sorted lexically. The other three sorted naturally.
    if panel == 0:
        records.sort(key=lambda r: r['donor'])
    else:
        records.sort(key=lambda r: (r['donor'].rstrip('0123456789'),
                                    int(re.search(r'[0-9]+$', r['donor']).group())))
    values = np.array([float(r[field]) for r in records])
    group_id = int(group == 'MS')
    spawn_key = (panel, group_id) if panel else (group_id,)
    seed = np.random.SeedSequence(20261018, spawn_key=spawn_key)
    interval = bootstrap((values,), np.mean, method='BCa', confidence_level=.95,
                         n_resamples=50000, batch=5000, vectorized=True,
                         random_state=np.random.default_rng(seed)).confidence_interval
    mean_summaries.append(dict(marker=marker, endpoint=endpoint, group=group, n=len(values),
                               mean=values.mean(), ci_low=interval.low, ci_high=interval.high,
                               seed=20261018, spawn_key=';'.join(map(str, spawn_key)), resamples=50000,
                               donors=';'.join(r['donor'] for r in records)))
check(len(mean_summaries) == 8, '8 mean/BCa summaries')
write_csv('Mean_BCa_summaries_reproduced.csv', mean_summaries)

# All 44 saved same-batch Spearman tests, not just the four displayed comparisons.
permutations={};f_results=[]
for q in saved_f:
    marker,ep,g=q['marker'],q['measurement'],q['group']
    rr=sorted([r for r in matched if r['group']==g and r[ep] is not None],key=lambda r:r['donor'])
    x=rankdata([r[marker+'_area'] for r in rr]);y=rankdata([r[ep] for r in rr]);x-=x.mean();y-=y.mean()
    n = len(rr)
    if n not in permutations:
        permutations[n]=np.fromiter(itertools.chain.from_iterable(itertools.permutations(range(n))),dtype=np.int8,count=math.factorial(n)*n).reshape(-1,n)
    den=np.linalg.norm(x)*np.linalg.norm(y);check(den>0,'nonconstant correlation '+str((marker,ep,g)))
    rho=float(x@y/den);extreme=int(np.count_nonzero(np.abs(y[permutations[n]]@x/den)>=abs(rho)-1e-12));p=extreme/len(permutations[n])
    f_results.append(dict(marker=marker,measurement=ep,group=g,n=n,rho=rho,P_raw=p,extreme=extreme,permutations=len(permutations[n]),donors=';'.join(r['donor'] for r in rr)))
holm(f_results,'P_raw','P_family_Holm')

write_csv('Vascular_tests_reproduced.csv',d_results)
write_csv('Bar_summaries_reproduced.csv',summaries)
write_csv('Same_batch_correlations_reproduced.csv',f_results)
print(f'Calculated {len(d_results)} vascular comparisons, {len(f_results)} correlations and {len(summaries) + len(mean_summaries)} interval summaries.')
