#!/usr/bin/env python3
"""Freeze and summarize 32-line candidate sharing with exposure sensitivities."""
import argparse
import bisect
import collections
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

from pairwise_report import subtract, union

RUN = Path('/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom')
OLD = RUN.parent / '44run_finescale_ibd_pilot'
OUT = RUN / 'ibd/region_sharing_v1'
REPORT = RUN / 'ibd/reports_v2'
META = RUN.parent / '39run_global_history/samples.tsv'
ROSTER = OLD / 'panel/cp_train32/train32.tsv'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def table(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def bp(spans):
    return sum(b-a+1 for a,b in spans)


def write(path, rows):
    if not rows:
        raise ValueError(f'No rows: {path}')
    with path.open('x', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def freeze():
    if OUT.exists() or OUT.is_symlink():
        raise FileExistsError('Use a fresh output directory')
    roster, metadata = table(ROSTER), table(META)
    ids = {r['sample'] for r in roster}
    matched = [r for r in metadata if r['sample'] in ids]
    if len(roster) != 32 or len(ids) != 32 or len(matched) != 32 or len({r['sample'] for r in matched}) != 32:
        raise ValueError('Nonunique metadata join')
    if len({r['germplasm_id'] for r in matched}) != 32 or any(not r['germplasm_id'] for r in matched):
        raise ValueError('Germplasm IDs missing or duplicated')
    if collections.Counter(r['type'] for r in roster) != {'LR': 16, 'CL': 16}:
        raise ValueError('Unexpected panel classes')
    windows = table(REPORT / 'windows.tsv')
    gated = [r['chromosome'] for r in windows if r['effective_spacing_gate'] == 'True']
    if len(windows) != 21 or len(gated) != 20 or 'chr7B' in gated:
        raise ValueError('Unexpected effective window gates')
    pairs = table(REPORT / 'pairwise.tsv')
    if len(pairs) != 21 * 496 or len({(r['chromosome'],r['sample1'],r['sample2']) for r in pairs}) != len(pairs):
        raise ValueError('Invalid pair inventory')
    paths = [ROSTER, META, REPORT/'pairwise.tsv', REPORT/'segments_spacing_pass.tsv',
             REPORT/'overlap_spacing_pass.tsv', REPORT/'windows.tsv']
    for c in gated:
        name = 'chr1A_mask_v2' if c == 'chr1A' else c
        paths += [RUN/'painting'/f'{name}.markers.tsv', RUN/'maps'/f'{c}.map']
    record = {'input_sha256': {str(p): sha(p) for p in paths}, 'samples': sorted(ids), 'windows': gated,
              'excluded': {'chr7B': 'retained marker spacing gate failed'},
              'methods': ['ibdseq', 'hapibd', 'exact_overlap'], 'network_thresholds': [.01,.05,.10],
              'rules': {'physical_exposure': 'first-to-last retained selected-marker bp inclusive; not callable genome',
                        'marker_exposure': 'number of retained complete homozygous SNP markers',
                        'sg_weighting': 'mean within SG then equal mean over A/B/D; missing SG is NA',
                        'map_sensitivity': 'mask physical anchor intervals with local map step >1 cM, remove same intervals from candidate numerator and exposure; postprocessing only, no caller rerun',
                        'dependence': 'delete one accession and leave one of 20 windows out; sensitivity ranges, not confidence intervals',
                        'groups': 'LR-LR, CL-LR, CL-CL and same/cross/unknown coarse region; small groups reported without inference',
                        'networks': 'edge if equal-SG mean candidate fraction >= fixed threshold; no-call is not evidence of no sharing',
                        'season': 'no season field in source metadata; unavailable, not inferred'},
              'limitations': '32 selected training lines, unknown relationships, sparse/different geographic representation, 2A/7D introgression context, cohort LD filtering and uncalibrated map; descriptive engineering only'}
    OUT.mkdir()
    with (OUT/'preregistration.json').open('x') as f:
        json.dump(record, f, indent=2)
        f.write('\n')
    print('Frozen 32 IDs, 20 windows, 496 pairs/window; season unavailable', flush=True)


def execute():
    p = OUT/'preregistration.json'
    if sha(p) != '4a7b3bd9e14fcf06f83ad040a9aba0f01219a4e2521767368fcf6e5b4c70813e':
        raise ValueError('Preregistration changed')
    pre = json.loads(p.read_text())
    for path, digest in pre['input_sha256'].items():
        if sha(Path(path)) != digest:
            raise ValueError(f'Frozen input changed: {path}')
    output_names = ['pair_window.tsv','consensus_pair_window.tsv','pair_summary.tsv','group_summary.tsv','accession_summary.tsv',
                    'network_comparison.tsv','drop_accession.tsv','leave_window_out.tsv','complete.json']
    if any((OUT/x).exists() or (OUT/x).is_symlink() for x in output_names):
        raise FileExistsError('Output exists')
    metadata = {r['sample']:r for r in table(META) if r['sample'] in pre['samples']}
    types = {r['sample']:r['type'] for r in table(ROSTER)}
    ids, windows = pre['samples'], pre['windows']
    pairs = list(itertools.combinations(ids,2))
    expected = {(c,a,b) for c in windows for a,b in pairs}
    ptab = {(r['chromosome'],r['sample1'],r['sample2']):r for r in table(REPORT/'pairwise.tsv') if r['effective_spacing_gate']=='True'}
    if set(ptab) != expected:
        raise ValueError('Pair denominator mismatch')
    segs = collections.defaultdict(list)
    for r in table(REPORT/'segments_spacing_pass.tsv'):
        segs[(r['chromosome'],r['sample1'],r['sample2'],r['method'])].append((int(r['start_bp']),int(r['end_bp'])))
    for r in table(REPORT/'overlap_spacing_pass.tsv'):
        segs[(r['chromosome'],r['sample1'],r['sample2'],'exact_overlap')].append((int(r['start_bp']),int(r['end_bp'])))
    info = {}
    for c in windows:
        name = 'chr1A_mask_v2' if c == 'chr1A' else c
        markers = [int(r['pos']) for r in table(RUN/'painting'/f'{name}.markers.tsv')]
        if not markers or any(b<=a for a,b in zip(markers,markers[1:])):
            raise ValueError('Invalid selected marker positions')
        points = [(int(r[3]),float(r[2])) for r in (line.split() for line in (RUN/'maps'/f'{c}.map').read_text().splitlines())]
        if any(not math.isfinite(y) for _,y in points) or any(b[0]<=a[0] or b[1]<a[1] for a,b in zip(points,points[1:])):
            raise ValueError('Invalid map')
        mask = union([(max(markers[0],a[0]),min(markers[-1],b[0])) for a,b in zip(points,points[1:]) if b[1]-a[1]>1 and max(markers[0],a[0])<=min(markers[-1],b[0])])
        kept = subtract([(markers[0],markers[-1])],mask)
        marker_kept = [x for x in markers if not any(a<=x<=b for a,b in mask)]
        info[c] = {'markers':markers,'mask':mask,'kept':kept,'marker_kept':marker_kept}
    rows = []
    for c in windows:
        z = info[c]
        for a,b in pairs:
            source = ptab[(c,a,b)]
            if int(source['callable_selected_markers']) != len(z['markers']):
                raise ValueError('Marker denominator mismatch')
            pairclass = '-'.join(sorted((types[a],types[b])))
            ra,rb = metadata[a]['area_coarse'],metadata[b]['area_coarse']
            known = lambda x: x not in ('', 'No data', 'Unassigned', 'Unknown')
            region = 'unknown' if not known(ra) or not known(rb) else 'same' if ra==rb else 'cross'
            region_pair = ' | '.join(sorted((ra or 'Unknown',rb or 'Unknown')))
            for method,field in [('ibdseq','ibdseq_bp'),('hapibd','hapibd_bp'),('exact_overlap','intersection_bp')]:
                original = union(segs[(c,a,b,method)])
                if bp(original) != int(source[field]):
                    raise ValueError(f'Candidate union mismatch: {c} {a} {b} {method}')
                for variant in ('base','mask_gt_1cm'):
                    usable = original if variant=='base' else subtract(original,z['mask'])
                    span = z['markers'][-1]-z['markers'][0]+1 if variant=='base' else bp(z['kept'])
                    markers = z['markers'] if variant=='base' else z['marker_kept']
                    nmarkers = sum(bisect.bisect_right(markers,y)-bisect.bisect_left(markers,x) for x,y in usable)
                    if bp(usable)>span or nmarkers>len(markers):
                        raise ValueError('Numerator exceeds exposure')
                    rows.append({'chromosome':c,'sample1':a,'sample2':b,'pair_class':pairclass,'region_relation':region,
                                 'region_pair':region_pair,'method':method,'map_variant':variant,'candidate_bp':bp(usable),
                                 'exposure_bp':span,'candidate_markers':nmarkers,'exposure_markers':len(markers),
                                 'bp_fraction':bp(usable)/span if span else 'NA',
                                 'marker_fraction':nmarkers/len(markers) if markers else 'NA'})
    write(OUT/'pair_window.tsv',rows)
    consensus=[]
    by_window={(r['chromosome'],r['sample1'],r['sample2'],r['method'],r['map_variant']):r for r in rows}
    for c,(a,b),variant in itertools.product(windows,pairs,('base','mask_gt_1cm')):
        x=by_window[(c,a,b,'ibdseq',variant)]
        y=by_window[(c,a,b,'hapibd',variant)]
        shared=by_window[(c,a,b,'exact_overlap',variant)]
        numerator=shared['candidate_bp']
        denominator=x['candidate_bp']+y['candidate_bp']-numerator
        if not 0<=numerator<=min(x['candidate_bp'],y['candidate_bp']) or denominator<0:
            raise ValueError('Invalid consensus intersection/union')
        consensus.append({'chromosome':c,'sample1':a,'sample2':b,'map_variant':variant,
                          'intersection_bp':numerator,'union_bp':denominator,
                          'jaccard':numerator/denominator if denominator else 'NA'})
    write(OUT/'consensus_pair_window.tsv',consensus)
    index = collections.defaultdict(list)
    for r in rows:
        index[(r['sample1'],r['sample2'],r['method'],r['map_variant'])].append(r)

    def summarize_pair(entries, omit=None):
        selected = [r for r in entries if r['chromosome'] != omit]
        result = {}
        for scope in ('A','B','D','ABD'):
            vals = [r for r in selected if scope=='ABD' or r['chromosome'].endswith(scope)]
            per_sg = [[float(r['bp_fraction']) for r in vals if r['chromosome'].endswith(sg) and r['bp_fraction']!='NA'] for sg in ('ABD' if scope=='ABD' else scope)]
            marker_sg = [[float(r['marker_fraction']) for r in vals if r['chromosome'].endswith(sg) and r['marker_fraction']!='NA'] for sg in ('ABD' if scope=='ABD' else scope)]
            frac = sum(sum(x)/len(x) for x in per_sg)/len(per_sg) if all(per_sg) else None
            mfrac = sum(sum(x)/len(x) for x in marker_sg)/len(marker_sg) if all(marker_sg) else None
            result[scope] = {'fraction':frac,'marker_fraction':mfrac,'windows':len(vals),
                             'candidate_bp':sum(r['candidate_bp'] for r in vals),'exposure_bp':sum(r['exposure_bp'] for r in vals),
                             'candidate_markers':sum(r['candidate_markers'] for r in vals),'exposure_markers':sum(r['exposure_markers'] for r in vals)}
        return result

    def summarize_all(omit=None):
        result=[]
        for (a,b,method,variant),entries in index.items():
            for scope,x in summarize_pair(entries,omit).items():
                result.append({'sample1':a,'sample2':b,'pair_class':entries[0]['pair_class'],
                               'region_relation':entries[0]['region_relation'],'region_pair':entries[0]['region_pair'],
                               'method':method,'map_variant':variant,'scope':scope,**x})
        return result
    pair_summary = summarize_all()
    write(OUT/'pair_summary.tsv',pair_summary)
    groups = []
    for method,variant,scope,field in itertools.product(pre['methods'],('base','mask_gt_1cm'),('A','B','D','ABD'),('pair_class','region_relation','region_pair')):
        subset = [r for r in pair_summary if (r['method'],r['map_variant'],r['scope'])==(method,variant,scope)]
        for label in sorted({r[field] for r in subset}):
            x=[r for r in subset if r[field]==label and r['fraction'] is not None]
            groups.append({'method':method,'map_variant':variant,'scope':scope,'grouping':field,'group':label,'pairs':len(x),
                           'mean_equal_sg_bp_fraction':sum(r['fraction'] for r in x)/len(x) if x else 'NA',
                           'candidate_bp_sum':sum(r['candidate_bp'] for r in x),'exposure_bp_sum':sum(r['exposure_bp'] for r in x),
                           'candidate_markers_sum':sum(r['candidate_markers'] for r in x),'exposure_markers_sum':sum(r['exposure_markers'] for r in x)})
    write(OUT/'group_summary.tsv',groups)
    accessions=[]
    for sample,method,variant,scope in itertools.product(ids,pre['methods'],('base','mask_gt_1cm'),('A','B','D','ABD')):
        x=[r for r in pair_summary if sample in (r['sample1'],r['sample2']) and (r['method'],r['map_variant'],r['scope'])==(method,variant,scope) and r['fraction'] is not None]
        accessions.append({'sample':sample,'type':types[sample],'area':metadata[sample]['area_coarse'],'method':method,
                           'map_variant':variant,'scope':scope,'partners':len(x),'mean_partner_fraction':sum(r['fraction'] for r in x)/len(x) if x else 'NA',
                           'partners_at_005':sum(r['fraction']>=.05 for r in x)})
    write(OUT/'accession_summary.tsv',accessions)
    network=[]
    for scope,threshold in itertools.product(('A','B','D','ABD'),pre['network_thresholds']):
        edges={}
        for method,variant in itertools.product(pre['methods'],('base','mask_gt_1cm')):
            subset=[r for r in pair_summary if (r['method'],r['map_variant'],r['scope'])==(method,variant,scope) and r['fraction'] is not None]
            edges[(method,variant)]={(r['sample1'],r['sample2']) for r in subset if r['fraction']>=threshold}
            active={x for pair in edges[(method,variant)] for x in pair}
            network.append({'scope':scope,'threshold':threshold,'comparison':method+'_'+variant,'edges':len(edges[(method,variant)]),'isolates':32-len(active),'intersection_edges':'NA','union_edges':'NA','jaccard':'NA'})
        for a,b in [(('ibdseq','base'),('hapibd','base')),(('ibdseq','base'),('exact_overlap','base')),
                    (('hapibd','base'),('exact_overlap','base'))]+[((m,'base'),(m,'mask_gt_1cm')) for m in pre['methods']]:
            x,y=edges[a],edges[b]
            network.append({'scope':scope,'threshold':threshold,'comparison':str(a)+' vs '+str(b),'edges':'NA','isolates':'NA',
                            'intersection_edges':len(x&y),'union_edges':len(x|y),'jaccard':len(x&y)/len(x|y) if x|y else 'NA'})
    write(OUT/'network_comparison.tsv',network)
    drop=[]
    for sample,method,variant,group in itertools.product(ids,pre['methods'],('base','mask_gt_1cm'),('LR-LR','CL-LR','CL-CL')):
        x=[r for r in pair_summary if sample not in (r['sample1'],r['sample2']) and (r['method'],r['map_variant'],r['scope'],r['pair_class'])==(method,variant,'ABD',group) and r['fraction'] is not None]
        drop.append({'excluded_accession':sample,'method':method,'map_variant':variant,'pair_class':group,'remaining_pairs':len(x),
                     'mean_equal_sg_bp_fraction':sum(r['fraction'] for r in x)/len(x) if x else 'NA',
                     'network_edges_at_005':sum(r['fraction']>=.05 for r in x)})
    write(OUT/'drop_accession.tsv',drop)
    loco=[]
    for omitted in windows:
        subset=summarize_all(omitted)
        for method,variant,group in itertools.product(pre['methods'],('base','mask_gt_1cm'),('LR-LR','CL-LR','CL-CL')):
            x=[r for r in subset if (r['method'],r['map_variant'],r['scope'],r['pair_class'])==(method,variant,'ABD',group) and r['fraction'] is not None]
            loco.append({'omitted_window':omitted,'context':'introgression caveat' if omitted in ('chr2A','chr7D') else '',
                         'method':method,'map_variant':variant,'pair_class':group,'pairs':len(x),
                         'mean_equal_sg_bp_fraction':sum(r['fraction'] for r in x)/len(x) if x else 'NA',
                         'network_edges_at_005':sum(r['fraction']>=.05 for r in x)})
    write(OUT/'leave_window_out.tsv',loco)
    with (OUT/'complete.json').open('x') as f:
        json.dump({'preregistration_sha256':sha(p),'pair_window_rows':len(rows),'pair_summary_rows':len(pair_summary),
                   'selected_samples':32,'gated_windows':20,'pairs_per_window':496,
                   'limits':pre['limitations'],'status':'descriptive postprocessing complete'},f,indent=2)
        f.write('\n')
    print('Completed',len(rows),'pair-window/method/variant rows',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=('freeze','run'))
    args=parser.parse_args()
    freeze() if args.action=='freeze' else execute()
