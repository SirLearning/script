"""K10 diversity from chromosome PLINK2 inputs, streamed through a BED pipe."""

import os
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit

from infra.utils.io import load_df_from_tsv, save_df_to_tsv
from infra.wheat.ref_v1 import get_ref_v1_genome_segment_layout

SCHEMES = ('original', 'ge50', 'ge80')
_ANALYZE_OUTPUT_SUFFIXES = (
    '.bed', '.bim', '.fam', '.log', '.stdout',
    '.windows.pi.tsv', '.windows.fst.tsv',
    '.total.pi.tsv', '.total.fst.tsv', '.ld.tsv',
)


@njit
def _accumulate(bed, positions, groups, sizes, start, width, pi, fst):
    """BED codes 00/01/10/11 represent A1/A1, missing, het, A2/A2."""
    n = np.zeros(10, np.int64)
    x = np.zeros(10, np.int64)
    p = np.empty(10)
    h = np.empty(10)
    for row in range(len(bed)):
        n[:] = 0
        x[:] = 0
        for i in range(len(groups)):
            code = (bed[row, i // 4] >> (2 * (i % 4))) & 3
            if code != 1:
                g = groups[i]
                n[g] += 1
                if code:
                    x[g] += code - 1
        limit = 3
        for g in range(10):
            if 2*n[g] < sizes[g]:
                limit = 1
            elif 5*n[g] < 4*sizes[g]:
                limit = min(limit, 2)
            if n[g] >= 2:
                an = 2*n[g]
                p[g] = x[g] / an
                h[g] = 2*x[g]*(an-x[g]) / (an*(an-1))
        w = (positions[row]-start) // width
        for g in range(10):
            for s in range(limit):
                pi[w,s,g,0] += 1
                pi[w,s,g,1] += n[g]
                if n[g] >= 2:
                    pi[w,s,g,2] += 1
                    pi[w,s,g,3] += h[g]
            if n[g] < 2:
                continue
            for j in range(g+1,10):
                if n[j] < 2:
                    continue
                d = p[g]*(1-p[j]) + p[j]*(1-p[g])
                if d > 0:
                    k = g*(19-g)//2 + j-g-1
                    num = d - (h[g]+h[j])/2
                    for s in range(limit):
                        fst[w,s,k,0] += 1
                        fst[w,s,k,1] += num
                        fst[w,s,k,2] += d


def _tables(chrom, start, end, width, sizes, pi, fst):
    diversity, pairs = [], []
    for w in range(len(pi)):
        left = start + w*width
        right = min(end, left+width-1)
        for s, scheme in enumerate(SCHEMES):
            key = (chrom, left, right, scheme)
            for g, (total, calls, valid, h) in enumerate(pi[w,s]):
                diversity.append((*key, f'C{g+1}', sizes[g], int(total), int(valid),
                                  calls/(sizes[g]*total) if total else np.nan,
                                  h if valid else np.nan, h/valid if valid else np.nan,
                                  h/(right-left+1) if valid else np.nan))
            for k, (g,j) in enumerate(zip(*np.triu_indices(10,1))):
                count, num, den = fst[w,s,k]
                pairs.append((*key, f'C{g+1}', f'C{j+1}', int(count), num, den,
                              num/den if den else np.nan))
    base = ['chrom','start','end','scheme']
    return (pd.DataFrame(diversity, columns=base+['group','samples','sites','valid_H_sites',
                                                  'call_rate','sum_H','mean_H','pi_physical']),
            pd.DataFrame(pairs, columns=base+['group1','group2','valid_sites','num','den','fst']))


def _groups(prefix, labels):
    ids = pd.read_csv(prefix+'.fam', sep=r'\s+', header=None, dtype=str)[1]
    clusters = load_df_from_tsv(labels).set_index('sample').admix_cluster
    if not ids.is_unique or not clusters.index.is_unique or set(ids) != set(clusters.index):
        raise ValueError('K10 samples and FAM must match exactly')
    if set(clusters) != {f'C{i}' for i in range(1,11)}:
        raise ValueError('Expected C1 through C10')
    return clusters.loc[ids].str[1:].astype(np.int64).to_numpy()


def _stream(prefix, command, labels, start, end, width, expected):
    # PLINK writes FAM and BIM before opening BED. Keep a nonblocking reader
    # during startup so a failed PLINK launch cannot hang the consumer.
    pipe = prefix+'.bed'
    os.mkfifo(pipe)
    fd = os.open(pipe, os.O_RDONLY | os.O_NONBLOCK)
    with os.fdopen(fd, 'rb') as raw, open(prefix+'.stdout','xb') as log:
        proc = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT)
        try:
            while not raw.peek(3):
                if proc.poll() is not None and not raw.peek(3):
                    raise RuntimeError(f'No BED stream, see {prefix}.stdout')
                time.sleep(0.2)
            os.set_blocking(fd, True)
            if raw.read(3) != b'\x6c\x1b\x01':
                raise ValueError('Invalid SNP-major BED')
            groups = _groups(prefix, labels)-1
            sizes = np.bincount(groups)
            stride = (len(groups)+3)//4
            windows = (end-start)//width+1
            pi = np.zeros((windows,3,10,4))
            fst = np.zeros((windows,3,45,3))
            markers, genotypes = [], []
            last = start-1
            seen = 0
            for chunk in pd.read_csv(prefix+'.bim', sep='\t', header=None,
                                     usecols=[3], chunksize=32768):
                pos = chunk[3].to_numpy(dtype=np.int64)
                if pos[0] <= last or pos[-1] > end or np.any(np.diff(pos) <= 0):
                    raise ValueError('Invalid or duplicate positions')
                last = pos[-1]
                data = raw.read(len(pos)*stride)
                bed = np.frombuffer(data, dtype=np.uint8).reshape(len(pos),stride)
                _accumulate(bed, pos, groups, sizes, start, width, pi, fst)
                take = slice((-seen) % 1000, None, 1000)
                markers.append(pos[take].copy())
                genotypes.append(bed[take].copy())
                seen += len(pos)
                if seen % 1048576 == 0:
                    print(prefix, seen, last, flush=True)
            if raw.read(1) or (expected is not None and seen != expected):
                raise ValueError(f'Unexpected variant count {seen}, expected {expected}')
        finally:
            raw.close()
            status = proc.wait()
        if status:
            raise RuntimeError(f'PLINK exited with {status}')
    return pi, fst, sizes, groups, np.concatenate(markers), np.concatenate(genotypes)


@njit
def _ld(pos, dosages, edges):
    """Complete-case genotype r squared, pooled by distance in bp."""
    out = np.zeros((len(edges)-1, 3))
    for i in range(len(pos)):
        b = 0
        for j in range(i+1,len(pos)):
            distance = pos[j]-pos[i]
            if distance > edges[-1]:
                break
            while distance > edges[b+1]:
                b += 1
            n = x = y = xx = yy = xy = 0
            for k in range(dosages.shape[1]):
                a, c = dosages[i,k], dosages[j,k]
                if a >= 0 and c >= 0:
                    n += 1
                    x += a
                    y += c
                    xx += a*a
                    yy += c*c
                    xy += a*c
            var = (n*xx-x*x)*(n*yy-y*y)
            if n >= 30 and var > 0:
                out[b,0] += 1
                out[b,1] += (n*xy-x*y)**2/var
                out[b,2] += n
    return out


def _ld_table(chrom, pos, bed, groups):
    edges = np.array([0,5000,10000,20000,50000,100000,200000,500000,1000000])
    rows = []
    for g in range(10):
        idx = np.flatnonzero(groups == g)
        codes = (bed[:,idx//4] >> (2*(idx%4)).astype(np.uint8)) & 3
        dose = np.array([0,-1,1,2], dtype=np.int8)[codes]
        values = _ld(pos, np.ascontiguousarray(dose), edges)
        for lo, hi, (count, total, calls) in zip(edges,edges[1:],values):
            rows.append((chrom, f'C{g+1}', lo, hi, len(pos), int(count), total,
                         total/count if count else np.nan, calls/count if count else np.nan))
    return pd.DataFrame(rows, columns=['chrom','group','lower_exclusive','upper_inclusive',
                                      'markers','pairs','sum_r2','mean_r2','mean_n'])


def analyze_chromosome(source, clusters, chrom, plink, interval=None, width=50000):
    """Write exclusive run-local outputs. Coordinates are one-based inclusive."""
    prefix = chrom
    blocked = [Path(f'{prefix}{suffix}') for suffix in _ANALYZE_OUTPUT_SUFFIXES
               if os.path.lexists(f'{prefix}{suffix}')]
    if blocked:
        raise FileExistsError('Refusing to overwrite existing outputs: '
                              + ', '.join(map(str, blocked)))
    segments, _ = get_ref_v1_genome_segment_layout()
    length = sum(s['length_bp'] for s in segments if s['ref_name']==chrom)
    start, end = interval or (1,length)
    if not 1 <= start <= end <= length or width < 1:
        raise ValueError('Invalid interval')
    command = [str(plink), '--pfile', str(Path(source)/(chrom+'.plink2')), '--chr', chrom,
               '--snps-only','just-acgt','--max-alleles','2','--make-bed','--threads','2',
               '--memory','12000','--out',prefix]
    expected = None
    if interval:
        command.extend(['--from-bp',str(start),'--to-bp',str(end)])
    else:
        counts = load_df_from_tsv(Path(source)/'variant'/f'{chrom}.v4_filter.counts.tsv')
        expected = int(counts.n_sites_pass.item())
    labels = Path(clusters)/f'{chrom[-1]}.common.clusters.k10.tsv'
    pi, fst, sizes, groups, pos, bed = _stream(prefix,command,labels,start,end,width,expected)
    for suffix, tables in [('windows', (pi,fst)), ('total',(pi.sum(0,keepdims=True),
                                                          fst.sum(0,keepdims=True)))]:
        frames = _tables(chrom,start,end,width if suffix=='windows' else length,sizes,*tables)
        for name, frame in zip(('pi','fst'),frames):
            save_df_to_tsv(frame, f'{prefix}.{suffix}.{name}.tsv', float_format='%.12g', na_rep='NA')
    save_df_to_tsv(_ld_table(chrom,pos,bed,groups), prefix+'.ld.tsv',
                   float_format='%.12g', na_rep='NA')
    print(chrom, 'complete', int(pi[:,0,0,0].sum()), flush=True)


def random_ld(source, clusters, chrom, plink, seed=20261215):
    """Random thinning preserves short pairs lost with systematic spacing."""
    prefix = chrom+'.random'
    if any(Path('.').glob(prefix+'.*')):
        raise FileExistsError(prefix)
    command = [str(plink), '--pfile', str(Path(source)/(chrom+'.plink2')), '--chr', chrom,
               '--snps-only', 'just-acgt', '--max-alleles', '2', '--make-bed',
               '--thin', '0.001', '--seed', str(seed), '--threads', '2',
               '--memory', '12000', '--out', prefix]
    with open(prefix+'.stdout','xb') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    labels = Path(clusters)/f'{chrom[-1]}.common.clusters.k10.tsv'
    groups = _groups(prefix, labels)-1
    pos = pd.read_csv(prefix+'.bim', sep='\t', header=None, usecols=[3])[3].to_numpy()
    if np.any(np.diff(pos) <= 0):
        raise ValueError('Unsorted marker positions')
    with open(prefix+'.bed','rb') as stream:
        if stream.read(3) != b'\x6c\x1b\x01':
            raise ValueError('Invalid BED header')
        bed = np.fromfile(stream, dtype=np.uint8).reshape(len(pos), (len(groups)+3)//4)
    table = _ld_table(chrom, pos, bed, groups)
    save_df_to_tsv(table, prefix+'.ld.tsv', float_format='%.12g', na_rep='NA')
    print(chrom, len(pos), table.pairs.min(), flush=True)


def summarize_subgenomes(directory):
    """Pool seven chromosomes by sufficient statistics, keeping A/B/D separate."""
    root = Path(directory)
    outputs = {'pi': [], 'fst': [], 'ld': [], 'systematic.ld': []}
    for sg in 'ABD':
        chroms = [f'chr{i}{sg}' for i in range(1,8)]
        for name, suffix, keys, values in [
            ('pi','total.pi',['scheme','group','samples'],
             ['sites','valid_H_sites','sum_H','bp','calls']),
            ('fst','total.fst',['scheme','group1','group2'],['valid_sites','num','den']),
            ('systematic.ld','ld',['group','lower_exclusive','upper_inclusive'],
             ['markers','pairs','sum_r2','calls']),
            ('ld','random.ld',['group','lower_exclusive','upper_inclusive'],
             ['markers','pairs','sum_r2','calls']),
        ]:
            frames = []
            for chrom in chroms:
                df = load_df_from_tsv(root/f'{chrom}.{suffix}.tsv')
                if (len(df) != {'pi':30,'fst':135}.get(name,80)
                        or not df.chrom.eq(chrom).all() or df.duplicated(keys).any()):
                    raise ValueError(f'Incomplete {chrom} {name}')
                if name == 'pi':
                    df['bp'] = df.end - df.start + 1
                    df['calls'] = (df.call_rate*df.sites*df.samples).round()
                elif name.endswith('ld'):
                    df['calls'] = (df.mean_n*df.pairs).round()
                frames.append(df)
            grouped = pd.concat(frames).groupby(keys, sort=False)
            if not grouped.size().eq(7).all():
                raise ValueError('Mismatched chromosome keys')
            combined = grouped[values].sum(min_count=1).reset_index()
            combined.insert(0,'subgenome',sg)
            if name == 'pi':
                combined['pi_physical'] = combined.sum_H/combined.bp
                combined['mean_H'] = combined.sum_H/combined.valid_H_sites
                combined['call_rate'] = combined.pop('calls')/(combined.sites*combined.samples)
            elif name == 'fst':
                combined['fst'] = combined.num/combined.den
            else:
                combined['mean_r2'] = combined.sum_r2/combined.pairs
                combined['mean_n'] = combined.pop('calls')/combined.pairs
            outputs[name].append(combined)
    for name, tables in outputs.items():
        path = root/f'k10.{name}.tsv'
        if path.exists():
            raise FileExistsError(path)
        save_df_to_tsv(pd.concat(tables), path, float_format='%.12g', na_rep='NA')
