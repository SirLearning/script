#!/usr/bin/env python3
"""Document every v1 selected pair and its path in the full 5% graph."""
import collections
from multiregion_freeze import BASE, OLD, INPUTS, read, write_tsv

run = BASE / '52run_finescale_ibd_multiregion'
v1 = read(run / 'design/roster.tsv')
inv = read(INPUTS['inventory'])
split = {x['sample']: x['component'] for x in read(INPUTS['splits']) if x['threshold'] == '0.05' and x['seed'] == '20261219'}
nodes = set(split)
graph = {x: set() for x in nodes}
accessions = collections.defaultdict(list)
for x in inv:
    if x['sample'] in nodes and x['germplasm_id'].strip():
        accessions[x['germplasm_id'].strip()].append(x['sample'])
for group in accessions.values():
    for other in group[1:]:
        graph[group[0]].add(other)
        graph[other].add(group[0])
for e in read(OLD / 'panel/relationship_v3/collisions.tsv'):
    a, b = e['IID1'], e['IID2']
    graph[a].add(b)
    graph[b].add(a)
out = []
selected = {x['sample'] for x in v1}
for i, a in enumerate(v1):
    start = a['sample']
    queue = collections.deque([start])
    prev = {start: None}
    while queue:
        node = queue.popleft()
        for neighbor in sorted(graph[node]):
            if neighbor not in prev:
                prev[neighbor] = node
                queue.append(neighbor)
    for b in v1[i+1:]:
        end = b['sample']
        linked = split[start] == split[end]
        if linked != (end in prev):
            raise ValueError('Graph path and component disagree')
        path = []
        if linked:
            q = end
            while q is not None:
                path.append(q)
                q = prev[q]
            path.reverse()
        out.append({'IID1': start, 'IID2': end, 'role1': a['role'], 'role2': b['role'], 'same_05_component': str(linked).lower(), 'cross_role': str(a['role'] != b['role']).lower(), 'edge_count': len(path)-1 if path else '', 'path_contains_unselected': str(any(x not in selected for x in path)).lower() if path else '', 'path': ';'.join(path)})
dest = run / 'design_v2/v1_graph_pairs.tsv'
write_tsv(dest, out, list(out[0]))
print('pairs', len(out), 'linked', sum(x['same_05_component'] == 'true' for x in out), 'paths_through_unselected', sum(x['path_contains_unselected'] == 'true' for x in out))
