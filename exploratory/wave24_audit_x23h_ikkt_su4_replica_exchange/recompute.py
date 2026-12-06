"""Read archived data from pinned Git objects; no Track 23H module imports."""
from collections import defaultdict
from fractions import Fraction
import hashlib
from io import BytesIO
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile

from jobs import wait_for_load

import numpy as np

from independent import DESIGN, HERE, label, log_ratio
from sampler import Model

TRACK = 'exploratory/wave23_track23h_ikkt_su4_replica_exchange'
TIP = 'eaab11948e7e03d846b5ee33844f7fa5599fabf9'
FREEZE = '7ed65ad06720733b79e41f255dd840f4a4a50608'
MID = 'de91da6f0388ead6d5c8c8bc45ae95e40415d806'
X17D = '8cdf148:exploratory/wave17_audit_x17d_ikkt_polarized_localization/sector_table.tsv'
NAMES = ('X3', 'X10', 'gate', 'cos')


def git(*args):
    root = os.environ.get('X23H_GIT_ROOT', HERE.parent.parent)
    return subprocess.check_output(['git', '-C', root, *args])


def blob(ref, path):
    return git('show', f'{ref}:{TRACK}/{path}')


def archive():
    with tarfile.open(fileobj=BytesIO(git('archive', TIP, '--', TRACK))) as tar:
        return {Path(m.name).relative_to(TRACK).as_posix(): tar.extractfile(m).read()
                for m in tar if m.isfile()}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def dump(path, value):
    (HERE / path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def load_series(files, directory):
    parts, labels, metas = [], [], []
    for path in sorted(p for p in files if p.startswith(directory + '/measure_') and p.endswith('.npz')):
        with np.load(BytesIO(files[path]), allow_pickle=False) as z:
            parts.append({k: z[k] for k in z if k != 'meta'})
            metas.append(json.loads(str(z['meta'])))
        label_path = path.replace('/measure_', '/labels_measure_').replace('.npz', '.json')
        lab = json.loads(files[label_path])
        assert np.array_equal(lab['c_sweep'], parts[-1]['c_sweep'])
        labels.extend(lab['labels'])
    data = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    assert np.array_equal(data['sweeps'], np.arange(len(data['sweeps'])))
    return data, labels, metas


def trips(walker_at, sweeps):
    positions = np.argsort(walker_at, axis=1)
    assert np.array_equal(np.sort(walker_at, axis=1), np.broadcast_to(np.arange(positions.shape[1]), positions.shape))
    k = positions.shape[1]
    result = []
    for route in positions.T:
        endpoints = [(int(s), int(p)) for s, p in zip(sweeps, route) if p in (0, k-1)]
        compressed = []
        for s, p in endpoints:
            if not compressed or p != compressed[-1][2]:
                compressed.append([s, s, p])
            else:
                compressed[-1][1] = s
        result.append([(a[1], b[0], c[0])
                       for a, b, c in zip(compressed, compressed[1:], compressed[2:]) if a[2] == k-1])
    return positions, result


def mobility(walkers, sweeps, marked, seeds, irr, valid):
    slots, history = trips(walkers, sweeps)
    k = len(seeds)
    low = {w: next((int(s) for s in sweeps[slots[:, w] == 0]), math.inf) for w in range(k)}
    changes, arrivals, genuine, first_out, sector_trips = {}, {}, {}, {}, {}
    for w, entries in marked.items():
        mobile = [(s, p) for s, j, p in entries if j <= 1 and p in valid]
        changes[w] = [[b[0], a[1], b[1]] for a, b in zip(mobile, mobile[1:]) if a[1] != b[1]]
        seen_out = next((s for s, j, p in entries if j <= 1 and p in valid-{irr} and s > 0), math.inf)
        if seeds[w] != irr:
            tops = [s for s, j, p in entries if j == k-1 and p == irr and s > low[w]]
            if tops:
                arrivals[w] = tops[0]
                after_label_bottom = next((int(s) for s in sweeps[(slots[:, w] == 0) & (sweeps >= seen_out)]), math.inf)
                proven = [s for s in tops if s > after_label_bottom]
                if proven:
                    genuine[w] = proven[0]
        flag = 0 if seeds[w] != irr else next((s for s, _, p in entries if p in valid-{irr}), math.inf)
        return_bottom = next((int(s) for s in sweeps[(slots[:, w] == 0) & (sweeps >= flag)]), math.inf)
        top = next((int(s) for s in sweeps[(slots[:, w] == k-1) & (sweeps > return_bottom)]), None)
        if top is not None:
            first_out[w] = top
        sector_trips[w] = sum(any(a <= s <= c and p in valid-{irr} for s, _, p in entries)
                              or (j == 0 and seeds[w] != irr)
                              for j, (a, _, c) in enumerate(history[w]))
    ntrips = sum(map(len, history))
    return {'round_trips': ntrips, 'round_trip_walkers': sum(bool(h) for h in history),
            'trip_history': history, 'mean_rate_trip_sweeps': k*len(sweeps)/ntrips if ntrips else None,
            'mobile_events': changes, 'changes': sum(map(len, changes.values())),
            'changing_walkers': sum(bool(h) for h in changes.values()), 'arrivals': arrivals,
            'observed_low_nonirrep_arrivals': genuine, 'frozen_outside_flags': first_out,
            'sector_trips': sum(sector_trips.values()), 'sector_trip_walkers': sum(v > 0 for v in sector_trips.values()),
            'outside_seeds': sum(p != irr for p in seeds)}


def estimate(traces, weights, block, select=None, truncate=True):
    select = np.ones(len(weights), bool) if select is None else np.asarray(select)
    sums = np.column_stack([traces[:, 0]*weights, traces[:, 1]*weights,
                            (traces[:, 0]-traces[:, 1])*weights, weights, np.ones(len(weights))])
    sums *= select[:, None]
    nb = len(sums) // block
    chunks = sums[:nb*block].reshape(nb, block, 5).sum(axis=1)
    if not truncate and nb:
        chunks = np.array([p.sum(axis=0) for p in np.array_split(sums, nb)])
    # Empty outside-arrived blocks provide no direct information about a ratio.
    chunks = chunks[chunks[:, 4] > 0]
    total = chunks.sum(axis=0) if truncate and len(chunks) >= 2 else sums.sum(axis=0)

    def ratios(x):
        return np.r_[x[:3] / x[3], x[3] / x[4]]

    if total[4] == 0:
        return None
    values = ratios(total)
    err = [None]*4
    if len(chunks) >= 2:
        deleted = np.array([ratios(total-x) for x in chunks])
        err = np.sqrt((len(chunks)-1)*np.var(deleted, axis=0)).tolist()
    return {'blocks': len(chunks), 'n_used': int(total[4]), 'block': block,
            **{key: {'value': float(v), 'error': e} for key, v, e in zip(NAMES, values, err)}}


def trace_arrays(data, slot, burn):
    keep = data['m_sweep'] >= burn
    tr = data['m_tr2'][keep, slot]
    return np.column_stack([tr[:, :3].mean(axis=1), tr[:, 3:].mean(axis=1)]), data['m_phase_re'][keep, slot]


def frozen_estimate(traces, cosine, b, select=None):
    out = estimate(traces, cosine, b, select)
    if len(cosine) // (2*b) >= 5:
        other = estimate(traces, cosine, 2*b, select)
        for name in NAMES:
            out[name]['error'] = max(out[name]['error'], other[name]['error'])
    return out


def edge_stats(data, burn, key):
    mask = data['sweeps'] >= burn
    rr = data[key][mask]
    accept = data['swap_acc'][mask]
    result, series = [], np.full_like(rr, np.nan)
    for i, row in enumerate(rr.T):
        valid = np.isfinite(row)
        r = row[valid]
        a = np.exp(np.minimum(r, 0))
        score = a-2*(r > 0)
        series[valid, i] = score
        b = min(200, len(score)//10)
        blocks = score[:len(score)//b*b].reshape(-1, b)
        se = blocks.mean(axis=1).std(ddof=1)/np.sqrt(len(blocks))
        result.append({'edge': i, 'attempts': len(r), 'rb': float(a.mean()),
                       'empirical': float(accept[valid, i].mean()),
                       'T': float(blocks.mean()), 'z': float(blocks.mean()/se),
                       'zero_ratios': int((r == 0).sum())})
    return result, series


def exact_swap(data, omegas):
    def target_action(model, x, matrix):
        # Independently evaluate S_B in matrix coordinates and |Pf| by skew
        # pivots, while the proposal action uses the X18D adjoint and LU.
        matrices = np.einsum('ia,abc->ibc', x, model.basis)
        product = matrices[:, None] @ matrices[None, :]
        bracket = product-product.swapaxes(0, 1)
        s4 = np.sum(np.abs(bracket)**2)/4
        cubic = (1j*model.omega*np.trace(matrices[0] @ bracket[1, 2])).real
        mass = np.sum(model.mass_b[:, 0] * np.sum(np.abs(matrices)**2, axis=(1, 2)))
        mat = matrix.copy()
        log_abs = 0.
        for k in range(0, len(mat), 2):
            partner = k+1+np.argmax(np.abs(mat[k, k+1:]))
            mat[[k+1, partner], k:] = mat[[partner, k+1], k:]
            mat[k:, [k+1, partner]] = mat[k:, [partner, k+1]]
            p = mat[k, k+1]
            log_abs += math.log(abs(p))
            u, v = mat[k, k+2:], mat[k+1, k+2:]
            mat[k+2:, k+2:] += (np.outer(v, u)-np.outer(u, v))/p
        return s4+cubic+mass-log_abs

    rng = np.random.default_rng(1)
    points = data['c_X']
    models = [Model(3, o) for o in omegas]
    correct, wrong, rvalues = [], [], []
    for i, (a, b) in enumerate(zip(models, models[1:])):
        mid = Model(3, (a.omega+b.omega)/2)
        for j in rng.choice(len(points), size=12, replace=False):
            x, y = points[j, i:i+2].astype(float)
            slots = ((a, x), (b, y), (a, y), (b, x))
            evals = [m.evaluate(xx) for m, xx in slots]
            aa, bb, ab, ba = [e[0] for e in evals]
            r = log_ratio(aa, bb, ab, ba)
            ta, tb, tc, td = [target_action(m, xx, e[2]) for (m, xx), e in zip(slots, evals)]
            lpx, lpy = -(ta+tb), -(tc+td)
            residual = lambda f, rev: (lpx+min(0, f))-(lpy+min(0, rev))
            correct.append(abs(residual(r, -r)))
            wrong.append(abs(residual(r+mid.evaluate(x)[0]-aa, -r+mid.evaluate(y)[0]-ab)))
            rvalues.append(r)
    return {'correct': max(correct), 'wrong': max(wrong), 'n': len(correct), 'ratios': rvalues}


def load_targets():
    rows = git('show', X17D).decode().splitlines()[1:]
    res = {}
    for n in (3, 4):
        for omega in (4.2, 8.):
            parts = [r.split('\t') for r in rows if r.startswith(f'{n}\t{omega}\t')]
            z = [float(p[4]) for p in parts]
            res[f'{n}@{omega:g}'] = sum(a*float(p[5]) for a, p in zip(z, parts))/sum(z)
    return res


def check_label_sample(data, labels, mobility_summary, kind, omegas):
    """Re-flow the P4 examples and stratified mobile points with the X18D force."""
    model = Model(4, 1.)
    translate = {1: '(1,1,1,1)', 2: '(1,1,2)', 22: '(2,2)', 3: '(1,3)', 4: '(4)', 0: 'other'}
    row_index = {int(s): i for i, s in enumerate(data['c_sweep'])}
    pairs = [(row, col) for row in range(4) for col in range(row+1, 4)]
    basis = model.basis
    if kind == 'C':
        # The C archive uses 18D B coordinates: reversed Cartans first, then
        # reverse-lex pairs with opposite orientation of the imaginary axis.
        reverse = [basis[12:, ::-1, ::-1]]
        for k in reversed(range(len(pairs))):
            reverse.append(basis[2*k:2*k+2] * np.array([1, -1])[:, None, None])
        basis = np.concatenate(reverse)
    rotation = np.einsum('aij,bji->ab', basis, model.basis).real
    assert np.allclose(rotation @ rotation.T, np.eye(model.d), atol=1e-12)
    cases = {(s, len(omegas)-1) for s in mobility_summary['arrivals'].values()}
    # Check the first and last available mobile snapshot for each archived partition.
    for part in translate.values():
        matches = [(int(s), k) for s, row in zip(data['c_sweep'], labels)
                   for k in (0, 1) if row[k] == part]
        cases.update(matches[:1] + matches[-1:])
    rows = []
    for sweep, slot in sorted(cases):
        row = row_index[sweep]
        x = data['c_X'][row, slot].astype(float) @ rotation
        actual = translate[label(model, x/omegas[slot])]
        rows.append({'sweep': sweep, 'slot': slot, 'archive': labels[row][slot], 'independent': actual})
    return {'cases': rows, 'mismatches': sum(r['archive'] != r['independent'] for r in rows)}


def archive_numbers(files):
    original = json.loads(files['results.json'])
    d = json.loads(files['design_gate.json'])
    pilot = json.loads(files['pilot.json'])
    s1 = json.loads(files['results/stage1a.json'])
    targets = load_targets()
    ledger = [json.loads(row) for row in files['runs/ledger.jsonl'].splitlines()]
    measure_cpus, out = {}, {}
    for name in ('S1a_A', 'P_A', 'P_C'):
        directory = 'runs/'+name
        data, lab, metas = load_series(files, directory)
        k = data['walker_at'].shape[1]
        c = d['ladders'][name]
        label_string = lambda p: '('+','.join(map(str, p))+')'
        starts = [label_string(c['seed_cycle_from_top'][(k-1-i) % len(c['seed_cycle_from_top'])]) for i in range(k)]
        irr = label_string([c['N']])
        marked = defaultdict(list)
        for s, ww, row in zip(data['c_sweep'], data['c_walker'], lab):
            for slot, (w, part) in enumerate(zip(ww, row)):
                marked[int(w)].append((int(s), slot, part))
        m = mobility(data['walker_at'], data['sweeps'], marked, starts, irr, set(starts))
        burn = 300
        keep = data['m_sweep'] >= burn
        sweeps = data['m_sweep'][keep]
        stats, series = edge_stats(data, burn, 'swap_r')
        cpu_rows = [r for r in ledger if r['label'].endswith(':'+name) and r['file'].startswith('measure_')]
        intervals = [r['sweeps'] for r in cpu_rows]
        assert intervals[0][0] == 0 and intervals[-1][1] == len(data['sweeps'])
        assert all(a[1] == b[0] for a, b in zip(intervals, intervals[1:]))
        chunk_cpu = sum(float(x['cpu_seconds']) for x in metas)
        assert abs(chunk_cpu - sum(r['cpu'] for r in cpu_rows)) < .15
        used = int((data['sweeps'] >= burn).sum())
        labels_cpu = sum(float(json.loads(v)['cpu_seconds']) for p, v in files.items()
                         if p.startswith(directory+'/labels_measure_'))
        measure_cpus[name] = {'total': chunk_cpu, 'used': used*chunk_cpu/len(data['sweeps']),
                              'label_fraction': labels_cpu/chunk_cpu, 'intervals': intervals,
                              'wall_backoff_seconds': sum(r['backoff'] for r in cpu_rows)}
        values, full = {}, {}
        reported = s1 if name == 'S1a_A' else pilot['ladders'][name]['estimates']
        for slot, at in ((0, '4.2'), (k-1, '8')):
            traces, phase = trace_arrays(data, slot, burn)
            ref = reported['omega42' if at == '4.2' else 'omega8_outside_arrived'] if name == 'S1a_A' else reported[at]
            b = ref['block']
            mask = None
            if name == 'S1a_A' and slot == k-1:
                top_walkers = data['m_walker'][keep, slot]
                mask = np.array([s >= m['frozen_outside_flags'].get(int(w), math.inf) for s, w in zip(sweeps, top_walkers)])
                strict = np.array([s >= m['observed_low_nonirrep_arrivals'].get(int(w), math.inf) for s, w in zip(sweeps, top_walkers)])
                m['strict_seeded_only'] = frozen_estimate(traces, phase, b, strict)
                m['outside_n'] = int(mask.sum())
            values[at] = frozen_estimate(traces, phase, b, mask)
            triple = math.ceil(3*m['mean_rate_trip_sweeps']/2)
            full[at] = estimate(traces, phase, triple, truncate=False)
            for key in NAMES:
                for field in ('value', 'error'):
                    assert abs(values[at][key][field] - ref[key][field]) < 1e-11, (name, key, field)
        out[name] = {'mobility': m, 'edges': stats, 'frozen_estimates': values, 'three_trip_attempt': full}
        if name != 'S1a_A':
            out[name]['label_reflow'] = check_label_sample(data, lab, m, c['kind'], metas[0]['omegas'])
        if name == 'S1a_A':
            exact = exact_swap(data, metas[0]['omegas'])
            exact['producer_max_r_disagreement_subset'] = max(abs(a['r']-b) for a, b in zip(s1['controls']['nc1_rows'], exact.pop('ratios')))
            wrong, _ = edge_stats(data, burn, 'swap_rbad')
            # Each block spans all edges simultaneously, preserving their correlations.
            nc2_joint = []
            for b in (500, 1006, 2010):
                bl = series[:len(series)//b*b].reshape(-1, b, series.shape[1])
                by_edge = np.nanmean(bl, axis=1)
                joint = by_edge.mean(axis=1)
                nc2_joint.append({'sweeps_per_block': b, 'blocks': len(bl), 'mean_T': float(joint.mean()),
                                  'se': float(joint.std(ddof=1)/np.sqrt(len(bl))),
                                  'z': float(np.sqrt(len(bl))*joint.mean()/joint.std(ddof=1))})
            pc = values['4.2']
            pc_z = {key: (pc[key]['value']-d['targets']['erratum52']['4.2'][key][0]) /
                    math.hypot(pc[key]['error'], d['targets']['erratum52']['4.2'][key][1]) for key in NAMES[:3]}
            pc_z['target'] = (pc['gate']['value']-targets['3@4.2'])/pc['gate']['error']
            out['controls'] = {'nc1': exact, 'nc2_wrong': wrong, 'joint_correct': nc2_joint, 'pc_z': pc_z}
    cap, reserve = (d['budget'][key] for key in ('total_cap_core_hours', 'analysis_reserve_core_hours'))
    available = cap-sum(r['cpu'] for r in ledger)/3600-reserve
    decision_available = cap-sum(r['cpu'] for r in ledger if r['file'] != 'results/ward_pilot.json')/3600-reserve
    assert abs(decision_available-pilot['projection']['available_core_hours']) < .05/3600
    ladders = ('P_A', 'P_C')
    label_fraction = max(measure_cpus[name]['label_fraction'] for name in ladders)
    target_error = float(Fraction(4, 125))
    projection, combined, scatter = {}, {}, {}
    for at in ('4.2', '8'):
        combined[at], scatter[at] = {}, {}
        for key in NAMES:
            aa, cc = [out[name]['frozen_estimates'][at][key] for name in ladders]
            # Cosine at the high endpoint can be one to working precision.
            # A standard error rounded to zero is not an infinite weight.
            sa, sc = [max(item['error'], np.finfo(float).eps) if key == 'cos' else item['error']
                      for item in (aa, cc)]
            denom = 1/sa**2+1/sc**2
            val = (aa['value']/sa**2 + cc['value']/sc**2)/denom
            z = (aa['value']-cc['value'])/math.hypot(sa, sc)
            se = max(1, abs(z))/math.sqrt(denom)
            combined[at][key] = {'value': val, 'error': se, 'z_A_minus_C': z}
            a, c = [out[name]['three_trip_attempt'][at][key]['value'] for name in ladders]
            midpoint, dj = (a+c)/2, abs(a-c)/2
            scatter[at][key] = {'value': midpoint, 'error': dj, 'inflation_vs_frozen': dj/se,
                                'stage2_sqrt_cpu_sensitivity_h': (dj/midpoint/target_error)**2 *
                                sum(measure_cpus[name]['used'] for name in ladders)*(1+label_fraction)/3600}
            if key in ('X3', 'X10'):
                inv = sum(1/((v['error']/v['value'])**2*measure_cpus[name]['used'])
                          for name, v in zip(ladders, (aa, cc)))
                projection[key+'@'+at] = 1/(target_error**2*inv)
    result_p5 = 2*max(projection.values())*(1+label_fraction)/3600
    assert abs(result_p5-pilot['projection']['required_core_hours']) < 1e-9
    hash_records = original['chains']['files']
    assert all(sha(files[path]) == info['sha256'] for path, info in hash_records.items())
    ladder = json.loads(files['ladder.json'])
    assert all(sha(files[info['continue_from']]) == info['checkpoint_sha256'] for info in ladder['ladders'].values())
    assert sha(files['pilot.json']) == ladder['pilot_sha256'] and sha(files['design_gate.json']) == ladder['design_gate_sha256']
    tracked_freeze = ('design_gate.json', 'design_gate.py', 'pt.py', 'verdicts.py', 'analyze_pilot.py', 'analyze_1a.py')
    token = bytes((111, 114, 120))
    out.update({'targets': targets, 'p5': {'per_ladder_seconds': projection, 'required_h': result_p5,
                'available_h_at_decision': decision_available,
                'archived_at_decision_h': pilot['projection']['available_core_hours'],
                'available_h_final_ledger': available, 'label_fraction': label_fraction},
                'combined': combined, 'delete_ladder_sensitivity': scatter, 'measure_cpus': measure_cpus,
                'retune_cost_ratio': (measure_cpus['P_C']['total']/out['P_C']['mobility']['round_trips']) /
                                     (measure_cpus['P_A']['total']/out['P_A']['mobility']['round_trips']),
                'ledger': {'by_stage_seconds': {s: sum(r['cpu'] for r in ledger if r['label'].startswith(s+':'))
                                                for s in ('1a', '1b', '4')}, 'entries': len(ledger),
                           'peak_chunk_seconds': max(r['cpu'] for r in ledger)},
                'provenance': {'files': len(files), 'chains': len(hash_records),
                               'chain_bytes': sum(len(files[p]) for p in hash_records),
                               'banned_files': [p for p, b in files.items() if token in b.lower() or token in p.lower().encode()],
                               'freeze_by_file': {p: blob(FREEZE, p) == files[p] for p in tracked_freeze},
                               'dates': git('show', '-s', '--format=%H %P %ci', FREEZE, MID, TIP).decode().splitlines(),
                               'stage2_authorized': ladder['stage2_authorized_by_frozen_rule'],
                               'stage2_present': any('/prod_' in p or p == 'results/stage2.json' for p in files)},
                'su3_ward_z': [s1['ward_top']['W1_z'], s1['ward_top']['W2_z']],
                'su4_ward_max_z': max(abs(v[f'W{i}_z']) for w in json.loads(files['results/ward_pilot.json'])['ladders'].values()
                                      for v in w.values() for i in (1, 2))})
    return out


def independent_numbers():
    result = {}
    for run, config in DESIGN['runs'].items():
        parts, labels, metas, hashes = [], [], [], {}
        for file in sorted((HERE/'independent_chains').glob(f'{run}_*.npz')):
            assert not file.name.endswith('.tmp.npz')
            with np.load(file, allow_pickle=False) as z:
                metas.append(json.loads(str(z['metadata'])))
                parts.append({k: z[k] for k in ('observations', 'walkers', 'swaps', 'hmc')})
                labels.extend(z['labels'].tolist())
            hashes[file.name] = sha(file.read_bytes())
        if not parts:
            continue
        assert all(m['config'] == config and m['start_load'] <= 16 and m['chunk_cpu'] < 1800 for m in metas)
        assert metas[0]['start'] == 0 and all(a['end'] == b['start'] for a, b in zip(metas, metas[1:]))
        o, walkers, swaps, hmc = [np.concatenate([p[k] for p in parts]) for k in ('observations', 'walkers', 'swaps', 'hmc')]
        assert len(o) == metas[-1]['end']
        burn = config['burn']
        data = {'sweeps': len(o), 'burn': burn, 'cpu_seconds': metas[-1]['total_cpu'], 'hashes': hashes,
                'chunks': len(parts), 'hmc_acceptance': hmc[burn:].mean(axis=0).tolist(),
                'seed_labels': metas[0]['validated_seed_labels']}
        top = o[burn:, -1]
        if run == 'su3':
            marked = defaultdict(list)
            for s, k, w, p in labels:
                marked[w].append((s, k, p))
            mob = mobility(walkers, np.arange(len(o)), marked, config['starts'], 3, {1, 2, 3})
            by_walker = mob['observed_low_nonirrep_arrivals']
            selected = [s >= by_walker.get(int(w), math.inf) for s, w in enumerate(walkers[:, -1]) if s >= burn]
            durations = [c-a for cycle in mob['trip_history'] for a, b, c in cycle]
            b = max(50, math.ceil(3*np.median(durations))) if durations else len(top)
            data.update({'mobility': mob, 'strict_n': sum(selected),
                         'strict_top': estimate(top[:, :2], top[:, 3], b, selected, truncate=False),
                         'all_top': estimate(top[:, :2], top[:, 3], b, truncate=False),
                         'edge_rb': np.nanmean(np.exp(np.minimum(swaps[burn:], 0.)), axis=0).tolist(),
                         'median_completed_trip_sweeps': float(np.median(durations)) if durations else None})
        else:
            data.update({'estimate': estimate(top[:, :2], top[:, 3], 100 if run=='su4_high' else 500, truncate=False),
                         'label_counts': {p: sum(s >= burn and lab == p for s, _, _, lab in labels)
                                          for p in sorted({lab for _, _, _, lab in labels})}})
            if run == 'su4_high':
                data['block_200'] = estimate(top[:, :2], top[:, 3], 200, truncate=False)
        result[run] = data
    return result


if __name__ == '__main__':
    wait_for_load()
    dump('archive_recomputed.json', archive_numbers(archive()))
    dump('independent_summary.json', independent_numbers())
