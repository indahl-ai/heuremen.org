# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import os, sys, json, math, datetime
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); H = os.path.expanduser('~/repo/')
D4 = H + 'parallax/darkwave_disco/pack/data/rigetti_20261004/'
DEVICE = 'arn:aws:braket:us-west-1::device/qpu/rigetti/Cepheus-1-108Q'; PT, PS, GUARD = 0.30, 0.000425, 150.0
LIT = [7, 22, 27, 57, 62, 72, 104]; NS = [1, 2, 3, 4, 6, 8]; ARMS = ['ON', 'OFF', 'DET', 'OFF2']; WAITS = [0, 1.5, 3, 4.5, 6, 7.5, 9, 12, 15, 18]; HOLDOUT = [4.5, 7.5]
TONE, RING, AMP, CLOCK_SHIFT, SHOTS, SEED = 1.0, 0.5, 0.045, 100e3, 2700, 2026122201
EDGES = [tuple(e) for e in json.load(open(D4 + 'cepheus_edges.json'))['edges']]
def links():
    adj = {}
    for a, b in EDGES: adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
    d = {q: 0 for q in LIT}; fr = list(LIT)
    while fr:
        nx = []
        for q in fr:
            for n in adj.get(q, ()):
                if n not in d: d[n] = d[q] + 1; nx.append(n)
        fr = nx
    return d
SPECT = sorted(q for q, k in links().items() if 1 <= k <= 3)
def ns(us): return float(f'{int(round(us * 1000 / 4)) * 4}e-9')
def circuits(dev):
    from braket.circuits import Circuit
    from braket.pulse import PulseSequence, ConstantWaveform
    qs = sorted(int(q) for q in dev.properties.paradigm.connectivity.connectivityGraph); cl = [q for q in qs if q not in LIT]
    assert set(LIT) <= set(qs), 'a lit qubit is gone'
    ro = {q: dev.frames[f'Transmon_{q}_readout_tx'] for q in LIT}; fr = {q: dev.frames[f'Transmon_{q}_charge_tx_f12'] for q in qs}; ch = {q: dev.frames[f'Transmon_{q}_charge_tx'] for q in cl}
    allf = list(ro.values()) + list(fr.values()) + list(ch.values())
    every = np.array([v.frequency for k, v in dev.frames.items() if k.endswith('_readout_tx')]); det = {}; clear = {}
    for q in LIT:
        cands = [s * m * 1e6 for s in (1, -1) for m in np.arange(10, 60.01, .25)]
        best = max(cands, key=lambda d: np.abs(every - (ro[q].frequency + d)).min()); det[q] = float(best); clear[q] = float(np.abs(every - (ro[q].frequency + best)).min())
    def wait(c, us):
        if us <= 0: return
        ps = PulseSequence()
        for q in qs: ps = ps.delay(fr[q], ns(us))
        c.pulse_gate(qs, ps)
    def slot(c, arm):
        ps = PulseSequence().barrier(allf)
        for q in LIT:
            if arm == 'DET': ps = ps.shift_frequency(ro[q], det[q])
        for q in LIT: ps = ps.play(ro[q], ConstantWaveform(TONE * 1e-6, AMP)) if arm in ('ON', 'DET') else ps.delay(ro[q], TONE * 1e-6)
        for q in LIT:
            if arm == 'DET': ps = ps.shift_frequency(ro[q], -det[q])
        ps = ps.delay(list(fr.values()) + list(ch.values()), TONE * 1e-6).barrier(allf)
        c.pulse_gate(qs, ps); wait(c, RING)
    def circ(kind, arm, x, hand):
        c = Circuit()
        for q in qs: c.rz(q, 0.0)
        ps = PulseSequence()
        for q in cl: ps = ps.shift_frequency(ch[q], CLOCK_SHIFT)
        c.pulse_gate(cl, ps)
        for q in LIT: c.rx(q, math.pi)
        for q in cl: c.rx(q, math.pi / 2)
        if kind == 'tone':
            for _ in range(x): slot(c, arm)
        else: wait(c, x)
        if hand == 'Y':
            for q in cl: c.rz(q, math.pi / 2)
        for q in cl: c.rx(q, math.pi / 2)
        out = Circuit().add_verbatim_box(c)
        for q in qs: out.measure(q)
        return out
    def ref(bit):
        c = Circuit()
        for q in qs: c.rz(q, 0.0)
        if bit:
            for q in qs: c.rx(q, math.pi)
        out = Circuit().add_verbatim_box(c)
        for q in qs: out.measure(q)
        return out
    items = [(['tone', a, n, h], circ('tone', a, n, h)) for a in ARMS for n in NS for h in 'XY'] + [(['wait', '-', w, h], circ('wait', '-', w, h)) for w in WAITS for h in 'XY'] + [(['ref', '-', b, '-'], ref(b)) for b in (0, 1)]
    items = [items[i] for i in np.random.default_rng(SEED).permutation(len(items))]
    return qs, items, det, clear
def main(m):
    import boto3
    from braket.aws import AwsDevice, AwsSession, AwsQuantumTask
    from braket.program_sets import ProgramSet
    S = boto3.Session(profile_name='heuremen', region_name='us-west-1'); ss = AwsSession(S); SF = os.path.join(HERE, 'sent.json')
    if m == 'collect':
        J = json.load(open(SF)); t = AwsQuantumTask(J['task'], aws_session=ss); st = t.state(); print(st)
        if st != 'COMPLETED': print(t.metadata().get('failureReason', '')); return
        R = t.result(); assert len(R) == len(J['tags'])
        arrs = {}; mq = None
        for tag, r in zip(J['tags'], R):
            e = r[0]; arrs[json.dumps(tag)] = np.array(e.measurements, np.uint8); mq = [int(q) for q in e.measured_qubits]
        np.savez_compressed(os.path.join(HERE, 'tone8.npz'), **arrs); json.dump(dict(measured_qubits=mq, metadata=str(t.result().task_metadata)), open(os.path.join(HERE, 'meta.json'), 'w'))
        try: open(os.path.join(HERE, 'compiled.txt'), 'w').write('\n\n'.join(str(r[0].additional_metadata) for r in R)[:4_000_000])
        except Exception as ex: print('compiled schedule not returned:', type(ex).__name__)
        print('saved', len(arrs), 'arms'); return
    dev = AwsDevice(DEVICE, aws_session=ss); qs, items, det, clear = circuits(dev); shots = SHOTS * len(items); cost = PT + shots * PS
    price = dev.properties.service.deviceCost.price
    print(f'{len(items)} circuits x {SHOTS} = {shots} shots; est ${cost:.2f} (guard ${GUARD:.0f}); price {price}; device {dev.status}; spectators {len([q for q in SPECT if q in qs])}; slot laid {TONE + RING} us')
    print('missed-tone shift MHz / clearance MHz:', {q: (round(det[q] / 1e6, 2), round(clear[q] / 1e6, 2)) for q in LIT})
    assert cost <= GUARD and abs(price - PS) < 1e-9 and shots <= 200000 and len(items) <= 100
    pset = ProgramSet([c for _, c in items]); pset.to_ir(); print('program set serializes')
    if m == 'send':
        if os.path.exists(SF): sys.exit('already sent')
        today = datetime.date.today(); tomorrow = datetime.datetime.now(datetime.timezone.utc).date() + datetime.timedelta(1)
        bill = S.client('ce', region_name='us-east-1').get_cost_and_usage(TimePeriod={'Start': f'{tomorrow.year}-{tomorrow.month:02d}-01', 'End': str(tomorrow)}, Granularity='MONTHLY', Metrics=['UnblendedCost'], GroupBy=[{'Type': 'DIMENSION', 'Key': 'SERVICE'}])
        g = {x['Keys'][0]: float(x['Metrics']['UnblendedCost']['Amount']) for p in bill['ResultsByTime'] for x in p['Groups']}
        print(f'WHOLE AWS BILL this month ${sum(g.values()):.2f}:', {k: round(v, 2) for k, v in g.items() if v >= .01}, f'-> after this run about ${sum(g.values()) + cost:.2f}')
        if dev.status != 'ONLINE': sys.exit(f'NOT SENT: device {dev.status}')
        tags = [t for t, _ in items]; json.dump(dict(task='SENDING', tags=tags), open(SF, 'w'))
        q = dev.run(pset, shots=shots, disable_qubit_rewiring=True, s3_destination_folder=('amazon-braket-us-west-1-%s' % ss.account_id, 'tasks'))
        json.dump(dict(task=q.id, tags=tags, sent=datetime.datetime.now(datetime.timezone.utc).isoformat()), open(SF, 'w')); print('SENT', q.id.split('/')[-1])
if __name__ == '__main__': main(sys.argv[1])
