"""Check all phase transitions and the previous base list. Run alongside audit_research.py."""
import csv
import json
from collections import Counter
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys

import numpy as np
from replay_conference_inputs import from_graph, from_verma
from replay_marked_progressions import verify_structured_gram, conference_rows
from replay_weight_three import checked_core, MARK
from verify_breakthroughs import prime
from verify_last_seven import NEW, verify_seven

ROOT=Path('results')
SIDES=('rows','columns')
STATUS={'verified_exact','proved_exact','verified_mod512_two_sided','proved_mod512_two_sided'}
MOVED={332:14,428:26,492:14}

def read(name):
    return json.loads((ROOT/name).read_bytes())

def coupling(a,s):
    b,d=s['b'],s['d']
    assert s['repeated_input']==a and s['step']==b*(a-d)-a
    c=s['coupling']
    kind=c['certificate']
    if kind=='integer_matrix_replayed':
        choices=json.loads(Path('data/sources/yum/couplings.json').read_bytes())
        item,=[z for z in choices if (z['b'],z['d'])==(b,d)]
        P=np.asarray(item['P'],dtype=np.int64)
    else:
        if kind=='conference_matrix_replayed':
            Q={66:from_graph,86:from_verma}[b](json.loads(Path(c['data']).read_bytes()))
        else:
            assert kind in ('paley_skew','paley_conference') and c['q']==b-1 and prime(b-1)
            Q=conference_rows(b-1,np.arange(b))
        P=np.kron(Q,[[0,1],[-1,0]]) if d==2 else Q
        P=P.astype(np.int64)
    assert d in (1,2) and P.shape==(b*d,b*d) and np.array_equal(P,-P.T)
    assert np.isin(P,[-1,0,1]).all()
    for X in (P,P.T):
        assert np.array_equal(X@X.T,(b-1)*np.eye(b*d,dtype=int))
        sums=np.abs(X.reshape(b,d,b,d)).sum(axis=3)
        assert (sums==(1-np.eye(b,dtype=int))[:,None,:]).all()
    return dict(b=b,d=d,kind=kind,sha256_int8=sha256(P.astype('i1').tobytes()).hexdigest())

def audit():
    ledger=read('mod512_research_ledger.json')
    with (ROOT/'gap_report.csv').open(encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    bases={int(t['order']):t for t in rows}
    assert len(rows)==len(bases)==ledger['base_count']==1422
    assert ledger['modulus']==512 and ledger['without_mod512_witness_count']==0
    assert not ledger['smallest_without_mod512_witness']
    assert ledger['classes_with_all_bases_locally_proved']==list(range(4,512,8))
    assert Counter(z['status'] for z in rows)==ledger['status_counts']
    assert [r['residue'] for r in ledger['rows']]==list(range(4,512,8))
    assert all(z['status'] in STATUS and int(z['residue'])==n%512 for n,z in bases.items())
    marks={(t['seed_order'],t['step']):t for t in read('marked_progressions.json')}
    required=set()
    methods=Counter()
    proofs=dict(bases)
    old=dict(bases)
    output=[]
    for r in ledger['rows']:
        a=r['residue']
        if a==4:
            assert r['direct']=='J - 2I' and not r['base_count']
            output.append(dict(residue=a,method=r['direct'],base_count=0))
            methods['direct']+=1
            continue
        s=r['selected']
        method=s['method']
        methods[method]+=1
        T=s['T']
        period=s.get('step',s.get('period'))
        assert T>=a and (T-a)%512==0 and period>0 and period%512==0
        pre=list(range(a,T,512))
        assert pre==sorted(n for n in bases if n%512==a)
        assert len(pre)==r['base_count']==s['base_count']
        assert not s['pending_independent_replay'] and not s['without_mod512_witness']
        detail=dict(residue=a,method=method,base_count=len(pre),threshold=T,period=period)
        if method in ('splice','weight_three_enlargement'):
            assert T==a+period
            starts={n%period:n for n in pre}
            if method=='splice':detail['coupling']=coupling(a,s)
            else:
                u,v=s['outer_core'],s['inner_core']
                assert u*v%512==1 and period==4*(u*v-1) and (3*(v+1)-a)%512==0
                for X in (MARK,MARK.T):assert np.array_equal(X@X.T,3*np.eye(4))
                detail['cores']=[checked_core(q)[1] for q in (u,v)]
        else:
            starts={int(k):h for k,h in s['phase_seeds'].items()}
            if method=='marked_progression_cover':
                required.update((h,period) for h in starts.values())
            else:
                assert method in ('direct_inflation_cover','conference_progression_cover','corner_progression_cover')
                cert,=[x for x in json.loads(Path(s['replay']).read_bytes()) if x['residue']==a]
                assert cert['period']==period and cert['certificate']['phase_seeds']==s['phase_seeds']
                assert cert['certificate']['T']==T
                for side in SIDES:
                    evidence=cert['certificate'][side]
                    if method!='corner_progression_cover':assert str(period) in evidence
                    else:assert evidence['shift_count']==cert['template']['p']
                if method=='corner_progression_cover':
                    for j,h in starts.items():
                        v=cert['seeds'][str(j)]
                        assert v['status'] in STATUS and v['order']==h
                        proofs[h]=v
                    if a in MOVED:
                        for n in range(a,a+512*MOVED[a],512):
                            assert n not in old and starts[n%period]==n
                            old[n]=proofs[n]
        # First target in each class at or above T must be reachable.
        # Every later target takes one additional iteration of the very same step.
        assert set(starts)=={n%period for n in range(T,T+period,512)}
        for n in range(T,T+period,512):
            h=starts[n%period]
            assert a<=h<=n and (n-h)%period==0 and h%512==a
        if 'phase_seeds' in s:
            assert T==max(a,max(starts.values())-period+512)
        detail['starts_in_target_order']=[starts[n%period] for n in range(T,T+period,512)]
        output.append(detail)
    for n,t in proofs.items():
        if t['source'].endswith('marked_progressions.json'):
            h,s=int(t['proof_seed_order']),int(t['proof_step'])
            assert n>h and (n-h)%s==0
            required.add((h,s))
    assert len(old)==1476 and all(v['status'] in STATUS for v in old.values())
    assert set(NEW)<=old.keys()
    seven=verify_seven(old)
    print('replaying',len(required),'used marked steps',flush=True)
    for h,s in sorted(required):
        report=verify_structured_gram(marks[h,s],[h+s])
        assert all(report[side]['mod512'] for side in SIDES)
    # Preserve the checkpoint's order list even where the updated threshold
    # makes a previous finite base an explicit start of a progression.
    stream=StringIO()
    fields=list(rows[0])+['role','new_witness']
    writer=csv.DictWriter(stream,fieldnames=fields,lineterminator='\n',extrasaction='ignore')
    writer.writeheader()
    for n,v in sorted(old.items()):
        writer.writerow({**v,'order':n,'residue':n%512,'new_witness':int(n in NEW),
                         'role':'finite_base' if n in bases else 'corner_phase_start'})
    previous=stream.getvalue().encode()
    totals={side:sum(v[side]['pairs'] for v in seven.values()) for side in SIDES}
    return previous,dict(previous_csv_sha256=sha256(previous).hexdigest(),method_counts=methods,classes=len(output),finite_bases=len(bases),
                statuses=ledger['status_counts'],moved_to_phase_starts=sorted(old.keys()-bases.keys()),
                previous_base_count=len(old),previous_base_statuses=Counter(t['status'] for t in old.values()),
                previously_missing=list(NEW),seven=seven,pair_totals=totals,used_marks=len(required),
                all_phases=sum(len(x.get('starts_in_target_order',[])) for x in output),
                ledger_sha256=sha256((ROOT/'mod512_research_ledger.json').read_bytes()).hexdigest(),
                csv_sha256=sha256((ROOT/'gap_report.csv').read_bytes()).hexdigest(),residues=output)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    previous,report=audit()
    csv_file=ROOT/'checkpoint_1476_20261218.csv'
    if '--write' in sys.argv:csv_file.write_bytes(previous)
    else:assert previous==csv_file.read_bytes()
    data=(json.dumps(report,indent=2,ensure_ascii=False)+'\n').encode()
    file=ROOT/'finite_coverage_20261218.json'
    if '--write' in sys.argv:file.write_bytes(data)
    else:assert data==file.read_bytes()
    print(report['classes'],report['finite_bases'],report['previous_base_count'],report['pair_totals'])
