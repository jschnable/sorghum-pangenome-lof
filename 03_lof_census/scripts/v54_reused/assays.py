"""Assay-to-event-set relationships; shared junction evidence never merges DNA IDs."""
import collections
from common import stable_id
from lofcore import rc

def window_keys(w,k=31):
    out=set()
    for start in range(w['hi']-k+1,w['lo']+1):
        if w['lo']==w['hi'] and (start>=w['lo'] or start+k<=w['lo']):continue
        j=start-w['start'];s=w['seq'][j:j+k]
        if j>=0 and len(s)==k and not set(s)-set('ACGT'):out.add(min(s,rc(s)))
    return out

def family_policy(events):
    statuses={e['homopolymer_status'] for e in events}
    status='unknown' if statuses & {'unknown','partially_verified_unknown_carriers'} else 'verified' if 'verified' in statuses else 'not_applicable'
    runs=[e['hp_long'] for e in events if e['hp_long'] is not None]
    return status,max(runs) if runs else None

def build(events,windows,assemblies,prone):
    byid={e['event_id']:e for e in events};bywindow=collections.defaultdict(list)
    for w in windows:bywindow[w['event_id']].append(w)
    keys={eid:set().union(*(window_keys(w) for w in ws if w['role']=='ALT')) for eid,ws in bywindow.items()}
    groups=collections.defaultdict(set)
    for e in events:
        if e.get('is_indel') and len(e['alt'])>=30:
            for side,junction,position in [('L',e['alt'][:20],e['pos0']),('R',e['alt'][-20:],e['pos0']+len(e['ref']))]:
                groups[e['gene'],e['donor'],e['chr'],side,position,junction].add(e['event_id'])
    # Stop-loss haplotypes may overlap by a private nucleotide difference. The
    # family is defined by identical direct 31-mers, not by shared consequence.
    stop=[e for e in events if e['functional_consequence']=='stop_lost']
    for i,a in enumerate(stop):
        for b in stop[i+1:]:
            if abs(a['pos0']-b['pos0'])<=31 and len(keys.get(a['event_id'],set())&keys.get(b['event_id'],set()))>=3:
                groups['stop_junction',a['event_id'],b['event_id']].update([a['event_id'],b['event_id']])
    families=sorted({tuple(sorted(m)) for m in groups.values() if len(m)>1})
    families=[m for m in families if not any(set(m)<set(other) for other in families)]
    assays=[];extra=[]
    sibling=collections.defaultdict(set)
    for members in families:
        shared=set.intersection(*(keys.get(x,set()) for x in members))
        if len(shared)<3:continue
        for x in members:sibling[x].update(y for y in members if y!=x)
        es=[byid[x] for x in members];car=set().union(*(set(e['carriers']) for e in es));non=set.intersection(*(set(e['noncarriers']) for e in es))-car
        aid=stable_id(es[0]['gene']+':A',('shared_junction',members,sorted(shared)))
        categories={e['functional_category'] for e in es}
        category=next(iter(categories)) if len(categories)==1 else 'functionally_uncertain'
        hp_status,hp_long=family_policy(es)
        assay=dict(assay_id=aid,event_id=aid,gene=es[0]['gene'],member_event_ids=list(members),resolution='shared_junction_subtype_unresolved',
            carriers=sorted(car),noncarriers=sorted(non),uncertain=sorted(set(assemblies)-car-non),
            allowed_alt_kmers=sorted(shared),subtype_exclusion_carriers=[],n_carriers_nonprone=len(car-set(prone)),
            type='junction_family',functional_category=category,functional_consequence='junction_family',
            large_insertion=any(e['large_insertion'] for e in es),is_indel=any(e['is_indel'] for e in es),
            homopolymer_status=hp_status,hp_long=hp_long,flags=sorted({'subtype_unresolved'}|{f for e in es for f in e['flags']}|({'majority_event'} if len(car)>len(assemblies)/2 else set())),
            functional_carrier_exceptions=sorted({a for e in es for a in e.get('functional_carrier_exceptions',[])}),
            consequence_ids=sorted({e['consequence_id'] for e in es}),component_ids=sorted({e['component_id'] for e in es}))
        assays.append(assay)
        for eid in members:
            for w in bywindow[eid]:
                if w['role']=='ALT' or w['assembly'] in non:extra.append(dict(w,event_id=aid,member_source=eid))
    for e in events:
        eid=e['event_id'];other=set().union(*(set(byid[x]['carriers']) for x in sibling[eid]))-set(e['carriers']) if sibling[eid] else set()
        non=set(e['noncarriers'])-other
        assays.append(dict(assay_id=eid,event_id=eid,gene=e['gene'],member_event_ids=[eid],resolution='exact',
            carriers=e['carriers'],noncarriers=sorted(non),uncertain=sorted(set(e['uncertain'])|other),
            subtype_exclusion_carriers=sorted(other),allowed_alt_kmers=None,n_carriers_nonprone=e['n_carriers_nonprone'],
            functional_carrier_exceptions=e.get('functional_carrier_exceptions',[]),type=e['type'],functional_category=e['functional_category'],functional_consequence=e['functional_consequence'],
            large_insertion=e['large_insertion'],is_indel=e['is_indel'],homopolymer_status=e['homopolymer_status'],hp_long=e['hp_long'],flags=e['flags'],
            consequence_ids=[e['consequence_id']],component_ids=[e['component_id']]))
        e['assay_ids']=[a['assay_id'] for a in assays if eid in a['member_event_ids']]
    amap={a['assay_id']:a for a in assays}
    # B-results-97 (fix of B-91): synthetic ALT windows (an error-prone-only event applied to the donor) are kept although
    # their label (the donor) is never a carrier
    eligible=[w for w in windows+extra if (w['role']=='ALT' and w.get('synthetic')) or w['assembly'] in amap[w['event_id']]['carriers' if w['role']=='ALT' else 'noncarriers']]
    return sorted(assays,key=lambda x:x['assay_id']),eligible

def conservative_components(assays):
    """Co-occurrence plus shared assay resolution, counting only, once per unit."""
    parent={a['assay_id']:a['assay_id'] for a in assays};seen={}
    def find(x):
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    for a in assays:
        for token in [('event',x) for x in a['member_event_ids']]+[('component',x) for x in a['component_ids']]:
            if token in seen:
                x,y=find(a['assay_id']),find(seen[token]);parent[max(x,y)]=min(x,y)
            else:seen[token]=a['assay_id']
    groups=collections.defaultdict(list)
    for a in assays:groups[find(a['assay_id'])].append(a['assay_id'])
    return list(groups.values())
