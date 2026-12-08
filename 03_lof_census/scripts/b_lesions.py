"""B-results-94 (James 2026-10-27): a lesion is a site, not an exact sequence.

Events (exact sequence edits) of the same unit, the same b_class and the same site are ONE lesion, whatever the inserted
sequence or length (no sequence or length test). Site: exon_deletion -> the deleted template exon (event 'exon', template
aa interval); splice_site -> the intron(s) hit (the set of template aa positions q of the event's splice_hits; the donor and
acceptor sites of one intron share q); gene_absent -> the unit; every other class -> pos0 (donor coordinate).
lesion_id = '<unit>:L' + sha1(b_class|site)[:20] (stable across runs for the same site).
"""
import collections
import hashlib

def site(e):
    b = e['b_class']
    if b == 'gene_absent':
        return 'unit'
    if b == 'exon_deletion' and e.get('exon'):
        return 'exon:%d-%d' % tuple(e['exon'][:2])
    if b == 'splice_site' and e.get('splice_hits'):
        return 'intron_q:' + ','.join(str(q) for q in sorted({int(h['q']) for h in e['splice_hits']}))
    return 'pos0:%s' % e['pos0']

def lesion_id(unit, b_class, s):
    return unit + ':L' + hashlib.sha1(f'{b_class}|{s}'.encode()).hexdigest()[:20]

def group(events):
    """events: iterable of run event dicts (calls/events.*.jsonl.gz). Returns (event_id -> lesion_id, lesion_id -> lesion)."""
    by = collections.defaultdict(list)
    for e in events:
        by[(e['unit'], e['b_class'], site(e))].append(e)
    ev2l = {}; les = {}
    for (unit, b, s), mem in sorted(by.items()):
        lid = lesion_id(unit, b, s)
        car = sorted(set().union(*[set(e.get('carriers', [])) for e in mem]))
        mem = sorted(mem, key=lambda e: e['event_id'])
        les[lid] = dict(lesion_id=lid, unit=unit, b_class=b, site=s, member_event_ids=[e['event_id'] for e in mem], n_members=len(mem),
                        carriers=car, n_carriers=len(car),
                        pos0_min=min(int(e['pos0']) for e in mem), pos0_max=max(int(e['pos0']) for e in mem),
                        span=[(int(e['pos0']), int(e['pos0']) + max(1, len(e['ref']))) for e in mem])
        for e in mem:
            ev2l[e['event_id']] = lid
    return ev2l, les

def supported_assays_by_event(assays):
    """C-2 (James, BUILD_C_BRIEF item 2; B-results-90/97/102): event_id -> supported assay ids that contain it. assays: iterable
    of (assay_id, member_event_ids, supported). An event's own assay and every error-prone-only cluster assay containing it
    (a cluster assay lists the cluster members in member_event_ids) both count."""
    out = collections.defaultdict(list)
    for aid, mem, sup in assays:
        if sup:
            for x in mem:
                out[x].append(aid)
    return out
