#!/usr/bin/env python3
"""Build normalized sequence events, complete status sets, consequences and components.

All assembly nucleotide edits are collected before LoF eligibility is considered.
An upstream lesion therefore cannot hide a downstream sequence carrier. Unmapped
or different local alleles are explicit unknowns, never REF design sources.
"""
import argparse
import collections
import gzip
import json
import sqlite3
import zlib
from pathlib import Path
import config as C
from common import read_json, write_json, write_tsv, stable_id, complete, require_compute
from sequence import alignment, genomic_edit, forward_interval, normalize, event_effect, reconstruct_hp, contiguous
import lofcore as L
import edlib
from molecular import describe
from functional import assess
from reconstruction import genomic_candidates, genomic_reference_interval, adjudicate_local_allele

def load_locus(db, gene):
    row=db.execute('SELECT record FROM loci WHERE gene=?',(gene,)).fetchone()
    if row is None: raise ValueError(f'Missing locus {gene}')
    return json.loads(zlib.decompress(row[0]))

def choose_donor(loci, protein, prone):
    def rank(item):
        a,l=item; k=l['classification'];r=l['raw']
        p=L.tr(l['cds']); first=p.find('*'); first=len(p) if first<0 else first
        return (not k['intact_strict'],not (a=='BTx623'),abs(first-len(protein)),a)
    usable=[(a,l) for a,l in loci.items() if a not in prone and 'cds' in l and l['raw']['qs']==0 and
            l['classification']['intact_strict']]
    if not usable: return None
    return min(usable,key=rank)[0]

def instance(locus, lo, hi, alt, ref, donor_strand):
    """Own-assembly normalized edit; bases are always on assembly forward strand."""
    if locus['strand']!=donor_strand: ref,alt=L.rc(ref),L.rc(alt)
    seq=locus['genomic'];off=lo-locus['lo']
    if seq[off:off+(hi-lo)]!=alt: return None
    virtual=seq[:off]+ref+seq[off+len(alt):]
    p,r,a=normalize(virtual,off,ref,alt)
    if seq[p:p+len(a)]!=a: return None
    return dict(assembly=locus['asm'],chr=locus['chr'],strand=locus['strand'],pos0=locus['lo']+p,
                end0=locus['lo']+p+len(a),ref=r,alt=a)

def project_site(donor, locus, aln, event):
    iv = _project_cds_site(donor,locus,aln,event)
    return iv if iv is not None else genomic_reference_interval(donor,locus,event)

def _project_cds_site(donor, locus, aln, event):
    """Get a reference-matching non-carrier interval from aligned flanking bases."""
    if event.get('source_kind')=='splice':
        matches=[i for i in locus['introns'] if abs(i[0]-event['junction_q'])<=C.NOVEL_INTRON_TOL and i[1]==event['phase']]
        if len(matches)!=1:return None
        intron=matches[0];g0,g1=intron[5:7]
        anchor=g0 if event['junction']=='donor' else g1
        lo=anchor if (locus['strand']=='+' and event['junction']=='donor') or (locus['strand']=='-' and event['junction']=='acceptor') else anchor-1
        off=event['junction_offset'] if locus['strand']==donor['strand'] else 2-event['junction_offset']-len(event['ref'])
        lo+=off;hi=lo+len(event['ref'])
        expected=event['ref'] if locus['strand']==donor['strand'] else L.rc(event['ref'])
        observed=locus['genomic'][lo-locus['lo']:hi-locus['lo']]
        return (lo,hi) if observed==expected else None
    if aln is None: return None
    pos,ref,alt=event['pos0'],event['ref'],event['alt']
    inv={g:i for i,g in enumerate(donor['cds_coords'])}
    if donor['strand']=='+':
        left,right=inv.get(pos-1),inv.get(pos+len(ref))
    else:
        left,right=inv.get(pos+len(ref)),inv.get(pos-1)
    if left is None or right is None or left>=right: return None
    am=aln['mapping'];a,b=am.get(left),am.get(right)
    if a is None or b is None or a>=b: return None
    ac=donor['cds'][left]+donor['cds'][right]
    if locus['cds'][a]+locus['cds'][b]!=ac: return None
    observed=locus['cds'][a+1:b]
    expected=ref if donor['strand']=='+' else L.rc(ref)
    if observed!=expected: return None
    # Adjacency must hold in genomic space, including the flanking bases.
    cc=locus['cds_coords'][a:b+1]
    if len(cc)!=len(expected)+2 or not contiguous(cc):return None
    iv=forward_interval(locus['cds_coords'],a+1,b-a-1)
    if iv is None:return None
    expected_forward=ref if locus['strand']==donor['strand'] else L.rc(ref)
    observed_genomic=locus['genomic'][iv[0]-locus['lo']:iv[1]-locus['lo']]
    return iv if observed_genomic==expected_forward else None

def window(locus, iv, role, event_id):
    """Up to two exact breakpoint windows; retained sequence is forward-strand."""
    lo,hi=iv; sites=[(lo,hi)] if hi-lo<=3 else [(lo,lo),(hi,hi)]
    out=[]
    for j,(a,b) in enumerate(sites):
        start=max(locus['lo'],a-C.K+1);end=min(locus['hi'],b+C.K-1)
        out.append(dict(event_id=event_id,role=role,assembly=locus['asm'],site=j,chr=locus['chr'],strand=locus['strand'],
                        lo=a,hi=b,start=start,seq=locus['genomic'][start-locus['lo']:end-locus['lo']]))
    return out

def primary_match(locus, q, typ):
    les=[x for x in locus['classification']['lesions'] if x['lof']]
    families={'frameshift':{'frameshift','frameshift_compensated'},'stop_gained':{'stop_gained','CDS_insertion_stop'},
              'inframe_deletion':{'inframe_deletion'},'start_lost':{'start_lost'},'splice_site':{'splice_site'}}
    return any(x['type'] in families.get(typ,{typ}) and abs(x['q']-q)<=4 for x in les)

def structural_candidates(donor,locus,info):
    """Reconstruct exact SV alleles between independently aligned genomic anchors.

    Miniprot's intron is a proposal, not the insertion boundary. Its flanks can
    contain extra TE bases or target-site duplications; use outer homologous
    anchors and nucleotide alignment to recover the complete genomic operation.
    """
    target=donor['genomic']
    oriented=locus['genomic'] if locus['strand']==donor['strand'] else L.rc(locus['genomic'])
    def own_interval(a,b):
        return (locus['lo']+a,locus['lo']+b) if locus['strand']==donor['strand'] else (locus['hi']-b,locus['hi']-a)
    invq={gp:q for gp,q in zip(donor['cds_coords'],donor['cds_q'])}
    for q,ph,n,d,ac,g0,g1 in locus['introns']:
        if n<C.NOVEL_INTRON_MIN or any(abs(i[0]-q)<=C.NOVEL_INTRON_TOL for i in info['introns']):continue
        low,high=min(g0,g1),max(g0,g1)+1
        lo,hi=(low-locus['lo'],high-locus['lo']) if locus['strand']==donor['strand'] else (locus['hi']-high,locus['hi']-low)
        dp=donor['qmap'].get(str(q),donor['qmap'].get(q))
        if dp is None:continue
        center=dp-donor['lo'];w0=max(0,center-600);w1=min(len(target),center+600)
        target_window=target[w0:w1]
        anchors=[]
        for side in ('left','right'):
            hits=[]
            for distance in (64,96,160,256,512,1024,2048,4096,8192):
                start=lo-distance if side=='left' else hi+distance-40
                if start<0 or start+40>len(oriented):continue
                query=oriented[start:start+40]
                al=edlib.align(query,target_window,mode='HW',task='path',k=4)
                if al['editDistance']<0 or len(al['locations'])!=1:continue
                a,b=al['locations'][0]
                hits.append((start,w0+a,w0+b+1,al['editDistance']))
                if len(hits)>=2:break
            anchors.append(hits)
        pairs=[(left,right) for left in anchors[0] for right in anchors[1] if left[1]<right[1] and left[0]<lo and right[0]+40>hi]
        if not pairs:continue
        left,right=min(pairs,key=lambda pair:(pair[0][3]+pair[1][3],pair[1][0]-pair[0][0]))
        a0,a1=left[0],right[0]+40;r0,r1=left[1],right[2]
        al=alignment(target[r0:r1],oriented[a0:a1],affine=True)
        for rp,r,alt,ap in al['edits']:
            if len(alt)-len(r)<C.NOVEL_INTRON_MIN:continue
            # The reconstructed insertion must explain the proposed intron.
            start=a0+ap;end=start+len(alt)
            if max(0,min(end,hi)-max(start,lo))<.8*(hi-lo):continue
            p,rr,aa=normalize(target,r0+rp,r,alt)
            nearby=[(abs(gp-(p+donor['lo'])),qq) for gp,qq in invq.items() if abs(gp-(p+donor['lo']))<=9]
            eq=min(nearby)[1] if nearby else q
            delta=len(aa)-len(rr)
            typ='CDS_insertion_large' if delta>=C.NOVEL_INTRON_SV_MIN else ('novel_intron' if (d,ac) in C.CANON_SPLICE else 'CDS_insertion')
            yield dict(pos0=p+donor['lo'],ref=rr,alt=aa,type=typ,q=eq,frac_lost=(1-eq/info['qlen']) if typ=='CDS_insertion' else 0.0,
                       stop_q=None,structural=True,canonical_splice=(d,ac) in C.CANON_SPLICE,splice_pair=d+'-'+ac,
                       miniprot_intron_nt=n,genomic_insertion_nt=delta),own_interval(start,end),r,alt


def splice_candidates(donor,locus,info):
    for q,phase,ln,d,ac,g0,g1 in locus['introns']:
        matches=[i for i in donor['introns'] if abs(i[0]-q)<=C.NOVEL_INTRON_TOL and i[1]==phase]
        if len(matches)!=1:continue
        di=matches[0]
        if (di[3],di[4]) not in C.CANON_SPLICE:continue
        for junction,anchor,danchor,bases,dbases in [('donor',g0,di[5],d,di[3]),('acceptor',g1,di[6],ac,di[4])]:
            if bases==dbases:continue
            plus_side=lambda strand:(strand=='+' and junction=='donor') or (strand=='-' and junction=='acceptor')
            lo=anchor if plus_side(locus['strand']) else anchor-1
            dlo=danchor if plus_side(donor['strand']) else danchor-1
            dr=dbases if donor['strand']=='+' else L.rc(dbases)
            da=bases if donor['strand']=='+' else L.rc(bases)
            p,r,a=normalize(donor['genomic'],dlo-donor['lo'],dr,da)
            # Trim equal dinucleotide flanks in each assembly's own orientation.
            offset=p+donor['lo']-dlo
            own_offset=offset if donor['strand']==locus['strand'] else 2-offset-len(a)
            e=dict(pos0=p+donor['lo'],ref=r,alt=a,type='splice_site',q=di[0],frac_lost=1-di[0]/info['qlen'],stop_q=None,
                   structural=False,canonical_splice=False,source_kind='splice',junction=junction,junction_q=di[0],phase=phase,junction_offset=offset)
            yield e,(lo+own_offset,lo+own_offset+len(a)),(d,ac) not in C.CANON_SPLICE

def verify_genomic_event(donor,locus,event,own,pad=C.LOCAL_GENOMIC_PAD):
    """CDS/junction projections must reproduce the exact local genomic operation.

    Shifted splice boundaries and divergent terminal CDS alignments can otherwise
    invent substitutions or deletions. Nonhomologous flanks remain unresolved.
    """
    p=event['pos0']-donor['lo'];a=own['pos0']-locus['lo']
    carrier=locus['genomic'];virtual=carrier[:a]+own['ref']+carrier[a+len(own['alt']):]
    if donor['strand']!=locus['strand']:
        a=len(virtual)-a-len(own['ref']);virtual=L.rc(virtual);carrier=L.rc(carrier)
        a,_,_=normalize(virtual,a,L.rc(own['ref']),L.rc(own['alt']))
    rs=donor['genomic'][max(0,p-pad):p+len(event['ref'])+pad]
    al=carrier[max(0,a-pad):a+len(own['alt'])+pad]
    expected=normalize(rs,min(pad,p),event['ref'],event['alt'])
    edits=alignment(rs,al,affine=True)['edits']
    normalized=[normalize(rs,rp,r,alt) for rp,r,alt,ap in edits]
    other_edits=sum(max(len(r),len(a)) for p,r,a in normalized if (p,r,a)!=expected)
    if expected in normalized and other_edits<=C.LOCAL_MAX_OTHER_EDITS:return True
    # A bounded complex replacement can have multiple equally optimal edit paths.
    # Verify its complete haplotype, including both flanks and exact ALT bases.
    if event['ref'] and event['alt'] and max(len(event['ref']),len(event['alt']))>=30:
        ep,er,ea=expected;predicted=rs[:ep]+ea+rs[ep+len(er):]
        residual=alignment(predicted,al,affine=True)
        return residual['distance']<=C.LOCAL_MAX_OTHER_EDITS and all(
            rp+len(r)<=ep or rp>=ep+len(ea) for rp,r,aa,ap in residual['edits'])
    return False


def overlapping_operations(a,b):
    """Different verified alleles whose donor operations overlap are competitors."""
    if (a['pos0'],a['ref'],a['alt'])==(b['pos0'],b['ref'],b['alt']):return False
    if a['pos0']==b['pos0']:return True
    return bool(a['ref'] and b['ref'] and max(a['pos0'],b['pos0'])<min(a['pos0']+len(a['ref']),b['pos0']+len(b['ref'])))

def gene_events(gene,ref,loci,manifest):
    prone=set(manifest['prone']);asm=manifest['assemblies']
    donor_name=choose_donor(loci,ref['protein'],prone)
    raw_calls=[]
    for a,l in loci.items():
        k=l['classification'];r=l['raw']
        raw_calls.append(dict(gene=gene,assembly=a,status=r['status'],state=k['state'],intact_strict=int(k['intact_strict']),
                              flags=r.get('flags',[]),lesions=k['lesions'],donor=donor_name or '',reference=ref['query'],
                              trimmed_start_rescued=int(0<r.get('qs',0)<=3 and r.get('resc_up',-1)==r.get('qs') and k.get('start_ok',False))))
    if donor_name is None:
        from reference_tiers import qualify
        qualify(gene,ref,[],loci,prone,manifest.get("model_evidence"))
        return [],[],raw_calls,[dict(gene=gene,reason='no_strict_intact_nucleotide_donor',assembly='all')]
    donor=loci[donor_name];length=len(ref['protein'])
    events={};all_edits={};alignments={};unresolved=[]
    def add(a,l,e,iv,primary,raw_ref=None,raw_alt=None):
        key=(gene,donor_name,donor['chr'],e['pos0'],e['ref'],e['alt'])
        eid=stable_id(gene+':E',key)
        own=instance(l,*iv,e['alt'] if raw_alt is None else raw_alt,e['ref'] if raw_ref is None else raw_ref,donor['strand'])
        if own is None: return
        if eid not in events:
            events[eid]=dict(e,event_id=eid,gene=gene,reference=ref['query'],donor=donor_name,chr=donor['chr'],strand=donor['strand'],
                             instances={},primary_carriers=[],flags=[])
        events[eid]['instances'][a]=own
        if primary: events[eid]['primary_carriers'].append(a)
        all_edits.setdefault(a,set()).add(eid)
    for a,l in loci.items():
        if 'cds' not in l: alignments[a]=None;continue
        reconstructed=list(structural_candidates(donor,l,ref['info']))
        reconstructed+=list(genomic_candidates(donor,l,length))
        for e,iv,raw_ref,raw_alt in reconstructed:
            add(a,l,e,iv,e['type']=='CDS_insertion' or primary_match(l,e['q'],e['type']),raw_ref,raw_alt)
        for q,phase,n,d,ac,g0,g1 in l['introns']:
            if n>=C.NOVEL_INTRON_SV_MIN and not any(abs(i[0]-q)<=C.NOVEL_INTRON_TOL for i in ref['info']['introns']) and not any(abs(e['q']-q)<=4 for e,*_ in reconstructed):
                unresolved.append(dict(gene=gene,assembly=a,reason='structural_proposal_without_verified_homologous_flanks',
                    q=q,proposal_length_nt=n,chr=l['chr'],strand=l['strand'],proposal_start0=min(g0,g1),proposal_end0=max(g0,g1)+1,
                    interpretation='alignment proposal only; not a normalized sequence event or supported LoF'))
        for e,iv,disruptive in splice_candidates(donor,l,ref['info']):
            add(a,l,e,iv,disruptive)
        # Divergent or partial transcripts remain uncertain; never force an alignment.
        start_rescued=0<l['raw']['qs']<=3 and l['raw']['resc_up']==l['raw']['qs'] and l['classification']['start_ok']
        if (l['raw']['qs']>0 and not start_rescued) or l['raw']['qe']<.9*length:
            alignments[a]=None
            unresolved.append(dict(gene=gene,assembly=a,reason='partial_alignment_no_exact_breakpoint'))
            continue
        al=alignment(donor['cds'],l['cds'],max_distance=int(max(len(donor['cds']),len(l['cds']))*C.MAX_CDS_ALIGN_DISTANCE_FRAC),affine=True)
        alignments[a]=al
        if al is None:
            unresolved.append(dict(gene=gene,assembly=a,reason='divergent_CDS_alignment'));continue
        for pos,r,alt,ap in al['edits']:
            if pos>=len(donor['cds_q']) or donor['cds_q'][pos]>length: continue
            ge=genomic_edit(donor,pos,r,alt)
            iv=forward_interval(l['cds_coords'],ap,len(alt))
            if ge is None or iv is None: continue
            typ,lost,stop=event_effect(donor['cds'],pos,r,alt,length)
            q=donor['cds_q'][pos]
            primary=primary_match(l,q,typ)
            # Keep every sequence instance while deciding event eligibility later.
            e=dict(pos0=ge[0],ref=ge[1],alt=ge[2],type=typ,q=q,frac_lost=lost,stop_q=stop,
                   structural=typ.startswith('CDS_insertion'),canonical_splice=False)
            # Record codon changes in transcription orientation, including stop-loss.
            if typ in ('stop_gained','stop_lost','start_lost'):
                cs=3*(pos//3);e['ref_codon']=donor['cds'][cs:cs+3]
                mut=donor['cds'][:pos]+alt+donor['cds'][pos+len(r):]
                e['alt_codon']=mut[cs:cs+3]
            # The normalized donor placement can rotate an indel in a repeat.
            # Normalize the assembly instance from its actual original edit.
            rr,aa=(r,alt) if donor['strand']=='+' else (L.rc(r),L.rc(alt))
            add(a,l,e,iv,primary,rr,aa)
    kept=[];windows=[]
    for eid,e in sorted(events.items()):
        typ=e['type']
        # Primary evidence establishes consequence; sequence carriers do not need
        # to have this event as their first lesion. Stop-loss is a separate candidate.
        e.update(describe(e['ref'],e['alt'],e.get('coding_delta_nt')))
        eligible=e['frac_lost']>=C.LOST_FRAC or e['large_insertion'] or typ in ('CDS_insertion','stop_lost')
        if not eligible: continue
        rejected=[a for a,x in e['instances'].items() if not verify_genomic_event(donor,loci[a],e,x)]
        for a in rejected:
            unresolved.append(dict(gene=gene,assembly=a,reason='unverified_local_genomic_event',event_id=eid,
                type=e['type'],q=e['q'],pos0=e['pos0'],ref=e['ref'],alt=e['alt'],
                interpretation='CDS or splice projection disagrees with independent local genomic operation'))
            del e['instances'][a]
        e['primary_carriers']=[a for a in e['primary_carriers'] if a not in rejected]
        if not e['instances']:continue
        if not e['primary_carriers']:e['flags'].append('secondary_only_or_genomic_reconstruction')
        competing=[ce for ce in events.values() if overlapping_operations(e,ce)]
        carriers=set(e['instances']);non=[];unknown=[];unknown_reasons={};ref_instances={};adjudications={}
        for a in asm:
            if a in carriers: continue
            l=loci[a]
            iv=project_site(donor,l,alignments.get(a),e) if 'cds' in l and a not in rejected else None
            evidence='reference_matching_allele'
            if iv is None and a not in rejected:
                # A different VERIFIED allele at overlapping normalized donor operations
                # is a known noncarrier, not an unknown. Its sequence must reject
                # ALT kmers shared by two mutually exclusive insertion alleles.
                alternatives=[ce for ce in competing if a in ce['instances']]
                for ce in alternatives:
                    own=ce['instances'][a]
                    if verify_genomic_event(donor,l,ce,own):
                        iv=(own['pos0'],own['end0']);evidence='verified_alternative_allele:'+ce['event_id'];break
            if iv is None:
                local=adjudicate_local_allele(donor,l,e)
                if local:
                    adjudications[a]=local
                    if local['state']=='ALT':
                        own=instance(l,*local['interval'],e['alt'],e['ref'],donor['strand'])
                        if own and verify_genomic_event(donor,l,e,own):
                            carriers.add(a);e['instances'][a]=own
                            continue
                    elif local['state']=='other_allele':
                        non.append(a);iv=local['interval']
                        ref_instances[a]=dict(assembly=a,chr=l['chr'],strand=l['strand'],pos0=iv[0],end0=iv[1],
                                              evidence='independently_anchored_alternative_allele',bases=l['genomic'][iv[0]-l['lo']:iv[1]-l['lo']])
                        continue
                unknown.append(a);unknown_reasons[a]='unmapped_or_unverified_local_allele'
            else:
                non.append(a)
                ref_instances[a]=dict(assembly=a,chr=l['chr'],strand=l['strand'],pos0=iv[0],end0=iv[1],evidence=evidence,
                                      bases=l['genomic'][iv[0]-l['lo']:iv[1]-l['lo']])
                if evidence=='reference_matching_allele':windows.extend(window(l,iv,'REF',eid))
        for a,x in e['instances'].items():
            windows.extend(window(loci[a],(x['pos0'],x['end0']),'ALT',eid))
        e.update(carriers=sorted(carriers),noncarriers=non,noncarrier_instances=ref_instances,uncertain=unknown,uncertain_reasons=unknown_reasons,
                 n_carriers=len(carriers),n_carriers_nonprone=len(carriers-prone),primary_carriers=sorted(set(e['primary_carriers'])),local_status_adjudication=adjudications)
        if not carriers-prone: e['flags'].append('error_prone_origin_only')
        if len(carriers)>len(asm)/2: e['flags'].append('majority_event')
        if typ in ('CDS_insertion_large','CDS_insertion','stop_lost','CDS_insertion_inframe'):
            e['flags'].append('functional_consequence_unverified')
        if typ=='frameshift' and any(not primary_match(loci[a],e['q'],typ) and loci[a]['classification']['state']=='intact' for a in carriers):
            e['flags'].append('compensated_or_intact_background')
        # A reference-aligned downstream stop belongs to the same consequence only
        # at EXACT codon/stop position. No positional tolerance or transitive chain.
        ck=(gene,'stop',e['stop_q']) if typ in ('frameshift','stop_gained') and e['stop_q'] is not None else (gene,eid)
        e['consequence_id']=stable_id(gene+':Q',ck)
        e['consequences_by_assembly']={a:dict(native_stop_q=loci[a]['raw']['native_stop_q'],
                    state=loci[a]['classification']['state'],misframed_aa=loci[a]['raw']['misframed'],
                    consequence_id=stable_id(gene+':Q',(gene,'stop',loci[a]['raw']['native_stop_q']))) for a in carriers}
        e['homopolymer_status']='not_applicable';e['hp_long']=None;e['hp_evidence']=[]
        if e['hp_required']:
            hp=[]
            for a,own in sorted(e['instances'].items()):
                la=loci[a]
                # Compare only same-strand assembly windows; try every non-carrier.
                for b in non:
                    lb=loci[b]
                    if la['strand']!=lb['strand']: continue
                    iv=project_site(donor,lb,alignments[b],e)
                    if iv is None: continue
                    pa,pb=own['pos0'],iv[0];nref=len(own['ref']);nalt=len(own['alt']);pad=24
                    sa=la['genomic'][pa-la['lo']-pad:pa-la['lo']+nalt+pad]
                    sb=lb['genomic'][pb-lb['lo']-pad:pb-lb['lo']+nref+pad]
                    run,why=reconstruct_hp(sb,sa,pad,own['ref'],own['alt'])
                    if run is not None:
                        hp.append(run);e['hp_evidence'].append(dict(carrier=a,noncarrier=b,run=run,ref_window=sb,alt_window=sa,why=why))
                        break
            if hp:
                e['homopolymer_status']='verified' if len(hp)==len(carriers) else 'partially_verified_unknown_carriers'
                e['hp_long']=max(hp)
            else: e['homopolymer_status']='unknown'
            if e['homopolymer_status']!='verified': e['flags'].append('homopolymer_unknown')
            if e['hp_long'] is not None and e['hp_long']>=C.HOMOPOLYMER_RUN: e['flags'].append('homopolymer')
        assess(e,ref,loci,donor,prone)
        kept.append(e)
    from reference_tiers import qualify
    qualify(gene,ref,kept,loci,prone,manifest.get("model_evidence"))
    for e in kept:
        assess(e,ref,loci,donor,prone)
    # Co-occurrence components cannot change any event's carrier set or genotype.
    parent={e['event_id']:e['event_id'] for e in kept}
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b: parent[max(a,b)]=min(a,b)
    for a in asm:
        ids=[e['event_id'] for e in kept if a in e['carriers']]
        for x in ids[1:]: union(ids[0],x)
    groups=collections.defaultdict(list)
    for x in parent: groups[find(x)].append(x)
    for e in kept: e['component_id']=stable_id(gene+':C',sorted(groups[find(e['event_id'])]))
    # Conservative consequence groups retain all per-background stop relationships.
    # This second graph is counting-only and cannot alter sequence-event identity.
    qp={e['event_id']:e['event_id'] for e in kept};seen={}
    def qfind(x):
        while qp[x]!=x:x=qp[x]
        return x
    for e in kept:
        qs={e['consequence_id']}
        if e['type'] in ('frameshift','stop_gained'):
            qs.update(x['consequence_id'] for x in e['consequences_by_assembly'].values() if x['native_stop_q']<length*(1-C.LOST_FRAC))
        e['consequence_ids']=sorted(qs)
        for q in qs:
            if q in seen:
                a,b=qfind(e['event_id']),qfind(seen[q]);qp[max(a,b)]=min(a,b)
            else:seen[q]=e['event_id']
    qgroups=collections.defaultdict(list)
    for eid in qp:qgroups[qfind(eid)].append(eid)
    for e in kept:e['consequence_group_id']=stable_id(gene+':QG',sorted(qgroups[qfind(e['event_id'])]))
    return kept,windows,raw_calls,unresolved

def main(run,shard=0,shards=1):
    require_compute();run=C.output(run);man=read_json(run/'manifest.json');refs=read_json(run/'references.json')
    man['model_evidence']=read_json(run/'model_evidence.json')
    dbs={a:sqlite3.connect(f'file:{run}/loci/{a}.sqlite?mode=ro',uri=True) for a in man['assemblies']}
    out=run/'events';out.mkdir(parents=True,exist_ok=True)
    from freeze import sha
    write_json(out/f'rules.{shard:03d}.json',{p.name:sha(p) for p in sorted((C.ROOT/'scripts').glob('*.py'))})
    paths={k:out/f'{k}.{shard:03d}.jsonl.gz' for k in ('events','windows','calls','unresolved','assays','references')}
    fhs={k:gzip.open(p,'xt') for k,p in paths.items()}
    counts=collections.Counter()
    for i,g in enumerate(man['genes']):
        if i%shards!=shard: continue
        loci={a:load_locus(db,g) for a,db in dbs.items()}
        ev,win,calls,unresolved=gene_events(g,refs[g],loci,man)
        from assays import build
        assays,win=build(ev,win,man['assemblies'],man['prone'])
        results=ev,win,calls,unresolved,assays,[dict(gene=g,**refs[g])]
        for key,rows in zip(paths,results):
            for r in rows: fhs[key].write(json.dumps(r,separators=(',',':'))+'\n')
            counts[key]+=len(rows)
        print(g,{k:len(v) for k,v in zip(paths,results)},flush=True)
    for f in fhs.values(): f.close()
    for db in dbs.values(): db.close()
    complete(run,f'events.{shard:03d}',paths.values())
    print(dict(counts),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('run');p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=1)
    a=p.parse_args();main(a.run,a.shard,a.shards)
