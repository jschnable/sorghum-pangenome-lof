"""Genomic anchor reconstruction independent of the carrier's spliced CDS."""
import edlib
from sequence import alignment,normalize
from lofcore import rc
from functional import coding_effect

def unique_anchor(query,target,k=4):
    if len(query)<32 or set(query)-set('ACGT'):return None
    m=edlib.align(query,target,mode='HW',task='locations',k=k)
    if m['editDistance']<0 or len(m['locations'])!=1:return None
    a,b=m['locations'][0]
    return a,b+1,m['editDistance']

def oriented(locus,donor):
    return locus['genomic'] if locus['strand']==donor['strand'] else rc(locus['genomic'])

def own_interval(locus,donor,a,b):
    return (locus['lo']+a,locus['lo']+b) if locus['strand']==donor['strand'] else (locus['hi']-b,locus['hi']-a)

def genomic_reference_interval(donor,locus,event):
    """Verify the actual reference allele between genomic flanks, not CDS flanks."""
    if 'genomic' not in locus:return None
    seq=donor['genomic'];target=oriented(locus,donor);p=event['pos0']-donor['lo'];n=len(event['ref'])
    if p<40 or p+n+40>len(seq):return None
    left=unique_anchor(seq[p-40:p],target);right=unique_anchor(seq[p+n:p+n+40],target)
    if not left or not right or left[1]>right[0]:return None
    if target[left[1]:right[0]]!=event['ref']:return None
    if left[2]+right[2]>7:return None
    return own_interval(locus,donor,left[1],right[0])

def adjudicate_local_allele(donor,locus,event):
    """Resolve an unknown only between unique, verified homologous DNA flanks.

    This uses actual bases, not the panel's ALT frequency or an alignment's LoF
    classification. A divergent/missing flank remains explicitly unresolved.
    """
    if 'genomic' not in locus:return None
    seq=donor['genomic'];target=oriented(locus,donor);p=event['pos0']-donor['lo'];n=len(event['ref'])
    if p<40 or p+n+40>len(seq):return None
    left=unique_anchor(seq[p-40:p],target);right=unique_anchor(seq[p+n:p+n+40],target)
    if not left or not right or left[1]>right[0] or left[2]+right[2]>7:return None
    observed=target[left[1]:right[0]]
    state='ALT' if observed==event['alt'] else 'REF' if observed==event['ref'] else 'other_allele'
    return dict(state=state,interval=own_interval(locus,donor,left[1],right[0]),
                observed_donor_orientation=observed,left_errors=left[2],right_errors=right[2])

def bounded_edits(ref,alt,edits,max_gap=12):
    """Unify split large operations within a bounded replacement; no event clustering.

    Adjacent changed operations separated by <=12 aligned bases are represented
    by the entire intervening REF/ALT strings only if an operation is >=30 nt.
    Small isolated edits retain independent exact identities and linkage.
    """
    groups=[];current=[]
    for e in edits:
        if current:
            p,r,a,q=current[-1]
            rg=e[0]-p-len(r);ag=e[3]-q-len(a)
            if not (0<=rg<=max_gap and 0<=ag<=max_gap):groups.append(current);current=[]
        current.append(e)
    if current:groups.append(current)
    for group in groups:
        if len(group)>1 and any(abs(len(x[2])-len(x[1]))>=30 for x in group):
            p=group[0][0];q=group[0][3];last=group[-1]
            yield p,ref[p:last[0]+len(last[1])],alt[q:last[3]+len(last[2])],q
        else:yield from group

def anchored_edits(ref,alt):
    """Partition at unique exact 40-mers before affine alignment of each gap.

    This keeps long SVs as bounded operations, rather than a unit-cost alignment
    scattering them over chance matches. Anchors must be collinear and unique.
    """
    anchors=[(0,0)]
    for p in range(40,len(ref)-40,80):
        h=unique_anchor(ref[p:p+40],alt,k=0)
        if h and h[0]>=anchors[-1][1]+40 and p>=anchors[-1][0]+40 and h[1]<=len(alt)-40:anchors.append((p,h[0]))
    anchors.append((len(ref),len(alt)))
    for (r0,a0),(r1,a1) in zip(anchors,anchors[1:]):
        rr,aa=ref[r0:r1],alt[a0:a1]
        # Rare highly divergent huge gaps are not assigned exact events.
        if len(rr)*len(aa)>40_000_000:continue
        al=alignment(rr,aa,affine=True)
        for p,r,a,q in bounded_edits(rr,aa,al['edits']):yield r0+p,r,a,a0+q

def genomic_candidates(donor,locus,length):
    """Align bounded homologous genomic haplotypes, including all downstream DNA.

    Outer 40-nt anchors must be unique in the selected locus and bracket the gene.
    No gene-wide search or positional event union is performed.
    """
    if 'genomic' not in locus or not donor.get('cds_coords'):return
    ref=donor['genomic'];alt=oriented(locus,donor)
    coding=[p for p,q in zip(donor['cds_coords'],donor['cds_q']) if q<length]
    lo=min(coding)-donor['lo'];hi=max(coding)+1-donor['lo']
    hits=[]
    for side in ('left','right'):
        options=[]
        for distance in (64,128,256,32,512,1024,2048,4096,8192):
            start=lo-distance if side=='left' else hi+distance-40
            if start<0 or start+40>len(ref):continue
            h=unique_anchor(ref[start:start+40],alt)
            if h:options.append((start,*h))
        hits.append(options)
    pairs=[(a,b) for a in hits[0] for b in hits[1] if a[1]<b[1] and a[0]<b[0]]
    if not pairs:return
    left,right=min(pairs,key=lambda p:(p[0][3]+p[1][3],p[1][0]-p[0][0]))
    r0,r1=left[0],right[0]+40;a0,a1=left[1],right[2]
    rseq,aseq=ref[r0:r1],alt[a0:a1]
    for p,r,a,ap in anchored_edits(rseq,aseq):
        # Boundary-touching changes are not bounded by both homologous anchors.
        if p<32 or p+len(r)>len(rseq)-32:continue
        gp,rr,aa=normalize(ref,r0+p,r,a)
        if not rr and not aa:continue
        e=dict(pos0=donor['lo']+gp,ref=rr,alt=aa,source_kind='genomic_haplotype',
               genomic_anchor_evidence=dict(donor_interval=[donor['lo']+r0,donor['lo']+r1],carrier_interval=list(own_interval(locus,donor,a0,a1)),left_errors=left[3],right_errors=right[3]))
        effect=coding_effect(donor,e,length)
        if effect is None:continue
        qpos=effect['cds_pos0'];q=donor['cds_q'][qpos] if qpos<len(donor['cds_q']) else length
        if q>length:continue
        typ='splice_site' if effect['spans_splice_boundary'] and aa else effect['isolated_consequence']
        e.update(type=typ,q=q,frac_lost=(1-q/length if typ=='splice_site' else effect['affected_fraction']),stop_q=effect['isolated_stop_aa'],
                 structural=max(len(rr),len(aa))>=30,canonical_splice=False,coding_delta_nt=effect['coding_delta_nt'])
        if typ in ('stop_gained','stop_lost','start_lost'):
            cs=3*(qpos//3);e['ref_codon']=donor['cds'][cs:cs+3]
            mut=donor['cds'][:qpos]+effect['cds_alt']+donor['cds'][qpos+len(effect['cds_ref']):]
            e['alt_codon']=mut[cs:cs+3]
        yield e,own_interval(locus,donor,a0+ap,a0+ap+len(a)),r,a
