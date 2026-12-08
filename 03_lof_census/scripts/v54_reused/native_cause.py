"""Event-specific consequences in each carrier's own, unrepaired reading frame.

The donor predicts a candidate consequence, never supplies a carrier's codon.
Reverting just the exact allele is a local counterfactual, not an assertion that
the rest of that haplotype is functional. Unrelated classifier lesions do not vote.
"""
import config as C
from lofcore import rc, tr

STOPS = {'TAA', 'TAG', 'TGA'}

def insertion_pending(locus):
    return any(x['type'] == 'CDS_insertion_large' and x.get('lost',0)>=C.LOST_FRAC
               for x in locus['classification']['lesions'])

def edited_native_codons(cds, reverted, start, end, reference):
    """Map codons through an exact in-frame edit, in transcript orientation.

    Unchanged downstream codons move by the edit's length delta. They are not
    new stops. Inserted codons may have no homologous reverted codon; retain
    that fact instead of comparing an unrelated codon at the same offset.
    """
    from sequence import alignment
    alternate=cds[start:end];delta=len(alternate)-len(reference)
    internal={j:i for i,j in alignment(reference,alternate)['mapping'].items()} if reference and alternate else {}
    def mapped(i):
        if i<start:return i
        if i>=end:return i-delta
        return start+internal[i-start] if i-start in internal else None
    for j in range(3*(start//3), min(len(cds)-2, max(end,start+1))+1, 3):
        positions=[mapped(i) for i in range(j,j+3)]
        homologous=(None not in positions and positions==list(range(positions[0],positions[0]+3)) and positions[0]%3==0)
        before=reverted[positions[0]:positions[0]+3] if homologous else None
        codon=cds[j:j+3]
        if before==codon:continue
        # A boundary-aligned pure deletion creates no junction codon.
        overlaps=(j<end and j+3>start) or (not alternate and j<start<j+3)
        if not overlaps:continue
        yield dict(native_cds_pos0=j,reverted_cds_positions=positions,
                   reverted_cds_pos0=positions[0] if homologous else None,
                   native_codon=codon,reverted_codon=before,
                   codon_attribution='changed_homologous_codon' if homologous else 'created_or_junction_codon')

def native_cause(event, locus, assembly, effect, length):
    own = event.get('instances', {}).get(assembly)
    out = dict(status='unresolved', reason='native_coding_projection_unavailable',
               native_codon=None, reverted_codon=None, event_cds_pos0=None,
               native_stop_q=locus['raw'].get('native_stop_q'), causal_lesion=None,
               background_status='insertion_transcript_pending' if insertion_pending(locus)
               else locus['classification']['state'])
    if own is None or effect is None or 'cds' not in locus:
        return out
    cds=locus['cds']; coords=locus['cds_coords']; inv={p:i for i,p in enumerate(coords)}
    pos=own['pos0']; end=pos+len(own['alt'])
    observed=[i for i,p in enumerate(coords) if pos<=p<end]
    a=b=None
    if observed and observed==list(range(min(observed),max(observed)+1)):
        a,b=min(observed),max(observed)+1
    elif not own['alt']:
        left,right=inv.get(pos-1),inv.get(pos)
        if left is not None and right is not None and abs(left-right)==1:
            a=b=max(left,right)
    oriented_alt=own['alt'] if locus['strand']=='+' else rc(own['alt'])
    oriented_ref=own['ref'] if locus['strand']=='+' else rc(own['ref'])
    # The actual genomic insertion and overlapping aligner gap are checked
    # separately by functional.insertion_splice_evidence.
    if event.get('large_insertion'):
        from functional import insertion_splice_evidence
        witness=insertion_splice_evidence(event,locus,assembly)
        insertion_loss=max(0.,1-event.get('q',effect['cds_pos0']/3)/length)
        if witness['verified'] and effect.get('insertion_within_coding_exon') and insertion_loss>=C.LOST_FRAC:
            out.update(status='transcript_pending',reason='verified_CDS_insertion_aligner_spliced',
                       causal_lesion=dict(type='large_CDS_insertion',genomic_ALT_nt=len(own['alt']),splice_evidence=witness))
            return out
    intact=(locus['classification']['intact_strict'] or
            (locus['classification']['state']=='intact' and not any(x.get('lof') for x in locus['classification']['lesions'])))
    if insertion_pending(locus): intact=False
    # A pure deletion with both genomic breakpoints verified can remove whole
    # exons absent from the carrier transcript; do not insert introns into cDNA.
    if not own['alt'] and effect.get('coding_deleted_fraction',0)>=C.LOST_FRAC:
        out.update(status='non_disruptive' if intact else 'confirmed_disruptive',
                   reason='intact_native_deletion_background' if intact else 'verified_loss_of_reference_coding_bases',
                   causal_lesion=dict(type='coding_deletion',deleted_reference_fraction=effect['coding_deleted_fraction'],
                                     native_boundary_projected=a is not None))
        return out
    if a is None or cds[a:b]!=oriented_alt or len(observed)!=len(own['alt']):
        if insertion_pending(locus):
            out.update(status='transcript_pending',reason='allele_coding_projection_depends_on_spliced_insertion')
        return out
    if effect.get('spans_splice_boundary'):
        out['reason']='exon_intron_spanning_replacement_requires_transcript_validation'
        return out
    reverted=cds[:a]+oriented_ref+cds[b:]; delta=len(oriented_alt)-len(oriented_ref)
    cs=3*(a//3)
    out.update(event_cds_pos0=a,native_codon=cds[cs:cs+3],reverted_codon=reverted[cs:cs+3],
               coding_delta_nt=delta,reason='no_event_caused_native_disruption',status='non_disruptive')
    typ=effect['isolated_consequence']
    if typ=='stop_gained' and delta%3==0:
        for witness in edited_native_codons(cds,reverted,a,b,oriented_ref):
            j=witness['native_cds_pos0'];codon=witness['native_codon'];before=witness['reverted_codon']
            q=locus.get('cds_q',[])[j] if j<len(locus.get('cds_q',[])) else j//3
            if codon in STOPS and before not in STOPS and q<length*(1-C.LOST_FRAC):
                out.update(status='confirmed_disruptive',reason='actual_carrier_stop_removed_by_exact_allele_reversion',
                           native_codon=codon,reverted_codon=before,
                           causal_lesion=dict(type='stop_gained',q=q,**witness))
                break
    elif delta%3:
        # Query-aligned codon starts reveal the native phase without trusting
        # whole-gene LoF. Count only the continuous frame tract caused by this
        # edit, ending at the next compensating/change-of-frame event.
        right_boundary=b
        repeat=oriented_alt or oriented_ref
        if not oriented_alt or not oriented_ref:
            # The genomic allele is left-normalized, whereas the protein
            # aligner may place the same operation at the repeat's right end.
            # Derive the equivalent placement from bases, never an aa tolerance.
            while repeat and right_boundary<len(cds) and cds[right_boundary]==repeat[0]:
                repeat=repeat[1:]+repeat[0];right_boundary+=1
        aligned=sorted((int(q),inv[gp]) for q,gp in locus.get('qmap',{}).items()
                       if gp in inv and 0<=int(q)<length and
                       locus.get('cds_q',[])[inv[gp]:inv[gp]+3]==[int(q)]*3)
        after=[(q,i) for q,i in aligned if i>=right_boundary]
        tract=[]
        for q,i in after:
            if i%3==0 or (i-delta)%3!=0: break
            tract.append((q,i))
        lost=len(tract)/length; causal_stop=None
        if tract:
            stop_limit=after[len(tract)][1] if len(after)>len(tract) else min(len(cds),3*length+abs(delta)+90)
            for j in range(cs,stop_limit-2,3):
                if cds[j:j+3] in STOPS:
                    q=locus['cds_q'][j]
                    # A stop upstream of the altered frame is not caused by it.
                    if j+3>a and q>=event.get('q',effect['cds_pos0']//3)-1:
                        causal_stop=dict(q=q,codon=cds[j:j+3],cds_pos0=j)
                        lost=max(lost,1-q/length)
                    break
        out['causal_lesion']=dict(type='frameshift',coding_delta_nt=delta,
            equivalent_repeat_right_boundary=right_boundary,
            attributable_misframed_codons=len(tract),attributable_fraction=lost,
            observed_stop=causal_stop,first_tract_q=tract[0][0] if tract else None,
            last_tract_q=tract[-1][0] if tract else None)
        if lost>=C.LOST_FRAC and not intact:
            out.update(status='confirmed_disruptive',reason='exact_allele_causes_native_frame_tract_or_stop')
        elif not tract and after and after[0][1]%3 and (after[0][1]-delta)%3:
            out.update(reason='downstream_of_prior_frame_disruption')
        elif insertion_pending(locus):
            out.update(status='transcript_pending',reason='native_frame_consequence_depends_on_insertion_transcript')
    elif typ=='start_lost' and cs==0 and cds[:3]!='ATG' and reverted[:3]=='ATG' and not intact:
        out.update(status='confirmed_disruptive',reason='actual_start_loss_without_native_rescue',
                   causal_lesion=dict(type='start_lost',native_codon=cds[:3],reverted_codon=reverted[:3]))
    if event.get('large_insertion') and out['status']=='confirmed_disruptive':
        out.update(status='transcript_pending',reason='large_CDS_insertion_native_prediction_requires_transcript_validation')
    return out
