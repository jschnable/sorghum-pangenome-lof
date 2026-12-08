"""Post-review v5.4 functional predictions; DNA partitions remain immutable."""
import config as C
from lofcore import rc,tr
from sequence import event_effect
from molecular import describe
from native_cause import native_cause, insertion_pending
KNOWN_FALSE_LEAD={'Sobic.008G188950':'curated short-ORF false lead; DNA variants retained'}

def coding_effect(donor,event,length):
    pos=event['pos0'];end=pos+len(event['ref'])
    # Extraction includes downstream sequence for stop-loss discovery. It is not
    # reference coding sequence and must not inflate coding-deletion fractions.
    coords=donor['cds_coords'];inv={p:i for i,p in enumerate(coords)}
    removed=[i for i,p in enumerate(coords) if pos<=p<end]
    if removed:
        a,b=min(removed),max(removed)+1
        if removed!=list(range(a,b)):return None
        spans_boundary=len(removed)!=len(event['ref'])
    elif not event['ref']:
        spans_boundary=False;left,right=inv.get(pos-1),inv.get(pos)
        if left is None or right is None or abs(left-right)!=1:return None
        a=b=max(left,right)
    else:return None
    alt=event['alt'] if donor['strand']=='+' else rc(event['alt'])
    ref=donor['cds'][a:b];changed=donor['cds'][:a]+alt+donor['cds'][b:]
    typ,lost,stop=event_effect(donor['cds'],a,ref,alt,length)
    protein=tr(changed);deleted=max(0,min(b,3*length)-min(a,3*length))/(3*length)
    shortening=max(0.,1-stop/length) if stop is not None else 0.
    reference_loss=lost if typ=='frameshift' else shortening if typ=='stop_gained' else deleted
    return dict(spans_splice_boundary=spans_boundary,cds_pos0=a,cds_ref=ref,cds_alt=alt,coding_delta_nt=len(alt)-len(ref),
        isolated_consequence=typ,isolated_stop_aa=stop,observed_stop_aa=stop,translated_length_aa=len(protein),
        sequence_exhausted_without_stop=stop is None,isolated_protein_loss=shortening,reference_sequence_lost_fraction=reference_loss,
        coding_deleted_fraction=deleted,insertion_within_coding_exon=not spans_boundary and bool(alt),
        isolated_translation=protein[:length+31],affected_fraction=lost)

def insertion_splice_evidence(event,locus,assembly):
    """A genomic insertion is aligner-spliced only with an actual overlapping gap.

    Introns are recorded in transcription order, so normalize both strands.
    Sequence absent merely because of a clipped alignment is insufficient.
    """
    own=event.get('instances',{}).get(assembly)
    if own is None:return dict(verified=False,aligned_ALT_bases=None,omitted_ALT_bases=None,overlapping_introns=0)
    start=own['pos0'];end=start+len(own['alt'])
    coords=locus.get('cds_coords',[])[:locus.get('aligned_cds_length',0)]
    retained=sum(start<=p<end for p in coords);omitted=len(own['alt'])-retained
    introns=sum(max(start,min(int(x[-2]),int(x[-1])))<=min(end-1,max(int(x[-2]),int(x[-1]))) for x in locus.get('introns',[]))
    return dict(verified=bool(omitted>=C.NOVEL_INTRON_MIN and introns),aligned_ALT_bases=retained,omitted_ALT_bases=omitted,overlapping_introns=introns)

def assess(event,reference,loci,donor,prone=()):
    length=len(reference['protein']);effect=coding_effect(donor,event,length)
    event.update(describe(event['ref'],event['alt'],effect['coding_delta_nt'] if effect else None));event['coding_effect']=effect
    event['functional_consequence']=('splice_site' if effect['spans_splice_boundary'] and event['alt'] else effect['isolated_consequence']) if effect else event['type']
    backgrounds={}
    for a in event['carriers']:
        loc=loci[a];c=loc['classification'];raw=loc['raw'];lesions=c['lesions']
        native=native_cause(event,loc,a,effect,length)
        intact=(c['intact_strict'] or (c['state']=='intact' and not any(x.get('lof') for x in lesions))) and not insertion_pending(loc)
        # An aligner may omit a genomic insertion as an intron. Record that
        # transcript hypothesis separately, not as observed biological rescue.
        splice_evidence=insertion_splice_evidence(event,loc,a) if event['large_insertion'] else None
        spliced=bool(event['large_insertion'] and effect and effect['insertion_within_coding_exon'] and splice_evidence['verified'])
        backgrounds[a]=dict(state=c['state'],intact_strict=c['intact_strict'],native_stop_q=raw['native_stop_q'],
            misframed_aa=raw['misframed'],compensated=any(x['type']=='frameshift_compensated' for x in lesions),
            contradictory_functionally_intact=bool(intact and not spliced),aligner_spliced_insertion_hypothesis=spliced,
            eligible_functional_vote=a not in prone,native_cause=native,
            background_status=native['background_status'])
        if splice_evidence is not None:backgrounds[a]['insertion_splice_evidence']=splice_evidence
    event['background_outcomes']=backgrounds
    exceptions=sorted(a for a,x in backgrounds.items() if x['native_cause']['status'] in ('non_disruptive','unresolved') or
                      (x['native_cause']['status']=='transcript_pending' and not event['large_insertion']))
    event['functional_carrier_exceptions']=exceptions
    eligible=[x for x in backgrounds.values() if x['eligible_functional_vote']]
    confirmed=sum(x['native_cause']['status']=='confirmed_disruptive' for x in eligible)
    pending=sum(x['native_cause']['status']=='transcript_pending' for x in eligible)
    all_confirmed=sum(x['native_cause']['status']=='confirmed_disruptive' for x in backgrounds.values())
    all_pending=sum(x['native_cause']['status']=='transcript_pending' for x in backgrounds.values())
    # Raw sequence in a poor assembly can establish a candidate consequence,
    # never panel support. The downstream origin/Illumina gates remain binding.
    majority=bool(all_confirmed>len(backgrounds)/2 and (not eligible or confirmed>len(eligible)/2))
    pending_majority=bool(event['large_insertion'] and all_confirmed+all_pending>len(backgrounds)/2 and
                          (not eligible or confirmed+pending>len(eligible)/2))
    event['native_causal_support']=dict(eligible=len(eligible),confirmed_disruptive=confirmed,transcript_pending=pending,
                                       all_carriers=len(backgrounds),all_confirmed=all_confirmed,all_pending=all_pending,
                                       majority_confirmed=majority,majority_large_insertion_pending=pending_majority)
    category='functionally_uncertain';reason='coding_outcome_not_reconstructed'
    if event['gene'] in KNOWN_FALSE_LEAD:category='excluded_false_lead';reason=KNOWN_FALSE_LEAD[event['gene']]
    elif event['functional_consequence']=='stop_lost':category='stop_loss';reason='extension_is_not_a_knockout_prediction'
    elif not reference.get('functional_reference_valid',True):reason='known_broken_reference'
    elif not reference.get('justified',False) and reference.get('reference_tier')!='common_LoF_model_unverified':reason='unreliable_reference_model'
    elif length<100 and not reference.get('functional_source'):reason='short_protein_without_functional_source'
    elif effect and effect['spans_splice_boundary'] and event['alt']:reason='exon_intron_spanning_replacement_requires_transcript_validation'
    elif effect:
        typ=effect['isolated_consequence'];loss=effect['reference_sequence_lost_fraction']
        if pending_majority:
            category='predicted_disruptive';reason='large_insertion_native_transcript_pending'
        elif not majority:
            reason='native_disruption_transcript_pending' if all_pending>len(backgrounds)/2 else 'no_majority_event_caused_native_disruption'
        elif typ=='frameshift' and loss>=C.LOST_FRAC:
            category='predicted_disruptive';reason='verified_frameshift_alters_at_least_10_percent_reference_sequence'
        elif typ=='stop_gained' and effect['observed_stop_aa'] is not None and loss>=C.LOST_FRAC:
            category='predicted_disruptive';reason='observed_premature_stop_loses_at_least_10_percent'
        elif not effect['cds_alt'] and effect['coding_deleted_fraction']>=C.LOST_FRAC:
            category='predicted_disruptive';reason='verified_coding_deletion_at_least_10_percent'
        else:reason='coding_change_does_not_meet_prespecified_disruption_rule'
    if category=='predicted_disruptive' and reference.get('reference_tier')=='common_LoF_model_unverified':
        category='common_LoF_model_unverified';reason='native_disruption_on_common_LoF_model_without_independent_verification'
    event['functional_category']=category;event['functional_reason']=reason
    event['reference_tier']=reference.get('reference_tier','majority_justified' if reference.get('justified') else 'unreliable_reference')
    flags=set(event.get('flags',[]))
    flags.difference_update({'reference_not_majority_strict','model_unverified','minority_reference_common_allele'})
    if category in ('predicted_disruptive','common_LoF_model_unverified'):flags.discard('functional_consequence_unverified');flags.discard('compensated_or_intact_background')
    if exceptions:flags.add('carrier_specific_functional_exceptions')
    if event['large_insertion'] or any(x['background_status']=='insertion_transcript_pending' for x in backgrounds.values()):flags.add('transcript_validation_pending')
    if event['reference_tier'].startswith('common_LoF'):flags.add('minority_reference_common_allele')
    if not reference.get('justified',False):flags.add('model_unverified' if event['reference_tier']=='common_LoF_model_unverified' else 'reference_not_majority_strict')
    event['flags']=sorted(flags)
    return category
