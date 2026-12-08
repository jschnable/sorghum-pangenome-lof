"""Panel call/support helpers copied from v5.4 scripts/panel.py (functions: pool, specificity, call_groups, support, concordance_label).

Copied because panel.py imports reference_tiers at module load (B-3). Verbatim except James's B-rev6-5 changes:
  - the indel carrier floor is >= 2 strict carrier lines on any platform (was >= 2 Illumina strict carriers);
  - the error-prone-origin substitution rescue needs >= 2 strict carrier lines on any platform (was >= 2 Illumina);
  B-results-30/88: Ultima genotypes use the same calling rules; homopolymer and error-prone-only rescues
  require at least two strict Illumina carriers.
Pipeline C (BUILD_C_BRIEF): C-4 single matched carrier (support, matched_carriers); C-3 lesion cell rule (lesion_cell).
"""
import numpy as np
import config as C

def pool(calls,nlines):
    # B-results-60 (James 2026-10-26): 1 = ALT at any supported assay of the gene; 0 = REF at >= 1 supported assay and ALT at
    # none (an assay where the line is unresolved counts as "does not carry this allele"); NA (-1) = no supported assay is
    # callable for the line (was: 0 only when REF at every supported assay)
    if not len(calls): return np.full(nlines,-1,dtype=np.int8)
    m=np.asarray(calls);return np.where((m==1).any(axis=0),1,np.where((m==0).any(axis=0),0,-1)).astype(np.int8)

def specificity(counts,good,bad,require_good=True):
    """Mask local duplicated backgrounds; require a single-copy origin and class specificity.
    B-results-97 (fix of B-91): for a synthetic ALT k-mer (built from the donor with the event applied) require_good=False:
    it need not occur in a carrier genome, only be absent from every noncarrier (multicopy / local-copy rules unchanged)."""
    repeated=counts>1
    if int(repeated.sum())>C.MAX_REPEAT_ASSEMBLIES:return False
    g=[i for i in good if not repeated[i]];b=[i for i in bad if not repeated[i]]
    return bool(g) and (counts[g].max(initial=0)>0 or not require_good) and counts[b].max(initial=0)==0

def call_groups(alt,ref,platforms,hp_status,hp_long):
    """Call two-sided assays from per-group masks built with B_TWOSIDED_KMC_MIN_COUNT."""
    n=len(platforms);call=np.full(n,-1,dtype=np.int8);strict=np.zeros(n,dtype=bool)
    ga,gr=len(alt),len(ref)
    pa=alt.sum(axis=0) if ga else np.zeros(n);pr=ref.sum(axis=0) if gr else np.zeros(n)
    fa=pa/ga if ga else np.zeros(n);fr=pr/gr if gr else np.zeros(n)
    # Calls need direct presence evidence from at least three distinct offsets.
    car=(fa>=C.STRICT_HI)&(fr<C.STRICT_LO)&(pa>=C.MIN_KMER_GROUPS) if ga else np.zeros(n,bool)
    non=(fr>=C.STRICT_HI)&(fa<C.STRICT_LO)&(pr>=C.MIN_KMER_GROUPS) if gr else np.zeros(n,bool)
    call[car]=1;call[non]=0;strict=car.copy()
    # B-results-30 (James 2026-10-26): the Ultima homopolymer NA masking is removed; Ultima lines are called like any other
    # line (hp_status / hp_long kept in the signature, unused). The support count for homopolymer assays stays Illumina-only.
    return call,strict,pa,pr

def lesion_cell(calls,nlines):
    # C-3 (James, BUILD_C_BRIEF item 3): a line's code for a lesion from its supported member assays (own and cluster, C-2):
    # 1 = ALT at any; 0 = REF at EVERY one; NA (-1) otherwise. The gene level stays pool (B-results-60).
    if not len(calls): return np.full(nlines,-1,dtype=np.int8)
    m=np.asarray(calls);return np.where((m==1).any(axis=0),1,np.where((m==0).all(axis=0),0,-1)).astype(np.int8)

def support(call,strict,platforms,car_indices,non_indices,kind,good_carriers,ga,gr,*,is_indel=None,alt_only=False,alt_present=None,hp=False,matched_carriers=()):
    indel=(kind=='frameshift') if is_indel is None else is_indel
    cc=int((call[car_indices]==1).sum());cn=int((call[car_indices]==0).sum())
    nn=int((call[non_indices]==0).sum());nc=int((call[non_indices]==1).sum())
    carrier_testable=cc+cn>0;noncarrier_testable=nn+nc>=5
    conc_ok=(not carrier_testable or cc/(cc+cn)>=C.CONC_FLOOR) and (not noncarrier_testable or nc/(nn+nc)<=C.NONCAR_CEIL)
    nill=int((strict & (platforms=='Illumina')).sum());nst=int(strict.sum())
    count_ok=nst>=2   # B-rev6-5: >= 2 strict carriers on any platform, indels included (was nill>=2 for indels)
    # C-4 (James, BUILD_C_BRIEF item 4): a single strict carrier counts when it is the matched panel line of one of the
    # assay's assembly carriers (matched_carriers: panel indices, mismatched pairs excluded by the caller): the assembly and
    # the same line's resequencing both show the allele. Not for hp (the >= 2 strict Illumina rule below stays).
    if nst==1 and int(np.flatnonzero(strict)[0]) in set(int(i) for i in matched_carriers):count_ok=True
    if hp:count_ok=nill>=C.KMER_SUPPORT_ILLUMINA_FS   # B-results-30: homopolymer indel assays: >= 2 strict Illumina carriers
    reasons=[]
    if not count_ok:reasons.append('strict_carrier_floor')
    if ga<C.MIN_KMER_GROUPS:reasons.append('insufficient_ALT_groups')
    if not alt_only and gr<C.MIN_KMER_GROUPS:reasons.append('insufficient_REF_groups')
    if alt_only:
        # Negative ALT evidence is never a noncarrier genotype, but known
        # assembly labels still provide a sensitivity/false-presence check.
        nc_any=int((alt_present[non_indices]>0).sum()) if alt_present is not None else nc
        carrier_testable=bool(car_indices);noncarrier_testable=len(non_indices)>=5
        conc_ok=bool(car_indices) and cc/len(car_indices)>=C.CONC_FLOOR and cc>=1
        conc_ok=conc_ok and (not noncarrier_testable or nc_any/len(non_indices)<=C.NONCAR_CEIL)
    testable=carrier_testable or noncarrier_testable
    # The poor assembly never supplies a vote. A substitution may instead have
    # independent Illumina support and measured carrier or noncarrier concordance.
    rescue=not indel and nst>=2 and testable and conc_ok and not alt_only   # B-rev6-5: any platform (was nill>=2)
    origin_ok=good_carriers>0 or rescue
    if not origin_ok:reasons.append('error_prone_origin')
    if not conc_ok:reasons.append('concordance')
    evidence=count_ok and ga>=C.MIN_KMER_GROUPS and (alt_only or gr>=C.MIN_KMER_GROUPS)
    sup=bool(evidence and conc_ok and origin_ok)
    return dict(supported=int(sup),panel_evidence=int(evidence),supported_concordance_tested=int(sup and carrier_testable and noncarrier_testable),
                concordance_testable=int(testable),carrier_concordance_testable=int(carrier_testable),noncarrier_concordance_testable=int(noncarrier_testable),
                concordance_ok=int(conc_ok and carrier_testable and noncarrier_testable),concordance_status=(concordance_label(carrier_testable,noncarrier_testable) if conc_ok else 'failed'),asm_carrier_called_carrier=cc,asm_carrier_called_noncarrier=cn,
                asm_carrier_unresolved=len(car_indices)-cc-cn,asm_noncarrier_called_noncarrier=nn,
                asm_noncarrier_called_carrier=nc,asm_noncarrier_unresolved=len(non_indices)-nn-nc,
                n_strict_carriers=nst,n_illumina_strict=nill,error_prone_substitution_rescue=int(sup and good_carriers==0 and rescue),drop_reasons=reasons)

def concordance_label(carrier,noncarrier):
    if carrier and noncarrier:return 'passed'
    if carrier:return 'partial_noncarrier_not_testable'
    if noncarrier:return 'partial_carrier_not_testable'
    return 'partial_both_classes_not_testable'
