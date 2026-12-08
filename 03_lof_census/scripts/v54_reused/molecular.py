"""Molecular operation and size policy, independent of consequence labels."""
import config as C

def describe(ref,alt,coding_delta=None):
    nr,na=len(ref),len(alt)
    op='insertion' if not nr else 'deletion' if not na else 'substitution' if nr==na else 'replacement'
    indel=op in ('insertion','deletion','replacement')
    return dict(molecular_operation=op,ref_nt=nr,alt_nt=na,inserted_nt=na if indel else 0,
                deleted_nt=nr if indel else 0,net_nt=na-nr,is_indel=indel,
                coding_delta_nt=coding_delta,frameshifting_indel=indel and coding_delta is not None and coding_delta%3!=0,
                large_insertion=indel and na>=C.NOVEL_INTRON_SV_MIN,
                hp_required=op in ('insertion','deletion') and max(nr,na)<=C.HOMOPOLYMER_MAX_INDEL)

def policy(event):
    return describe(event.get('ref',''),event.get('alt',''),event.get('coding_delta_nt'))
