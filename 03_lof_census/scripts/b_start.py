"""SPEC_B start-loss rescue facts for one assembly locus.

The event is always recorded when the ancestral start codon aligns (qs == 0) and is not ATG.
Rescue (a) upstream: an in-frame ATG inside the search window with no in-frame stop between it and the
ancestral start. Window = the template 5' UTR projected into this assembly and read as spliced sequence
in frame with the ancestral start; floor 210 nt for every gene: when the spliced UTR is shorter (or absent),
genomic sequence upstream of the most-upstream UTR exon is added until the spliced length reaches the
template's target length (max(210, UTR length)). Rescue (b) downstream: an in-frame ATG in the native CDS,
before any stop, that keeps >=70% of the ancestral protein.
If the UTR exons cannot all be projected and the scan reaches unprojected sequence without finding either an
ATG or a stop, the result is 'rescue_unknown' (status uncertain, never LoF).
"""
import edlib
import config as C
import lofcore as L

STOPS = {'TAA', 'TAG', 'TGA'}

def upstream_region(rec, G, n):
    ch = G[rec['chr']]
    if rec['strand'] == '+':
        s = ch[max(0, rec['ts'] - n):rec['ts']]
    else:
        s = L.rc(ch[rec['te']:rec['te'] + n])
    return s.upper()

def project_utr(U, segments):
    """Map BTx623 5'UTR exon pieces (transcript order) into U (sequence ending just before the ancestral start)."""
    mapped = []; limit = len(U); complete = True; notes = []
    for i, seg in enumerate(reversed(segments)):
        s = seg['seq'].upper(); n = len(s)
        if n < 12:
            complete = False; notes.append(f'segment_{len(segments)-i}_too_short({n})'); break
        k = max(2, int(0.2 * n))
        region0 = max(0, limit - n - 60) if i == 0 else 0
        region = U[region0:limit]
        if not region:
            complete = False; notes.append('no_upstream_sequence'); break
        al = edlib.align(s, region, mode='HW', task='locations', k=k)
        if al['editDistance'] < 0 or not al['locations']:
            complete = False; notes.append(f'segment_{len(segments)-i}_unmapped'); break
        a, b = max(al['locations'], key=lambda x: x[1])   # 3'-most best location
        a += region0; b += region0
        if i == 0:
            if b < limit - 1 - 10:
                complete = False; notes.append('start_proximal_segment_not_adjacent'); break
            b = limit - 1
        mapped.append((a, b + 1))
        limit = a
    mapped.reverse()
    return mapped, complete, notes

def scan_upstream(spliced, complete_window):
    """Codons read backward from the ancestral start, in frame."""
    n = len(spliced) // 3
    for k in range(1, n + 1):
        cod = spliced[len(spliced) - 3 * k:len(spliced) - 3 * k + 3]
        if cod in STOPS:
            return dict(result='stop_first', codons_upstream=k, codon=cod)
        if cod == 'ATG':
            return dict(result='ATG_rescue', codons_upstream=k)
    return dict(result='window_exhausted' if complete_window else 'unknown_beyond_projection', codons_scanned=n)

def scan_downstream(w, qlen):
    nat, nq = w['cds'], w['cds_q']
    for k in range(3, len(nat) - 2, 3):
        cod = nat[k:k + 3]
        if cod in STOPS:
            return dict(result='stop_first', cds_pos=k, q=nq[k] if k < len(nq) else None)
        if cod == 'ATG':
            q = nq[k] if k < len(nq) else k // 3
            keep = (qlen - q) / qlen
            if keep >= C.B_START_DOWN_KEEP:
                return dict(result='ATG_rescue', cds_pos=k, q=q, kept_fraction=round(keep, 4))
            return dict(result='ATG_too_late', cds_pos=k, q=q, kept_fraction=round(keep, 4))
    return dict(result='none')

def assess(rec, w, G, u):
    if rec['qs'] > 0:
        trimmed = 0 < rec['qs'] <= 3 and rec['resc_up'] == rec['qs'] and rec.get('start_ident', 0) >= C.START_MIN_IDENT
        return dict(state='start_present_trimmed_alignment' if trimmed else 'start_not_aligned')
    if rec['start'] == 'ATG':
        return dict(state='start_ok')
    out = dict(state='start_lost', ancestral_codon_observed=rec['start'], start_ident=rec.get('start_ident'),
               start_rule_supported=u['start_rule_supported'])
    utr = u['utr']; target = utr['target_len']; segs = utr.get('segments') or []
    span = (max(s['end'] for s in segs) - min(s['start'] for s in segs) + 1) if segs else 0
    n = min(C.B_UPSTREAM_MAX, max(target + 2000, 3 * span + 2000))
    U = upstream_region(rec, G, n)
    if segs:
        mapped, complete, notes = project_utr(U, segs)
        spliced = ''.join(U[a:b] for a, b in mapped)
        if complete and len(spliced) < target:
            top = mapped[0][0] if mapped else len(U)
            spliced = U[max(0, top - (target - len(spliced))):top] + spliced
        window_complete = complete
        out['utr_projection'] = dict(segments=len(segs), mapped=len(mapped), complete=complete, notes=notes, spliced_len=len(spliced))
    else:
        spliced = U[-target:] if target <= len(U) else U
        window_complete = len(spliced) >= target
        out['utr_projection'] = dict(segments=0, mapped=0, complete=window_complete, notes=[utr.get('structure', '')], spliced_len=len(spliced))
    if 'N' in spliced:
        # an assembly gap inside the window: cannot exclude rescue beyond it
        spliced = spliced[spliced.rfind('N') + 1:]; window_complete = False
        out['utr_projection']['notes'].append('N_in_window')
    out['window_target_len'] = target
    out['upstream'] = scan_upstream(spliced, window_complete)
    out['downstream'] = scan_downstream(w, u['qlen'])
    up = out['upstream']['result']; down = out['downstream']['result']
    if up == 'ATG_rescue' or down == 'ATG_rescue':
        out['rescue'] = 'rescued_upstream' if up == 'ATG_rescue' else 'rescued_downstream'
    elif up == 'unknown_beyond_projection':
        out['rescue'] = 'rescue_unknown'
    else:
        out['rescue'] = 'no_rescue'
    return out
