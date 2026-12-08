#!/usr/bin/env python3
"""Generate the README of a finished run's deliverables directory from its own outputs (no extra runs).

Reads summary_counts.tsv, benchmark_report.tsv, compare_previous.tsv (if present) in <outdir>,
the run's templates and submissions.txt, and writes <outdir>/README.md with: provenance, the rules in force (static
text kept in sync with SPEC_B Revision 4 and logs/decisions.log), flags, counts, benchmarks and per-rule changes.
Usage: b12_readme.py <local run copy> <outdir>
"""
import argparse, csv, gzip, json, collections
from pathlib import Path
import config as C

RULES = """## Rules in force (SPEC_B through Revision 4, James's B-rev5 ... B-rev10 decisions and B-results-1 ... B-results-76; logs/decisions.log; the B-results changes are summarized in the next section and take precedence over older lines below)
- Templates: matches -> BTx623 v5.1 model or A corrected model; disrupted -> A consensus CDS; model_uncertain with a QC-clean
  BTx623 ORF and >=1 aligned outgroup -> BTx623 model (btx623_unconfirmed, association only); shared_ancestral_model -> own A
  consensus (flagged class); missing-in-BTx623 -> A consensus, or (no A consensus) the closest intact syntenic outgroup ortholog.
  Rule-supported BTx623 exon = >=50% reciprocal overlap with a placed rule-supported A exon.
- Hit choice: the syntenic hit is the hit; other window hits go through own hit -> reciprocal best hit -> gene order with
  BTx623 self-check -> uncertain; no syntenic window -> uncertain; a strong non-syntenic hit goes to the absence check;
  alignments borrowing other genes' loci are not used; a new intron >= 20 kb with no template intron within +-3 aa = chimeric (uncertain).
- Donor: BTx623 for BTx623 templates when intact; otherwise the intact non-error-prone assembly with the highest identity to the template.
- Intact: QC-intact ORF >= 0.90 of template, observed ATG (no upstream-ATG excuse for a trimmed N-terminus), no lesion candidate,
  at the projected syntenic location; no identity bar.
- LoF (whole-allele test): the carrier's coding sequence read through the donor exon structure from one anchored genomic
  alignment with ALL differences applied, translated and judged against the template: premature stop; frameshift not restored
  before a premature stop (restoration without a stop is an in-frame change); stop loss only for indels on the stop codon (non-LoF); changed canonical
  dinucleotide at a TEMPLATE rule-supported intron; insertion >= 50 bp in a coding exon before the stop; a template-supported
  exon deleted; start loss judged by the rescue rules. An annotated BTx623 or corrected-model intron with an identical
  splice pair in the carrier adds no splice-loss candidate. Chain edits are verified by coverage.
  Exon sequence is read per carrier between the outer anchors. Divergent exons can be recovered from the carrier's own
  codon-aware alignment or sequence. Divergence alone adds no uncertainty gate.
  Allele test not evaluable: intact stays intact, anything else is uncertain.
  Units with no intact sorghum allele anywhere: set aside (uncertain; no_intact_sorghum_allele.tsv).
  Absence: no template hit in a gap-free syntenic interval anchored on both flanks (missing genes) and no other hit scoring
  better (DIAMOND blastx bitscore, fixed dbsize, own gene excluded) to the template than to any other BTx623 protein.
- Gates include the ortholog-set flag (except for btx623_unconfirmed), ambiguous tandem placement, assembly gaps,
  chimeric alignments and unresolved starts. Error-prone small indels and homopolymer indels use the panel rescue rules below.
- Reproducibility: PYTHONHASHSEED=0, coordinate tie-breaks, fixed DIAMOND dbsize and per-unit template databases,
  deterministic shard plan and row order.
"""

CRULES = """## Pipeline C rules after the 2026-12-02 repairs
- Panel presence uses the r6 recount. Two-sided ALT and REF markers require count >= 2. One-sided whole-gene absence
  and coverage markers require count >= 1, including in the coverage inversion and absence null. The absence null uses
  c0 = 3.0x (B_ABS_C0_OVERRIDE) and the 1% lower quantile (B_ABS_Q = 0.01). Measured coverage is reported separately.
- An event is panel-supported when its own assay or an error-prone-only cluster assay containing it is supported.
- Support: a single strict carrier line also counts when it is the matched panel line of one of the assay's assembly
  carriers (never the 4 mismatched pairs); homopolymer and error-prone-only assays keep >= 2 strict Illumina carriers.
- Lesion cells (products lesion table): 1 = ALT at any supported member assay; 0 = REF at every one; NA otherwise. Gene level unchanged (B-results-60).
- recount_readcheck.tsv: reads counted per line by the recount vs v4 (report only; empty where no read check exists).
"""

BRESULTS = """## B-results rules and outputs (James 2026-10-26; logs/decisions.log B-results-1 … B-results-76)
- 5' UTR indels are judged at their 5'-most equivalent placement (no start loss or frameshift from a UTR-only indel).
- Homopolymer indels (<= 3 identical bases in a run >= 5, run measured on the donor sequence) are lesions only when their
  panel assay is supported (>= 2 strict Illumina carriers, concordance, >= 3 ALT and REF groups; flag
  homopolymer_indel_panel_supported); otherwise not scored (intact if the only lesion; flag homopolymer_indel_not_scored).
  Ultima lines are called like any other line (the Ultima homopolymer NA masking is removed). Note: the events table's
  hp_long is the donor-measured run of the event's own bases; the rule uses b_events.hp_indel (identical bases, run >= 5),
  so an indel next to a long run can show a large hp_long without being a homopolymer indel by the rule.
- Small indels (< 50 nt) seen only in error-prone assemblies are not lesions unless an individual or cluster panel assay supporting the event passes
  (B-results-74/88): >= 2 strict ILLUMINA carrier lines (homopolymer or not) plus matched-line concordance; assays are
  designed from the event alone on the donor sequence; nearby supported events in one carrier are read together; an
  event whose edit contains N is never rescued. Otherwise they leave no lesion and no uncertain reason.
- Edits with any N (assembly gap) are never lesions; a row resting only on them is uncertain (assembly_gap_in_edit).
- Chain events are verified by coverage only (the +-24-nt / <= 7 other-edits rule is retired); a chain gap too large to
  align is one unaligned block judged by the exon-presence search; lesions whose events all cross an exon-intron boundary
  are judged by finding each exon in the carrier's sequence (exonwise read).
- Tandem anchoring: no widened anchors pairing inside- and outside-window k-mers; an insertion holding >= 70% of the gene's own
  CDS is tandem_anchor_artifact (flag), not a lesion.
- In-frame stop shift (M3), frameshift cause capped at the donor stop (M5), splice loss after indels only if the carrier
  dinucleotides are no longer canonical (M2), intronic splice-dinucleotide edits and same-codon double substitutions are events
  (M1, M4; merged parts are substitutions of <= 2 nt in one unsplit codon). An LoF lesion still without an event stays LoF
  with suspicious_no_event = 1 (and is dropped from the second headline as unobservable).
- PI544069, PI656031, PI554648, PI533869: mismatched_genotype in assembly_panel_mapping.tsv; excluded from concordance,
  support, absence calibration and the confirmation tables.

## Lesions = sites (B-results-94, James 2026-10-27; lesions.tsv.gz, events.tsv lesion_id)
- A lesion is a site, not an exact sequence: events of the same unit, the same b_class and the same site are ONE lesion,
  whatever the inserted sequence or length (no sequence or length test). Site (scripts/b_lesions.py): exon_deletion = the
  deleted template exon; splice_site = the intron(s) hit (template aa positions of the splice hits); gene_absent = the unit;
  every other class = pos0. lesion_id = '<unit>:L' + sha1(b_class|site)[:20] (stable).
- Allele-level outputs count lesions: a lesion's carriers = union of its member events' carriers; observed in the panel =
  any member's assay has a line called ALT (absence: absent). single_assembly_unobserved_in_panel / _reason, the second
  headline and the confirmation tables use lesions. The assembly calls (status) do not change.
- lesions.tsv.gz: lesion_id, unit, gene, call_scope, b_class, lof_class, site, pos0_min, pos0_max, n_members,
  member_event_ids, n_carriers, carriers (union), n_LoF_rows_citing (distinct LoF rows citing
  any member), panel_assays (union), panel_supported (any member assay supported; absence assay for gene_absent),
  panel_observed. summary_counts section 'lesions'.
- LoF alleles not genotypable in the panel (B-results-95, James 2026-10-27): LoF alleles (lesions of an LoF class or
  gene_absent cited by a counted LoF row) with no supported panel assay stay in the assembly-level numbers unchanged and are
  reported as one count, LoF_alleles_detected_from_assemblies_but_not_genotypable_in_panel (summary_counts.tsv, by scope and
  lesion type). They are not rows of the products lesion / gene tables.

## Events and other result files (B-results-55)
- events.tsv.gz: lof_class = 1 when the event's own class (b_class) is an LoF class; it describes the event type, not
  causality (LoF rows can cite events whose class is not an LoF class). n_LoF_rows_citing = LoF rows citing the event.
  ref / alt are cut at 200 nt for readability (first 100 nt + '...[N nt]'); the full alleles are in events_alleles.jsonl.gz
  (event_id, unit, chr, pos0, ref, alt, merged_from). b07 refuses to write results if an LoF row cites an event id that is not
  in the events table.
- fixed_in_pangenome.tsv: label fixed_in_sampled_cultivated_sorghum / lost_in_sampled_cultivated_sorghum only when LoF calls
  are the majority of the cultivated calls; otherwise no_intact_cultivated_allele_observed (report label only); counts
  n_LoF / n_uncertain / n_intact (all assemblies) and cultivated_LoF / cultivated_uncertain / cultivated_intact.
- gene_summary.tsv counts exclude rows reported separately (report_class, e.g. tandem_unresolved), as the headline does.
- unit_coordinates.tsv: per unit the donor, its chromosome, strand, coding span and coding exons (0-based, half-open, donor
  assembly coordinates) and the BTx623 v5.1 transcript / CDS span where annotated.
- assay_calls.npy (int8; rows = assay_rows.json, columns = panel_names.json; 1 ALT strict carrier / absent, 0 REF / present,
  -1 NA): the final per-assay line calls used by the matrices and the confirmation tables.

## Round 9 (B-results-68 … 76)
- BTx623 allele of a BTx623-model template = the template model's own CDS exons (miniprot cannot place tiny first CDS
  exons; ~630 units). The carrier's own downstream start rescue is the first ATG whose frame runs to the donor stop.
  Donors must be on the template gene's syntenic chromosome. An exon absent next to / inside an N block, and lesions in an
  exon whose read contains N, are missing data. Before a gene is called absent (B-61) its exons are read over the whole
  extracted locus with the divergent-exon rule (not when b04 flags the hit ortholog_not_best_hit). Re-found exons out of
  order -> uncertain (enforced).
- Error-prone-only small indels (flag error_prone_only_indel in events) get panel assays built from the event alone on the
  donor sequence (B-results-91); a supported assay (>= 2 strict ILLUMINA carriers for every such indel, homopolymer or not,
  plus matched-line concordance tested on the error-prone carriers' own lines; B-results-88) makes the event count (flag
  error_prone_indel_panel_supported); nearby events in one carrier are read together (B-results-90); events with N are never
  rescued (B-results-89).
- compare_previous.tsv compares with the previous deliverables named in its 'previous' column (r4 against results_r3).

## Panel gene matrix coding (panel_gene_matrix_v4*.tsv.gz)
(B-results-60, James 2026-10-26) 1 = the line is called ALT (strict carrier) at >= 1 supported LoF assay of the gene
(absence assays: called absent); 0 = the line is called REF (absence: present) at >= 1 supported assay and ALT at none (an
assay where the line is unresolved counts as "does not carry this allele"); NA = no supported assay is callable for the
line. A line carrying an LoF allele that has no supported assay can be 0. Both matrices and their summaries use this coding.

## Row flags (assembly_calls.tsv.gz)
- homopolymer_indel_not_scored: lesions (type@aa) that rested only on homopolymer indels and were not scored.
- tandem_anchor_artifact: insertion edits (pos:+size) that held >= 70% of the gene's own CDS.
- suspicious_no_event: 1 = LoF row with a lesion that has no exact event (kept LoF, flagged).
- rare_absence: 1 = gene_absent LoF in a unit where 1-2 assemblies are called absent.
- insertion_full_length_orf: 1 = insertion_ge50 LoF row whose own ORF (native_len) is >= 0.90 of the template.
- single_assembly_unobserved_in_panel: 1 = LoF row that cannot be confirmed as present in the panel: either it has no event id
  (nothing can be observed), or every lesion (site, B-results-94: union of its member events' carriers) is carried by exactly
  1 assembly (error-prone carriers included) and is not observed (no line called ALT = strict carrier at any assay containing
  a member event, supported or not; absences: no line called absent). The second headline drops these rows: it counts LoF alleles carried by >= 2 assemblies or observed in the panel
  (a visibility filter, not panel confirmation; summary_counts.tsv keys second_headline(alleles_in_>=2_assemblies_or_observed_in_panel):*).
- single_assembly_unobserved_reason: why the row is flagged: no_event; no_assay (no assay contains its lesions' events);
  no_usable_kmers (assays exist but none has >= 3 ALT and >= 3 REF groups); testable_not_seen (a usable assay exists and no
  line is called ALT); empty when not flagged.
- homopolymer_indel_panel_supported: homopolymer events whose supported assay made the row LoF (panel rescue).
- homopolymer_indel_event_ids: homopolymer events behind unscored lesions (assays designed for them).
- tandem_array_005G1926_1932: 1 = unit in the chr5 kafirin-like array Sobic.005G192600-005G193260 (disclosure only).
- lesion_upstream_of_rescued_start: lesions (type@aa) wholly upstream of a rescued in-frame ATG keeping >= 70% of the protein
  (frame-checked), which do not count (James 2026-10-26, including a deleted first exon); disclosed on the rows it affects.
- downstream_met_keeps_ge70: template aa of a downstream in-frame ATG (frame reaching the donor stop, >= 70% of the protein
  kept) on LoF rows that keep the start ATG and whose first lesion is a truncating frameshift or stop (James 2026-10-27; flag
  only, no status change; count LoF_rows_flag:downstream_met_keeps_ge70).
- intact_paralog_in_locus: 1 = LoF row whose carrier locus also holds a full-length intact ORF that is not the syntenic copy
  judged by the allele test (b04 found another quick-intact hit, tandem or in the synteny window; e.g. 001G160700). Flag only:
  the syntenic hit is the hit (James 2026-10-26); count in summary_counts (LoF_rows_flag:intact_paralog_in_locus).
- allele_not_evaluable_cause: why the whole-allele test was not evaluable (anchoring failure: no_chain_k_mer_on_one_flank,
  widened_anchor_pairs_rejected(B-results-4), inconsistent_overlapping_anchors, no_genomic_sequence_or_donor_cds; else the
  allele test's first issue); empty when evaluable. Since B-results-28 an unalignable chain gap no longer makes the test
  not evaluable (it is one unaligned block judged by the exon-presence search); unalignable_chain_gap(...) appears only in
  the 2026-10-25 / r2 comparison column. Table:
  allele_not_evaluable_by_cause.tsv (now vs the 2026-10-25 run).

## Supplementary confirmation tables (supp_reseq_confirmation_by_assembly.tsv, supp_reseq_confirmation_by_lesion.tsv)
Computed from the final assay calls (panel/assay_calls.npy), scope lof_calls. Unit of count (B-results-94): one (lesion = site,
assembly carrier called LoF citing it) pair whose assembly has a same-named panel line; each lesion is counted once per matched
line. The line is read only at assays of member events carried by that assembly. Classes: single_ = the lesion (union of member carriers) is carried
by exactly 1 assembly; single_site_ = single and no event outside the lesion carried by another assembly overlaps a member's
donor span (a stricter "private site" class; absences count as single_site when single); multi_ = 2 or more assemblies;
ge20_ = 20 or more (a subset of multi_, the background rate).
- assembly, panel_name, pair_status (matched, or mismatched_genotype(excluded)), taxon_group, sequencing_platform (long-read
  platform where recorded), census_frameshift_rate, error_prone: as in supp_error_prone_assemblies.tsv.
- Usable assay: >= 3 (MIN_KMER_GROUPS) ALT groups AND >= 3 REF groups after the k-mer filters (absence assays: a callable null, T > 0).
  Only usable assays are read, so an assay that could confirm but never contradict is not counted as a test.
- <class>_n_confirmed: the line is called ALT (absence: absent) at >= 1 usable assay containing the event.
- <class>_n_contradicted: not confirmed and called REF (absence: present) at >= 1 usable such assay.
- <class>_n_line_not_callable: a usable assay exists but the line is NA at every usable one.
- <class>_n_no_usable_kmers: assays contain the event but none is usable.
- <class>_n_tested = confirmed + contradicted + line_not_callable (pairs whose event has a usable assay).
- <class>_n_no_assay: pairs whose event has no assay design.
- <class>_confirmed_rate = confirmed / (confirmed + contradicted); empty when both are 0.
- <class>_usable_assay_fraction = n_tested / (n_tested + n_no_usable_kmers + n_no_assay): the share of pairs that could be
  tested; the confirmed rate describes only that subset.
- by_lesion: one row per lesion class (column lesion_b_class: the lesion's b_class, gene_absent for absences; LoF rows
  can cite lesions whose class is not an LoF class, e.g. stop_lost_by_frameshift) plus 'all', pooled over the matched pairs
  only (n_assembly_pairs; the four mismatched pairs excluded).
"""

def tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t')) if Path(p).exists() else []

def main(run, outdir, run_label=None):
    run, out = Path(run), Path(outdir)
    sc = tsv(out / 'summary_counts.tsv'); bm = tsv(out / 'benchmark_report.tsv'); cp = tsv(out / 'compare_previous.tsv')
    T = json.load(gzip.open(run / 'templates/templates.json.gz'))['units']
    sub = (run / 'submissions.txt').read_text() if (run / 'submissions.txt').exists() else '(no submissions.txt)'
    has_panel = (out / 'assay_panel.tsv').exists()
    panel_status = ('Panel deliverables are included.' if has_panel
                    else 'Assembly-only report. Panel rescues and resequencing confirmation tables were skipped.')
    pack = run / 'kmer/recount_pack.json'
    presence_rule = json.loads(pack.read_text()).get('presence_rule', '') if pack.is_file() else ''
    if run.name == 'C_C1' and 'two-sided assays' not in presence_rule:
        panel_status = ('C_C1 is the historical pre-repair run with 52 assemblies analyzed without HITCHOICE/D14 '
                        'and count-one two-sided calls. The rules below describe the repaired code.')
    L = ['# Workflow B (v6) pangenome LoF census: results', '',
         'Generated automatically by `scripts/b12_readme.py` from this directory and the run copy `%s`.' % (run_label or run), '',
         '## Provenance', f'- Template units: {len(T)} ({json.dumps(dict(collections.Counter(u["template_basis"] for u in T)))})',
         f'- Jobs: `{sub.strip()}`', f'- {panel_status}', f'- Code: see MANIFEST_sha256.txt (scripts/, ref/, logs/decisions.log, SPEC_B_pangenomics.md).', '', RULES, CRULES,
         '## Products', '- Headline: call_scope lof_calls (A-confirmed templates) and missing_assembly_only with an A consensus (assembly level).',
         '- Association variant set: headline + btx623_unconfirmed + shared-model class (+ no-consensus missing rows, assembly level); template_basis per row.', '', BRESULTS,
         '## Counts (summary_counts.tsv)', '| section | key | value |', '|---|---|---|']
    L += [f"| {r['section']} | {r['key']} | {r['value']} |" for r in sc]
    L += ['', '## Benchmarks (benchmark_report.tsv)', '| benchmark | result | detail |', '|---|---|---|']
    L += [f"| {r['benchmark']} | {r['result']} | {r['detail'][:300].replace('|', '/')} |" for r in bm]
    if cp:
        L += ['', f"## Comparison with {cp[0]['previous']} on shared rows (compare_previous.tsv)", '| scope | before | now | rows |', '|---|---|---|---|']
        L += [f"| {r['call_scope']} | {r['status_before']} | {r['status_now']} | {r['n_rows']} |" for r in cp]
    (C.output(out) / 'README.md').write_text('\n'.join(L) + '\n')
    print('README written', out / 'README.md')

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('run')
    parser.add_argument('outdir')
    parser.add_argument('--run-label', help='provenance label for a temporary copy of the run')
    args = parser.parse_args()
    main(args.run, args.outdir, args.run_label)
