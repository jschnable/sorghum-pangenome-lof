"""Synthetic unit tests for Module 02 (cv6lib PAF break parser & classify_v3_9 guards)."""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
MOD02 = REPO_ROOT / "02_ancestral_models"
for p in (str(REPO_ROOT), str(MOD02)):
    if p not in sys.path:
        sys.path.insert(0, p)

import classify_v3_9 as C9
import cv6lib as L


def test_paf_breaks_frameshift_and_stop() -> None:
    # 10M (30nt, 10aa), 1F frameshift at q=10 t=30, 5M (15nt, 5aa); cs has an in-frame taa stop at q=3
    breaks = L._paf_breaks(
        qs=0,
        strand="+",
        ts=1000,
        te=1046,
        cg="10M1F5M",
        cs=":3*taaQ:11",
    )
    kinds = {b[0] for b in breaks}
    assert "frameshift" in kinds
    assert "stop" in kinds
    # Stop at q=3 -> tpos = 9 -> 1-based global = 1000 + 9 + 1 = 1010
    assert ("stop", 3, 1010) in breaks
    # Frameshift at q=10 -> tpos = 30 -> 1-based global = 1000 + 30 + 1 = 1031
    assert ("frameshift", 10, 1031) in breaks


def test_classify_v3_9_guards() -> None:
    class FakeFa:
        def fetch(self, chrom, lo, hi):
            return "GT" + "A" * max(0, hi - lo - 3) + "AG" if hi - lo + 1 >= 4 else "ATG"

    orig_pm = C9.pairwise_metrics
    orig_li = C9.local_identity
    try:
        C9.pairwise_metrics = lambda *a, **kw: dict(
            nterm_diff=0, cterm_diff=0, ident=0.9, internal_gap=0, start_spread=0, end_spread=0
        )
        C9.local_identity = lambda aln, gp, strand, off, W=30: dict(n_up=30, n_dn=30, id_up=0.10, id_dn=0.10)

        ctx_base = dict(
            model=dict(chr="1", strand="+", cds_list=[(100, 200), (301, 640)]),
            qc=dict(prot_len="180", intact="1", start_ATG="1"),
            prot="M" + "A" * 179,
            def_ok=lambda sps: len(set(sps)) >= 3 or {"Zmays", "Msinensis"} <= set(sps),
            array_only=False,
            rbh_partner=[],
            excl=set(),
            tier="conserved",
            fa=FakeFa(),
            neighbors=[],
        )

        with tempfile.TemporaryDirectory() as td:
            # 1. V37-5 single-lesion guard MUST NOT clear 2-cluster frameshift gene; lesion_type deduplicated
            model = dict(
                cons_prot="M" + "A" * 199,
                cons_cds="ATG" + "GCT" * 199 + "TAA",
                exons=[
                    dict(fid="E1", length=300, n_support=3, support=["Zmays", "Msinensis", "Sviridis"]),
                    dict(fid="E2", length=300, n_support=3, support=["Zmays", "Msinensis", "Sviridis"]),
                ],
                cons_introns=[dict(fid="I1")],
                seqs=[dict(species=sp, prot="M" + "A" * 199) for sp in ("Zmays", "Msinensis", "Sviridis")],
                species=["Zmays", "Msinensis", "Sviridis"],
                n_species=3,
            )
            alns = {
                f"{sp}|g1": dict(
                    cov=0.95, identity=0.85, qlen=200, tstart=1, tend=200, start=100, end=700, strand="+",
                    overlaps_span=True, frameshift=1, stopcodon=0,
                    cds=[(100, 200), (301, 700)], stop=(698, 700),
                    breaks=[("frameshift", 50, 250), ("frameshift", 120, 450)],
                )
                for sp in ("Zmays", "Msinensis", "Sviridis")
            }
            alns["Zmays|intact_copy"] = dict(
                cov=0.98, identity=0.95, qlen=180, tstart=1, tend=180, start=100, end=700, strand="+",
                overlaps_span=True, frameshift=0, stopcodon=0,
                cds=[(100, 200), (301, 700)], stop=(698, 700), breaks=[],
            )
            cols, _ = C9._classify("Sobic.TEST1", model, dict(feats=[], alns=alns, strand="+", region=(1, 1000)), ctx_base, td, None)
            assert cols["btx623_model_status"] == "disrupted"
            assert cols["lesion_type"] == "frameshift"

            # 2. Tier-independent rice-only guard
            rice_model = dict(
                cons_prot="M" + "A" * 199,
                cons_cds="ATG" + "GCT" * 199 + "TAA",
                exons=[dict(fid="E1", length=600, n_support=1, support=["Osativa"])],
                cons_introns=[],
                seqs=[dict(species="Osativa", prot="M" + "A" * 199)],
                species=["Osativa"],
                n_species=1,
            )
            rice_alns = {
                "Osativa|o1": dict(
                    cov=0.98, identity=0.75, qlen=200, tstart=1, tend=200, start=100, end=700, strand="+",
                    overlaps_span=True, frameshift=0, stopcodon=0, cds=[(100, 700)], stop=(698, 700), breaks=[],
                )
            }
            ctx_weak = dict(
                ctx_base, tier="weak", model=dict(chr="1", strand="+", cds_list=[(100, 700)]),
                qc=dict(prot_len="200", intact="1", start_ATG="1"), prot="M" + "A" * 199,
            )
            cols_r, _ = C9._classify("Sobic.010G206100", rice_model, dict(feats=[], alns=rice_alns, strand="+", region=(1, 1000)), ctx_weak, td, None)
            assert cols_r["btx623_model_status"] == "model_uncertain"
            assert cols_r["status_reason"] == "rice_only_model"

            # 3. V39-4 Rice Option 1: 2 panicoids + Osativa break -> model_uncertain, not disrupted
            ro1_model = dict(
                cons_prot="M" + "A" * 199,
                cons_cds="ATG" + "GCT" * 199 + "TAA",
                exons=[dict(fid="E1", length=600, n_support=3, support=["Zmays", "Claxum", "Osativa"])],
                cons_introns=[],
                seqs=[dict(species=sp, prot="M" + "A" * 199) for sp in ("Zmays", "Claxum", "Osativa")],
                species=["Zmays", "Claxum", "Osativa"],
                n_species=3,
            )
            ro1_alns = {
                f"{sp}|g1": dict(
                    cov=0.95, identity=0.85, qlen=200, tstart=1, tend=200, start=100, end=700, strand="+",
                    overlaps_span=True, frameshift=1, stopcodon=0, cds=[(100, 700)], stop=(698, 700),
                    breaks=[("frameshift", 100, 400)],
                )
                for sp in ("Zmays", "Claxum", "Osativa")
            }
            ctx_ro1 = dict(ctx_base, model=dict(chr="1", strand="+", cds_list=[(100, 640)]))
            cols_ro1, _ = C9._classify("Sobic.TEST_RO1", ro1_model, dict(feats=[], alns=ro1_alns, strand="+", region=(1, 1000)), ctx_ro1, td, None)
            assert cols_ro1["btx623_model_status"] == "model_uncertain"
            assert cols_ro1["status_reason"].startswith("disruption_threshold_only_with_rice:")
    finally:
        C9.pairwise_metrics = orig_pm
        C9.local_identity = orig_li
