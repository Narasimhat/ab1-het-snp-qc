#!/usr/bin/env python3
"""
accuracy_test.py - reproducible accuracy harness for het_snp_qc.py (standard library only).

It builds synthetic Sanger .ab1 traces with the trace/ABIF writer from generate_demo_ab1.py, for cases
whose ground truth is known by construction, runs het_snp_qc.main() on them (in-process, --json) and
scores the tool's edit call, het-SNP call and combined clone verdict against that truth.

Strata (each is a set of groups; a group = one parental WT trace + several clones sequenced from it):
  noise_donor     9 genotype classes (hom/het edit, WT, dropout, indels, compound, large deletion)
                  x 5 noise levels, --donor mode
  noise_grna      the same idea, --grna only (KO / unguided) mode
  ratio_sweep     homozygous edit with the minor het-SNP allele at 0..1.0 of the major (PASS/WARN/FLAG boundaries)
  edit_fraction   edited allele at 0.05..1.0 of the other allele (HOM / HET / WT boundaries at the edit site)
  edit_position   the intended edit moved around / away from the gRNA window (100 .. 190, PAM, pad edge)
  snp_position    the het-SNP moved into / out of the gRNA exclusion window
  indel_size      same deletion / insertion on both alleles, 1..80 bp (where does INDEL become DELETED_OR_MISSING?)
  multisite       2- and 3-site donors (point edit + PAM-blocking), incl. partial incorporation
  reverse         clone read from the opposite strand (dropout must only be a WARN)
  wt_ratio        parental het-SNP ratio swept below / above the 0.35 anchor threshold

Usage:
  python3 tests/accuracy_test.py                       # full run (~2 min on 4 cores, 10 seeds per cell)
  python3 tests/accuracy_test.py --quick               # 3 seeds per cell, ~30 s
  python3 tests/accuracy_test.py --seeds 20 --jobs 4 --outdir tests/accuracy_out
  python3 tests/accuracy_test.py --strata noise_donor reverse
  python3 -m unittest tests.accuracy_test              # fast sanity tests (demo ground truth, harness fidelity)

Outputs (in --outdir): cases.jsonl (one row per clone with truth, prediction, tool detail and a
reproducible group id), summary.json, summary.md.  The harness never edits the tool.

Ground-truth conventions
  * het-SNP truth comes from the true minor/major allele peak weight ratio r: PASS r>=0.35, FLAG r<0.15,
    WARN between (the tool's documented thresholds). Cases within +/-0.03 of a threshold are "ambiguous"
    and are excluded from scoring (they are reported separately).
  * edit-site truth comes from the construction (which alleles carry the edit / indel). Edited-allele
    fractions within [0.12, 0.19] of the 0.15 double-peak cut-off are ambiguous.
  * a reverse-strand clone with allelic dropout is *expected* to be WARN, not FLAG (documented behaviour).
  * "NO_RESULT" means the tool aborted (exit 64): expected only where the README says it must (no usable
    anchor); otherwise it counts as a miss.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import multiprocessing as mp
import os
import random
import sys
import tempfile
import unittest
from collections import Counter, defaultdict
from typing import Dict, List, Optional, Tuple

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import generate_demo_ab1 as gen  # noqa: E402
import het_snp_qc as qc  # noqa: E402

# --------------------------------------------------------------------------- noise model
# Same trace model as generate_demo_ab1.simulate(); the numeric constants become parameters.
# NOISE["L0"] reproduces the demo files byte for byte (checked by the unit tests).
NOISE = {
    #        baseline sd, per-base height jitter, pull-up, signal, mean Phred
    "L0": dict(sd=2.5, jitter=0.22, pullup=0.06, signal=1500, q=52),   # demo / clean
    "L1": dict(sd=8.0, jitter=0.28, pullup=0.08, signal=1200, q=50),
    "L2": dict(sd=15.0, jitter=0.33, pullup=0.10, signal=900, q=46),
    "L3": dict(sd=25.0, jitter=0.40, pullup=0.12, signal=700, q=42),
    "L4": dict(sd=40.0, jitter=0.50, pullup=0.15, signal=500, q=38),   # severe: anchor auto-detection gives up
}
SPACING, SIGMA, START = gen.SPACING, gen.SIGMA, gen.START


def simulate_noisy(calls, rng, p):
    n = len(calls)
    ploc, pos = [], START
    for _ in range(n):
        pos += SPACING + rng.uniform(-1.2, 1.2)
        ploc.append(int(round(pos)))
    nsamp = ploc[-1] + 160
    shift = {"A": 0.0, "C": 0.6, "G": -0.4, "T": 0.9}
    base_off = {"A": 38, "C": 31, "G": 44, "T": 35}
    ch = {L: [base_off[L] + rng.gauss(0, p["sd"]) for _ in range(nsamp)] for L in "ACGT"}
    bases, qual = [], []
    for i, comp in enumerate(calls):
        env = min(1.0, 0.35 + i / 45.0) * (1.0 - 0.45 * max(0.0, (i - 300) / 400.0))
        height = p["signal"] * env * math.exp(rng.gauss(0, p["jitter"]))
        c = ploc[i]
        for L, w in comp:
            amp = height * w
            for x in range(c - 12, c + 13):
                ch[L][x] += amp * math.exp(-((x - c - shift[L]) ** 2) / (2 * SIGMA ** 2))
        for L in "ACGT":
            if L not in [l for l, _ in comp]:
                amp = height * rng.uniform(0.0, p["pullup"])
                for x in range(c - 8, c + 9):
                    ch[L][x] += amp * math.exp(-((x - c) ** 2) / (2 * (SIGMA * 1.3) ** 2))
        ranked = sorted(comp, key=lambda t: -t[1])
        mixed = len(comp) > 1 and ranked[1][1] >= 0.15
        letter = ranked[0][0]
        if mixed and rng.random() < 0.5 and i == gen.SNP2_IDX:
            letter = "N"
        bases.append(letter)
        if i < 25 or i > n - 45:
            q = max(6, int(rng.gauss(18, 5)))
        else:
            q = max(30 if p["q"] >= 44 else 6, min(60, int(rng.gauss(p["q"], 4))))
        if mixed:
            q = int(rng.uniform(7, 14))
        qual.append(q)
    for L in ch:
        ch[L] = [max(0, int(round(v))) for v in ch[L]]
    return ch, ploc, "".join(bases), qual


@contextlib.contextmanager
def noise_model(level):
    """Temporarily route generate_demo_ab1.build_file() through simulate_noisy()."""
    p = NOISE[level]
    old = gen.simulate
    gen.simulate = lambda calls, rng: simulate_noisy(calls, rng, p)
    try:
        yield
    finally:
        gen.simulate = old


# --------------------------------------------------------------------------- sequence helpers
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
CUT_IDX = gen.EDIT_IDX            # 0-based base left of the Cas9 cut (126)
GRNA = (gen.GRNA_START, gen.GRNA_START + gen.GRNA_LEN)


def apply_sites(h: str, sites: Dict[int, str]) -> str:
    out = list(h)
    for i, b in sites.items():
        out[i] = b
    return "".join(out)


def ins(h: str, seq: str = "T") -> str:
    """insert `seq` after base index CUT_IDX (sequence length +len(seq))"""
    return h[:CUT_IDX + 1] + seq + h[CUT_IDX + 1:]


def dele(h: str, k: int, start: Optional[int] = None) -> str:
    """delete k bases centred on the cut (or starting at `start`)"""
    s = CUT_IDX + 1 - k // 2 if start is None else start
    return h[:s] + h[s + k:]


def rc_calls(calls):
    return [[(COMP[L], w) for L, w in c] for c in reversed(calls)]


def sample_calls(hA: str, hB: str, wA: float, wB: float):
    return gen.sample_calls(hA, hB, wA, wB)


def truth_het(r: float, reverse_dropout_ok: bool = False) -> Tuple[str, bool]:
    """(PASS|WARN|FLAG, ambiguous) from the true minor/major allele weight ratio."""
    amb = abs(r - qc.PASS_RATIO) < 0.03 or abs(r - qc.FLAG_RATIO) < 0.03
    t = "PASS" if r >= qc.PASS_RATIO else ("FLAG" if r < qc.FLAG_RATIO else "WARN")
    return t, amb


def label(edit_call: str, het: str) -> str:
    """short combined-verdict label (mirrors qc.combined_verdict's table)"""
    if edit_call in (None, "", "NO_RESULT"):
        return "NO_RESULT"
    if edit_call == "DELETED_OR_MISSING":
        return "LOCUS_MISSING"
    if edit_call in qc.HOM_LIKE:
        return {"PASS": "TRUE_HOM", "FLAG": "FALSE_HOM"}.get(het, "UNCONF_HOM")
    if edit_call in qc.HET_LIKE:
        return {"PASS": "CONF_HET", "FLAG": "HET_LOH"}.get(het, "HET_CHECK")
    if edit_call == "WT":
        return {"PASS": "WT", "FLAG": "WT_DROPOUT"}.get(het, "WT_CHECK")
    return "MIXED_DROPOUT" if het == "FLAG" else "MIXED"


# --------------------------------------------------------------------------- case construction
# A case is built by build_case(cls, params, ctx, rng) -> (calls, truth)
#   truth = dict(edit=<expected edit call>, het=<PASS|WARN|FLAG>, amb=<bool>, note=str)

def intact_w(rng):
    u = rng.uniform(0.6, 1.0)
    return (1.0, u) if rng.random() < 0.5 else (u, 1.0)


def dropout_w(rng, residual=0.10):
    u = rng.uniform(0.0, residual)
    return (1.0, u) if rng.random() < 0.5 else (u, 1.0)


class Ctx:
    def __init__(self, hap1, hap2, sites, mode):
        self.h1, self.h2, self.sites, self.mode = hap1, hap2, sites, mode   # sites: {idx: newbase}

    def E(self, h):
        return apply_sites(h, self.sites)


def mk_truth(edit, w=None, r=None, reverse=False, amb_edit=False, note=""):
    if w is not None:
        r = min(w) / max(w)
    if r is None:
        het, amb = "PASS", False
    else:
        het, amb = truth_het(r)
    if reverse and het == "FLAG":
        het = "WARN"        # documented: opposite-strand collapse is downgraded to WARN
    return dict(edit=edit, het=het, amb=amb or amb_edit, note=note, r=None if r is None else round(r, 3))


INDELS = [("ins", 1), ("ins", 2), ("ins", 5), ("del", 1), ("del", 2), ("del", 4), ("del", 10)]
HOM_INDELS = [("ins", 1), ("ins", 2), ("del", 1), ("del", 3), ("del", 8), ("del", 20), ("del", 45)]
BIG_DELS = [55, 70, 100]


def indel_edit_truth(kind, k, donor):
    """expected edit call for the same indel on both alleles. A deletion eats into the 12-bp flanks that the
    tool uses to find the edit window once it reaches ~36 bp (cut-centred), so it is then (correctly)
    DELETED_OR_MISSING; an insertion is tolerated up to the +/-50 bp search range."""
    small = "INDEL_OR_MIXED" if donor else "HOM_INDEL"
    if kind == "del":
        return ("DELETED_OR_MISSING", False) if k >= 40 else (small, 30 < k < 40)
    return ("DELETED_OR_MISSING", False) if k >= 60 else (small, 40 < k < 60)


def do_indel(h, kind, k):
    return ins(h, "T" * k) if kind == "ins" else dele(h, k)


def build_case(cls, prm, ctx: Ctx, rng):
    h1, h2, E = ctx.h1, ctx.h2, ctx.E
    donor = ctx.mode == "donor"
    rev = prm.get("reverse", False)

    def finish(calls, truth):
        return (rc_calls(calls) if rev else calls), truth

    if cls == "WT":
        w = prm.get("w") or intact_w(rng)
        return finish(sample_calls(h1, h2, *w), mk_truth("WT", w, reverse=rev))
    if cls == "WT_DROP":
        w = prm.get("w") or dropout_w(rng)
        return finish(sample_calls(h1, h2, *w), mk_truth("WT", w, reverse=rev))

    if cls in ("HOM", "HOM_DROP"):
        w = prm.get("w") or (intact_w(rng) if cls == "HOM" else dropout_w(rng))
        edit = "HOM_EDIT" if donor else "HOM_SUBSTITUTION"
        return finish(sample_calls(E(h1), E(h2), *w), mk_truth(edit, w, reverse=rev))

    if cls == "HET":
        w = prm.get("w") or intact_w(rng)
        edited_on = prm.get("edited_on") or rng.choice((1, 2))
        a, b = (E(h1), h2) if edited_on == 1 else (h1, E(h2))
        edit = "HET_EDIT" if donor else "HET_OR_MIXED_EDIT"
        return finish(sample_calls(a, b, *w), mk_truth(edit, w, reverse=rev))

    if cls == "EDIT_FRACTION":                 # allele 2 is the minor allele (weight f); `on` = edited allele
        f, on = prm["f"], prm["edited_on"]
        a, b = (E(h1), h2) if on == 1 else (h1, E(h2))
        w = (1.0, f)
        if f >= 0.15:
            edit = "HET_EDIT"
        else:
            edit = "HOM_EDIT" if on == 1 else "WT"
        if not donor:
            edit = {"HOM_EDIT": "HOM_SUBSTITUTION", "WT": "WT", "HET_EDIT": "HET_OR_MIXED_EDIT"}[edit]
        return sample_calls(a, b, *w), mk_truth(edit, w, amb_edit=0.12 <= f <= 0.19)

    if cls == "HET_INDEL":                     # one allele carries an indel (optionally also the edit)
        kind, k = prm.get("indel") or rng.choice(INDELS)
        w = prm.get("w") or intact_w(rng)
        with_edit = donor and rng.random() < 0.5
        mutated = do_indel(E(h1) if with_edit else h1, kind, k)
        edit = "INDEL_OR_MIXED" if donor else "HET_OR_MIXED_EDIT"
        return finish(sample_calls(mutated, h2, *w), mk_truth(edit, w, note="%s%d" % (kind, k)))

    if cls in ("HOM_INDEL", "HOM_INDEL_DROP"):          # same indel on both alleles (optionally one allele lost)
        kind, k = prm.get("indel") or rng.choice(HOM_INDELS)
        w = prm.get("w") or (intact_w(rng) if cls == "HOM_INDEL" else dropout_w(rng))
        a = do_indel(E(h1) if donor else h1, kind, k)
        b = do_indel(E(h2) if donor else h2, kind, k)
        edit, amb = indel_edit_truth(kind, k, donor)
        return finish(sample_calls(a, b, *w), mk_truth(edit, w, amb_edit=amb, note="%s%d" % (kind, k)))

    if cls == "COMPOUND":                      # edit on allele 1, indel on allele 2 (very common in practice)
        kind, k = prm.get("indel") or rng.choice(INDELS)
        w = prm.get("w") or intact_w(rng)
        return finish(sample_calls(E(h1), do_indel(h2, kind, k), *w),
                      mk_truth("INDEL_OR_MIXED" if donor else "HET_OR_MIXED_EDIT", w, note="edit/%s%d" % (kind, k)))

    if cls == "LARGE_DEL":                     # same >50 bp deletion on both alleles (primer sites intact)
        k = prm.get("k") or rng.choice(BIG_DELS)
        w = prm.get("w") or intact_w(rng)
        return finish(sample_calls(dele(h1, k), dele(h2, k), *w), mk_truth("DELETED_OR_MISSING", w, note="del%d" % k))

    if cls == "PARTIAL":                       # multi-site donor: only a subset of the sites incorporated
        w = prm.get("w") or intact_w(rng)
        keep = prm["keep"]
        part = {i: b for i, b in ctx.sites.items() if i in keep}
        return (finish(sample_calls(apply_sites(h1, part), apply_sites(h2, part), *w),
                       mk_truth("INDEL_OR_MIXED", w, note="partial %s" % sorted(keep))))
    raise ValueError(cls)


# --------------------------------------------------------------------------- groups
CLS_DONOR = [("HOM", 2), ("HOM_DROP", 2), ("HET", 2), ("WT", 2), ("WT_DROP", 2), ("HET_INDEL", 2),
             ("HOM_INDEL", 2), ("HOM_INDEL_DROP", 1), ("COMPOUND", 2), ("LARGE_DEL", 1)]
CLS_GRNA = [("HOM", 2), ("HOM_DROP", 2), ("HET", 2), ("WT", 2), ("WT_DROP", 2), ("HET_INDEL", 2),
            ("HOM_INDEL", 2), ("HOM_INDEL_DROP", 1), ("LARGE_DEL", 1)]


def spec(cls, n=1, **prm):
    return [(cls, dict(prm)) for _ in range(n)]


def make_groups(strata, seeds, base_seed):
    G = []

    def add(stratum, key, **kw):
        kw.setdefault("noise", "L0")
        kw.setdefault("snps", (gen.SNP1_IDX, gen.SNP2_IDX))
        kw.setdefault("sites", {CUT_IDX: None})
        kw.setdefault("wt_w2", None)
        kw.setdefault("expect_noresult", False)
        G.append(dict(stratum=stratum, gid="%s|%s|seed%d" % (stratum, key, kw.pop("seed")), base_seed=base_seed, **kw))

    for s in range(seeds):
        if "noise_donor" in strata:
            for lv in NOISE:
                cases = [c for cls, n in CLS_DONOR for c in spec(cls, n)]
                add("noise_donor", lv, seed=s, mode="donor", noise=lv, cases=cases)
        if "noise_grna" in strata:
            for lv in NOISE:
                cases = [c for cls, n in CLS_GRNA for c in spec(cls, n)]
                add("noise_grna", lv, seed=s, mode="grna", noise=lv, cases=cases)
        if "ratio_sweep" in strata:
            for lv in ("L0", "L2"):
                cases = []
                for r in (0.0, 0.03, 0.06, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.34, 0.40, 0.50, 0.65, 0.80, 1.0):
                    for flip in (False, True):
                        cases.append(("HOM", dict(w=(r, 1.0) if flip else (1.0, r), tag="r=%.2f" % r)))
                add("ratio_sweep", lv, seed=s, mode="donor", noise=lv, cases=cases)
        if "edit_fraction" in strata:
            for lv in ("L0", "L2"):
                cases = []
                for f in (0.03, 0.06, 0.10, 0.14, 0.18, 0.25, 0.40, 0.60, 0.85, 1.0):
                    for on in (1, 2):
                        cases.append(("EDIT_FRACTION", dict(f=f, edited_on=on, tag="f=%.2f/on%d" % (f, on))))
                add("edit_fraction", lv, seed=s, mode="donor", noise=lv, cases=cases)
        if "edit_position" in strata:
            for lv in ("L0", "L2"):
                for pos in (95, 105, 110, 115, 120, 124, 126, 128, 130, 132, 135, 140, 150, 160, 175, 190):
                    cases = [c for cls, n in (("HOM", 2), ("HOM_DROP", 2), ("HET", 2), ("WT", 1), ("WT_DROP", 1),
                                              ("HET_INDEL", 1))
                             for c in spec(cls, n)]
                    add("edit_position", "%s|pos%d" % (lv, pos), seed=s, mode="donor", noise=lv,
                        sites={pos: None}, cases=cases)
        if "snp_position" in strata:
            for pos in (60, 85, 100, 120, 140, 154, 155, 156, 160, 175, 200):
                cases = [c for cls, n in (("HOM", 2), ("HOM_DROP", 2), ("HET", 1), ("WT", 1), ("WT_DROP", 1))
                         for c in spec(cls, n)]
                add("snp_position", "snp%d" % pos, seed=s, mode="donor", snps=(pos, gen.SNP2_IDX), cases=cases)
            # a single anchor: inside the exclusion window (0-based 85..154) the tool must refuse; just outside it must work
            for pos in (84, 85, 100, 140, 154, 155):
                cases = [c for cls, n in (("HOM", 2), ("HOM_DROP", 2)) for c in spec(cls, n)]
                add("snp_position", "only_snp%d" % pos, seed=s, mode="donor", snps=(pos,), cases=cases,
                    expect_noresult=85 <= pos <= 154)
        if "indel_size" in strata:
            for mode in ("donor", "grna"):
                cases = []
                for k in (1, 3, 8, 15, 20, 25, 30, 33, 36, 40, 44, 50, 60, 80):
                    cases.append(("HOM_INDEL", dict(indel=("del", k), tag="del%d" % k)))
                for k in (1, 2, 5, 10, 20, 30, 40, 50, 60, 80):
                    cases.append(("HOM_INDEL", dict(indel=("ins", k), tag="ins%d" % k)))
                add("indel_size", mode, seed=s, mode=mode, cases=cases)
        if "multisite" in strata:
            for name, sites in (("2site", {CUT_IDX: None, 131: None}), ("3site", {CUT_IDX: None, 131: None, 134: None})):
                cases = []
                for cls, n in (("HOM", 2), ("HOM_DROP", 2), ("HET", 2), ("WT", 1)):
                    cases += spec(cls, n)
                for keep in ([CUT_IDX], [131]):
                    cases += spec("PARTIAL", 2, keep=keep)
                add("multisite", name, seed=s, mode="donor", sites=sites, cases=cases)
        if "reverse" in strata:
            for lv in ("L0", "L2"):
                cases = [c for cls, n in (("HOM", 2), ("HOM_DROP", 3), ("HET", 2), ("WT", 2), ("WT_DROP", 2),
                                          ("HET_INDEL", 1)) for c in spec(cls, n)]
                for _, p in cases:
                    p["reverse"] = True
                add("reverse", lv, seed=s, mode="donor", noise=lv, cases=cases)
        if "wt_ratio" in strata:
            for r in (0.20, 0.28, 0.33, 0.40, 0.50, 0.70, 1.0):
                cases = [c for cls, n in (("HOM", 2), ("HOM_DROP", 2), ("WT", 1)) for c in spec(cls, n)]
                add("wt_ratio", "wt%.2f" % r, seed=s, mode="donor", wt_w2=r, cases=cases)
    return G


def expected_noresult(g):
    """README-documented abort: no WT het-SNP can be used as an anchor."""
    if g["expect_noresult"]:
        return True
    r = g["wt_w2"]
    return r is not None and r < 0.31


def ambiguous_group(g):
    r = g["wt_w2"]
    return r is not None and 0.31 <= r <= 0.39


# --------------------------------------------------------------------------- run one group
def make_haps(rng, snps):
    h1 = list(gen.make_amplicon(rng))
    h2 = list(h1)
    for p in snps:
        h2[p] = TRANSITION[h1[p]]
    return "".join(h1), "".join(h2)


def run_group(g):
    rng = random.Random("%s|%s" % (g["base_seed"], g["gid"]))
    h1, h2 = make_haps(rng, g["snps"])
    sites = {}
    for pos in g["sites"]:
        sites[pos] = "T" if pos == CUT_IDX else TRANSITION[h1[pos]]
    ctx = Ctx(h1, h2, sites, g["mode"])
    grna = h1[GRNA[0]:GRNA[1]]
    edited1 = apply_sites(h1, sites)
    lo_s, hi_s = min(sites), max(sites)
    if lo_s == hi_s:
        d0 = max(0, lo_s - 14)
        donor = edited1[d0:d0 + 30]
    else:
        d0 = lo_s - 8
        donor = edited1[d0:d0 + max(30, hi_s - lo_s + 17)]
    wt_w = (1.0, g["wt_w2"] if g["wt_w2"] is not None else rng.uniform(0.75, 1.0))

    rows, err = [], None
    with tempfile.TemporaryDirectory(prefix="ab1acc_") as tmp:
        with noise_model(g["noise"]):
            gen.build_file(os.path.join(tmp, "wt.ab1"), "WT", sample_calls(h1, h2, *wt_w), rng)
            clones = []
            for i, (cls, prm) in enumerate(g["cases"]):
                calls, truth = build_case(cls, prm, ctx, rng)
                name = "c%03d_%s" % (i, cls)
                gen.build_file(os.path.join(tmp, name + ".ab1"), name, calls, rng)
                clones.append((name, cls, prm, truth))
        args = ["--wt", os.path.join(tmp, "wt.ab1")] + [os.path.join(tmp, n + ".ab1") for n, *_ in clones]
        args += ["--grna", grna] + (["--donor", donor] if g["mode"] == "donor" else [])
        args += ["--no-plot", "--no-color", "--json", os.path.join(tmp, "out.json")]
        out, errbuf = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(errbuf):
            rc = qc.main(args)
        err = errbuf.getvalue().strip() or None
        res = {}
        if os.path.exists(os.path.join(tmp, "out.json")):
            with open(os.path.join(tmp, "out.json"), encoding="utf-8") as fh:
                doc = json.load(fh)
            res = {c["clone"]: c for c in doc["clones"]}
            anchors = len(doc["anchors"])
        else:
            anchors = 0
    exp_nr = expected_noresult(g)
    amb_g = ambiguous_group(g)
    for name, cls, prm, truth in clones:
        c = res.get(name)
        pred_edit = c["edit_call"] if c else "NO_RESULT"
        pred_het = c["overall_verdict"] if c else "NO_RESULT"
        t_edit, t_het = truth["edit"], truth["het"]
        t_label = "NO_RESULT" if exp_nr else label(t_edit, t_het)
        rows.append(dict(
            gid=g["gid"], stratum=g["stratum"], mode=g["mode"], noise=g["noise"], cls=cls,
            tag=prm.get("tag") or truth.get("note") or "", reverse=bool(prm.get("reverse")),
            case=name, truth_edit="NO_RESULT" if exp_nr else t_edit, truth_het="NO_RESULT" if exp_nr else t_het,
            truth_label=t_label, truth_ratio=truth["r"], ambiguous=bool(truth["amb"] or amb_g),
            pred_edit=pred_edit, pred_het=pred_het, pred_label=label(pred_edit, pred_het),
            detail=(c or {}).get("edit_detail") or (err or ""), exit_code=rc, anchors=anchors,
            grna=grna, donor=donor if g["mode"] == "donor" else None))
    return rows


# --------------------------------------------------------------------------- metrics
def pct(a, b):
    return "n/a" if b == 0 else "%.1f%% (%d/%d)" % (100.0 * a / b, a, b)


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(out)


def confusion(rows, tkey, pkey):
    cnt = Counter((r[tkey], r[pkey]) for r in rows)
    ts = sorted({t for t, _ in cnt})
    ps = sorted({p for _, p in cnt})
    body = [[t] + [cnt.get((t, p), "") or "." for p in ps] + [sum(cnt.get((t, p), 0) for p in ps)] for t in ts]
    return md_table(["truth \\ predicted"] + ps + ["n"], body)


def binary(rows, is_pos, is_pred_pos):
    tp = fp = tn = fn = 0
    for r in rows:
        t, p = is_pos(r), is_pred_pos(r)
        tp += t and p
        fn += t and not p
        fp += (not t) and p
        tn += (not t) and not p
    return dict(tp=tp, fn=fn, fp=fp, tn=tn)


def fmt_bin(b):
    return ("TP=%d FN=%d FP=%d TN=%d | sensitivity %s | specificity %s | FNR %s | FPR %s"
            % (b["tp"], b["fn"], b["fp"], b["tn"], pct(b["tp"], b["tp"] + b["fn"]), pct(b["tn"], b["tn"] + b["fp"]),
               pct(b["fn"], b["tp"] + b["fn"]), pct(b["fp"], b["fp"] + b["tn"])))


# classes where one allele is shifted by a heterozygous indel upstream of the anchors: the two alleles'
# traces are out of register at the SNP, so a clean A/G double peak cannot be expected there.
SHIFTED = {"HET_INDEL", "COMPOUND"}
TYPICAL = ("L0", "L1", "L2")      # noise levels at which the tool is expected to work (L3-L4 are stress tests)
INDEL_LIKE = {"INDEL_OR_MIXED", "HOM_INDEL", "HET_OR_MIXED_EDIT", "DELETED_OR_MISSING"}
EDITED_TRUTH = {"HOM_EDIT", "HET_EDIT"}


def summarize(rows):
    S = {}
    scored = [r for r in rows if not r["ambiguous"]]
    S["n_total"], S["n_scored"], S["n_ambiguous"] = len(rows), len(scored), len(rows) - len(scored)

    def acc(sub, tk, pk):
        return sum(1 for r in sub if r[tk] == r[pk])

    def block(sub):
        ans = [r for r in sub if r["pred_label"] != "NO_RESULT" or r["truth_label"] == "NO_RESULT"]
        return dict(n=len(sub), edit=acc(sub, "truth_edit", "pred_edit"), het=acc(sub, "truth_het", "pred_het"),
                    label=acc(sub, "truth_label", "pred_label"), answered=len(ans),
                    label_ans=acc(ans, "truth_label", "pred_label"))

    S["overall"] = block(scored)
    typ = [r for r in scored if r["noise"] in TYPICAL]
    S["typical"] = block(typ)
    S["typical_noshift"] = block([r for r in typ if r["cls"] not in SHIFTED])
    S["typical_dropout"] = binary([r for r in typ if not r["reverse"] and r["cls"] not in SHIFTED
                                   and r["truth_het"] in ("PASS", "FLAG")],
                                  lambda r: r["truth_het"] == "FLAG", lambda r: r["pred_het"] == "FLAG")
    S["by_stratum"] = {k: block([r for r in scored if r["stratum"] == k]) for k in sorted({r["stratum"] for r in scored})}
    S["by_noise"] = {k: block([r for r in scored if r["noise"] == k and r["stratum"].startswith("noise_")])
                     for k in NOISE}
    S["by_class"] = {k: block([r for r in scored if r["cls"] == k]) for k in sorted({r["cls"] for r in scored})}
    # dropout binary (positive = true minor allele ratio < 0.15, same-strand reads, a result was expected)
    ds = [r for r in scored if not r["reverse"] and r["truth_het"] in ("PASS", "FLAG", "WARN")
          and r["cls"] not in SHIFTED]
    ds_strict = [r for r in ds if r["truth_het"] != "WARN"]
    S["dropout_flag"] = binary(ds_strict, lambda r: r["truth_het"] == "FLAG", lambda r: r["pred_het"] == "FLAG")
    S["dropout_flag_or_warn"] = binary(ds_strict, lambda r: r["truth_het"] == "FLAG",
                                       lambda r: r["pred_het"] in ("FLAG", "WARN"))
    S["dropout_flag_nonoise"] = binary([r for r in ds_strict if r["noise"] == "L0"],
                                       lambda r: r["truth_het"] == "FLAG", lambda r: r["pred_het"] == "FLAG")
    sh = [r for r in scored if r["cls"] in SHIFTED and not r["reverse"]]
    S["shifted"] = dict(n=len(sh), flag=sum(1 for r in sh if r["pred_het"] == "FLAG"),
                        warn=sum(1 for r in sh if r["pred_het"] == "WARN"),
                        inconclusive=sum(1 for r in sh if r["pred_het"] == "INCONCLUSIVE"),
                        edit_ok=sum(1 for r in sh if r["pred_edit"] == r["truth_edit"]))
    rv = [r for r in scored if r["reverse"] and r["truth_het"] != "NO_RESULT"]
    S["reverse_dropout"] = dict(
        n=sum(1 for r in rv if r["truth_het"] == "WARN"),
        warn=sum(1 for r in rv if r["truth_het"] == "WARN" and r["pred_het"] == "WARN"),
        flag=sum(1 for r in rv if r["truth_het"] == "WARN" and r["pred_het"] == "FLAG"),
        pass_=sum(1 for r in rv if r["truth_het"] == "WARN" and r["pred_het"] == "PASS"))
    # false-homozygote trap: truth FALSE_HOM
    fh = [r for r in scored if r["truth_label"] == "FALSE_HOM"]
    S["false_hom"] = dict(n=len(fh), caught=sum(1 for r in fh if r["pred_label"] == "FALSE_HOM"),
                          missed_as_true_hom=sum(1 for r in fh if r["pred_label"] == "TRUE_HOM"),
                          other=Counter(r["pred_label"] for r in fh if r["pred_label"] not in ("FALSE_HOM",)))
    nd = [r for r in scored if r["truth_label"] == "TRUE_HOM"]
    S["true_hom"] = dict(n=len(nd), pass_=sum(1 for r in nd if r["pred_label"] == "TRUE_HOM"),
                         flagged_false_hom=sum(1 for r in nd if r["pred_label"] == "FALSE_HOM"),
                         other=Counter(r["pred_label"] for r in nd if r["pred_label"] != "TRUE_HOM"))
    # edit-site binary metrics on donor-mode, anything that produced a result
    dm = [r for r in scored if r["mode"] == "donor" and r["truth_edit"] != "NO_RESULT"]
    S["hdr_detect"] = binary(dm, lambda r: r["truth_edit"] in EDITED_TRUTH,
                             lambda r: r["pred_edit"] in EDITED_TRUTH)
    edited = [r for r in dm if r["truth_edit"] in EDITED_TRUTH]
    S["zygosity"] = dict(n=len(edited), ok=sum(1 for r in edited if r["pred_edit"] == r["truth_edit"]))
    allm = [r for r in scored if r["truth_edit"] != "NO_RESULT"]
    S["indel_detect"] = binary(allm, lambda r: r["truth_edit"] in INDEL_LIKE, lambda r: r["pred_edit"] in INDEL_LIKE)
    S["no_result"] = dict(
        expected=sum(1 for r in scored if r["truth_label"] == "NO_RESULT"),
        expected_ok=sum(1 for r in scored if r["truth_label"] == "NO_RESULT" and r["pred_label"] == "NO_RESULT"),
        unexpected=sum(1 for r in scored if r["truth_label"] != "NO_RESULT" and r["pred_label"] == "NO_RESULT"))
    return S


def failure_groups(rows, limit=40):
    bad = [r for r in rows if not r["ambiguous"] and r["truth_label"] != r["pred_label"]]
    key = lambda r: (r["stratum"], r["cls"], r["truth_label"], r["pred_label"], r["pred_edit"], r["pred_het"])
    g = defaultdict(list)
    for r in bad:
        g[key(r)].append(r)
    total = Counter()
    for k, v in g.items():
        total[k] = len(v)
    out = []
    for k, n in total.most_common(limit):
        ex = g[k][0]
        out.append((k, n, ex))
    return bad, out


def write_markdown(path, rows, S, args):
    L = []
    P = L.append
    P("# ab1-het-snp-qc accuracy harness results\n")
    P("seeds per cell: %d, base seed: %s, strata: %s. Cases: %d total, %d scored, %d ambiguous (within +/-0.03 of a threshold, excluded).\n"
      % (args.seeds, args.base_seed, ", ".join(args.strata), S["n_total"], S["n_scored"], S["n_ambiguous"]))
    o = S["overall"]
    P("## Headline\n")
    P(md_table(["metric", "result"], [
        ["combined-verdict accuracy (aborts count as wrong)", pct(o["label"], o["n"])],
        ["combined-verdict accuracy, cases where the tool answered", pct(o["label_ans"], o["answered"])],
        ["coverage (tool produced a result)", pct(o["answered"], o["n"])],
        ["verdict accuracy, noise L0-L2 (all classes)", pct(S["typical"]["label"], S["typical"]["n"])],
        ["verdict accuracy, noise L0-L2, excl. het-indel classes", pct(S["typical_noshift"]["label"], S["typical_noshift"]["n"])],
        ["dropout detection (FLAG), noise L0-L2", fmt_bin(S["typical_dropout"])],
        ["edit-call accuracy", pct(o["edit"], o["n"])],
        ["het-SNP call accuracy", pct(o["het"], o["n"])],
        ["allelic-dropout detection (FLAG), same-strand, excl. het-indel classes", fmt_bin(S["dropout_flag"])],
        ["  ... clean traces (L0) only", fmt_bin(S["dropout_flag_nonoise"])],
        ["  ... FLAG or WARN counted as caught", fmt_bin(S["dropout_flag_or_warn"])],
        ["false-homozygote trap caught as FALSE_HOM", pct(S["false_hom"]["caught"], S["false_hom"]["n"])],
        ["false homozygote passed as TRUE_HOM (dangerous)", pct(S["false_hom"]["missed_as_true_hom"], S["false_hom"]["n"])],
        ["true homozygote passed as TRUE_HOM", pct(S["true_hom"]["pass_"], S["true_hom"]["n"])],
        ["true homozygote wrongly called FALSE_HOM", pct(S["true_hom"]["flagged_false_hom"], S["true_hom"]["n"])],
        ["het-indel / compound clones (alleles intact): het-SNP verdict FLAG / WARN / INCONCLUSIVE",
         "%d / %d / %d of %d (edit call correct %s)" % (S["shifted"]["flag"], S["shifted"]["warn"],
                                                         S["shifted"]["inconclusive"], S["shifted"]["n"],
                                                         pct(S["shifted"]["edit_ok"], S["shifted"]["n"]))],
        ["HDR edit detection (edited vs not)", fmt_bin(S["hdr_detect"])],
        ["zygosity of detected edits (HOM vs HET)", pct(S["zygosity"]["ok"], S["zygosity"]["n"])],
        ["indel / mixed / deletion detection", fmt_bin(S["indel_detect"])],
        ["reverse-strand dropout -> WARN as documented", "%s; FLAG %d, PASS %d" % (
            pct(S["reverse_dropout"]["warn"], S["reverse_dropout"]["n"]), S["reverse_dropout"]["flag"],
            S["reverse_dropout"]["pass_"])],
        ["tool aborted where documented / unexpectedly", "%d/%d expected aborts OK; %d unexpected aborts" % (
            S["no_result"]["expected_ok"], S["no_result"]["expected"], S["no_result"]["unexpected"])],
    ]))
    P("\n## Accuracy by stratum\n")
    P(md_table(["stratum", "n", "coverage", "verdict (all)", "verdict (answered)", "edit call (all)", "het-SNP call (all)"],
               [[k, v["n"], pct(v["answered"], v["n"]), pct(v["label"], v["n"]), pct(v["label_ans"], v["answered"]),
                 pct(v["edit"], v["n"]), pct(v["het"], v["n"])]
                for k, v in S["by_stratum"].items()]))
    P("\n## Accuracy by noise level (noise_* strata)\n")
    P(md_table(["level", "sd / jitter / pull-up / signal / Phred", "n", "coverage", "verdict (answered)", "edit call (all)", "het-SNP call (all)"],
               [[k, "%g / %g / %g / %g / %g" % tuple(NOISE[k][x] for x in ("sd", "jitter", "pullup", "signal", "q")),
                 v["n"], pct(v["answered"], v["n"]), pct(v["label_ans"], v["answered"]), pct(v["edit"], v["n"]),
                 pct(v["het"], v["n"])]
                for k, v in S["by_noise"].items() if v["n"]]))
    P("\n## Accuracy by genotype class\n")
    P(md_table(["class", "n", "coverage", "verdict (answered)", "edit call (all)", "het-SNP call (all)"],
               [[k, v["n"], pct(v["answered"], v["n"]), pct(v["label_ans"], v["answered"]), pct(v["edit"], v["n"]),
                 pct(v["het"], v["n"])]
                for k, v in S["by_class"].items()]))
    scored = [r for r in rows if not r["ambiguous"]]
    for title, sub in (("Combined verdict, all scored cases", scored),
                       ("Combined verdict, clean traces (L0), same strand",
                        [r for r in scored if r["noise"] == "L0" and not r["reverse"]])):
        P("\n## Confusion matrix: %s\n" % title)
        P(confusion(sub, "truth_label", "pred_label"))
    P("\n## Confusion matrix: edit call, --donor mode\n")
    P(confusion([r for r in scored if r["mode"] == "donor"], "truth_edit", "pred_edit"))
    P("\n## Confusion matrix: edit call, --grna only mode\n")
    P(confusion([r for r in scored if r["mode"] == "grna"], "truth_edit", "pred_edit"))
    P("\n## Confusion matrix: het-SNP verdict (same strand)\n")
    P(confusion([r for r in scored if not r["reverse"]], "truth_het", "pred_het"))
    # sweeps
    P("\n## Sweep: minor het-SNP allele ratio -> het-SNP call (all ratio_sweep cases, ambiguous included)\n")
    sw = defaultdict(Counter)
    for r in rows:
        if r["stratum"] == "ratio_sweep":
            sw[(r["noise"], r["tag"])][r["pred_het"]] += 1
    P(md_table(["noise", "true ratio", "PASS", "WARN", "FLAG", "INCONCLUSIVE/other"],
               [[k[0], k[1][2:], c["PASS"], c["WARN"], c["FLAG"], sum(v for x, v in c.items() if x not in ("PASS", "WARN", "FLAG"))]
                for k, c in sorted(sw.items())]))
    P("\n## Sweep: edited allele fraction -> edit call (edited_on1 = edited allele is the major one)\n")
    sw = defaultdict(Counter)
    for r in rows:
        if r["stratum"] == "edit_fraction":
            sw[(r["noise"], r["tag"])][r["pred_edit"]] += 1
    P(md_table(["noise", "f / edited allele", "calls"],
               [[k[0], k[1], ", ".join("%s x%d" % (a, b) for a, b in c.most_common())] for k, c in sorted(sw.items())]))
    P("\n## Sweep: parental het-SNP ratio -> anchors / outcome\n")
    sw = defaultdict(Counter)
    for r in rows:
        if r["stratum"] == "wt_ratio":
            sw[r["gid"].split("|")[1]][r["pred_label"]] += 1
    P(md_table(["parental ratio", "outcomes"],
               [[k, ", ".join("%s x%d" % (a, b) for a, b in c.most_common())] for k, c in sorted(sw.items())]))
    P("\n## Sweep: edit position vs gRNA window (L0 and L2 pooled; combined-verdict accuracy)\n")
    sw = defaultdict(lambda: [0, 0])
    for r in rows:
        if r["stratum"] == "edit_position" and not r["ambiguous"]:
            pos = int(r["gid"].split("|")[2][3:])
            sw[pos][1] += 1
            sw[pos][0] += r["truth_label"] == r["pred_label"]
    P(md_table(["edit at 0-based idx", "location", "verdict accuracy"],
               [[p, "in protospacer" if 110 <= p <= 129 else "PAM" if 130 <= p <= 132 else
                 "upstream of gRNA" if p < 110 else "downstream of PAM", pct(a, n)] for p, (a, n) in sorted(sw.items())]))
    P("\n## Sweep: indel size on both alleles -> edit call (all noise-free cases incl. ambiguous)\n")
    sw = defaultdict(Counter)
    for r in rows:
        if r["stratum"] == "indel_size":
            sw[(r["mode"], r["tag"])][r["pred_edit"]] += 1
    key = lambda kv: (kv[0][0], kv[0][1][:3], int(kv[0][1][3:]))
    P(md_table(["mode", "indel", "calls"], [[k[0], k[1], ", ".join("%s x%d" % (a, b) for a, b in c.most_common())]
                                           for k, c in sorted(sw.items(), key=key)]))
    P("\n## Sweep: het-SNP position vs gRNA exclusion window (0-based idx; exclusion = 85..154)\n")
    sw = defaultdict(Counter)
    for r in rows:
        if r["stratum"] == "snp_position":
            sw[r["gid"].split("|")[1]][r["pred_label"] + (" (ok)" if r["pred_label"] == r["truth_label"] else " (!)")] += 1
    P(md_table(["SNP position", "outcomes"], [[k, ", ".join("%s x%d" % (a, b) for a, b in c.most_common())]
                                              for k, c in sorted(sw.items(), key=lambda kv: kv[0])]))
    bad, groups = failure_groups(rows)
    P("\n## Failure cases (non-ambiguous, truth label != predicted label): %d of %d scored\n" % (len(bad), S["n_scored"]))
    P(md_table(["n", "stratum", "class", "truth", "predicted", "edit/het call", "example group / case", "tool detail (example)"],
               [[n, k[0], k[1], k[2], k[3], "%s / %s" % (k[4], k[5]), "`%s` %s" % (ex["gid"], ex["case"]),
                 (ex["detail"] or "").replace("|", "/")[:110]] for k, n, ex in groups]))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


# --------------------------------------------------------------------------- CLI
ALL_STRATA = ["noise_donor", "noise_grna", "ratio_sweep", "edit_fraction", "edit_position", "snp_position",
              "indel_size", "multisite", "reverse", "wt_ratio"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, default=10, help="replicates per cell (default 10)")
    ap.add_argument("--quick", action="store_true", help="3 seeds")
    ap.add_argument("--base-seed", default="ab1acc-1")
    ap.add_argument("--strata", nargs="+", default=ALL_STRATA, choices=ALL_STRATA)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--outdir", default=os.path.join(ROOT, "tests", "accuracy_out"))
    ap.add_argument("--min-dropout-sensitivity", type=float, default=None,
                    help="exit 1 if same-strand dropout FLAG sensitivity (clean traces) is below this fraction")
    ap.add_argument("--max-false-pass", type=float, default=None,
                    help="exit 1 if more than this fraction of false homozygotes are passed as TRUE_HOM")
    a = ap.parse_args(argv)
    if a.quick:
        a.seeds = 3
    groups = make_groups(a.strata, a.seeds, a.base_seed)
    os.makedirs(a.outdir, exist_ok=True)
    print("running %d groups on %d workers ..." % (len(groups), a.jobs), file=sys.stderr)
    if a.jobs > 1:
        with mp.Pool(a.jobs) as pool:
            res = pool.map(run_group, groups, chunksize=1)
    else:
        res = [run_group(g) for g in groups]
    rows = [r for rr in res for r in rr]
    with open(os.path.join(a.outdir, "cases.jsonl"), "w", encoding="utf-8") as fh:
        for r in rows:
            fh.write(json.dumps(r, ensure_ascii=False) + "\n")
    S = summarize(rows)
    S["false_hom"]["other"] = dict(S["false_hom"]["other"])
    S["true_hom"]["other"] = dict(S["true_hom"]["other"])
    with open(os.path.join(a.outdir, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(S, fh, indent=2)
    write_markdown(os.path.join(a.outdir, "summary.md"), rows, S, a)
    o = S["overall"]
    print("scored %d cases (%d ambiguous excluded): verdict %s | edit %s | het %s" % (
        o["n"], S["n_ambiguous"], pct(o["label"], o["n"]), pct(o["edit"], o["n"]), pct(o["het"], o["n"])))
    print("dropout FLAG: " + fmt_bin(S["dropout_flag"]))
    print("false homozygotes passed as TRUE_HOM: " + pct(S["false_hom"]["missed_as_true_hom"], S["false_hom"]["n"]))
    print("report: %s" % os.path.join(a.outdir, "summary.md"))
    rc = 0
    b = S["dropout_flag_nonoise"]
    if a.min_dropout_sensitivity is not None and b["tp"] + b["fn"] and b["tp"] / (b["tp"] + b["fn"]) < a.min_dropout_sensitivity:
        rc = 1
    fh_ = S["false_hom"]
    if a.max_false_pass is not None and fh_["n"] and fh_["missed_as_true_hom"] / fh_["n"] > a.max_false_pass:
        rc = 1
    return rc


# --------------------------------------------------------------------------- unit tests (fast)
class DemoGroundTruth(unittest.TestCase):
    """README demo: true homozygous edit must PASS, allelic dropout must be flagged."""

    def test_demo_traces_match_committed_examples(self):
        """the harness' L0 noise model + generator reproduce examples/*.ab1 byte for byte (harness fidelity)"""
        with tempfile.TemporaryDirectory() as tmp:
            rng = random.Random(7)
            hap1 = gen.make_amplicon(rng)
            h2 = list(hap1)
            h2[gen.SNP1_IDX], h2[gen.SNP2_IDX] = "G", "T"
            hap2 = "".join(h2)
            e = lambda h: h[:gen.EDIT_IDX] + "T" + h[gen.EDIT_IDX + 1:]
            jobs = [("wt_parental.ab1", "WT_parental", hap1, hap2, (1.0, 0.88)),
                    ("clone_pass_true_hom.ab1", "Clone_A_biallelic", e(hap1), e(hap2), (1.0, 0.80)),
                    ("clone_flag_allelic_dropout.ab1", "Clone_B_dropout", e(hap1), e(hap1), (1.0, 0.0))]
            with noise_model("L0"):
                for fn, smp, a_, b_, w in jobs:
                    gen.build_file(os.path.join(tmp, fn), smp, sample_calls(a_, b_, *w), rng)
            for fn, *_ in jobs:
                with open(os.path.join(tmp, fn), "rb") as x, open(os.path.join(ROOT, "examples", fn), "rb") as y:
                    self.assertEqual(x.read(), y.read(), fn)

    def test_demo_verdicts(self):
        ex = os.path.join(ROOT, "examples")
        with tempfile.TemporaryDirectory() as tmp:
            j = os.path.join(tmp, "o.json")
            with contextlib.redirect_stdout(io.StringIO()):
                rc = qc.main(["--wt", os.path.join(ex, "wt_parental.ab1"), os.path.join(ex, "clone_pass_true_hom.ab1"),
                              os.path.join(ex, "clone_flag_allelic_dropout.ab1"), "--grna", "GCCTATAGTGGTCGTGCAGG",
                              "--donor", "CTATAGTGGTCGTGTAGGAGGCGTGCGGTT", "--no-plot", "--no-color", "--json", j])
            with open(j, encoding="utf-8") as fh:
                c = {x["clone"]: x for x in json.load(fh)["clones"]}
        self.assertEqual(rc, 2)
        self.assertTrue(c["clone_pass_true_hom"]["combined_verdict"].startswith("TRUE HOMOZYGOUS EDIT"))
        self.assertTrue(c["clone_flag_allelic_dropout"]["combined_verdict"].startswith("FALSE HOMOZYGOTE"))

    def test_small_group_clean_traces(self):
        """one clean group, all genotype classes: verdict labels equal ground truth"""
        g = make_groups(["noise_donor"], 1, "unit")
        g = [x for x in g if x["noise"] == "L0"][0]
        rows = run_group(g)
        bad = [r for r in rows if not r["ambiguous"] and r["truth_label"] != r["pred_label"]
               and r["cls"] not in SHIFTED]
        self.assertEqual(len(bad), 0, [(r["cls"], r["truth_label"], r["pred_label"]) for r in bad])


if __name__ == "__main__":
    sys.exit(main())
