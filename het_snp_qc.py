#!/usr/bin/env python3
"""
het_snp_qc.py - detect CRISPR allelic dropout ("false homozygote trap") in Sanger
.ab1 chromatograms using internal heterozygous anchor SNPs.

Why: after a CRISPR cut, one allele can lose a primer-binding site (large deletion,
LOH, gene conversion). PCR + Sanger then reads only the surviving allele and the
clone *looks* like a clean homozygous edit. If the parental line is heterozygous at
a SNP inside the amplicon, that SNP must still show a double peak in a real
biallelic clone. A collapsed double peak = one allele is missing.

How:
  1. Read the parental/WT .ab1 and find (or accept) anchor het-SNPs: base calls whose
     secondary/primary peak height ratio is >= 0.35 inside clean flanking sequence.
  2. Find the same anchor in each edited clone by its flanking sequence (so it still
     works when the edit shifts coordinates) and measure the allele peak ratio.
  3. Call PASS / WARN / FLAG and (optionally) draw a comparison chromatogram PNG.

Optional (--grna [+ --donor]): also verify the CRISPR edit itself (HOM_EDIT / HET_EDIT / WT /
INDEL_OR_MIXED / DELETED_OR_MISSING) and combine it with the het-SNP QC into one clone verdict,
e.g. "TRUE HOMOZYGOUS EDIT" vs "FALSE HOMOZYGOTE - LIKELY ALLELIC DROPOUT". The gRNA window is
excluded from anchor auto-detection. Without --grna the behaviour is the plain het-SNP QC.

Dependencies: Python >= 3.8 standard library only (pure-Python ABIF reader).
              matplotlib is optional and only needed for the PNG report.

Exit codes: 0 all clones PASS | 1 any WARN / INCONCLUSIVE | 2 any FLAG | 64 usage/IO error

MIT License - see LICENSE.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import statistics
import struct
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

__version__ = "0.3.0"

PASS_RATIO = 0.35   # secondary/primary >= this  -> both alleles present
FLAG_RATIO = 0.15   # secondary/primary <  this  -> allele collapsed (dropout)

VERDICT_TEXT = {
    "PASS": "PASS (Both alleles intact)",
    "FLAG": "FLAG \u2014 ALLELIC DROPOUT (False homozygote risk!)",
    "WARN": "WARN \u2014 SKEWED / MOSAIC",
    "INCONCLUSIVE": "INCONCLUSIVE \u2014 anchor not found / no signal",
}
REVERSE_NOTE = ("reverse-strand read \u2014 Sanger dye/termination bias can mask one peak; "
                "confirm with same-strand primer")
SINGLE_ANCHOR_NOTE = ("Note: only 1 anchor SNP checked \u2014 a PASS confirms heterozygosity at this site only; "
                      "pair with a second flanking SNP or copy-number assay (ddPCR/qPCR) to rule out "
                      "deletions outside this amplicon.")
SEVERITY = {"PASS": 0, "INCONCLUSIVE": 1, "WARN": 2, "FLAG": 3}

IUPAC = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"C", "G"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
    "H": {"A", "C", "T"}, "V": {"A", "C", "G"}, "N": {"A", "C", "G", "T"},
}
PAIR_TO_IUPAC = {frozenset(v): k for k, v in IUPAC.items() if len(v) == 2}


def iupac_pair(a: str, b: str) -> str:
    return PAIR_TO_IUPAC.get(frozenset((a, b)), "N")


# --------------------------------------------------------------------------- #
# Pure-Python ABIF reader
# --------------------------------------------------------------------------- #
class ABIFError(Exception):
    pass


_ENTRY = struct.Struct(">4sihhiiii")  # name, number, type, elemsize, nelem, datasize, offset, handle


def _decode(etype: int, nelem: int, raw: bytes):
    if etype == 1:                               # byte
        return list(raw[:nelem])
    if etype == 2:                               # char
        return raw[:nelem]
    if etype == 3:                               # unsigned 16
        return list(struct.unpack(">%dH" % nelem, raw[: 2 * nelem]))
    if etype == 4:                               # signed 16
        return list(struct.unpack(">%dh" % nelem, raw[: 2 * nelem]))
    if etype == 5:                               # signed 32
        return list(struct.unpack(">%di" % nelem, raw[: 4 * nelem]))
    if etype == 7:                               # float
        return list(struct.unpack(">%df" % nelem, raw[: 4 * nelem]))
    if etype == 8:                               # double
        return list(struct.unpack(">%dd" % nelem, raw[: 8 * nelem]))
    if etype == 13:                              # bool
        return [bool(b) for b in raw[:nelem]]
    if etype == 18:                              # pascal string
        ln = raw[0] if raw else 0
        return raw[1 : 1 + ln].decode("latin-1")
    if etype == 19:                              # c string
        return raw[: max(nelem - 1, 0)].decode("latin-1")
    return raw


def read_abif(path: str) -> Dict[Tuple[str, int], object]:
    """Return {(tag, number): value} for every directory entry of an ABIF file."""
    with open(path, "rb") as fh:
        buf = fh.read()
    if buf[:4] != b"ABIF":
        raise ABIFError("%s: not an ABIF file (missing 'ABIF' magic)" % path)
    try:
        _n, _num, _t, _es, nelem, _ds, doff, _h = _ENTRY.unpack_from(buf, 6)
        tags: Dict[Tuple[str, int], object] = {}
        for k in range(nelem):
            off = doff + k * _ENTRY.size
            name, num, etype, _esz, ne, dsize, dataoff, _hd = _ENTRY.unpack_from(buf, off)
            raw = buf[off + 20 : off + 20 + dsize] if dsize <= 4 else buf[dataoff : dataoff + dsize]
            key = (name.decode("latin-1"), num)
            if key not in tags:
                tags[key] = _decode(etype, ne, raw)
    except (struct.error, IndexError) as exc:
        raise ABIFError("%s: corrupt ABIF directory (%s)" % (path, exc))
    return tags


@dataclass
class Trace:
    """One Sanger read: base calls, peak positions, Phred scores and 4 dye channels."""
    path: str
    name: str
    bases: str
    ploc: List[int]
    qual: List[int]
    channels: Dict[str, List[int]]
    spacing: float
    hw: int = 3                      # half-width (samples) used to find a peak near a base call
    has_qual: bool = True            # False when the file carries no Phred scores (all zero)
    bw: int = 20                     # half-width (samples) used to estimate local baseline
    _cache: Dict[int, Dict[str, float]] = field(default_factory=dict, repr=False)

    @classmethod
    def load(cls, path: str) -> "Trace":
        t = read_abif(path)

        def pick(*keys):
            for k in keys:
                if k in t:
                    return t[k]
            return None

        fwo = pick(("FWO_", 1), ("FWO_1", 1))
        fwo = fwo.decode("latin-1").upper() if isinstance(fwo, (bytes, bytearray)) else "GATC"
        if sorted(fwo) != ["A", "C", "G", "T"]:
            fwo = "GATC"
        channels: Dict[str, List[int]] = {}
        for k, letter in enumerate(fwo):
            data = pick(("DATA", 9 + k), ("DATA", 1 + k))
            if data is None:
                raise ABIFError("%s: missing trace channel DATA%d" % (path, 9 + k))
            channels[letter] = data
        bases = pick(("PBAS", 2), ("PBAS", 1))
        ploc = pick(("PLOC", 2), ("PLOC", 1))
        qual = pick(("PCON", 2), ("PCON", 1))
        if bases is None or ploc is None:
            raise ABIFError("%s: missing basecalls/peak locations (PBAS/PLOC)" % path)
        bases = bases.decode("latin-1").upper()
        n = min(len(bases), len(ploc))
        qual = list(qual[:n]) if qual else [0] * n
        qual += [0] * (n - len(qual))
        ploc = [int(p) for p in ploc[:n]]
        gaps = [b - a for a, b in zip(ploc, ploc[1:]) if b > a]
        spacing = statistics.median(gaps) if gaps else 10.0
        smpl = pick(("SMPL", 1))
        name = smpl if isinstance(smpl, str) and smpl else os.path.splitext(os.path.basename(path))[0]
        tr = cls(path, name, bases[:n], ploc, qual, channels, spacing)
        tr.hw = max(2, int(round(0.3 * spacing)))
        tr.bw = max(8, int(round(2 * spacing)))
        tr.has_qual = any(q > 0 for q in tr.qual)
        return tr

    # ---- peak measurements -------------------------------------------------
    def baseline(self, letter: str, pos: int) -> float:
        ch = self.channels[letter]
        seg = sorted(ch[max(0, pos - self.bw) : pos + self.bw + 1])
        return float(seg[int(0.15 * (len(seg) - 1))]) if seg else 0.0   # low percentile: robust to dense peaks

    def heights(self, i: int) -> Dict[str, float]:
        """Baseline-corrected peak height of each dye channel at base call i."""
        if i in self._cache:
            return self._cache[i]
        c = self.ploc[i]
        out = {}
        for letter, ch in self.channels.items():
            seg = ch[max(0, c - self.hw) : c + self.hw + 1]
            out[letter] = max(0.0, (max(seg) if seg else 0) - self.baseline(letter, c))
        self._cache[i] = out
        return out

    def site(self, i: int) -> Tuple[str, float, str, float]:
        """(primary letter, primary height, secondary letter, secondary height)."""
        h = sorted(self.heights(i).items(), key=lambda kv: -kv[1])
        return h[0][0], h[0][1], h[1][0], h[1][1]

    def ratio(self, i: int) -> float:
        _, ph, _, sh = self.site(i)
        return sh / ph if ph > 0 else 0.0

    def median_primary(self) -> float:
        vals = [self.site(i)[1] for i in range(len(self.bases))
                if self.qual[i] >= 20 or not self.has_qual]
        return statistics.median(vals) if vals else 1.0


# --------------------------------------------------------------------------- #
# Anchor SNP discovery and lookup
# --------------------------------------------------------------------------- #
def base_match(a: str, b: str) -> bool:
    return bool(IUPAC.get(a, IUPAC["N"]) & IUPAC.get(b, IUPAC["N"]))


def context_mismatches(bases: str, j: int, left: str, right: str) -> int:
    """Mismatches of bases[j-len(left):j] and bases[j+1:j+1+len(right)] vs the flanks."""
    if j - len(left) < 0 or j + 1 + len(right) > len(bases):
        return 10 ** 6
    mm = 0
    for a, b in zip(bases[j - len(left) : j], left):
        mm += not base_match(a, b)
    for a, b in zip(bases[j + 1 : j + 1 + len(right)], right):
        mm += not base_match(a, b)
    return mm


@dataclass
class Anchor:
    index: int            # 0-based base index in WT
    allele1: str          # WT primary allele letter
    allele2: str          # WT secondary allele letter
    wt_ratio: float
    left: str
    right: str
    flank_q: float
    source: str           # auto | pos | motif

    @property
    def pos(self) -> int:
        return self.index + 1

    @property
    def code(self) -> str:
        return iupac_pair(self.allele1, self.allele2)


def make_anchor(wt: Trace, i: int, flank: int, source: str) -> Anchor:
    pl, ph, sl, sh = wt.site(i)
    nb = [j for j in range(max(0, i - 5), min(len(wt.bases), i + 6)) if j != i]
    fq = statistics.mean(wt.qual[j] for j in nb) if nb else 0.0
    return Anchor(i, pl, sl, sh / ph if ph else 0.0,
                  wt.bases[max(0, i - flank) : i], wt.bases[i + 1 : i + 1 + flank], fq, source)


@dataclass
class NearMiss:
    anchor: Anchor
    reason: str


def parse_exclusions(a) -> Tuple[set, str]:
    """--exclude-pos / --exclude-range -> (set of 1-based WT positions, human readable text)."""
    ex: set = set()
    parts: List[str] = []
    for p in (getattr(a, "exclude_pos", None) or []):
        if p < 1:
            raise SystemExit_("--exclude-pos must be >= 1 (1-based WT base)")
        ex.add(p)
        parts.append(str(p))
    for r in (getattr(a, "exclude_range", None) or []):
        m = re.match(r"^\s*(\d+)\s*[-:\u2013]\s*(\d+)\s*$", r)
        if not m:
            raise SystemExit_("--exclude-range expects START-END (1-based, e.g. 220-260), got %r" % r)
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo > hi:
            lo, hi = hi, lo
        ex.update(range(lo, hi + 1))
        parts.append("%d-%d" % (lo, hi))
    return ex, ", ".join(parts)


def find_anchors(wt: Trace, a, near_out: Optional[List[NearMiss]] = None) -> List[Anchor]:
    """Auto-detect clean heterozygous double-peak sites in the WT trace.

    A site is skipped (and, if near_out is given, reported as a near-miss) when a neighbouring base carries a
    strong second peak (ratio >= --neighbor-max-ratio): a shoulder next to a real SNP is indistinguishable
    from a messy region, so the tool does not silently use it but tells you how to opt in with --anchor-pos."""
    n, FL = len(wt.bases), a.flank
    excluded = getattr(a, "excluded", set())
    nmax = getattr(a, "neighbor_max_ratio", 0.30)
    med = wt.median_primary()
    cands = []
    messy = []
    for i in range(FL, n - FL):
        if (i + 1) in excluded:
            continue
        pl, ph, sl, sh = wt.site(i)
        if ph < 0.4 * med or ph <= 0 or sh / ph < a.min_ratio:
            continue
        nb = [j for j in range(i - 5, i + 6) if j != i]
        fq = [wt.qual[j] for j in nb]
        if wt.has_qual and (statistics.mean(fq) < a.min_flank_q or min(fq) < 15):
            continue
        bg = [wt.ratio(j) for j in nb]
        left, right = wt.bases[i - FL : i], wt.bases[i + 1 : i + 1 + FL]
        if (left + right).count("N") > 2:
            continue
        score = statistics.mean(fq) + 10 * sh / ph
        med_bg, max_bg = statistics.median(bg), max(bg)
        if med_bg >= 0.15 or max_bg >= nmax:
            if wt.has_qual and med_bg < 0.15:      # isolated shoulder peak, rest of the region is clean
                jn = nb[bg.index(max_bg)]
                messy.append((score, i, sh / ph, jn, max_bg))
            continue
        # flanking context must be unique so clones can be aligned unambiguously
        others = [j for j in range(FL, n - FL)
                  if j != i and context_mismatches(wt.bases, j, left, right) <= 2]
        if others:
            continue
        cands.append((score, i))
    cands.sort(reverse=True)
    chosen: List[int] = []
    for _, i in cands:
        if all(abs(i - c) >= 25 for c in chosen):
            chosen.append(i)
        if len(chosen) >= a.max_anchors:
            break
    if near_out is not None:
        messy.sort(reverse=True)
        kept = []
        for sc, i, r, jn, mb in messy:               # of adjacent shoulder peaks keep the strongest site
            if any(abs(i - k[1]) <= 3 and k[2] > r for k in messy):
                continue
            kept.append((sc, i, r, jn, mb))
        for sc, i, r, jn, mb in kept[:8]:
            left, right = wt.bases[i - FL : i], wt.bases[i + 1 : i + 1 + FL]
            if any(j != i and context_mismatches(wt.bases, j, left, right) <= 2 for j in range(FL, n - FL)):
                continue
            if len(near_out) >= 5:
                break
            near_out.append(NearMiss(make_anchor(wt, i, FL, "auto"),
                                     "neighbouring peak at base %d (ratio %.2f >= --neighbor-max-ratio %.2f)"
                                     % (jn + 1, mb, nmax)))
        near_out.sort(key=lambda nm: nm.anchor.index)
    return [make_anchor(wt, i, FL, "auto") for i in sorted(chosen)]


def anchors_from_motif(wt: Trace, motif: str, flank: int) -> List[Anchor]:
    """Motif like 'ACGTGA[R]CTTAGC': flanks are matched (IUPAC/N aware), [x] is the SNP base."""
    motif = motif.strip().upper()
    if motif.count("[") != 1 or motif.count("]") != 1 or len(motif[motif.index("[") + 1 : motif.index("]")]) != 1:
        raise SystemExit_("--anchor-motif must contain exactly one bracketed base, e.g. ACGTGA[R]CTTAGC")
    lo, hi = motif.index("["), motif.index("]")
    left, right = motif[:lo], motif[hi + 1 :]
    hits = [j for j in range(len(left), len(wt.bases) - len(right))
            if context_mismatches(wt.bases, j, left, right) == 0]
    if not hits:
        raise SystemExit_("anchor motif %s not found in WT basecalls" % motif)
    return [make_anchor(wt, j, flank, "motif") for j in hits]


class SystemExit_(Exception):
    """Usage / input error -> exit code 64."""


# --------------------------------------------------------------------------- #
# Clone evaluation
# --------------------------------------------------------------------------- #
@dataclass
class AnchorCall:
    anchor: Anchor
    index: Optional[int]          # base index of the anchor in the clone (None = not found)
    ratio: float = 0.0            # min/max of the two WT allele peaks in the clone
    h1: float = 0.0
    h2: float = 0.0
    third: float = 0.0            # tallest non-allele channel / tallest allele peak
    retained: str = ""
    verdict: str = "INCONCLUSIVE"
    note: str = ""
    mismatches: int = 0
    reverse: bool = False         # clone read is reverse-complemented relative to WT
    downgraded: bool = False      # FLAG downgraded to WARN because the read is on the opposite strand


@dataclass
class CloneResult:
    label: str
    trace: Trace
    calls: List[AnchorCall]
    reverse: bool = False
    edit: Optional["EditResult"] = None      # --grna: edit-locus verification
    combined: str = ""                       # --grna: combined clone verdict (plain English)
    combined_level: str = ""                 # PASS / WARN / FLAG

    @property
    def strand(self) -> str:
        return "-" if self.reverse else "+"

    @property
    def verdict(self) -> str:
        made = [c.verdict for c in self.calls if c.verdict != "INCONCLUSIVE"]
        if not made:
            return "INCONCLUSIVE"
        return max(made, key=lambda v: SEVERITY[v])


RC_MAP = str.maketrans("ACGTUNRYSWKMBDHV", "TGCAANYRSWMKVHDB")


def revcomp(seq: str) -> str:
    return seq.translate(RC_MAP)[::-1]


def _edit(a: str, b: str) -> int:
    """Levenshtein distance, substitutions counted unless the bases are IUPAC-compatible."""
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for k, cb in enumerate(b, 1):
            cur.append(min(prev[k] + 1, cur[k - 1] + 1, prev[k - 1] + (0 if base_match(ca, cb) else 1)))
        prev = cur
    return prev[-1]


def _flank_cost(bases: str, j: int, flank: str, left_side: bool, max_indel: int) -> int:
    """Best cost of matching flank against clone bases ending at j-1 (left) or starting at j+1 (right).
    Segment lengths L-max_indel..L+max_indel are tried so a small indel inside the flank is tolerated."""
    L = len(flank)
    best = 10 ** 6
    for d in range(-max_indel, max_indel + 1):
        n = L + d
        if n <= 0:
            continue
        if left_side:
            if j - n < 0:
                continue
            seg = bases[j - n : j]
        else:
            if j + 1 + n > len(bases):
                continue
            seg = bases[j + 1 : j + 1 + n]
        if d == 0:
            c = sum(0 if base_match(x, y) else 1 for x, y in zip(seg, flank))
        else:
            c = _edit(seg, flank)
        best = min(best, c)
    return best


def locate(anchor: Anchor, clone: Trace, max_mm: int, max_indel: int = 0) -> Tuple[Optional[int], int]:
    """Find the anchor base in the clone by its flanking sequence.
    max_indel=0 keeps the positional comparison; >0 also tolerates small indels inside a flank."""
    best, best_mm = None, 10 ** 6
    if max_indel <= 0:
        for j in range(len(anchor.left), len(clone.bases) - len(anchor.right)):
            mm = context_mismatches(clone.bases, j, anchor.left, anchor.right)
            key = (mm, abs(j - anchor.index))
            if mm <= max_mm and (best is None or key < (best_mm, abs(best - anchor.index))):
                best, best_mm = j, mm
        return best, (best_mm if best is not None else -1)
    for j in range(1, len(clone.bases) - 1):
        mm = (_flank_cost(clone.bases, j, anchor.left, True, max_indel)
              + _flank_cost(clone.bases, j, anchor.right, False, max_indel))
        key = (mm, abs(j - anchor.index))
        if mm <= max_mm and (best is None or key < (best_mm, abs(best - anchor.index))):
            best, best_mm = j, mm
    return best, (best_mm if best is not None else -1)


@dataclass
class CloneView:
    """How a clone read relates to the WT read: same strand or reverse-complemented."""
    trace: Trace
    bases: str
    reverse: bool = False

    def orig_index(self, j: int) -> int:
        return len(self.trace.bases) - 1 - j if self.reverse else j

    def allele(self, letter: str) -> str:
        return letter.translate(RC_MAP) if self.reverse else letter


def make_view(anchor_list, wt: Trace, clone: Trace, max_mm: int, prefer_reverse: bool = False) -> CloneView:
    """Use the forward orientation unless the reverse complement matches the WT anchors clearly better."""
    fwd = CloneView(clone, clone.bases, False)
    rev = CloneView(clone, revcomp(clone.bases), True)
    def found(v):
        n = 0
        for an in anchor_list:
            j, _ = locate_in_view(an, v, max_mm)
            n += j is not None
        return n
    if found(fwd) == 0 and (found(rev) > 0 or prefer_reverse):
        return rev
    return fwd


def locate_in_view(anchor: Anchor, view: CloneView, max_mm: int) -> Tuple[Optional[int], int]:
    """Mismatch search first; if the anchor is not found, retry allowing small indels in the flanks."""
    proxy = view.trace
    if view.reverse:
        proxy = Trace(view.trace.path, view.trace.name, view.bases, view.trace.ploc, view.trace.qual,
                      view.trace.channels, view.trace.spacing)
    j, mm = locate(anchor, proxy, max_mm)
    if j is None:
        j, mm = locate(anchor, proxy, max_mm, max_indel=2)
    return j, mm


def evaluate(anchor: Anchor, clone: Trace, a, view: Optional[CloneView] = None) -> AnchorCall:
    if view is None:
        view = CloneView(clone, clone.bases, False)
    j, mm = locate_in_view(anchor, view, a.max_mismatch)
    if j is None:
        return AnchorCall(anchor, None, verdict="INCONCLUSIVE", reverse=view.reverse,
                          note="flanking sequence not found - region deleted or read too short/poor")
    oi = view.orig_index(j)
    a1, a2 = view.allele(anchor.allele1), view.allele(anchor.allele2)
    h = clone.heights(oi)
    h1, h2 = h.get(a1, 0.0), h.get(a2, 0.0)
    others = [v for k, v in h.items() if k not in (a1, a2)]
    top = max(h1, h2)
    third = (max(others) / top) if top > 0 else 0.0
    call = AnchorCall(anchor, oi, h1=h1, h2=h2, third=third, mismatches=mm, reverse=view.reverse)
    if max(top, max(others)) < 0.15 * clone.median_primary():
        call.note = "no usable signal at anchor"
        return call
    call.ratio = min(h1, h2) / top
    kept = a1 if h1 >= h2 else a2
    # report the retained allele in WT (forward) orientation
    call.retained = kept.translate(RC_MAP) if view.reverse else kept
    if call.ratio >= a.pass_ratio:
        call.verdict = "PASS"
    elif call.ratio < a.flag_ratio:
        call.verdict = "FLAG"
        call.note = "only allele %s survives" % call.retained
    else:
        call.verdict = "WARN"
        call.note = "allele %s dominant" % call.retained
    if view.reverse:
        if call.verdict == "FLAG":
            call.verdict, call.downgraded = "WARN", True      # never a hard FLAG from one opposite-strand read
            call.note = (call.note + "; " if call.note else "") + REVERSE_NOTE
        elif call.verdict == "WARN":
            call.note = (call.note + "; " if call.note else "") + REVERSE_NOTE
        else:
            call.note = (call.note + "; " if call.note else "") + "reverse-strand read"
    if third >= 0.35:
        call.verdict = "WARN" if call.verdict == "PASS" else call.verdict
        call.note = (call.note + "; " if call.note else "") + "unexpected third base at anchor"
    cq = [clone.qual[k] for k in range(max(0, oi - 5), min(len(clone.bases), oi + 6)) if k != oi]
    if cq and clone.has_qual and statistics.mean(cq) < 20:
        call.note = (call.note + "; " if call.note else "") + "low-quality flank, low confidence"
    return call


# --------------------------------------------------------------------------- #
# Edit-locus verification (--grna / --donor)
# --------------------------------------------------------------------------- #
EDIT_FLANK = 12        # WT bases on each side of the edit window used to find it in a clone
CUT_PAD = 15           # bases either side of the Cas9 cut included in the edit window
MIX_RATIO = 0.30       # secondary/primary ratio that counts as a double peak in the edit window
HET_SUB_RATIO = 0.40   # ratio that counts as a heterozygous substitution (no-donor mode)
SUSTAINED_POST = 0.35  # fraction of double peaks after the cut = "sustained mixed trace"
MIXED_WINDOW = 0.25    # fraction of double peaks before the cut that makes the window "mixed"

MAX_EDIT_INDEL = 50    # the downstream flank must lie within +/- this many bp of its expected spot

HOM_LIKE = ("HOM_EDIT", "HOM_SUBSTITUTION", "HOM_INDEL")
HET_LIKE = ("HET_EDIT", "HET_OR_MIXED_EDIT")


@dataclass
class EditSite:
    pos: int      # 0-based WT index
    wt: str
    alt: str      # intended base, in WT read orientation


@dataclass
class EditLocus:
    grna: str
    strand: str               # strand of the gRNA protospacer relative to the WT read
    start: int                # 0-based inclusive protospacer span in the WT read
    end: int
    mismatches: int
    cut: int                  # 0-based index of the WT base immediately left of the Cas9 cut
    pam: str
    lo: int                   # edit window (0-based inclusive): gRNA U cut +/-15 U edit sites
    hi: int
    sites: List[EditSite] = field(default_factory=list)
    donor: str = ""
    donor_strand: str = ""
    donor_mm: int = 0


@dataclass
class EditResult:
    call: str
    detail: str
    reverse: bool = False
    cut_idx: Optional[int] = None                  # clone-view index of the base left of the cut
    sites: List[dict] = field(default_factory=list)


def _best_match(bases: str, query: str, max_mm: int, lo: int = 0, hi: Optional[int] = None):
    """Best ungapped placement of query in bases[lo:hi] -> (start, mismatches) or None."""
    hi = len(bases) if hi is None else min(hi, len(bases))
    L, best = len(query), None
    for st in range(max(0, lo), hi - L + 1):
        mm = 0
        for x, y in zip(bases[st:st + L], query):
            if not base_match(x, y):
                mm += 1
                if mm > max_mm:
                    break
        else:
            if best is None or mm < best[1]:
                best = (st, mm)
    return best


def locate_grna(wt: Trace, grna: str, donor: Optional[str]) -> EditLocus:
    g = re.sub(r"\s+", "", grna).upper().replace("U", "T")
    if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", g or "") or not 17 <= len(g) <= 25:
        raise SystemExit_("--grna must be a 17-25 nt DNA/RNA protospacer sequence (got %r)" % grna)
    f, r = _best_match(wt.bases, g, 2), _best_match(wt.bases, revcomp(g), 2)
    if f is None and r is None:
        raise SystemExit_("--grna not found in the WT trace on either strand (<= 2 mismatches allowed)")
    if r is None or (f is not None and f[1] <= r[1]):
        strand, (s, mm) = "+", f
    else:
        strand, (s, mm) = "-", r
    e = s + len(g) - 1
    if strand == "+":
        cut, pam = e - 3, wt.bases[e + 1:e + 4]
    else:
        cut, pam = s + 2, revcomp(wt.bases[max(0, s - 3):s])
    lo, hi = min(s, cut - CUT_PAD), max(e, cut + 1 + CUT_PAD)
    loc = EditLocus(g, strand, s, e, mm, cut, pam, lo, hi)
    if donor:
        d = re.sub(r"\s+", "", donor).upper().replace("U", "T")
        if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", d or "") or not 15 <= len(d) <= 60:
            raise SystemExit_("--donor must be a 15-60 nt DNA sequence spanning the edit (got %r)" % donor)
        cands = []
        for q, ds in ((d, "+"), (revcomp(d), "-")):
            m = _best_match(wt.bases, q, max(4, len(d) // 4), s - 80, e + 81)
            if m:
                cands.append((m[1], ds, m[0], q))
        if not cands:
            raise SystemExit_("--donor does not align to the WT trace around the --grna locus")
        mm_d, ds, st, q = min(cands)
        sites = [EditSite(st + k, wt.bases[st + k], q[k]) for k in range(len(q))
                 if not base_match(wt.bases[st + k], q[k])]
        if not sites:
            raise SystemExit_("--donor is identical to WT around the --grna locus - no intended edit found")
        loc.sites, loc.donor, loc.donor_strand, loc.donor_mm = sites, d, ds, len(sites)
        loc.lo, loc.hi = min(lo, sites[0].pos), max(hi, sites[-1].pos)
    if loc.lo < 8 or loc.hi > len(wt.bases) - 9:
        raise SystemExit_("the edit window (WT bases %d-%d) is too close to the read ends to find flanking sequence"
                          % (loc.lo + 1, loc.hi + 1))
    return loc


def _vheights(view: CloneView, j: int) -> Dict[str, float]:
    h = view.trace.heights(view.orig_index(j))
    return {L: h.get(view.allele(L), 0.0) for L in "ACGT"}


def _vsite(view: CloneView, j: int):
    h = sorted(_vheights(view, j).items(), key=lambda kv: -kv[1])
    return h[0][0], h[0][1], h[1][0], h[1][1]


def _vratio(view: CloneView, j: int) -> float:
    _, ph, _, sh = _vsite(view, j)
    return sh / ph if ph > 0 else 0.0


def _find_flank(bases: str, flank: str, expect: int, max_mm: int = 2,
                lo: int = 0, hi: Optional[int] = None) -> Optional[int]:
    L, best = len(flank), None
    for st in range(max(0, lo), (len(bases) - L if hi is None else min(hi, len(bases) - L)) + 1):
        mm = 0
        for x, y in zip(bases[st:st + L], flank):
            if not base_match(x, y):
                mm += 1
                if mm > max_mm:
                    break
        else:
            key = (mm, abs(st - expect))
            if best is None or key < best[0]:
                best = (key, st)
    return None if best is None else best[1]


def analyze_edit(locus: EditLocus, wt: Trace, clone: Trace, a, prefer_reverse: bool = False) -> EditResult:
    n, lo, hi = len(wt.bases), locus.lo, locus.hi
    W = hi - lo + 1
    left, right = wt.bases[max(0, lo - EDIT_FLANK):lo], wt.bases[hi + 1:hi + 1 + EDIT_FLANK]
    fwd = CloneView(clone, clone.bases, False)
    rev = CloneView(clone, revcomp(clone.bases), True)

    def flanks(v):
        l0 = _find_flank(v.bases, left, lo - len(left))
        if l0 is None:
            return None, None
        e = l0 + len(left) + W
        return l0, _find_flank(v.bases, right, e, 2, e - MAX_EDIT_INDEL, e + MAX_EDIT_INDEL)
    ff, fr = flanks(fwd), flanks(rev)
    score = lambda f: (f[0] is not None) + (f[1] is not None)
    view, (L0, R0) = (rev, fr) if score(fr) > score(ff) else (fwd, ff)
    res = EditResult("DELETED_OR_MISSING", "", reverse=view.reverse)
    if L0 is None:
        res.detail = "flank upstream of the edit window not found (large deletion, or the read starts inside it)"
        return res
    L1 = L0 + len(left)
    cut_idx = L1 + (locus.cut - lo)
    res.cut_idx = cut_idx
    nv = len(view.bases)
    C = (R0 - L1) if (R0 is not None and R0 >= L1) else None
    skip = {s.pos for s in locus.sites}

    def frac(pairs):
        pairs = [(j, p) for j, p in pairs if 0 <= j < nv and 0 <= p < n and p not in skip
                 and wt.ratio(p) < MIX_RATIO]
        if len(pairs) < 8:
            return 0.0
        return sum(1 for j, _ in pairs if _vratio(view, j) >= MIX_RATIO) / len(pairs)
    pre = frac([(L1 + k, lo + k) for k in range(locus.cut - lo + 1)])
    post = frac([(cut_idx + 1 + t, locus.cut + 1 + t) for t in range(30)])
    mixed = pre >= MIXED_WINDOW or post >= SUSTAINED_POST
    mix_txt = "%.0f%% double peaks after the cut, %.0f%% before it" % (100 * post, 100 * pre)
    donor_mode = bool(locus.sites)
    indel = (C - W) if (C is not None and C != W) else 0

    if R0 is None:
        if mixed:
            res.call = "INDEL_OR_MIXED" if donor_mode else "HET_OR_MIXED_EDIT"
            res.detail = ("%s, then sustained mixed trace (%s); downstream flank unreadable - heterozygous "
                          "indel / mixed clone" % ("clean WT upstream of the cut" if pre < MIXED_WINDOW
                                                    else "mixed trace across the window", mix_txt))
        else:
            res.detail = ("downstream flank not found, trace clean (%s) - possible large deletion over the cut"
                          % mix_txt)
        return res

    # per-site observations (donor mode)
    obs = []
    med = clone.median_primary()
    for s in locus.sites:
        j = (R0 - (hi + 1 - s.pos)) if (indel and s.pos > locus.cut) else (L1 + s.pos - lo)
        d = {"pos": s.pos + 1, "wt": s.wt, "alt": s.alt, "idx": j if 0 <= j < nv else None,
             "state": "NOSIGNAL", "ratio": 0.0}
        if d["idx"] is not None:
            hh = _vheights(view, j)
            hw, ha = hh[s.wt], hh[s.alt]
            oth = max(v for L, v in hh.items() if L not in (s.wt, s.alt))
            top = max(hw, ha)
            if max(top, oth) < 0.15 * med:
                d["state"] = "NOSIGNAL"
            elif oth >= 0.35 * max(top, 1e-9) and oth > min(hw, ha):
                d["state"] = "OTHER"
            else:
                d["ratio"] = min(hw, ha) / top if top > 0 else 0.0
                d["state"] = ("ALT" if ha > hw else "WT") if d["ratio"] < a.flag_ratio else "HET"
        obs.append(d)
    res.sites = obs

    def describe(d):
        return "%s>%s@%d %s" % (d["wt"], d["alt"], d["pos"], {
            "ALT": "%s only" % d["alt"], "WT": "%s only (no donor allele)" % d["wt"],
            "HET": "%s/%s %.2f" % (d["wt"], d["alt"], d["ratio"]), "OTHER": "unexpected base",
            "NOSIGNAL": "no signal"}[d["state"]])
    site_txt = "; ".join(describe(d) for d in obs)

    # unexpected clean substitutions / heterozygous bases inside the window (needs an ungapped alignment)
    subs, hets = [], []
    span = W if C == W else (locus.cut - lo + 1)
    for k in range(span):
        p, j = lo + k, L1 + k
        if p in skip or j >= nv or wt.ratio(p) >= MIX_RATIO or wt.bases[p] == "N":
            continue
        pl, ph, sl, sh = _vsite(view, j)
        if ph <= 0:
            continue
        r = sh / ph
        if not base_match(pl, wt.bases[p]) and r < MIX_RATIO:
            subs.append((p + 1, wt.bases[p], pl))
        elif r >= HET_SUB_RATIO:
            hets.append((p + 1, wt.bases[p], pl, sl, r))
    sub_txt = ", ".join("%s>%s@%d" % (w, c, p) for p, w, c in subs[:4]) + (" ..." if len(subs) > 4 else "")
    het_txt = ", ".join("%s/%s@%d" % (pl, sl, p) for p, _, pl, sl, _ in hets[:3]) + (" ..." if len(hets) > 3 else "")

    if donor_mode:
        states = {d["state"] for d in obs}
        if indel:
            res.call = "INDEL_OR_MIXED"
            res.detail = "%+d bp indel inside the edit window relative to WT%s" % (indel, " (mixed trace)" if mixed else "")
        elif "NOSIGNAL" in states:
            res.detail = "no usable signal at an intended edit site (%s)" % site_txt
        elif "OTHER" in states or subs:
            res.call = "INDEL_OR_MIXED"
            res.detail = "unexpected base(s) vs WT and donor: %s" % (sub_txt or site_txt)
        elif mixed or hets:
            res.call = "INDEL_OR_MIXED"
            res.detail = ("sustained double peaks beyond the edit sites (%s)" % mix_txt if mixed
                          else "unexpected heterozygous base(s): %s" % het_txt)
        elif states == {"ALT"}:
            res.call, res.detail = "HOM_EDIT", site_txt
        elif states == {"WT"}:
            res.call, res.detail = "WT", site_txt
        elif states == {"HET"}:
            res.call, res.detail = "HET_EDIT", site_txt
        else:
            res.call = "INDEL_OR_MIXED"
            res.detail = "partial / mixed donor incorporation: %s" % site_txt
        return res

    # --grna only: compare with WT, no intended edit
    if indel:
        if mixed:
            res.call, res.detail = "HET_OR_MIXED_EDIT", "%+d bp length change with a mixed trace (%s)" % (indel, mix_txt)
        else:
            res.call, res.detail = "HOM_INDEL", "clean single-peak trace, %+d bp vs WT across the edit window" % indel
    elif mixed:
        res.call, res.detail = "HET_OR_MIXED_EDIT", "sustained mixed trace (%s)" % mix_txt
    elif hets:
        res.call, res.detail = "HET_OR_MIXED_EDIT", "heterozygous substitution(s) vs WT: %s" % het_txt
    elif subs:
        res.call, res.detail = "HOM_SUBSTITUTION", "clean single-peak substitution(s) vs WT: %s" % sub_txt
    else:
        res.call, res.detail = "WT", "clean WT match across the edit window (%s)" % mix_txt
    return res


def combined_verdict(edit_call: str, het: str) -> Tuple[str, str]:
    """(plain-English verdict, level PASS/WARN/FLAG) from the edit call + internal het-SNP verdict."""
    if edit_call == "DELETED_OR_MISSING":
        return "EDIT LOCUS MISSING (POSSIBLE LARGE DELETION)", "FLAG"
    hom, het_like = edit_call in HOM_LIKE, edit_call in HET_LIKE
    if hom:
        return {"PASS": ("TRUE HOMOZYGOUS EDIT", "PASS"),
                "FLAG": ("FALSE HOMOZYGOTE \u2014 LIKELY ALLELIC DROPOUT", "FLAG"),
                "WARN": ("UNCONFIRMED HOMOZYGOTE \u2014 CHECK HET-SNP WARNING", "WARN"),
                "INCONCLUSIVE": ("UNCONFIRMED HOMOZYGOTE \u2014 NO USABLE HET-SNP CALL", "WARN")}[het]
    if het_like:
        return {"PASS": ("CONFIRMED HETEROZYGOUS / MIXED EDIT", "PASS"),
                "FLAG": ("HETEROZYGOUS / MIXED EDIT BUT ANCHOR ALLELE LOST \u2014 SUSPECT LOH", "FLAG"),
                "WARN": ("HETEROZYGOUS / MIXED EDIT \u2014 CHECK HET-SNP WARNING", "WARN"),
                "INCONCLUSIVE": ("HETEROZYGOUS / MIXED EDIT \u2014 NO USABLE HET-SNP CALL", "WARN")}[het]
    if edit_call == "WT":
        return {"PASS": ("UNEDITED (WT)", "PASS"),
                "FLAG": ("UNEDITED WITH ALLELIC DROPOUT / LOH", "FLAG"),
                "WARN": ("UNEDITED (WT) \u2014 CHECK HET-SNP WARNING", "WARN"),
                "INCONCLUSIVE": ("UNEDITED (WT) \u2014 NO USABLE HET-SNP CALL", "WARN")}[het]
    return {"PASS": ("MIXED / UNEXPECTED EDIT \u2014 SUBCLONE OR RE-SEQUENCE", "WARN"),
            "FLAG": ("MIXED / UNEXPECTED EDIT WITH ALLELIC DROPOUT SIGNAL", "FLAG"),
            "WARN": ("MIXED / UNEXPECTED EDIT \u2014 CHECK HET-SNP WARNING", "WARN"),
            "INCONCLUSIVE": ("MIXED / UNEXPECTED EDIT \u2014 NO USABLE HET-SNP CALL", "WARN")}[het]


def locus_wt_text(locus: EditLocus) -> Tuple[str, str]:
    s, e = locus.start + 1, locus.end + 1
    l1 = "gRNA %s (%d nt) on the %s strand at WT bases %d-%d (%d mismatch%s), PAM %s, Cas9 cut after base %d" % (
        locus.grna, len(locus.grna), locus.strand, s, e, locus.mismatches, "" if locus.mismatches == 1 else "es",
        locus.pam or "n/a", locus.cut + 1)
    l2 = "edit window WT %d-%d (gRNA \u222a cut \u00b1%d bp)" % (locus.lo + 1, locus.hi + 1, CUT_PAD)
    return l1, l2


# --------------------------------------------------------------------------- #
# Text report
# --------------------------------------------------------------------------- #
USE_COLOR = False
_COL = {"PASS": "32", "WARN": "33", "FLAG": "31", "INCONCLUSIVE": "90"}


def paint(text: str, verdict: str) -> str:
    return "\033[1;%sm%s\033[0m" % (_COL[verdict], text) if USE_COLOR else text


def print_report(wt: Trace, wt_label: str, anchors: List[Anchor], results: List[CloneResult], a,
                 near: Optional[List[NearMiss]] = None, locus: Optional[EditLocus] = None) -> None:
    near = near or []
    line = "=" * 78
    print(line)
    print(" het_snp_qc v%s  |  Anchor het-SNP allelic-dropout QC" % __version__)
    print(line)
    print("WT / parental : %s  (%d bases, ~%.1f samples/base)" % (wt_label, len(wt.bases), wt.spacing))
    print("Thresholds    : PASS ratio >= %.2f | FLAG ratio < %.2f | WARN in between" % (a.pass_ratio, a.flag_ratio))
    if getattr(a, "exclude_desc", ""):
        print("Excluded WT   : %s (edit window - never used as anchors)" % a.exclude_desc)
    if locus is not None:
        l1, l2 = locus_wt_text(locus)
        print("Edit locus    : %s" % l1)
        print("                %s; het-SNP anchors exclude WT bases %d-%d (--grna-pad %d)" % (
            l2, max(1, locus.start + 1 - a.grna_pad), locus.end + 1 + a.grna_pad, a.grna_pad))
        if locus.sites:
            print("Intended edit : %s  (--donor on the %s strand, %d substitution%s)" % (
                ", ".join("%s>%s @ WT base %d" % (x.wt, x.alt, x.pos + 1) for x in locus.sites),
                locus.donor_strand, len(locus.sites), "" if len(locus.sites) == 1 else "s"))
        else:
            print("Intended edit : none given (--grna only: KO / indel / unguided-edit mode, compared with WT)")
    auto = bool(anchors) and anchors[0].source == "auto"
    print("\nAnchor het-SNPs in WT (%s):" % ("auto-detected" if auto else "user-specified"))
    print("  %-3s %-9s %-10s %-10s %-9s %s" % ("#", "WT base", "SNP", "alleles", "ratio", "flank Q / context"))
    for k, an in enumerate(anchors, 1):
        print("  %-3d %-9d %-10s %-10s %-9.2f Q%.0f  %s[%s]%s" % (
            k, an.pos, an.code, "%s/%s" % (an.allele1, an.allele2), an.wt_ratio, an.flank_q,
            an.left[-6:], an.code, an.right[:6]))
        if an.wt_ratio < a.pass_ratio:
            print("      ! WT ratio < %.2f: this is not a clear heterozygous site in the parental trace" % a.pass_ratio)
    if near:
        print("\nNear-miss het-SNP candidates (NOT used - review them):")
        for nm in near:
            an = nm.anchor
            print("  base %-5d %s (%s/%s)  ratio %.2f  flank Q%.0f  skipped: %s" % (
                an.pos, an.code, an.allele1, an.allele2, an.wt_ratio, an.flank_q, nm.reason))
        hint = sorted(set([an.pos for an in anchors] + [nm.anchor.pos for nm in near]))
        print("  If these are real germline SNPs, re-run with: %s" % " ".join("--anchor-pos %d" % p for p in hint))
    print()
    if locus is not None:
        print("Edit verification (--grna%s):" % (" + --donor" if locus.sites else ""))
        eh = "  %-28s %-3s %-20s %s" % ("Clone", "str", "edit call", "detail")
        print(eh)
        print("  " + "-" * (len(eh) - 2))
        for r in results:
            print("  %-28s %-3s %-20s %s" % (r.label[:28], "-" if r.edit.reverse else "+", r.edit.call, r.edit.detail))
        print("\nInternal het-SNP QC (anchors outside the gRNA window):")
    hdr = "  %-28s %-3s %-3s %-9s %-8s %-8s %-9s %s" % ("Clone", "#", "str", "clone bp", "WT ratio", "ratio", "retained", "call")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in results:
        for k, c in enumerate(r.calls, 1):
            pos = str(c.index + 1) if c.index is not None else "n/a"
            ratio = "%.2f" % c.ratio if c.index is not None else "-"
            print("  %-28s %-3d %-3s %-9s %-8.2f %-8s %-9s %s" % (
                r.label[:28], k, r.strand, pos, c.anchor.wt_ratio, ratio, c.retained or "-",
                paint(c.verdict, c.verdict) + ("  (%s)" % c.note if c.note else "")))
    print("\nSummary")
    print("-" * 7)
    for r in results:
        n = len(r.calls)
        k = sum(1 for c in r.calls if c.verdict == r.verdict)
        if locus is not None:
            print("  %-26s [%s] %s" % (r.label, r.strand, paint(r.combined, r.combined_level)))
            print("  %-26s     edit %s | het-SNP %s [%d/%d anchors]" % ("", r.edit.call, r.verdict, k, n))
        else:
            print("  %-26s [%s] %s   [%d/%d anchors]" % (r.label, r.strand, paint(VERDICT_TEXT[r.verdict], r.verdict), k, n))
    notes = []
    if len(anchors) == 1:
        notes.append(SINGLE_ANCHOR_NOTE)
    else:
        thin = [r.label for r in results if sum(1 for c in r.calls if c.verdict != "INCONCLUSIVE") == 1]
        if thin:
            notes.append("Note: only 1 anchor SNP could be evaluated for %s \u2014 a PASS confirms heterozygosity at "
                         "that site only; pair with a second flanking SNP or copy-number assay (ddPCR/qPCR)."
                         % ", ".join(thin))
    if any(r.reverse for r in results):
        notes.append("Note: [-] = read matches the reverse complement of WT. A single-peak drop on the opposite "
                     "strand is reported as WARN, not FLAG (%s)." % REVERSE_NOTE.split(" \u2014 ")[1])
    if notes:
        print()
        for t in notes:
            print(t)
    print()


CSV_FIELDS = ["clone", "strand", "anchor_wt_pos", "clone_pos", "alleles", "wt_ratio", "clone_ratio",
              "retained_allele", "call", "overall_verdict", "note", "edit_call", "edit_detail", "combined_verdict"]


def flat_rows(results: List[CloneResult]) -> List[dict]:
    rows = []
    for r in results:
        for c in r.calls:
            found = c.index is not None and c.verdict != "INCONCLUSIVE"
            rows.append({
                "clone": r.label, "strand": r.strand, "anchor_wt_pos": c.anchor.pos,
                "clone_pos": c.index + 1 if c.index is not None else "",
                "alleles": "%s/%s" % (c.anchor.allele1, c.anchor.allele2),
                "wt_ratio": round(c.anchor.wt_ratio, 3),
                "clone_ratio": round(c.ratio, 3) if found else "",
                "retained_allele": c.retained, "call": c.verdict, "overall_verdict": r.verdict,
                "note": c.note,
                "edit_call": r.edit.call if r.edit else "", "edit_detail": r.edit.detail if r.edit else "",
                "combined_verdict": r.combined,
            })
    return rows


def write_csv(path: str, results: List[CloneResult]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(flat_rows(results))


def write_json(path: str, wt_label: str, anchors: List[Anchor], near: List[NearMiss],
               results: List[CloneResult], a, locus: Optional[EditLocus] = None) -> None:
    rows = flat_rows(results)
    flags = [c.downgraded for r in results for c in r.calls]
    for row, d in zip(rows, flags):
        row["strand_downgraded"] = d
    doc = {
        "tool": "het_snp_qc", "version": __version__, "wt": wt_label,
        "thresholds": {"pass_ratio": a.pass_ratio, "flag_ratio": a.flag_ratio,
                       "neighbor_max_ratio": getattr(a, "neighbor_max_ratio", None)},
        "excluded_wt_positions": getattr(a, "exclude_desc", ""),
        "anchors": [{"wt_pos": an.pos, "iupac": an.code, "alleles": "%s/%s" % (an.allele1, an.allele2),
                     "wt_ratio": round(an.wt_ratio, 3), "flank_q": round(an.flank_q, 1), "source": an.source}
                    for an in anchors],
        "near_miss_candidates": [{"wt_pos": nm.anchor.pos, "iupac": nm.anchor.code,
                                  "alleles": "%s/%s" % (nm.anchor.allele1, nm.anchor.allele2),
                                  "wt_ratio": round(nm.anchor.wt_ratio, 3), "reason": nm.reason} for nm in near],
        "edit_locus": None if locus is None else {
            "grna": locus.grna, "strand": locus.strand, "wt_start": locus.start + 1, "wt_end": locus.end + 1,
            "grna_mismatches": locus.mismatches, "pam": locus.pam, "cut_after_wt_base": locus.cut + 1,
            "window": [locus.lo + 1, locus.hi + 1], "grna_pad": getattr(a, "grna_pad", None),
            "donor": locus.donor or None, "donor_strand": locus.donor_strand or None,
            "intended_edits": [{"wt_pos": x.pos + 1, "wt": x.wt, "alt": x.alt} for x in locus.sites]},
        "clones": [{"clone": r.label, "strand": r.strand, "overall_verdict": r.verdict,
                    "anchors_evaluated": sum(1 for c in r.calls if c.verdict != "INCONCLUSIVE"),
                    "edit_call": r.edit.call if r.edit else None,
                    "edit_detail": r.edit.detail if r.edit else None,
                    "edit_sites": [{k: v for k, v in d.items() if k != "idx"} for d in r.edit.sites] if r.edit else None,
                    "combined_verdict": r.combined or None}
                   for r in results],
        "rows": rows,
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=2, ensure_ascii=False)
        fh.write("\n")


# --------------------------------------------------------------------------- #
# PNG report (matplotlib, optional)
# --------------------------------------------------------------------------- #
def make_png(wt: Trace, wt_label: str, anchors: List[Anchor], results: List[CloneResult],
             out: str, a, locus: Optional[EditLocus] = None) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("note: matplotlib not installed - skipped PNG (pip install matplotlib)", file=sys.stderr)
        return False
    import textwrap

    dark = a.dark
    bg, fg, grid = ("#0f1720", "#e8edf2", "#2b3947") if dark else ("#ffffff", "#1b2530", "#e3e8ee")
    chan = {"A": "#2fb457", "C": "#3b82f6", "G": ("#f2f2f2" if dark else "#222222"), "T": "#ef4444"}
    vcol = {"PASS": "#1a9850", "WARN": "#e08a00", "FLAG": "#d62f2f", "INCONCLUSIVE": "#6c757d", "REF": "#5b6b7c"}
    editcol = "#8b5cf6"
    msg = {"PASS": "Both alleles intact", "FLAG": "Allele lost \u2192 possible false homozygote",
           "WARN": "Skewed allele ratio \u2192 mosaic / PCR bias?", "INCONCLUSIVE": "No call",
           "REF": "Parental heterozygous reference"}
    grna = locus is not None

    k = min(max(a.plot_anchor, 1), len(anchors)) - 1
    an = anchors[k]
    rows = [dict(label=wt_label, tr=wt, ci=an.index, ratio=an.wt_ratio, verdict="REF", call=None,
                 rev=False, res=None)]
    for r in results:
        c = r.calls[k]
        rows.append(dict(label=r.label, tr=r.trace, ci=c.index, ratio=c.ratio, verdict=c.verdict, call=c,
                         rev=c.reverse, res=r))

    height = 2.55 * len(rows) + 1.5
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": fg, "axes.labelcolor": fg})
    fig = plt.figure(figsize=(19.5 if grna else 12.5, height), dpi=a.dpi, facecolor=bg)
    gs = fig.add_gridspec(len(rows), 3 if grna else 2, width_ratios=[5.4, 3.1, 2.3] if grna else [4.3, 1.35],
                          hspace=0.48 if grna else 0.38, wspace=0.05 if grna else 0.03,
                          left=0.02 if grna else 0.03, right=0.99 if grna else 0.985,
                          top=1 - 1.15 / height, bottom=0.55 / height)
    W = min(a.window, 5) if grna else a.window

    def draw_window(ax, tr, lo, hi, bands, bold, cutpair=None):
        """Chromatogram of read bases lo..hi; bands = [(base index, colour, label)]. Returns ymax."""
        lo, hi = max(0, lo), min(len(tr.bases) - 1, hi)
        sp = tr.spacing
        x0, x1 = tr.ploc[lo] - int(sp * 0.8), tr.ploc[hi] + int(sp * 0.8)
        xs = list(range(max(0, x0), min(len(tr.channels["A"]), x1)))
        ref = tr.ploc[(lo + hi) // 2]
        ymax, curves = 1.0, {}
        for L in "ACGT":
            b = tr.baseline(L, ref)
            curves[L] = [max(0.0, tr.channels[L][x] - b) for x in xs]
            ymax = max(ymax, max(curves[L]))
        for bi, bcol, btxt in bands:
            ax.axvspan(tr.ploc[bi] - sp * 0.75, tr.ploc[bi] + sp * 0.75, color=bcol, alpha=0.14, lw=0)
            if btxt:
                ax.text(tr.ploc[bi], ymax * 1.45, btxt, ha="center", va="center", fontsize=9, weight="bold", color=fg)
        for L in "ACGT":
            ax.plot(xs, curves[L], color=chan[L], lw=1.6, alpha=0.95)
        for j in range(lo, hi + 1):
            ax.text(tr.ploc[j], ymax * 1.24, tr.bases[j], ha="center", va="center", fontsize=9,
                    family="DejaVu Sans Mono", color=chan.get(tr.bases[j], fg),
                    weight="bold" if j in bold else "normal")
        if cutpair is not None:
            cx = (tr.ploc[cutpair[0]] + tr.ploc[cutpair[1]]) / 2.0
            ax.axvline(cx, color=fg, ls="--", lw=1.1, alpha=0.55)
            ax.text(cx, -ymax * 0.14, "Cas9 cut", ha="center", va="center", fontsize=8, color=fg, alpha=0.75)
        ax.set_xlim(xs[0], xs[-1])
        ax.set_ylim(-ymax * 0.26, ymax * 1.56)
        ax.set_xticks([])
        return ymax

    def style(ax):
        ax.set_facecolor(bg)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(grid)
        ax.set_yticks([])

    def not_found(ax, text):
        ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes,
                color=vcol["INCONCLUSIVE"], fontsize=11)
        ax.set_xticks([])

    if grna:
        site_lbl = ", ".join("%s>%s@%d" % (s.wt, s.alt, s.pos + 1) for s in locus.sites)

    for r_i, row in enumerate(rows):
        label, tr, ci, ratio, verdict, call, rev, res = (row[x] for x in
                                                          ("label", "tr", "ci", "ratio", "verdict", "call", "rev", "res"))
        al1, al2 = (an.allele1.translate(RC_MAP), an.allele2.translate(RC_MAP)) if rev else (an.allele1, an.allele2)
        col = 1 if grna else 0
        ax = fig.add_subplot(gs[r_i, col])
        info = fig.add_subplot(gs[r_i, col + 1])
        info.axis("off")
        style(ax)
        # ---- edit-locus panel (--grna)
        if grna:
            ex = fig.add_subplot(gs[r_i, 0])
            style(ex)
            ex.set_title(("Edit locus \u00b7 gRNA (%s) WT %d-%d%s" % (locus.strand, locus.start + 1, locus.end + 1,
                                                                    " \u00b7 " + site_lbl if site_lbl else "")),
                         loc="left", fontsize=9.5, color=fg, alpha=0.85, pad=6)
            ed = res.edit if res is not None else None
            if res is not None and (ed is None or ed.cut_idx is None):
                not_found(ex, "edit window not found in this read")
            else:
                erev = ed.reverse if ed is not None else False
                n = len(tr.bases)
                oi = (lambda v: n - 1 - v) if erev else (lambda v: v)
                cut = ed.cut_idx if ed is not None else locus.cut
                sites = ([(d["idx"], "%s>%s" % (d["wt"], d["alt"])) for d in ed.sites if d["idx"] is not None]
                         if ed is not None else [(s.pos, "%s>%s" % (s.wt, s.alt)) for s in locus.sites])
                vlo, vhi = min([cut - 11] + [i - 2 for i, _ in sites]), max([cut + 11] + [i + 2 for i, _ in sites])
                vlo, vhi = max(vlo, 0), min(vhi, n - 1)
                lo_i, hi_i = sorted((oi(vlo), oi(vhi)))
                bands = [(oi(i), editcol, t) for i, t in sites if 0 <= oi(i) < n]
                cutpair = (oi(cut), oi(cut + 1)) if 0 <= oi(cut + 1) < n and 0 <= oi(cut) < n else None
                draw_window(ex, tr, lo_i, hi_i, bands, {b[0] for b in bands}, cutpair)
                if erev:
                    ex.text(0.995, 0.02, "reverse read", transform=ex.transAxes, ha="right", va="bottom",
                            fontsize=7.5, color=fg, alpha=0.6)
            ax.set_title("Internal het-SNP anchor #%d \u00b7 WT base %d" % (k + 1, an.pos),
                         loc="left", fontsize=9.5, color=fg, alpha=0.85, pad=6)
        # ---- anchor panel
        if ci is None:
            not_found(ax, "anchor flank not found in this read")
        else:
            lo, hi = max(0, ci - W), min(len(tr.bases) - 1, ci + W)
            ymax = draw_window(ax, tr, lo, hi,
                               [(ci, vcol.get(verdict, vcol["REF"]),
                                 "anchor %s (%s/%s)%s" % (iupac_pair(al1, al2), al1, al2,
                                                         "  reverse strand" if rev and not grna else ""))], {ci})
            for L in (al1, al2):
                hL = tr.heights(ci).get(L, 0.0)
                ax.annotate(L, (tr.ploc[ci], hL), xytext=(0, 5), textcoords="offset points", ha="center",
                            fontsize=8, color=chan[L], weight="bold")
            if verdict == "FLAG" or (call is not None and call.downgraded):
                miss = an.allele2 if call and call.retained == an.allele1 else an.allele1
                if rev:
                    miss = miss.translate(RC_MAP)
                ax.text(tr.ploc[ci], -ymax * 0.17, "\u25b2 %s peak missing" % miss, ha="center", va="center",
                        color=vcol["FLAG"], fontsize=9, weight="bold")
        # ---- info column
        info.set_xlim(0, 1)
        info.set_ylim(0, 1)
        lab = label if len(label) <= 24 else label[:23] + "\u2026"
        if not grna:
            info.text(0.02, 0.90, lab, fontsize=11.5 if len(lab) <= 20 else 9.5, weight="bold", va="center", color=fg)
            info.text(0.02, 0.70, "sec / pri peak ratio", fontsize=8, va="center", color=fg, alpha=0.7)
            info.text(0.02, 0.50, "%.2f" % ratio if ci is not None else "n/a", fontsize=27, weight="bold",
                      va="center", color=vcol.get(verdict, vcol["REF"]))
            badge = {"REF": "REFERENCE"}.get(verdict, verdict)
            info.text(0.02, 0.27, badge, fontsize=10.5, weight="bold", va="center", color="white",
                      bbox=dict(boxstyle="round,pad=0.35", fc=vcol.get(verdict, vcol["REF"]), ec="none"))
            info.text(0.02, 0.08, ("Reverse-strand drop:\nconfirm w/ same-strand primer" if call is not None and call.downgraded else msg.get(verdict, "")), fontsize=8, va="center", color=fg, alpha=0.85)
        else:
            info.text(0.02, 0.92, lab, fontsize=11.5 if len(lab) <= 20 else 9.5, weight="bold", va="center", color=fg)
            if res is None:
                info.text(0.02, 0.78, "edit: WT reference", fontsize=9.5, va="center", color=fg, alpha=0.85)
            else:
                info.text(0.02, 0.78, "edit: %s" % (res.edit.call if res.edit else "n/a"), fontsize=9.5,
                          weight="bold", va="center", color=fg)
            info.text(0.02, 0.64, "het-SNP ratio", fontsize=8, va="center", color=fg, alpha=0.7)
            info.text(0.40, 0.64, ("%.2f" % ratio if ci is not None else "n/a") + "  " +
                      {"REF": "REF"}.get(verdict, verdict), fontsize=9.5, weight="bold", va="center",
                      color=vcol.get(verdict, vcol["REF"]))
            if res is None:
                btxt, bcol = "REFERENCE", vcol["REF"]
            else:
                btxt, bcol = textwrap.fill(res.combined, 21), vcol.get(res.combined_level, vcol["REF"])
            info.text(0.02, 0.34, btxt, fontsize=9.5, weight="bold", va="center", color="white", linespacing=1.3,
                      bbox=dict(boxstyle="round,pad=0.4", fc=bcol, ec="none"))
            if call is not None and call.downgraded:
                info.text(0.02, 0.04, "Reverse-strand anchor drop:\nconfirm w/ same-strand primer", fontsize=7.5,
                          va="center", color=fg, alpha=0.85)
    fig.suptitle("Edit verification + internal het-SNP allelic-dropout QC" if grna else
                 "Anchor het-SNP allelic-dropout QC", x=0.02 if grna else 0.03, y=1 - 0.2 / height, ha="left", fontsize=16,
                 weight="bold", color=fg)
    sub = ("Anchor #%d \u00b7 WT base %d \u00b7 %s (%s/%s) \u00b7 PASS ratio \u2265 %.2f \u00b7 FLAG ratio < %.2f \u00b7 shaded band = anchor base"
           % (k + 1, an.pos, an.code, an.allele1, an.allele2, a.pass_ratio, a.flag_ratio))
    if grna:
        sub = ("purple band = intended edit \u00b7 dashed = Cas9 cut \u00b7 anchor #%d = WT base %d, %s (%s/%s) \u00b7 "
               "PASS ratio \u2265 %.2f \u00b7 FLAG ratio < %.2f \u00b7 het-SNP anchors exclude the gRNA \u00b1%d bp"
               % (k + 1, an.pos, an.code, an.allele1, an.allele2, a.pass_ratio, a.flag_ratio, a.grna_pad))
    fig.text(0.02 if grna else 0.03, 1 - 0.68 / height, sub, ha="left", fontsize=9.5, color=fg, alpha=0.75)
    fig.text(0.985, 0.012, "het_snp_qc v%s" % __version__, ha="right", fontsize=7.5, color=fg, alpha=0.5)
    fig.savefig(out, dpi=a.dpi, facecolor=bg)
    plt.close(fig)
    return True


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
class _Parser(argparse.ArgumentParser):
    def error(self, message):  # keep exit code 2 for FLAG, use 64 for usage errors
        self.print_usage(sys.stderr)
        sys.stderr.write("%s: error: %s\n" % (self.prog, message))
        sys.exit(64)


def build_parser() -> argparse.ArgumentParser:
    p = _Parser(
        prog="het_snp_qc.py",
        description="Detect CRISPR allelic dropout (false homozygotes) in Sanger .ab1 files "
                    "using heterozygous anchor SNPs from the parental/WT trace.",
        epilog="Exit codes: 0 all PASS | 1 WARN/INCONCLUSIVE | 2 FLAG | 64 usage error",
    )
    p.add_argument("clones", nargs="+", metavar="CLONE.ab1", help="edited clone .ab1 file(s)")
    p.add_argument("--wt", required=True, metavar="WT.ab1", help="parental / wild-type .ab1 (heterozygous at the anchor SNP)")
    p.add_argument("--anchor-pos", type=int, action="append", metavar="N",
                   help="1-based WT base position of an anchor SNP (repeatable). Default: auto-detect")
    p.add_argument("--anchor-motif", metavar="MOTIF",
                   help="anchor by sequence, SNP base in brackets, e.g. GTCAGGTA[R]CTGATC")
    p.add_argument("--out", default="het_snp_qc_report.png", help="comparison PNG path (default: %(default)s)")
    p.add_argument("--no-plot", action="store_true", help="skip the PNG")
    p.add_argument("--dark", action="store_true", help="dark theme PNG")
    p.add_argument("--labels", nargs="+", metavar="LABEL", help="display labels: WT first, then each clone")
    p.add_argument("--window", type=int, default=7, help="bases shown either side of the anchor (default 7)")
    p.add_argument("--plot-anchor", type=int, default=1, help="which anchor to draw (default 1)")
    p.add_argument("--dpi", type=int, default=200)
    p.add_argument("--pass-ratio", type=float, default=PASS_RATIO, help="default %(default)s")
    p.add_argument("--flag-ratio", type=float, default=FLAG_RATIO, help="default %(default)s")
    p.add_argument("--min-ratio", type=float, default=PASS_RATIO,
                   help="auto-detect: min WT secondary/primary ratio (default %(default)s)")
    p.add_argument("--min-flank-q", type=float, default=30.0, help="auto-detect: min mean Phred of flanking bases (default %(default)s)")
    p.add_argument("--max-anchors", type=int, default=3, help="auto-detect: max anchors to use (default %(default)s)")
    p.add_argument("--flank", type=int, default=10, help="flank length used to locate the anchor in clones (default %(default)s)")
    p.add_argument("--max-mismatch", type=int, default=3, help="max flank mismatches when locating anchor (default %(default)s)")
    p.add_argument("--exclude-pos", type=int, action="append", metavar="N",
                   help="1-based WT base never used as an anchor (repeatable), e.g. the edit site")
    p.add_argument("--exclude-range", action="append", metavar="START-END",
                   help="1-based WT range never used as an anchor (repeatable), e.g. 220-260 for the gRNA/HDR window")
    p.add_argument("--neighbor-max-ratio", type=float, default=0.30,
                   help="auto-detect: skip a het site if a neighbouring base (+/-5) has a secondary/primary ratio "
                        ">= this (shoulder peak / messy region). Skipped good sites are listed as near-misses "
                        "(default %(default)s)")
    p.add_argument("--grna", metavar="SEQ",
                   help="17-25 nt gRNA protospacer (DNA or RNA). Verifies the edit at this locus in every clone and "
                        "automatically excludes the gRNA +/- --grna-pad from het-SNP anchor auto-detection")
    p.add_argument("--donor", metavar="SEQ",
                   help="with --grna: 15-60 nt expected edited sequence (HDR / base-edit oligo window, either strand); "
                        "aligned to WT to find the intended substitution(s)")
    p.add_argument("--grna-pad", type=int, default=25, metavar="N",
                   help="bases either side of the gRNA excluded from anchor auto-detection (default %(default)s)")
    p.add_argument("--csv", metavar="PATH", help="write flat per-clone/per-anchor results as CSV")
    p.add_argument("--json", metavar="PATH", help="write results (+ anchors, near-misses, thresholds) as JSON")
    p.add_argument("--no-color", action="store_true")
    p.add_argument("--version", action="version", version="het_snp_qc " + __version__)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    global USE_COLOR
    a = build_parser().parse_args(argv)
    USE_COLOR = sys.stdout.isatty() and not a.no_color and os.environ.get("NO_COLOR") is None
    near: List[NearMiss] = []
    locus: Optional[EditLocus] = None
    try:
        wt = Trace.load(a.wt)
        clones = [Trace.load(p) for p in a.clones]
        names = [os.path.splitext(os.path.basename(p))[0] for p in [a.wt] + a.clones]
        labels = a.labels if a.labels and len(a.labels) == len(names) else names
        if a.labels and len(a.labels) != len(names):
            print("note: --labels needs %d values (WT + clones); using file names" % len(names), file=sys.stderr)

        a.excluded, a.exclude_desc = parse_exclusions(a)
        if a.donor and not a.grna:
            raise SystemExit_("--donor needs --grna")
        if a.grna:
            locus = locate_grna(wt, a.grna, a.donor)
            gs, ge = locus.start + 1 - a.grna_pad, locus.end + 1 + a.grna_pad
            a.excluded = set(a.excluded) | set(range(max(1, gs), ge + 1)) | {x.pos + 1 for x in locus.sites}
            note = "gRNA %d-%d ±%d" % (locus.start + 1, locus.end + 1, a.grna_pad)
            a.exclude_desc = (a.exclude_desc + ", " if a.exclude_desc else "") + note
        if a.anchor_motif:
            anchors = anchors_from_motif(wt, a.anchor_motif, a.flank)
        elif a.anchor_pos:
            for p in a.anchor_pos:
                if not 1 <= p <= len(wt.bases):
                    raise SystemExit_("--anchor-pos %d outside WT read (1..%d)" % (p, len(wt.bases)))
            anchors = [make_anchor(wt, p - 1, a.flank, "pos") for p in a.anchor_pos]
        else:
            anchors = find_anchors(wt, a, near)
            if not anchors:
                raise SystemExit_("no clean heterozygous anchor SNP found in WT (ratio >= %.2f, flank Q >= %.0f). "
                                  "The parental line may be homozygous across this amplicon, or give --anchor-pos.%s"
                                  % (a.min_ratio, a.min_flank_q,
                                     " (excluded: %s)" % a.exclude_desc if a.exclude_desc else ""))
        bad = [an.pos for an in anchors if an.pos in a.excluded]
        if bad:
            raise SystemExit_("anchor position(s) %s fall inside --exclude-pos/--exclude-range" % bad)
    except (ABIFError, SystemExit_, OSError) as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 64

    results = []
    for lab, tr in zip(labels[1:], clones):
        edit = analyze_edit(locus, wt, tr, a) if locus is not None else None
        view = make_view(anchors, wt, tr, a.max_mismatch, prefer_reverse=bool(edit and edit.reverse))
        res = CloneResult(lab, tr, [evaluate(an, tr, a, view) for an in anchors], reverse=view.reverse, edit=edit)
        if edit is not None:
            res.combined, res.combined_level = combined_verdict(edit.call, res.verdict)
        results.append(res)
    print_report(wt, labels[0], anchors, results, a, near, locus)

    if not a.no_plot:
        if make_png(wt, labels[0], anchors, results, a.out, a, locus):
            print("Chromatogram comparison saved: %s" % os.path.abspath(a.out))
    try:
        if a.csv:
            write_csv(a.csv, results)
            print("CSV results saved: %s" % os.path.abspath(a.csv))
        if a.json:
            write_json(a.json, labels[0], anchors, near, results, a, locus)
            print("JSON results saved: %s" % os.path.abspath(a.json))
    except OSError as exc:
        print("error: %s" % exc, file=sys.stderr)
        return 64
    worst = max((SEVERITY[r.verdict] for r in results), default=0)
    return {0: 0, 1: 1, 2: 1, 3: 2}[worst]


if __name__ == "__main__":
    sys.exit(main())
