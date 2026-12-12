#!/usr/bin/env python3
"""
generate_demo_ab1.py - write synthetic but structurally valid ABIF (.ab1) files so
het_snp_qc.py can be tried without any real data.  Standard library only.

Scenario (a heterozygous parental iPSC line, amplicon ~560 bp, Sanger from the forward primer):
  A 20-nt gRNA (+ AGG PAM) cuts at WT base 127; the HDR donor installs a C>T point edit at base 127.
  Two germline het SNPs sit well outside the gRNA window (R = A/G at base 216, Y = C/T at base 341).
  wt_parental.ab1                 WT (C) at the edit site; clean double peaks at both het SNPs
  clone_pass_true_hom.ab1         homozygous C>T edit on BOTH alleles; both het SNPs still show
                                  double peaks   -> TRUE HOMOZYGOUS EDIT
  clone_flag_allelic_dropout.ab1  looks like the same perfect homozygous C>T edit, but one allele was
                                  lost (large deletion over the primer site); het SNPs collapsed to
                                  the surviving allele  -> FALSE HOMOZYGOTE - LIKELY ALLELIC DROPOUT
  --extra adds: clone_warn_mosaic.ab1 (homozygous edit, skewed ~0.26 het-SNP ratio -> WARN),
                clone_het_edit.ab1 (C/T at the edit site -> HET_EDIT),
                clone_het_indel.ab1 (+1 bp indel on one allele -> mixed trace after the cut),
                clone_unedited_dropout.ab1 (WT at the edit site, het SNPs collapsed).

The traces carry the real ABIF tags: DATA1-4 (raw) / DATA9-12 (analysed), FWO_1, PBAS1/2,
PLOC1/2, PCON1/2, SPAC1, SMPL1, MODL1.  They are synthetic: not real sequencing data.

Usage:  python3 generate_demo_ab1.py [--outdir examples] [--seed 7] [--extra]
"""
import argparse
import math
import os
import random
import struct

DYE_ORDER = "GATC"                     # FWO_1 of a typical ABI 3730 / BigDye v3.1 run
SNP1_IDX, SNP2_IDX = 215, 340          # 0-based positions of the het SNPs in the WT amplicon
GRNA_START, GRNA_LEN = 110, 20        # 0-based protospacer; PAM (AGG) follows at 130-132
EDIT_IDX = 126                         # intended C>T edit = protospacer nt 17; Cas9 cuts between 126 and 127
SPACING, SIGMA = 11.0, 2.0             # samples per base, peak width (samples)
START = 160                            # trace samples before the first peak


def make_amplicon(rng, n=560):
    """Random but sanger-friendly sequence (no long homopolymers) for haplotype 1."""
    s = []
    while len(s) < n:
        b = rng.choice("ACGTACGTGC")
        if len(s) >= 3 and s[-1] == s[-2] == s[-3] == b:
            continue
        s.append(b)
    seq = "".join(s)
    # force the SNP alleles used for the demo
    seq = seq[:SNP1_IDX] + "A" + seq[SNP1_IDX + 1:]
    seq = seq[:SNP2_IDX] + "C" + seq[SNP2_IDX + 1:]
    seq = seq[:EDIT_IDX] + "C" + seq[EDIT_IDX + 1:]
    seq = seq[:GRNA_START + GRNA_LEN] + "AGG" + seq[GRNA_START + GRNA_LEN + 3:]      # NGG PAM
    return seq


# --------------------------------------------------------------------------- trace synthesis
def simulate(calls, rng):
    """
    calls : list of (letters_with_weights) per base, e.g. [("A",1.0)] or [("A",1.0),("G",0.9)]
    returns channels{letter:[int]}, ploc[], bases, qual[]
    """
    n = len(calls)
    ploc, pos = [], START
    for i in range(n):
        pos += SPACING + rng.uniform(-1.2, 1.2)
        ploc.append(int(round(pos)))
    nsamp = ploc[-1] + 160
    shift = {"A": 0.0, "C": 0.6, "G": -0.4, "T": 0.9}                   # slight dye mobility offsets
    base_off = {"A": 38, "C": 31, "G": 44, "T": 35}
    ch = {L: [base_off[L] + rng.gauss(0, 2.5) for _ in range(nsamp)] for L in "ACGT"}
    bases, qual = [], []
    for i, comp in enumerate(calls):
        # overall signal strength: ramp up, plateau, slow decay, per-base jitter
        env = min(1.0, 0.35 + i / 45.0) * (1.0 - 0.45 * max(0.0, (i - 300) / 400.0))
        height = 1500 * env * math.exp(rng.gauss(0, 0.22))
        c = ploc[i]
        for L, w in comp:
            amp = height * w
            for x in range(c - 12, c + 13):
                ch[L][x] += amp * math.exp(-((x - c - shift[L]) ** 2) / (2 * SIGMA ** 2))
        # small pull-up / noise bumps in the other channels (a few % of peak height)
        for L in "ACGT":
            if L not in [l for l, _ in comp]:
                amp = height * rng.uniform(0.0, 0.06)
                for x in range(c - 8, c + 9):
                    ch[L][x] += amp * math.exp(-((x - c) ** 2) / (2 * (SIGMA * 1.3) ** 2))
        ranked = sorted(comp, key=lambda t: -t[1])
        mixed = len(comp) > 1 and ranked[1][1] >= 0.15
        letter = ranked[0][0]
        if mixed and rng.random() < 0.5 and i == SNP2_IDX:
            letter = "N"                                     # basecaller sometimes gives N at hets
        bases.append(letter)
        if i < 25 or i > n - 45:
            q = max(6, int(rng.gauss(18, 5)))
        else:
            q = max(30, min(60, int(rng.gauss(52, 4))))
        if mixed:
            q = int(rng.uniform(7, 14))                      # basecallers give low QV at double peaks
        qual.append(q)
    for L in ch:
        ch[L] = [max(0, int(round(v))) for v in ch[L]]
    return ch, ploc, "".join(bases), qual


# --------------------------------------------------------------------------- ABIF writer
def _entry(name, number, etype, esize, nelem, payload):
    """returns (entry-builder(dataoffset), blob). Payload <=4 bytes is stored inline."""
    dsize = len(payload)
    return dict(name=name, number=number, etype=etype, esize=esize, nelem=nelem,
                dsize=dsize, payload=payload)


def tag_short(name, num, vals):
    return _entry(name, num, 4, 2, len(vals), struct.pack(">%dh" % len(vals), *vals))


def tag_byte(name, num, vals):
    return _entry(name, num, 1, 1, len(vals), bytes(vals))


def tag_char(name, num, text):
    return _entry(name, num, 2, 1, len(text), text.encode("latin-1"))


def tag_float(name, num, v):
    return _entry(name, num, 7, 4, 1, struct.pack(">f", v))


def tag_pstring(name, num, text):
    raw = bytes([len(text)]) + text.encode("latin-1")
    return _entry(name, num, 18, 1, len(raw), raw)


def tag_cstring(name, num, text):
    raw = text.encode("latin-1") + b"\x00"
    return _entry(name, num, 19, 1, len(raw), raw)


def write_abif(path, entries):
    out = bytearray(b"ABIF" + struct.pack(">h", 101))
    out += b"\x00" * (128 - len(out))                       # header block reserved for root entry
    placed = []
    for e in entries:
        if e["dsize"] <= 4:
            off = None
        else:
            if len(out) % 2:
                out += b"\x00"
            off = len(out)
            out += e["payload"]
        placed.append((e, off))
    if len(out) % 2:
        out += b"\x00"
    dir_off = len(out)
    for e, off in placed:
        if off is None:
            inline = e["payload"].ljust(4, b"\x00")
            out += struct.pack(">4sihhii", e["name"].encode(), e["number"], e["etype"], e["esize"],
                               e["nelem"], e["dsize"]) + inline + struct.pack(">i", 0)
        else:
            out += struct.pack(">4sihhiiii", e["name"].encode(), e["number"], e["etype"], e["esize"],
                               e["nelem"], e["dsize"], off, 0)
    n = len(entries)
    out[6:6 + 28] = struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, n, 28 * n, dir_off, 0)
    with open(path, "wb") as fh:
        fh.write(out)


def build_file(path, sample, calls, rng):
    ch, ploc, bases, qual = simulate(calls, rng)
    entries = []
    for k, L in enumerate(DYE_ORDER):
        entries.append(tag_short("DATA", 1 + k, [v + 300 for v in ch[L]]))     # "raw"
    for k, L in enumerate(DYE_ORDER):
        entries.append(tag_short("DATA", 9 + k, ch[L]))                        # analysed
    entries += [
        tag_char("FWO_", 1, DYE_ORDER),
        tag_char("PBAS", 1, bases), tag_char("PBAS", 2, bases),
        tag_short("PLOC", 1, ploc), tag_short("PLOC", 2, ploc),
        tag_byte("PCON", 1, qual), tag_byte("PCON", 2, qual),
        tag_float("SPAC", 1, SPACING),
        tag_pstring("SMPL", 1, sample),
        tag_cstring("MODL", 1, "3730"),
        tag_pstring("MCHN", 1, "SYNTHETIC-DEMO"),
    ]
    write_abif(path, entries)
    return bases


def sample_calls(hap1, hap2, w1, w2, skew=None):
    """per-base component lists. hap1/hap2 are aligned strings (same length); the weights are per allele."""
    calls = []
    for a, b in zip(hap1, hap2):
        if a == b:
            calls.append([(a, 1.0)])
        else:
            calls.append([(a, w1), (b, w2)])
    return calls


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples"))
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--extra", action="store_true", help="also write clone_warn_mosaic.ab1")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rng = random.Random(a.seed)

    hap1 = make_amplicon(rng)
    h2 = list(hap1)
    h2[SNP1_IDX] = "G"
    h2[SNP2_IDX] = "T"
    hap2 = "".join(h2)

    def edit(h):                                              # intended C>T point edit
        return h[:EDIT_IDX] + "T" + h[EDIT_IDX + 1:]

    def indel(h):                                             # unintended +1 bp (T) insertion at the cut
        return h[:EDIT_IDX + 1] + "T" + h[EDIT_IDX + 1:]

    jobs = [
        ("wt_parental.ab1", "WT_parental", hap1, hap2, (1.00, 0.88)),
        ("clone_pass_true_hom.ab1", "Clone_A_biallelic", edit(hap1), edit(hap2), (1.00, 0.80)),
        ("clone_flag_allelic_dropout.ab1", "Clone_B_dropout", edit(hap1), edit(hap1), (1.00, 0.0)),   # one allele lost
    ]
    if a.extra:
        jobs.append(("clone_warn_mosaic.ab1", "Clone_C_mosaic", edit(hap1), edit(hap2), (1.00, 0.26)))
        jobs.append(("clone_het_edit.ab1", "Clone_D_het_edit", edit(hap1), hap2, (1.00, 0.90)))
        jobs.append(("clone_het_indel.ab1", "Clone_E_het_indel", indel(edit(hap1)), hap2, (1.00, 0.90)))
        jobs.append(("clone_unedited_dropout.ab1", "Clone_F_wt_dropout", hap1, hap1, (1.00, 0.0)))
    for fname, sample, h_a, h_b, (w1, w2) in jobs:
        calls = sample_calls(h_a, h_b, w1, w2)
        path = os.path.join(a.outdir, fname)
        bases = build_file(path, sample, calls, rng)
        print("wrote %-34s %4d bases  %6d bytes" % (path, len(bases), os.path.getsize(path)))
    print("Ground truth: SNP1 at WT base %d (A/G), SNP2 at WT base %d (C/T); C>T edit at base %d."
          % (SNP1_IDX + 1, SNP2_IDX + 1, EDIT_IDX + 1))
    print("gRNA  : %s  (WT bases %d-%d, PAM %s)" % (hap1[GRNA_START:GRNA_START + GRNA_LEN], GRNA_START + 1,
                                                    GRNA_START + GRNA_LEN, hap1[GRNA_START + GRNA_LEN:GRNA_START + GRNA_LEN + 3]))
    print("donor : %s  (30-nt edited window)" % edit(hap1)[GRNA_START + 2:GRNA_START + 32])


if __name__ == "__main__":
    main()
