---
name: ab1-het-snp-qc
description: QC CRISPR/iPSC clone Sanger .ab1 chromatograms locally. Verifies the edit at the gRNA locus (--grna, optional --donor) and detects allelic dropout / false homozygotes / LOH using the parental line's internal heterozygous anchor SNPs. Use when the user asks to screen, check or QC .ab1 files from CRISPR clones, find false homozygous edits, check het-SNPs, or export a CSV/JSON/PNG QC report. Runs 100% locally with the Python standard library.
---

# ab1-het-snp-qc

Screen CRISPR-edited clones from Sanger `.ab1` files with `het_snp_qc.py`. It answers two questions from the same traces:

1. **Was the clone edited as intended?** (`--grna`, optionally `--donor`)
2. **Are both parental alleles still there?** Internal heterozygous SNPs of the parental/WT line must still show a double peak in a true biallelic clone. A collapsed double peak means one allele was lost (large deletion, LOH, gene conversion): the clone can look like a clean homozygous edit but is a **false homozygote**.

## When to use this skill

- QC of Sanger `.ab1` files from CRISPR / base-editing / HDR clones (often iPSC lines).
- Checking whether a clone called "homozygous edit" is real or a false homozygote caused by allelic dropout.
- Verifying an intended point edit / HDR edit (`--grna` + `--donor`) or checking KO / indel outcomes (`--grna` only).
- Batch screening of a plate (24-96 clones) with CSV/JSON export and a chromatogram PNG.

Do **not** use it as a replacement for ddPCR/qPCR copy-number assays, SNP arrays or long reads, and do not use it when the parental line is homozygous across the amplicon (there is then no anchor; the tool stops and says so).

## Privacy: 100% local

- Everything runs on the user's own computer. The tool makes **no network calls**, and `.ab1` chromatograms never need to be uploaded anywhere.
- The core QC uses only the **Python 3.8+ standard library** (pure-Python ABIF reader). `matplotlib` is optional and only needed for the PNG; without it the tool prints the text report and skips the PNG.
- Never copy, upload or share the user's `.ab1` files with an external service. Write outputs (CSV/JSON/PNG) next to the data or where the user asks.

## Setup check

```bash
python3 het_snp_qc.py --version          # expect 0.3.0 or later
python3 generate_demo_ab1.py            # optional: writes 3 synthetic .ab1 files to examples/ and prints the demo gRNA + donor
pip install matplotlib                  # optional, only for PNG reports
```

Run from the cloned repo folder, or give the path to `het_snp_qc.py`.

## Command patterns

Clone files are positional arguments; glob patterns such as `clones/*.ab1` are fine. Always pass the parental/WT trace with `--wt`.

### 1. Standalone internal het-SNP QC (no edit verification)

```bash
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 \
    --csv results.csv --json results.json --out het_snp_qc_report.png
```

Anchors are auto-detected in the WT trace. Use `--no-plot` to skip the PNG, `--labels "WT" "Clone 1" ...` for display names (WT first, then each clone in order).

### 2. Unified edit verification + internal het-SNP QC

```bash
# HDR / base edit with an expected donor sequence (15-60 nt, either strand)
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 \
    --grna CGATGACCTGCAGAAGCGCC --donor GCCGATGATCTGCAGAAGTGCCTGGCAGTG \
    --csv results.csv --json results.json --out qc_report.png

# KO / indel / unguided edit: gRNA only, clones are compared with WT
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --grna TCCTGCCTGGCACCTGTGTC --csv results.csv
```

- `--grna`: 17-25 nt protospacer (DNA or RNA; `U` becomes `T`). It is found in the WT on either strand (up to 2 mismatches). The gRNA window ± `--grna-pad` (default 25) and any intended edit sites are **excluded from anchor auto-detection automatically**.
- `--donor`: needs `--grna`. Aligned to WT without gaps, so it describes substitutions (point/base edits, blocking or PAM-silencing mutations), not indels. For indels/KO use `--grna` alone.
- `--grna-pad N`: change the exclusion padding. If the exclusion swallows every het-SNP of a short amplicon, lower it or give `--anchor-pos`.

### 3. Reviewing near-miss het-SNP candidates

```bash
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --no-plot          # look for "Near-miss het-SNP candidates"
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --anchor-pos 38 --anchor-pos 71 --anchor-pos 80
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --neighbor-max-ratio 0.50   # accept sites next to a shoulder peak
```

Near-miss sites are good double peaks skipped only because a neighbouring base has a shoulder peak. They are listed with a ready-made `--anchor-pos` command. Only add them after the user confirms they are real germline het-SNPs (or when asked to); otherwise report them as suggestions.

### 4. Excluding custom edit coordinates (without `--grna`)

```bash
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --exclude-range 220-260 --exclude-pos 300
```

Coordinates are 1-based WT base positions. Use them to keep an edit / HDR window from being picked as an anchor. With `--grna` this is automatic, and these flags add further exclusions.

## Interpreting the results

### Exit codes

| Code | Meaning | What to do |
|---|---|---|
| `0` | all clones PASS the het-SNP QC | report the results |
| `1` | at least one WARN or INCONCLUSIVE | report; those clones need a look |
| `2` | at least one FLAG (allelic dropout signal) | report prominently; do not treat as a crash |
| `64` | usage / file error (bad `--grna`, missing file, no anchor found, ...) | read the `error:` line, fix the input or ask the user |

Codes 1 and 2 are **results, not failures**. The exit code reflects the **het-SNP QC only**; read the combined verdict for the edit.

### Per-anchor het-SNP calls

- `PASS`: both parental alleles intact (ratio >= 0.35).
- `WARN`: skewed ratio 0.15-0.35 (mosaic colony or PCR bias).
- `FLAG`: collapsed peak (< 0.15), one allele lost.
- `INCONCLUSIVE`: anchor flank not found (possible deletion) or no signal.
With several anchors the worst conclusive call decides the clone.

### Reverse-strand reads (`[-]`)

If a clone read matches only the reverse complement of the WT, the strand column shows `-`. A single-peak drop on the opposite strand is reported as **WARN, not FLAG**, because Sanger dye/termination bias can mask one peak on one strand. Tell the scientist to confirm with a same-strand primer; do not call it a confirmed dropout.

### Single-anchor caveat

If only one anchor was checked, the report prints a note: a PASS confirms heterozygosity at that site only. Say so, and suggest a second flanking SNP or a copy-number assay (ddPCR/qPCR).

### Edit calls and combined verdicts (only when `--grna` is used)

Edit calls: `HOM_EDIT`, `HET_EDIT`, `WT`, `INDEL_OR_MIXED`, `DELETED_OR_MISSING` (donor mode); `WT`, `HOM_SUBSTITUTION`, `HOM_INDEL`, `HET_OR_MIXED_EDIT`, `DELETED_OR_MISSING` (gRNA only).

| Combined verdict | Meaning for the scientist |
|---|---|
| `TRUE HOMOZYGOUS EDIT` | homozygous edit and all anchors intact: consistent with a real biallelic edit |
| `FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT` | looks homozygous, but an anchor allele is lost: **do not trust the genotype**; confirm with copy-number QC |
| `UNCONFIRMED HOMOZYGOTE — CHECK HET-SNP WARNING` | homozygous edit with a WARN (skewed ratio or reverse-strand drop) |
| `CONFIRMED HETEROZYGOUS / MIXED EDIT` | heterozygous/mixed edit, anchors intact |
| `UNEDITED (WT)` / `UNEDITED WITH ALLELIC DROPOUT / LOH` | WT at the edit site, with anchors intact / an anchor allele lost |
| `MIXED / UNEXPECTED EDIT — SUBCLONE OR RE-SEQUENCE` | indel, mixed trace, unexpected base or partial donor incorporation |
| `EDIT LOCUS MISSING (POSSIBLE LARGE DELETION)` | edit window flanks not found: possible large deletion over the cut |

Other combinations are printed in the same plain-English style; quote them as printed.

## What to present back to the scientist

1. The command you ran (so it can be reproduced).
2. A compact table per clone: edit call (if `--grna`), het-SNP verdict, strand, and combined verdict.
3. **Flag first**: clones with `FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT`, any `FLAG`, and `EDIT LOCUS MISSING`.
4. Caveats printed by the tool: single anchor, reverse-strand WARN downgrades, near-miss candidates, anchors with low WT ratio, missing Phred scores (`Q0`).
5. Paths of the CSV / JSON / PNG written.
6. A reminder that this is a first-pass screen: kept clones should be confirmed with ddPCR/qPCR copy number or a SNP array, and ICE/TIDE/DECODR is better for an indel spectrum.

Never invent calls: report only what the tool printed, and do not change thresholds unless the user asks.
