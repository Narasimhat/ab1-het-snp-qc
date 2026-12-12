# ab1-het-snp-qc

**Verify the CRISPR edit *and* catch allelic dropout (the "false homozygote trap") from the same Sanger `.ab1` files.** The parental line's own heterozygous SNPs are used as internal anchors: a clone that looks like a perfect homozygous edit must still show a double peak there, or one allele is gone.

One Python file, standard library only (pure-Python ABIF reader). `matplotlib` is optional and only draws the PNG. Built for CRISPR / iPSC clone screening: 24-96 clones in one command, CSV/JSON out.

![demo QC report](demo_qc_report.png)

## Quickstart (10 seconds)

```bash
git clone https://github.com/Narasimhat/ab1-het-snp-qc && cd ab1-het-snp-qc
python3 generate_demo_ab1.py            # writes 3 synthetic .ab1 files to examples/ and prints the demo gRNA + donor
pip install -r requirements.txt         # optional: matplotlib, only for the PNG
python3 het_snp_qc.py --wt examples/wt_parental.ab1 examples/clone_pass_true_hom.ab1 examples/clone_flag_allelic_dropout.ab1 \
    --labels "WT parental" "Clone A" "Clone B" \
    --grna GCCTATAGTGGTCGTGCAGG --donor CTATAGTGGTCGTGTAGGAGGCGTGCGGTT \
    --out demo_qc_report.png --csv results.csv
```

With your own data (verify the edit, auto-detect anchors outside the gRNA window, export a spreadsheet):

```bash
python3 het_snp_qc.py --wt parental.ab1 clones/*.ab1 --grna CGATGACCTGCAGAAGCGCC --donor GCCGATGATCTGCAGAAGTGCCTGGCAGTG --csv plate1.csv
```

No edit-verification needed? Leave out `--grna` and you get the plain het-SNP allelic-dropout QC, exactly as in v0.2 (`--exclude-range 220-260` keeps your edit window out of the anchors by hand).

## Two questions, one command

| Question | Flags | Answer |
|---|---|---|
| **1. Is the clone edited the way I intended?** (edit locus) | `--grna SEQ` [+ `--donor SEQ`] | `HOM_EDIT`, `HET_EDIT`, `WT`, `INDEL_OR_MIXED`, `DELETED_OR_MISSING` (with a donor) or `WT`, `HOM_SUBSTITUTION`, `HOM_INDEL`, `HET_OR_MIXED_EDIT`, `DELETED_OR_MISSING` (gRNA only) |
| **2. Are both parental alleles still there?** (internal het-SNPs) | automatic; the gRNA window is excluded from anchor detection | `PASS` / `WARN` / `FLAG` / `INCONCLUSIVE` per anchor |

The two answers are combined into one **clone verdict**, because an edit call alone cannot tell a true homozygous clone from a one-allele-survivor:

| Edit call | Het-SNP QC | Combined clone verdict |
|---|---|---|
| `HOM_EDIT` / `HOM_SUBSTITUTION` / `HOM_INDEL` | PASS | **TRUE HOMOZYGOUS EDIT** |
| same | FLAG | **FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT** |
| same | WARN | UNCONFIRMED HOMOZYGOTE — CHECK HET-SNP WARNING |
| same | INCONCLUSIVE | UNCONFIRMED HOMOZYGOTE — NO USABLE HET-SNP CALL |
| `HET_EDIT` / `HET_OR_MIXED_EDIT` | PASS | **CONFIRMED HETEROZYGOUS / MIXED EDIT** |
| same | FLAG | HETEROZYGOUS / MIXED EDIT BUT ANCHOR ALLELE LOST — SUSPECT LOH |
| same | WARN / INCONCLUSIVE | HETEROZYGOUS / MIXED EDIT — CHECK HET-SNP WARNING / NO USABLE HET-SNP CALL |
| `WT` | PASS | UNEDITED (WT) |
| `WT` | FLAG | **UNEDITED WITH ALLELIC DROPOUT / LOH** |
| `WT` | WARN / INCONCLUSIVE | UNEDITED (WT) — CHECK HET-SNP WARNING / NO USABLE HET-SNP CALL |
| `INDEL_OR_MIXED` | any | MIXED / UNEXPECTED EDIT — SUBCLONE OR RE-SEQUENCE (with the het-SNP result appended) |
| `DELETED_OR_MISSING` | any | **EDIT LOCUS MISSING (POSSIBLE LARGE DELETION)** |

### Example output (synthetic demo: same edit, two very different clones)

```text
Edit locus    : gRNA GCCTATAGTGGTCGTGCAGG (20 nt) on the + strand at WT bases 111-130 (0 mismatches), PAM AGG, Cas9 cut after base 127
                edit window WT 111-143 (gRNA ∪ cut ±15 bp); het-SNP anchors exclude WT bases 86-155 (--grna-pad 25)
Intended edit : C>T @ WT base 127  (--donor on the + strand, 1 substitution)

Anchor het-SNPs in WT (auto-detected):
  #   WT base   SNP        alleles    ratio     flank Q / context
  1   216       R          A/G        0.84      Q49  ATGCGG[R]GACAGC
  2   341       Y          C/T        0.89      Q51  GGTCGA[Y]TAACGT

Edit verification (--grna + --donor):
  Clone                        str edit call            detail
  ------------------------------------------------------------
  Clone A                      +   HOM_EDIT             C>T@127 T only
  Clone B                      +   HOM_EDIT             C>T@127 T only

Internal het-SNP QC (anchors outside the gRNA window):
  Clone                        #   str clone bp  WT ratio ratio    retained  call
  -------------------------------------------------------------------------------
  Clone A                      1   +   216       0.84     0.77     A         PASS
  Clone A                      2   +   341       0.89     0.82     C         PASS
  Clone B                      1   +   216       0.84     0.00     A         FLAG  (only allele A survives)
  Clone B                      2   +   341       0.89     0.00     C         FLAG  (only allele C survives)

Summary
-------
  Clone A                    [+] TRUE HOMOZYGOUS EDIT
                                 edit HOM_EDIT | het-SNP PASS [2/2 anchors]
  Clone B                    [+] FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT
                                 edit HOM_EDIT | het-SNP FLAG [2/2 anchors]
```

Clone A and Clone B have the identical, perfectly clean C>T trace at the edit site. Only the het-SNP anchors tell them apart. (Both exit with code 2 because Clone B is FLAG.)

## Edit verification (`--grna`, `--donor`)

- `--grna SEQ` - 17-25 nt protospacer, DNA or RNA (`U` is converted to `T`), case-insensitive. It is located in the WT trace on either strand (up to 2 mismatches, to tolerate base-call noise). The header prints its coordinates, strand, PAM and the Cas9 cut site (3 bp from the PAM). The window `[gRNA start - pad, gRNA end + pad]` (`--grna-pad`, default 25, 1-based inclusive) and every intended edit site are **excluded from het-SNP anchor auto-detection**, so the edit can never be mistaken for a parental anchor.
- `--donor SEQ` (optional, needs `--grna`) - 15-60 nt of the expected edited sequence (HDR / base-edit oligo window, either strand). It is aligned (ungapped) to the WT trace around the gRNA; every mismatch becomes an *intended edit site* with its WT and expected allele. Multi-site donors (the point edit plus blocking / PAM-silencing mutations) are supported.
- The edit window (gRNA ∪ cut ±15 bp ∪ edit sites) is found in each clone through the 12 bp of WT sequence on either side. Reverse-strand reads are detected and handled; indels up to ±50 bp are tolerated. The call is made from the **raw peak heights**, not just the base calls.

**With `--donor` (HDR / precise base edit)**

| Call | What it means |
|---|---|
| `HOM_EDIT` | every intended site shows only the donor allele (other peak < `--flag-ratio`, default 0.15) and the trace is clean around and downstream of the cut |
| `HET_EDIT` | every intended site shows WT + donor double peaks (ratio >= `--flag-ratio`), clean flanks |
| `WT` | no donor allele at any site, clean WT trace |
| `INDEL_OR_MIXED` | unexpected base/indel vs WT *and* donor, sustained double peaks after the cut, or partial donor incorporation (some sites edited, some not) |
| `DELETED_OR_MISSING` | the edit window's flanks cannot be found in the read (or no signal at an edit site) |

**With `--grna` only (KO / indel / unguided edit)**

| Call | What it means |
|---|---|
| `WT` | clean match to WT across the window and ±15 bp around the cut |
| `HOM_SUBSTITUTION` / `HOM_INDEL` | clean single-peak trace that differs from WT: substitution(s), or a shifted alignment (homozygous indel) |
| `HET_OR_MIXED_EDIT` | clean WT upstream of the cut, then sustained double peaks (classic heterozygous indel / mixed clone), or a localized heterozygous substitution inside the window |
| `DELETED_OR_MISSING` | flanks cannot be found, or the downstream flank is gone while the trace stays clean (possible large deletion over the cut) |

Positions that are already double peaks in the parental trace are ignored when comparing a clone with WT.

## Why existing Sanger QC tools miss allelic dropout

ICE, TIDE and DECODR take **one** edited trace plus a control trace and decompose the mixed signal into indel variants. That is the right tool for *"what edits are in the sequence I amplified, and how efficiently?"*. They all rest on one assumption: **the PCR product represents both alleles of the cell.** If one allele lost a primer site (large deletion, LOH, gene conversion), only the surviving allele is amplified. The trace then looks like a clean homozygous (or 100 % efficient) edit, and the decomposition result looks perfect. To our knowledge none of these tools asks whether both parental alleles are still present in the amplicon, and visual inspection cannot either, because a single clean sequence looks identical whether it came from one allele or two.

| Method | Answers | Detects allelic dropout? | Cost / effort |
|---|---|---|---|
| Visual inspection of .ab1 | "does the sequence look clean?" | No (clean = also what a dropout looks like) | free |
| ICE / TIDE / DECODR | indel spectrum and editing efficiency from one trace vs. control | Not by design (assume both alleles are amplified) | free, web/R |
| **ab1-het-snp-qc** (this tool) | "is the edit what I intended, and is the parental heterozygous SNP still a double peak?" | **Yes**, for deletions/LOH that span an internal het-SNP of the amplicon | free, reuses the Sanger you already have |
| ddPCR / qPCR copy number | allele/copy dosage at a locus | Yes, including deletions outside your amplicon | assay design + instrument |
| SNP array / karyotype-by-array | genome-wide CNV and LOH | Yes (resolution depends on the array) | per-line cost |
| Long-read sequencing of a long amplicon | both haplotypes end to end, phased | Yes, plus structural events | highest cost and effort |

Use this tool as a **cheap first-pass filter on every clone**, not as a replacement for copy-number or array QC of the clones you keep. Its edit verification is a quick triage of the edit site, not a replacement for ICE/TIDE/DECODR when you need an indel spectrum.

## Why the false homozygote trap happens

A Cas9 cut in an iPSC line is repaired independently on each allele. Sometimes one allele takes a **large deletion, loss of heterozygosity (LOH) or gene conversion** that removes a primer-binding site. Then PCR amplifies only the surviving allele, Sanger shows one clean sequence, and the clone **looks like a perfect homozygous edit**. If the parental line is **heterozygous at a SNP inside the amplicon**, that SNP is a free built-in control: a true biallelic clone must still show a double peak there. A collapsed double peak means one allele is gone.

## How the anchor SNP check works

1. **Find anchors in the parental/WT trace.** A base call is an anchor if secondary/primary peak height ratio >= 0.35, the flanking bases (+/-5) are clean (mean Phred >= 30), no neighbouring base has a strong second peak (`--neighbor-max-ratio`, default 0.30), and its +/-10 bp context is unique in the read. The call itself usually has a low Phred score at a double peak, so quality is judged on the flanks. Or choose anchors yourself with `--anchor-pos 216` or `--anchor-motif "ATGCGG[R]GACAGC"`.
2. **Never anchor on the edit.** With `--grna` this is automatic (gRNA ± `--grna-pad`, plus the donor's edit sites). Without it, `--exclude-pos N` and `--exclude-range START-END` (1-based WT coordinates, repeatable) do the same by hand.
3. **Locate the same SNP in each clone** by its flanking sequence (up to 3 mismatches). If it is not found, the search is retried tolerating up to 2 inserted/deleted bases per flank, so small indels next to the SNP do not hide it. Clones sequenced from the opposite primer are matched as the reverse complement.
4. **Measure the two parental allele peaks** (baseline-corrected, from `DATA9-12` using the `FWO_1` dye order and `PLOC2` peak positions; falls back to `DATA1-4`/`PLOC1`/`PBAS1`) and compute ratio = smaller / larger.
5. **Call it:**

| Clone ratio | Call | Meaning |
|---|---|---|
| >= 0.35 | `PASS (Both alleles intact)` | both alleles amplified |
| 0.15 - 0.35 | `WARN — SKEWED / MOSAIC` | mixed/mosaic colony or amplification bias |
| < 0.15 | `FLAG — ALLELIC DROPOUT (False homozygote risk!)` | one allele lost; do not trust the genotype |
| n/a | `INCONCLUSIVE` | anchor flank not found (could itself be a deletion) or no signal |

With several anchors the worst conclusive call wins. Thresholds are adjustable (`--pass-ratio`, `--flag-ratio`).

### Opposite-strand reads never produce a hard FLAG

Sanger dye and termination chemistry can suppress one peak differently on the forward and reverse strand. When a clone read matches only as the reverse complement of the WT, the table and summary show the strand (`+` / `-`), a **PASS is still reported** if both peaks are clearly retained, but a collapsed peak is downgraded to **WARN** with the note *"reverse-strand read — Sanger dye/termination bias can mask one peak; confirm with same-strand primer"*. In the unified verdict this becomes "UNCONFIRMED HOMOZYGOTE — CHECK HET-SNP WARNING".

### Nothing is silently skipped

Good double-peak sites that were rejected only because a neighbouring base carries a shoulder peak are printed as **near-miss candidates** with a ready-made `--anchor-pos` command, so real anchors are not missed. Example from real public iPSC Sanger traces (APOE amplicon, [Narasimhat/Assured_QC](https://github.com/Narasimhat/Assured_QC)):

```text
Anchor het-SNPs in WT (auto-detected):
  #   WT base   SNP        alleles    ratio     flank Q / context
  1   38        R          G/A        0.53      Q46  CAAGGA[R]CTGCAG

Near-miss het-SNP candidates (NOT used - review them):
  base 32    M (C/A)  ratio 0.39  flank Q40  skipped: neighbouring peak at base 29 (ratio 0.30 >= --neighbor-max-ratio 0.30)
  base 71    M (A/C)  ratio 0.82  flank Q46  skipped: neighbouring peak at base 72 (ratio 0.55 >= --neighbor-max-ratio 0.30)
  base 80    M (C/A)  ratio 0.92  flank Q48  skipped: neighbouring peak at base 77 (ratio 0.37 >= --neighbor-max-ratio 0.30)
  If these are real germline SNPs, re-run with: --anchor-pos 32 --anchor-pos 38 --anchor-pos 71 --anchor-pos 80
```

When only one anchor is evaluated, the report adds: *"Note: only 1 anchor SNP checked — a PASS confirms heterozygosity at this site only; pair with a second flanking SNP or copy-number assay (ddPCR/qPCR) to rule out deletions outside this amplicon."*

## Plain het-SNP QC (without `--grna`)

```bash
python3 het_snp_qc.py --wt examples/wt_parental.ab1 examples/clone_pass_true_hom.ab1 examples/clone_flag_allelic_dropout.ab1 --labels "WT parental" "Clone A" "Clone B"
```

```text
  Clone                        #   str clone bp  WT ratio ratio    retained  call
  -------------------------------------------------------------------------------
  Clone A                      1   +   216       0.84     0.77     A         PASS
  Clone A                      2   +   341       0.89     0.82     C         PASS
  Clone B                      1   +   216       0.84     0.00     A         FLAG  (only allele A survives)
  Clone B                      2   +   341       0.89     0.00     C         FLAG  (only allele C survives)

Summary
-------
  Clone A                    [+] PASS (Both alleles intact)   [2/2 anchors]
  Clone B                    [+] FLAG — ALLELIC DROPOUT (False homozygote risk!)   [2/2 anchors]
```

Exit code: `0` all PASS, `1` any WARN/INCONCLUSIVE, `2` any FLAG, `64` usage/file error, so it drops into scripts and pipelines. The exit code reflects the het-SNP QC; read the combined verdict for the edit.

## Plate-scale export

`--csv PATH` writes one flat row per clone x anchor; `--json PATH` writes the same rows plus thresholds, anchors, near-miss candidates, the edit locus and per-clone verdicts (and a `strand_downgraded` flag per row). `edit_call`, `edit_detail` and `combined_verdict` are filled when `--grna` is used and empty (CSV) / `null` (JSON) otherwise, so the schema never changes. Open the CSV in Excel/Sheets, R or pandas.

```text
clone,strand,anchor_wt_pos,clone_pos,alleles,wt_ratio,clone_ratio,retained_allele,call,overall_verdict,note,edit_call,edit_detail,combined_verdict
Clone A,+,216,216,A/G,0.839,0.766,A,PASS,PASS,,HOM_EDIT,C>T@127 T only,TRUE HOMOZYGOUS EDIT
Clone A,+,341,341,C/T,0.89,0.818,C,PASS,PASS,,HOM_EDIT,C>T@127 T only,TRUE HOMOZYGOUS EDIT
Clone B,+,216,216,A/G,0.839,0.003,A,FLAG,FLAG,only allele A survives,HOM_EDIT,C>T@127 T only,FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT
Clone B,+,341,341,C/T,0.89,0.003,C,FLAG,FLAG,only allele C survives,HOM_EDIT,C>T@127 T only,FALSE HOMOZYGOTE — LIKELY ALLELIC DROPOUT
```

`clone_pos` is the 1-based anchor position in that clone's own read (for `-` strand reads: in the read as sequenced). `wt_ratio` / `clone_ratio` are the smaller/larger allele peak ratios.

The PNG shows, for the WT and every clone, the **edit-locus chromatogram** (intended edit sites in purple, dashed Cas9 cut), the **internal het-SNP anchor** panel, and the edit call, het-SNP ratio and combined verdict.

## Options

| Flag | Purpose |
|---|---|
| `--wt WT.ab1` | parental / wild-type trace (required, must be heterozygous at the anchor) |
| `--grna SEQ` | 17-25 nt protospacer: verify the edit at this locus in every clone; its window is excluded from anchors |
| `--donor SEQ` | with `--grna`: 15-60 nt expected edited sequence (either strand); intended substitutions are found by aligning it to WT |
| `--grna-pad N` | bases either side of the gRNA excluded from anchor auto-detection (default 25) |
| `--anchor-pos N` / `--anchor-motif M` | choose anchors manually instead of auto-detect |
| `--exclude-pos N`, `--exclude-range START-END` | extra 1-based WT bases never used as anchors; repeatable |
| `--neighbor-max-ratio R` | auto-detect: skip a site if a base within +/-5 has secondary/primary >= R (default 0.30). Raise to accept sites next to a shoulder peak; skipped sites are listed as near-misses |
| `--min-ratio`, `--min-flank-q`, `--max-anchors` | auto-detect tuning |
| `--max-mismatch`, `--flank` | how the anchor is located in clones (defaults 3, 10) |
| `--pass-ratio`, `--flag-ratio` | het-SNP thresholds (0.35 / 0.15); `--flag-ratio` is also the single-vs-double peak cut-off at edit sites |
| `--csv PATH`, `--json PATH` | machine-readable results |
| `--out FILE.png`, `--no-plot`, `--dark`, `--dpi`, `--labels ...`, `--plot-anchor K`, `--window N` | report image |

Missing Phred scores (older ABI 310 files carry none) are handled: the quality filters are skipped and the run says so through `Q0` in the anchor table, so review those anchors by eye.

## Use locally with AI agents (Claude Code, Codex, Gemini CLI, Grok, Cursor)

This repo ships a [`SKILL.md`](SKILL.md) so an AI coding/assistant agent can run the QC for you from plain-language requests. **Everything runs 100% locally on your computer**: the tool makes no network calls, needs no external Python packages for the core QC, and your private lab `.ab1` traces never get uploaded to a cloud server.

![Local AI + ab1-het-snp-qc workflow](ai_workflow_diagram.png)

### Install the skill

Clone the repo first:

```bash
git clone https://github.com/Narasimhat/ab1-het-snp-qc && cd ab1-het-snp-qc
```

Then place `SKILL.md` where your agent looks for skills (a symlink keeps it in sync with the repo):

| Agent | Where to put it |
|---|---|
| **Claude Code** | `mkdir -p ~/.claude/skills/ab1-het-snp-qc && ln -s "$PWD/SKILL.md" ~/.claude/skills/ab1-het-snp-qc/SKILL.md` (or per project: `.claude/skills/ab1-het-snp-qc/`) |
| **Codex CLI** | `mkdir -p ~/.codex/skills/ab1-het-snp-qc && ln -s "$PWD/SKILL.md" ~/.codex/skills/ab1-het-snp-qc/SKILL.md` (or `.agents/skills/ab1-het-snp-qc/`) |
| **Gemini CLI** | `mkdir -p .gemini/skills/ab1-het-snp-qc && cp SKILL.md .gemini/skills/ab1-het-snp-qc/`, or reference `SKILL.md` from your `GEMINI.md` |
| **Cursor / Grok / any local agent** | `mkdir -p .cursor/skills/ab1-het-snp-qc && cp SKILL.md .cursor/skills/ab1-het-snp-qc/`, or simply point the agent at `SKILL.md` inside the cloned repo ("follow `SKILL.md` in this folder") |

Skill folders differ between tools and versions; if yours does not load the skill automatically, tell the agent to read `SKILL.md` before running the analysis.

### Example prompts

> Screen all `.ab1` files in `./apoe_plate1/` against `wt.ab1` with gRNA `CGATGACCTGCAGAAGCGCC` and donor `GCCGATGATCTGCAGAAGTGCCTGGCAGTG`, flag any suspected allelic dropout, and export a CSV + chromatogram PNG.

> Check the clones in `./myd88_ko/` against `myd88_wt.ab1` with gRNA `TCCTGCCTGGCACCTGTGTC` (KO, no donor). Which clones look like a large deletion or a mixed/heterozygous edit?

> Run the het-SNP dropout QC on `clones/*.ab1` vs `parental.ab1`, excluding WT bases 220-260. List any near-miss het-SNP candidates and tell me which clones are FLAG or WARN.

The agent runs `het_snp_qc.py` on your machine, reads the exit code and report, and summarises the verdicts, caveats and output files for you.

## Limitations & best practices

**What this can catch**
- Allelic dropout, large deletions and LOH that **span at least one heterozygous SNP inside the amplicon** and remove or silence that allele.
- Skewed / mixed colonies down to roughly the sensitivity of Sanger (a minor allele below about 15 % is usually invisible in a trace).
- At the edit site: clean homozygous / heterozygous edits, WT clones, clean or mixed indels (heterozygous indels show up as a sustained mixed trace after the cut), partial donor incorporation, and large deletions that remove the window's flanks.

**What it cannot rule out**
- Deletions that do **not** span a het-SNP, or that lie outside your amplicon.
- Balanced translocations and inversions (both alleles still amplify).
- Mosaicism below Sanger sensitivity (~15 %).
- Anything if the parental line is homozygous across the amplicon. There is nothing to anchor on, so the tool stops and says so. (If the gRNA ± `--grna-pad` covers every het-SNP of a short amplicon, lower `--grna-pad` or give `--anchor-pos`.)
- A single anchor only proves heterozygosity *at that site*.

**Edit-verification limits**
- `--donor` is aligned **without gaps**: it describes substitutions (point edits, base edits, blocking / PAM-silencing mutations), not insertions or deletions. Use `--grna` alone for those.
- The exact indel sequence and its frequency are not decomposed. Use ICE/TIDE/DECODR when you need the indel spectrum.
- Indels larger than about 50 bp are reported as `DELETED_OR_MISSING` (flank lost), not sized.
- Clean-looking edit calls are only as good as the read: short, noisy or primer-proximal reads near the window can give `DELETED_OR_MISSING`.

**Best practice**
- Use **two or more** het-SNPs, ideally on both sides of the cut and outside the edit window.
- Always sequence the parental line with the same primer and compare same-strand reads. Dye and termination bias means a peak that is weak on one strand can be normal on the other; that is why opposite-strand drops are only WARN.
- Treat FLAG as "do not trust the genotype". Confirm kept clones with ddPCR/qPCR copy number or a SNP array; use long reads for structural events.
- The Sanger demo files are **synthetic** (machine tag `SYNTHETIC-DEMO`).

## Validation

**ABIF reader.** The pure-Python reader was checked against **44 real ABI `.ab1` files** (ABI 310, 3100 and 3730 instruments: the Biopython test suite plus public iPSC CRISPR clone traces) and matched Biopython 1.88 exactly for base calls, all four `DATA9-12` channels, peak locations and Phred scores. Edge cases exercised: inline vs. offset tag data, signed and unsigned 16-bit channels, files with no Phred scores, files with only the `*1` (original) tags, a missing channel, a truncated file and a non-ABIF file.

**Real iPSC traces** ([Narasimhat/Assured_QC](https://github.com/Narasimhat/Assured_QC), BIHi005-A, ABI 3730), run with `--grna`:
- **APOE R176C** (WT + 24 clones). gRNA `CGATGACCTGCAGAAGCGCC` (WT bases 206-225, PAM TGG, found on either strand when given as the reverse complement, with identical calls). The donor below was reconstructed from the edited clones themselves (we do not have the lab's oligo): `GCCGATGATCTGCAGAAGTGCCTGGCAGTG` = R176C (C>T at WT base 222) plus the silent GAC>GAT at base 212. With the three manually chosen anchors (`--anchor-pos 38 --anchor-pos 71 --anchor-pos 80`): 2 clones **TRUE HOMOZYGOUS EDIT** (both T/T at 212 and 222, all anchors PASS), 11 UNEDITED (WT) (+1 with a het-SNP WARN), 10 MIXED / UNEXPECTED EDIT, no false homozygote. The mixed calls are real: a -13 bp and a -19 bp deletion, heterozygous indels with a sustained mixed trace after the cut, clones with heterozygous or partial donor incorporation (e.g. R176C homozygous but the silent base heterozygous), and clones carrying an extra PAM-blocking CTG>CTA at base 227 that this 2-site donor does not describe. Adding that site to the donor (`GCCGATGATCTGCAGAAGTGCCTAGCAGTG`) reports them as partial incorporation instead.
- **MYD88 KO** (WT + KO clones, gRNA `TCCTGCCTGGCACCTGTGTC`, no donor). Five clones lose the downstream flank (four carry the same clean, homozygous 79-bp deletion; one has a different junction): `DELETED_OR_MISSING` / EDIT LOCUS MISSING (POSSIBLE LARGE DELETION). Three clones and the KO pool show a sustained mixed trace after the cut: `HET_OR_MIXED_EDIT`. The anchor inside the deleted segment is INCONCLUSIVE, as it should be; the second anchor is weak (parental ratio 0.37), so its WARN/FLAG should be read with care.
- Plain het-SNP QC output on these traces is byte-identical to v0.2.0.

**Synthetic.** The demo set covers HOM_EDIT / HET_EDIT / WT / INDEL_OR_MIXED with and without `--donor`, `HOM_SUBSTITUTION`, `HOM_INDEL`, `HET_OR_MIXED_EDIT` in gRNA-only mode, reverse-strand clones, and a donor/gRNA given on the opposite strand (`python3 generate_demo_ab1.py --extra` writes the additional het-edit / het-indel / WT-dropout clones).

## License

MIT, see [LICENSE](LICENSE).
