# ab1-het-snp-qc v0.3.0: accuracy test report

Harness: `tests/accuracy_test.py` (stdlib only, deterministic, branch `cursor/accuracy-test-harness-4ff7`). Full run `python3 tests/accuracy_test.py` takes about 2 min on 4 cores: 720 groups, 7,880 synthetic clones, 270 near-threshold cases excluded, **7,610 scored**. The tool was not modified.

## 1. Demo (README scenario)

`generate_demo_ab1.py` output is byte-identical to the committed `examples/*.ab1`. The README command (plus the `--extra` clones) gives the expected verdicts:

| Clone (ground truth) | Edit call | het-SNP | Verdict |
|---|---|---|---|
| true hom edit | HOM_EDIT | PASS (0.77 / 0.82) | TRUE HOMOZYGOUS EDIT (correct) |
| allelic dropout | HOM_EDIT | FLAG (0.00 / 0.00) | FALSE HOMOZYGOTE - LIKELY ALLELIC DROPOUT (correct) |
| mosaic ~0.26 (extra) | HOM_EDIT | WARN | UNCONFIRMED HOMOZYGOTE (correct) |
| het edit (extra) | HET_EDIT | PASS | CONFIRMED HETEROZYGOUS (correct) |
| WT + dropout (extra) | WT | FLAG | UNEDITED WITH ALLELIC DROPOUT (correct) |
| het +1 bp indel (extra) | INDEL_OR_MIXED | PASS | MIXED / UNEXPECTED EDIT (correct; the het-SNP PASS is partly luck, see F1) |

## 2. Harness design

Traces use the ABIF writer and base model of `generate_demo_ab1.py`; its noise constants are parameterised (level L0 reproduces the demo files byte for byte, checked by a unit test). Ground truth comes from construction: which allele carries the edit or indel, which allele was lost, and the true minor:major peak weight. Cases within +/-0.03 of the 0.35 / 0.15 het-SNP thresholds, or with an edited-allele fraction of 0.12 to 0.19, are "ambiguous" and not scored.

Strata: genotype classes (hom/het edit, WT, dropout, het/hom/compound indel, large deletion) x 5 noise levels in `--donor` and `--grna`-only modes; minor het-SNP peak ratio 0 to 1.0; edited-allele fraction 0.03 to 1.0; edit moved from 15 bp upstream of the protospacer to 58 bp past the PAM; het-SNP moved across the gRNA +/-25 bp exclusion window; indel size 1 to 80 bp; 2- and 3-site donors with partial incorporation; opposite-strand reads; parental het ratio 0.2 to 1.0.

Noise levels (baseline sd / height jitter / pull-up / signal / mean Phred): L0 2.5/.22/.06/1500/52 (demo), L1 8/.28/.08/1200/50, L2 15/.33/.10/900/46, L3 25/.40/.12/700/42, L4 40/.50/.15/500/38. L0 to L2 are the typical regime; L3 and L4 are stress tests.

## 3. Headline numbers

| Metric | Result |
|---|---|
| Combined-verdict accuracy, all scored | 87.5% (6659/7610); 91.8% where the tool answered (coverage 95.3%) |
| Verdict accuracy, noise L0 to L2 | 92.8% (6432/6930); **99.7% (6391/6410) excluding het-indel clones (F1)** |
| **Allelic-dropout detection (FLAG), noise L0 to L2** | **sensitivity 100% (2030/2030), false alarms 0% (0/3700)** |
| Dropout detection, all noise, excl. het-indel | sensitivity 94.9% (2116/2230; the 114 misses are 105 L3/L4 aborts + 9 WARNs), false-alarm rate 0.5% (22/4060, all L3/L4) |
| False homozygote passed as TRUE HOMOZYGOUS | **0 / 1486** (95.7% called FALSE_HOM; the rest aborted at L3/L4 or got a different non-PASS label) |
| True homozygote wrongly called FALSE_HOM | 0.4% (6/1690, all L3) |
| Opposite-strand dropout reported as WARN (documented) | 100/100, never FLAG, never PASS |
| HDR detection (edited vs not), `--donor` | sensitivity 98.5%, specificity 99.2% (all 18 false positives at noise L2/L3) |
| Zygosity of detected edits (HOM vs HET) | 98.2% (3977/4050) |
| Indel / mixed / deletion detection | sensitivity 89.6% (misses are almost all L3/L4 aborts), specificity 99.8% |
| Documented aborts (no usable anchor) reproduced | 260/260, including the exact gRNA-window boundary (single SNP at 0-based 84 or 155 works, at 85 or 154 aborts) |
| Het-SNP position in/out of gRNA +/-25 window (whole stratum, 11 positions + single-anchor cases) | 100% correct |
| Multi-site donors incl. partial incorporation | 100% (220/220) |

Thresholds behave as documented. At L0 a true minor-peak ratio <= 0.14 gives FLAG, 0.18 to 0.34 WARN, >= 0.40 PASS. At the edit site an edited-allele fraction <= 0.14 gives HOM (or WT if the edited allele is the minor one), >= 0.18 gives HET. Edit position (all 16 positions tested) makes no difference to the edit call at L0/L1, and at L2 only noise flips a call.

Clean-trace (L0) confusion matrix, combined verdict, same strand (rows = truth; empty cells omitted):

| truth (n) \ predicted | TRUE_HOM | FALSE_HOM | UNCONF_HOM | CONF_HET | HET_LOH | HET_CHECK | WT | WT_DROPOUT | MIXED | MIXED_DROPOUT | LOCUS_MISSING | NO_RESULT |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| TRUE_HOM (996) | 996 | | | | | | | | | | | |
| FALSE_HOM (860) | | 860 | | | | | | | | | | |
| UNCONF_HOM (80) | | | 80 | | | | | | | | | |
| CONF_HET (610) | | | | 589 | 20 | 1 | | | | | | |
| WT (370) | | | | | | | 370 | | | | | |
| WT_DROPOUT (340) | | | | | | | | 340 | | | | |
| MIXED (436) | | | | | | | | | 247 | 189 | | |
| MIXED_DROPOUT (10) | | | | | | | | | | 10 | | |
| LOCUS_MISSING (168) | 2 | | | | | | | | 2 | | 164 | |
| NO_RESULT, expected (260) | | | | | | | | | | | | 260 |

Edit-call confusion, `--donor`, all noise (rows = truth, diagonal = HOM_EDIT 2867/2920, HET_EDIT 1110/1130, WT 1201/1260, INDEL_OR_MIXED 828/885, DELETED_OR_MISSING 128/145). Non-abort errors: HOM->HET 13, WT->HET 18, WT/HOM/HET->INDEL 11, DELETED->INDEL 2. The remaining shortfall in each row is NO_RESULT (L3/L4 aborts). The `--grna`-only matrix and all per-class, per-noise and sweep tables are in `tests/ACCURACY_REPORT.md` in the PR (or regenerate: `tests/accuracy_out/summary.md`).

## 4. Failures and root causes

**F1. A heterozygous indel upstream of the anchors triggers a spurious dropout FLAG (largest systematic error).** For clones with both alleles intact but a het indel (+/-1 to 10 bp) or edit-plus-indel compound, the het-SNP verdict is FLAG in 479/500 (96%) at noise L0 to L2, PASS 21 (mostly `ins1`/`del1`, by chance). The edit call stays correct (INDEL_OR_MIXED / HET_OR_MIXED_EDIT) but the combined verdict becomes "MIXED / UNEXPECTED EDIT WITH ALLELIC DROPOUT SIGNAL" or, in `--grna` mode, "HETEROZYGOUS EDIT BUT ANCHOR ALLELE LOST - SUSPECT LOH" (FLAG level). Root cause: after the indel the two alleles are out of register by k bases, so at the SNP column the trace shows h1[i-k] against h2[i] rather than the A/G pair; the ratio there is arbitrary and the tool reads a collapsed peak. This is physically expected in real mixed traces too. Practical cost is low (those clones get re-sequenced anyway) but the het-SNP result is not valid downstream of a het indel and the tool does not say so; the README `--extra` het-indel demo passes only by luck of the +1 shift.

**F2. Homozygous deletions of about 36 to 40 bp centred on the cut are mis-called, and a clean-looking one can become "TRUE HOMOZYGOUS EDIT".** In `--grna`-only mode a 36 bp deletion is reported as `HOM_SUBSTITUTION` in 10/10 seeds (40 bp in 2/10); with `--donor`, 40 bp gives INDEL_OR_MIXED in 2/10 (still a non-edit, so safe). Root cause, reproduced in `analyze_edit`: the 12 bp flanks are partly eroded but still match within 2 mismatches, the downstream flank is located before the upstream one (`R0 < L1`), so `C` is `None`, `indel` is 0 and the code falls back to an ungapped base-by-base comparison and reports substitutions. Related README mismatch: it says indels are tolerated to +/-50 bp and DELETED_OR_MISSING above that. In practice a cut-centred deletion >= ~40 bp is already DELETED_OR_MISSING (the 33 bp window plus 12 bp flank is consumed; correct per the flank rule, wrong limit in the text), while insertions follow the 50 bp rule (<= 50 INDEL, >= 60 DELETED). Window-sized deletions (<= 33 bp) are correct.

**F3. Anchor auto-detection collapses abruptly with noise, and then the edit call is lost too.** At L4 (pull-up 15%, baseline sd 40) 95% of groups abort with "no clean heterozygous anchor"; at L3 about 10%. Cause: the hard-coded gate `median(neighbour secondary/primary) >= 0.15` in `find_anchors`, which is not controlled by `--neighbor-max-ratio` (raising it to 0.6 changes nothing, verified). Passing `--anchor-pos` recovers a result (dropout gave FLAG in 4/6 L4 traces and WARN/INCONCLUSIVE in 2). With `--grna` the whole run aborts, so no edit call is produced even though edit calling does not need anchors (a homozygous parental line also loses edit verification). This is a cliff rather than a graceful degradation; normal-quality data is unaffected (100% coverage at L0 to L2).

**F4. The 0.15 edit-site single/double-peak cut-off sits inside the noise floor at L2/L3.** With pull-up >= 10% plus baseline noise, a single-peak site shows a secondary of 0.15 to 0.20: HOM_EDIT -> HET_EDIT 13 (L2: 5, L3: 8), WT -> HET_EDIT 18 (L2: 2, L3: 16), never at L0/L1. At L2 it is 6 of 1,440 edit-position clones. The worst consequence is a true homozygote reported as CONFIRMED HETEROZYGOUS (or, with dropout, as "anchor allele lost"), which errs towards "re-check".

**F5. Het-SNP ratio near thresholds under noise.** At L2 the PASS/WARN and WARN/FLAG boundaries shift by about 0.04 (6 mis-calls in 520 ratio-sweep cases, all within 0.05 of a threshold). At L3/L4 intact clones are FLAGged 22 times in 4,060 negatives (0.5%). Expected sampling error, not a bug.

**F6. Parental het ratio < 0.35 (tested 0.20, 0.28, 0.33) gives no anchor and exit 64** (as documented); >= 0.40 works in all 200 cases.

Net safety conclusion for the stated purpose (catching false homozygotes): across 1,486 synthetic dropout clones no false homozygote was reported as TRUE HOMOZYGOUS EDIT, and none was missed at typical noise (L0 to L2). The failure modes above are false alarms (F1, F4, F5), hard aborts (F3, F6), or mis-typing of deletions (F2); only F2 can produce a wrong "edited, both alleles present" message and it needs a hom 36 to 40 bp deletion.

## 5. Caveats

Synthetic traces from the same generator the demo was built with: idealised Gaussian peaks, no dye blobs, no compression or primer-proximal artefacts, het-SNPs always transitions with known allele weights, one amplicon geometry. Treat the numbers as an upper bound for real data; the noise levels were chosen to span the tool's failure knee, not measured from lab traces. The README's real-trace validation (APOE, MYD88) remains the better evidence for real-world behaviour.


# Appendix: full harness output (`python3 tests/accuracy_test.py`, 10 seeds)

seeds per cell: 10, base seed: ab1acc-1, strata: noise_donor, noise_grna, ratio_sweep, edit_fraction, edit_position, snp_position, indel_size, multisite, reverse, wt_ratio. Cases: 7880 total, 7610 scored, 270 ambiguous (within +/-0.03 of a threshold, excluded).

## Headline

| metric | result |
|---|---|
| combined-verdict accuracy (aborts count as wrong) | 87.5% (6659/7610) |
| combined-verdict accuracy, cases where the tool answered | 91.8% (6659/7256) |
| coverage (tool produced a result) | 95.3% (7256/7610) |
| verdict accuracy, noise L0-L2 (all classes) | 92.8% (6432/6930) |
| verdict accuracy, noise L0-L2, excl. het-indel classes | 99.7% (6391/6410) |
| dropout detection (FLAG), noise L0-L2 | TP=2030 FN=0 FP=0 TN=3700 | sensitivity 100.0% (2030/2030) | specificity 100.0% (3700/3700) | FNR 0.0% (0/2030) | FPR 0.0% (0/3700) |
| edit-call accuracy | 94.7% (7209/7610) |
| het-SNP call accuracy | 87.5% (6658/7610) |
| allelic-dropout detection (FLAG), same-strand, excl. het-indel classes | TP=2116 FN=114 FP=22 TN=4038 | sensitivity 94.9% (2116/2230) | specificity 99.5% (4038/4060) | FNR 5.1% (114/2230) | FPR 0.5% (22/4060) |
|   ... clean traces (L0) only | TP=1210 FN=0 FP=0 TN=2360 | sensitivity 100.0% (1210/1210) | specificity 100.0% (2360/2360) | FNR 0.0% (0/1210) | FPR 0.0% (0/2360) |
|   ... FLAG or WARN counted as caught | TP=2125 FN=105 FP=42 TN=4018 | sensitivity 95.3% (2125/2230) | specificity 99.0% (4018/4060) | FNR 4.7% (105/2230) | FPR 1.0% (42/4060) |
| false-homozygote trap caught as FALSE_HOM | 95.7% (1422/1486) |
| false homozygote passed as TRUE_HOM (dangerous) | 0.0% (0/1486) |
| true homozygote passed as TRUE_HOM | 95.0% (1606/1690) |
| true homozygote wrongly called FALSE_HOM | 0.4% (6/1690) |
| het-indel / compound clones (alleles intact): het-SNP verdict FLAG / WARN / INCONCLUSIVE | 519 / 6 / 0 of 620 (edit call correct 90.3% (560/620)) |
| HDR edit detection (edited vs not) | TP=3990 FN=60 FP=18 TN=2272 | sensitivity 98.5% (3990/4050) | specificity 99.2% (2272/2290) | FNR 1.5% (60/4050) | FPR 0.8% (18/2290) |
| zygosity of detected edits (HOM vs HET) | 98.2% (3977/4050) |
| indel / mixed / deletion detection | TP=1470 FN=170 FP=11 TN=5699 | sensitivity 89.6% (1470/1640) | specificity 99.8% (5699/5710) | FNR 10.4% (170/1640) | FPR 0.2% (11/5710) |
| reverse-strand dropout -> WARN as documented | 100.0% (100/100); FLAG 0, PASS 0 |
| tool aborted where documented / unexpectedly | 260/260 expected aborts OK; 354 unexpected aborts |

## Accuracy by stratum

| stratum | n | coverage | verdict (all) | verdict (answered) | edit call (all) | het-SNP call (all) |
|---|---|---|---|---|---|---|
| edit_fraction | 320 | 100.0% (320/320) | 99.1% (317/320) | 99.1% (317/320) | 99.7% (319/320) | 99.4% (318/320) |
| edit_position | 2880 | 100.0% (2880/2880) | 89.2% (2570/2880) | 89.2% (2570/2880) | 99.8% (2874/2880) | 89.4% (2576/2880) |
| indel_size | 420 | 100.0% (420/420) | 99.0% (416/420) | 99.0% (416/420) | 99.0% (416/420) | 100.0% (420/420) |
| multisite | 220 | 100.0% (220/220) | 100.0% (220/220) | 100.0% (220/220) | 100.0% (220/220) | 100.0% (220/220) |
| noise_donor | 900 | 82.0% (738/900) | 61.1% (550/900) | 74.5% (550/738) | 78.1% (703/900) | 62.1% (559/900) |
| noise_grna | 800 | 76.0% (608/800) | 65.2% (522/800) | 85.9% (522/608) | 75.9% (607/800) | 65.0% (520/800) |
| ratio_sweep | 520 | 100.0% (520/520) | 98.8% (514/520) | 98.8% (514/520) | 100.0% (520/520) | 98.8% (514/520) |
| reverse | 240 | 100.0% (240/240) | 100.0% (240/240) | 100.0% (240/240) | 100.0% (240/240) | 92.1% (221/240) |
| snp_position | 1010 | 100.0% (1010/1010) | 100.0% (1010/1010) | 100.0% (1010/1010) | 100.0% (1010/1010) | 100.0% (1010/1010) |
| wt_ratio | 300 | 100.0% (300/300) | 100.0% (300/300) | 100.0% (300/300) | 100.0% (300/300) | 100.0% (300/300) |

## Accuracy by noise level (noise_* strata)

| level | sd / jitter / pull-up / signal / Phred | n | coverage | verdict (answered) | edit call (all) | het-SNP call (all) |
|---|---|---|---|---|---|---|
| L0 | 2.5 / 0.22 / 0.06 / 1500 / 52 | 340 | 100.0% (340/340) | 82.9% (282/340) | 100.0% (340/340) | 82.9% (282/340) |
| L1 | 8 / 0.28 / 0.08 / 1200 / 50 | 340 | 100.0% (340/340) | 83.2% (283/340) | 100.0% (340/340) | 83.2% (283/340) |
| L2 | 15 / 0.33 / 0.1 / 900 / 46 | 340 | 100.0% (340/340) | 82.4% (280/340) | 100.0% (340/340) | 82.4% (280/340) |
| L3 | 25 / 0.4 / 0.12 / 700 / 42 | 340 | 90.6% (308/340) | 71.1% (219/308) | 82.9% (282/340) | 68.2% (232/340) |
| L4 | 40 / 0.5 / 0.15 / 500 / 38 | 340 | 5.3% (18/340) | 44.4% (8/18) | 2.4% (8/340) | 0.6% (2/340) |

## Accuracy by genotype class

| class | n | coverage | verdict (answered) | edit call (all) | het-SNP call (all) |
|---|---|---|---|---|---|
| COMPOUND | 100 | 82.0% (82/100) | 11.0% (9/82) | 82.0% (82/100) | 6.0% (6/100) |
| EDIT_FRACTION | 320 | 100.0% (320/320) | 99.1% (317/320) | 99.7% (319/320) | 99.4% (318/320) |
| HET | 1030 | 95.9% (988/1030) | 99.2% (980/988) | 95.7% (986/1030) | 95.1% (980/1030) |
| HET_INDEL | 540 | 92.2% (498/540) | 10.4% (52/498) | 92.2% (498/540) | 5.6% (30/540) |
| HOM | 1900 | 97.8% (1858/1900) | 98.9% (1837/1858) | 97.3% (1849/1900) | 97.1% (1844/1900) |
| HOM_DROP | 1400 | 97.0% (1358/1400) | 99.2% (1347/1358) | 96.4% (1349/1400) | 96.7% (1354/1400) |
| HOM_INDEL | 620 | 93.2% (578/620) | 98.8% (571/578) | 92.6% (574/620) | 91.8% (569/620) |
| HOM_INDEL_DROP | 100 | 79.0% (79/100) | 98.7% (78/79) | 79.0% (79/100) | 77.0% (77/100) |
| LARGE_DEL | 100 | 79.0% (79/100) | 100.0% (79/79) | 79.0% (79/100) | 75.0% (75/100) |
| PARTIAL | 80 | 100.0% (80/80) | 100.0% (80/80) | 100.0% (80/80) | 100.0% (80/80) |
| WT | 750 | 94.4% (708/750) | 97.6% (691/708) | 92.7% (695/750) | 93.3% (700/750) |
| WT_DROP | 670 | 93.7% (628/670) | 98.4% (618/628) | 92.4% (619/670) | 93.3% (625/670) |

## Confusion matrix: Combined verdict, all scored cases

| truth \ predicted | CONF_HET | FALSE_HOM | HET_CHECK | HET_LOH | LOCUS_MISSING | MIXED | MIXED_DROPOUT | NO_RESULT | TRUE_HOM | UNCONF_HOM | WT | WT_CHECK | WT_DROPOUT | n |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CONF_HET | 1144 | . | 4 | 74 | . | 1 | 1 | 66 | . | . | . | . | . | 1290 |
| FALSE_HOM | . | 1422 | . | 7 | . | 2 | . | 53 | . | 2 | . | . | . | 1486 |
| HET_CHECK | . | . | 40 | . | . | . | . | . | . | . | . | . | . | 40 |
| LOCUS_MISSING | . | . | . | . | 244 | 2 | . | 31 | 2 | . | . | . | . | 279 |
| MIXED | . | . | . | . | . | 343 | 449 | 50 | . | . | . | . | . | 842 |
| MIXED_DROPOUT | . | . | . | . | . | 1 | 35 | 7 | . | . | . | . | . | 43 |
| NO_RESULT | . | . | . | . | . | . | . | 260 | . | . | . | . | . | 260 |
| TRUE_HOM | 6 | 6 | . | . | . | 2 | . | 63 | 1606 | 6 | 1 | . | . | 1690 |
| UNCONF_HOM | . | 3 | . | . | . | . | . | . | . | 217 | . | . | . | 220 |
| WT | 9 | . | . | 2 | . | 1 | 1 | 42 | . | . | 671 | 1 | 3 | 730 |
| WT_CHECK | . | . | . | . | . | . | . | . | . | . | . | 40 | . | 40 |
| WT_DROPOUT | . | . | . | 7 | . | 2 | 1 | 42 | . | . | . | 1 | 637 | 690 |

## Confusion matrix: Combined verdict, clean traces (L0), same strand

| truth \ predicted | CONF_HET | FALSE_HOM | HET_CHECK | HET_LOH | LOCUS_MISSING | MIXED | MIXED_DROPOUT | NO_RESULT | TRUE_HOM | UNCONF_HOM | WT | WT_DROPOUT | n |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CONF_HET | 589 | . | 1 | 20 | . | . | . | . | . | . | . | . | 610 |
| FALSE_HOM | . | 860 | . | . | . | . | . | . | . | . | . | . | 860 |
| HET_CHECK | . | . | 20 | . | . | . | . | . | . | . | . | . | 20 |
| LOCUS_MISSING | . | . | . | . | 164 | 2 | . | . | 2 | . | . | . | 168 |
| MIXED | . | . | . | . | . | 247 | 189 | . | . | . | . | . | 436 |
| MIXED_DROPOUT | . | . | . | . | . | . | 10 | . | . | . | . | . | 10 |
| NO_RESULT | . | . | . | . | . | . | . | 260 | . | . | . | . | 260 |
| TRUE_HOM | . | . | . | . | . | . | . | . | 996 | . | . | . | 996 |
| UNCONF_HOM | . | . | . | . | . | . | . | . | . | 80 | . | . | 80 |
| WT | . | . | . | . | . | . | . | . | . | . | 370 | . | 370 |
| WT_DROPOUT | . | . | . | . | . | . | . | . | . | . | . | 340 | 340 |

## Confusion matrix: edit call, --donor mode

| truth \ predicted | DELETED_OR_MISSING | HET_EDIT | HOM_EDIT | INDEL_OR_MIXED | NO_RESULT | WT | n |
|---|---|---|---|---|---|---|---|
| DELETED_OR_MISSING | 128 | . | . | 2 | 15 | . | 145 |
| HET_EDIT | . | 1110 | . | 2 | 18 | . | 1130 |
| HOM_EDIT | . | 13 | 2867 | 4 | 36 | . | 2920 |
| INDEL_OR_MIXED | . | . | . | 828 | 57 | . | 885 |
| NO_RESULT | . | . | . | . | 260 | . | 260 |
| WT | . | 18 | . | 5 | 36 | 1201 | 1260 |

## Confusion matrix: edit call, --grna only mode

| truth \ predicted | DELETED_OR_MISSING | HET_OR_MIXED_EDIT | HOM_INDEL | HOM_SUBSTITUTION | NO_RESULT | WT | n |
|---|---|---|---|---|---|---|---|
| DELETED_OR_MISSING | 116 | . | . | 2 | 16 | . | 134 |
| HET_OR_MIXED_EDIT | . | 152 | . | . | 48 | . | 200 |
| HOM_INDEL | . | . | 244 | . | 32 | . | 276 |
| HOM_SUBSTITUTION | . | . | . | 151 | 48 | 1 | 200 |
| WT | . | . | . | . | 48 | 152 | 200 |

## Confusion matrix: het-SNP verdict (same strand)

| truth \ predicted | FLAG | NO_RESULT | PASS | WARN | n |
|---|---|---|---|---|---|
| FLAG | 2116 | 105 | . | 9 | 2230 |
| NO_RESULT | . | 260 | . | . | 260 |
| PASS | 541 | 249 | 3864 | 26 | 4680 |
| WARN | 3 | . | . | 197 | 200 |

## Sweep: minor het-SNP allele ratio -> het-SNP call (all ratio_sweep cases, ambiguous included)

| noise | true ratio | PASS | WARN | FLAG | INCONCLUSIVE/other |
|---|---|---|---|---|---|
| L0 | 0.00 | 0 | 0 | 20 | 0 |
| L0 | 0.03 | 0 | 0 | 20 | 0 |
| L0 | 0.06 | 0 | 0 | 20 | 0 |
| L0 | 0.10 | 0 | 0 | 20 | 0 |
| L0 | 0.14 | 0 | 0 | 20 | 0 |
| L0 | 0.18 | 0 | 20 | 0 | 0 |
| L0 | 0.22 | 0 | 20 | 0 | 0 |
| L0 | 0.26 | 0 | 20 | 0 | 0 |
| L0 | 0.30 | 0 | 20 | 0 | 0 |
| L0 | 0.34 | 0 | 20 | 0 | 0 |
| L0 | 0.40 | 20 | 0 | 0 | 0 |
| L0 | 0.50 | 20 | 0 | 0 | 0 |
| L0 | 0.65 | 20 | 0 | 0 | 0 |
| L0 | 0.80 | 20 | 0 | 0 | 0 |
| L0 | 1.00 | 20 | 0 | 0 | 0 |
| L2 | 0.00 | 0 | 0 | 20 | 0 |
| L2 | 0.03 | 0 | 0 | 20 | 0 |
| L2 | 0.06 | 0 | 0 | 20 | 0 |
| L2 | 0.10 | 0 | 0 | 20 | 0 |
| L2 | 0.14 | 0 | 1 | 19 | 0 |
| L2 | 0.18 | 0 | 17 | 3 | 0 |
| L2 | 0.22 | 0 | 20 | 0 | 0 |
| L2 | 0.26 | 0 | 20 | 0 | 0 |
| L2 | 0.30 | 0 | 20 | 0 | 0 |
| L2 | 0.34 | 1 | 19 | 0 | 0 |
| L2 | 0.40 | 17 | 3 | 0 | 0 |
| L2 | 0.50 | 20 | 0 | 0 | 0 |
| L2 | 0.65 | 20 | 0 | 0 | 0 |
| L2 | 0.80 | 20 | 0 | 0 | 0 |
| L2 | 1.00 | 20 | 0 | 0 | 0 |

## Sweep: edited allele fraction -> edit call (edited_on1 = edited allele is the major one)

| noise | f / edited allele | calls |
|---|---|---|
| L0 | f=0.03/on1 | HOM_EDIT x10 |
| L0 | f=0.03/on2 | WT x10 |
| L0 | f=0.06/on1 | HOM_EDIT x10 |
| L0 | f=0.06/on2 | WT x10 |
| L0 | f=0.10/on1 | HOM_EDIT x10 |
| L0 | f=0.10/on2 | WT x10 |
| L0 | f=0.14/on1 | HOM_EDIT x10 |
| L0 | f=0.14/on2 | WT x10 |
| L0 | f=0.18/on1 | HET_EDIT x10 |
| L0 | f=0.18/on2 | HET_EDIT x10 |
| L0 | f=0.25/on1 | HET_EDIT x10 |
| L0 | f=0.25/on2 | HET_EDIT x10 |
| L0 | f=0.40/on1 | HET_EDIT x10 |
| L0 | f=0.40/on2 | HET_EDIT x10 |
| L0 | f=0.60/on1 | HET_EDIT x10 |
| L0 | f=0.60/on2 | HET_EDIT x10 |
| L0 | f=0.85/on1 | HET_EDIT x10 |
| L0 | f=0.85/on2 | HET_EDIT x10 |
| L0 | f=1.00/on1 | HET_EDIT x10 |
| L0 | f=1.00/on2 | HET_EDIT x10 |
| L2 | f=0.03/on1 | HOM_EDIT x10 |
| L2 | f=0.03/on2 | WT x10 |
| L2 | f=0.06/on1 | HOM_EDIT x10 |
| L2 | f=0.06/on2 | WT x10 |
| L2 | f=0.10/on1 | HOM_EDIT x10 |
| L2 | f=0.10/on2 | WT x9, HET_EDIT x1 |
| L2 | f=0.14/on1 | HOM_EDIT x8, HET_EDIT x2 |
| L2 | f=0.14/on2 | WT x7, HET_EDIT x3 |
| L2 | f=0.18/on1 | HET_EDIT x9, HOM_EDIT x1 |
| L2 | f=0.18/on2 | HET_EDIT x9, WT x1 |
| L2 | f=0.25/on1 | HET_EDIT x10 |
| L2 | f=0.25/on2 | HET_EDIT x10 |
| L2 | f=0.40/on1 | HET_EDIT x10 |
| L2 | f=0.40/on2 | HET_EDIT x10 |
| L2 | f=0.60/on1 | HET_EDIT x10 |
| L2 | f=0.60/on2 | HET_EDIT x10 |
| L2 | f=0.85/on1 | HET_EDIT x10 |
| L2 | f=0.85/on2 | HET_EDIT x10 |
| L2 | f=1.00/on1 | HET_EDIT x10 |
| L2 | f=1.00/on2 | HET_EDIT x10 |

## Sweep: parental het-SNP ratio -> anchors / outcome

| parental ratio | outcomes |
|---|---|
| wt0.20 | NO_RESULT x50 |
| wt0.28 | NO_RESULT x50 |
| wt0.33 | NO_RESULT x50 |
| wt0.40 | TRUE_HOM x20, FALSE_HOM x20, WT x10 |
| wt0.50 | TRUE_HOM x20, FALSE_HOM x20, WT x10 |
| wt0.70 | TRUE_HOM x20, FALSE_HOM x20, WT x10 |
| wt1.00 | TRUE_HOM x20, FALSE_HOM x20, WT x10 |

## Sweep: edit position vs gRNA window (L0 and L2 pooled; combined-verdict accuracy)

| edit at 0-based idx | location | verdict accuracy |
|---|---|---|
| 95 | upstream of gRNA | 89.4% (161/180) |
| 105 | upstream of gRNA | 88.9% (160/180) |
| 110 | in protospacer | 89.4% (161/180) |
| 115 | in protospacer | 89.4% (161/180) |
| 120 | in protospacer | 89.4% (161/180) |
| 124 | in protospacer | 88.3% (159/180) |
| 126 | in protospacer | 90.0% (162/180) |
| 128 | in protospacer | 88.3% (159/180) |
| 130 | PAM | 88.9% (160/180) |
| 132 | PAM | 91.1% (164/180) |
| 135 | downstream of PAM | 89.4% (161/180) |
| 140 | downstream of PAM | 88.9% (160/180) |
| 150 | downstream of PAM | 88.9% (160/180) |
| 160 | downstream of PAM | 88.3% (159/180) |
| 175 | downstream of PAM | 88.9% (160/180) |
| 190 | downstream of PAM | 90.0% (162/180) |

## Sweep: indel size on both alleles -> edit call (all noise-free cases incl. ambiguous)

| mode | indel | calls |
|---|---|---|
| donor | del1 | INDEL_OR_MIXED x10 |
| donor | del3 | INDEL_OR_MIXED x10 |
| donor | del8 | INDEL_OR_MIXED x10 |
| donor | del15 | INDEL_OR_MIXED x10 |
| donor | del20 | INDEL_OR_MIXED x10 |
| donor | del25 | INDEL_OR_MIXED x10 |
| donor | del30 | INDEL_OR_MIXED x10 |
| donor | del33 | INDEL_OR_MIXED x10 |
| donor | del36 | INDEL_OR_MIXED x10 |
| donor | del40 | DELETED_OR_MISSING x8, INDEL_OR_MIXED x2 |
| donor | del44 | DELETED_OR_MISSING x10 |
| donor | del50 | DELETED_OR_MISSING x10 |
| donor | del60 | DELETED_OR_MISSING x10 |
| donor | del80 | DELETED_OR_MISSING x10 |
| donor | ins1 | INDEL_OR_MIXED x10 |
| donor | ins2 | INDEL_OR_MIXED x10 |
| donor | ins5 | INDEL_OR_MIXED x10 |
| donor | ins10 | INDEL_OR_MIXED x10 |
| donor | ins20 | INDEL_OR_MIXED x10 |
| donor | ins30 | INDEL_OR_MIXED x10 |
| donor | ins40 | INDEL_OR_MIXED x10 |
| donor | ins50 | INDEL_OR_MIXED x10 |
| donor | ins60 | DELETED_OR_MISSING x10 |
| donor | ins80 | DELETED_OR_MISSING x10 |
| grna | del1 | HOM_INDEL x10 |
| grna | del3 | HOM_INDEL x10 |
| grna | del8 | HOM_INDEL x10 |
| grna | del15 | HOM_INDEL x10 |
| grna | del20 | HOM_INDEL x10 |
| grna | del25 | HOM_INDEL x10 |
| grna | del30 | HOM_INDEL x10 |
| grna | del33 | HOM_INDEL x10 |
| grna | del36 | HOM_SUBSTITUTION x10 |
| grna | del40 | DELETED_OR_MISSING x8, HOM_SUBSTITUTION x2 |
| grna | del44 | DELETED_OR_MISSING x10 |
| grna | del50 | DELETED_OR_MISSING x10 |
| grna | del60 | DELETED_OR_MISSING x10 |
| grna | del80 | DELETED_OR_MISSING x10 |
| grna | ins1 | HOM_INDEL x10 |
| grna | ins2 | HOM_INDEL x10 |
| grna | ins5 | HOM_INDEL x10 |
| grna | ins10 | HOM_INDEL x10 |
| grna | ins20 | HOM_INDEL x10 |
| grna | ins30 | HOM_INDEL x10 |
| grna | ins40 | HOM_INDEL x10 |
| grna | ins50 | HOM_INDEL x10 |
| grna | ins60 | DELETED_OR_MISSING x10 |
| grna | ins80 | DELETED_OR_MISSING x10 |

## Sweep: het-SNP position vs gRNA exclusion window (0-based idx; exclusion = 85..154)

| SNP position | outcomes |
|---|---|
| only_snp100 | NO_RESULT (ok) x40 |
| only_snp140 | NO_RESULT (ok) x40 |
| only_snp154 | NO_RESULT (ok) x40 |
| only_snp155 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20 |
| only_snp84 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20 |
| only_snp85 | NO_RESULT (ok) x40 |
| snp100 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp120 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp140 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp154 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp155 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp156 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp160 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp175 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp200 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp60 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |
| snp85 | TRUE_HOM (ok) x20, FALSE_HOM (ok) x20, CONF_HET (ok) x10, WT (ok) x10, WT_DROPOUT (ok) x10 |

## Failure cases (non-ambiguous, truth label != predicted label): 951 of 7610 scored

| n | stratum | class | truth | predicted | edit/het call | example group / case | tool detail (example) |
|---|---|---|---|---|---|---|---|
| 304 | edit_position | HET_INDEL | MIXED | MIXED_DROPOUT | INDEL_OR_MIXED / FLAG | `edit_position|L0|pos95|seed0` c008_HET_INDEL | sustained double peaks beyond the edit sites (80% double peaks after the cut, 3% before it) |
| 73 | noise_donor | COMPOUND | MIXED | MIXED_DROPOUT | INDEL_OR_MIXED / FLAG | `noise_donor|L0|seed0` c015_COMPOUND | sustained double peaks beyond the edit sites (80% double peaks after the cut, 0% before it) |
| 72 | noise_donor | HET_INDEL | MIXED | MIXED_DROPOUT | INDEL_OR_MIXED / FLAG | `noise_donor|L0|seed0` c010_HET_INDEL | unexpected base(s) vs WT and donor: C>T@127 unexpected base |
| 70 | noise_grna | HET_INDEL | CONF_HET | HET_LOH | HET_OR_MIXED_EDIT / FLAG | `noise_grna|L0|seed0` c010_HET_INDEL | sustained mixed trace (67% double peaks after the cut, 0% before it) |
| 24 | noise_grna | HOM | TRUE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c000_HOM | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 24 | noise_grna | HOM_DROP | FALSE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c002_HOM_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 24 | noise_grna | HET | CONF_HET | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c004_HET | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 24 | noise_grna | WT | WT | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c006_WT | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 24 | noise_grna | WT_DROP | WT_DROPOUT | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c008_WT_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 24 | noise_grna | HET_INDEL | CONF_HET | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c010_HET_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 21 | noise_grna | HOM_INDEL | TRUE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c012_HOM_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | HOM | TRUE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c000_HOM | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | HOM_DROP | FALSE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c002_HOM_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | HET | CONF_HET | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c004_HET | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | WT | WT | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c006_WT | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | WT_DROP | WT_DROPOUT | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c008_WT_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | HET_INDEL | MIXED | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c010_HET_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 18 | noise_donor | COMPOUND | MIXED | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c015_COMPOUND | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 14 | noise_donor | HOM_INDEL | MIXED | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c012_HOM_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 12 | noise_grna | LARGE_DEL | LOCUS_MISSING | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c015_LARGE_DEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 11 | noise_grna | HOM_INDEL_DROP | FALSE_HOM | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed0` c014_HOM_INDEL_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 9 | noise_donor | LARGE_DEL | LOCUS_MISSING | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c017_LARGE_DEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 8 | noise_donor | WT | WT | CONF_HET | HET_EDIT / PASS | `noise_donor|L3|seed3` c006_WT | C>T@127 C/T 0.16 |
| 7 | noise_donor | HOM_INDEL_DROP | MIXED_DROPOUT | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c014_HOM_INDEL_DROP | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 6 | noise_donor | WT_DROP | WT_DROPOUT | HET_LOH | HET_EDIT / FLAG | `noise_donor|L3|seed1` c008_WT_DROP | C>T@127 C/T 0.20 |
| 5 | noise_donor | HOM_DROP | FALSE_HOM | HET_LOH | HET_EDIT / FLAG | `noise_donor|L3|seed1` c002_HOM_DROP | C>T@127 C/T 0.17 |
| 4 | noise_donor | HOM_INDEL | LOCUS_MISSING | NO_RESULT | NO_RESULT / NO_RESULT | `noise_donor|L4|seed0` c013_HOM_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 3 | edit_position | HOM | TRUE_HOM | CONF_HET | HET_EDIT / PASS | `edit_position|L2|pos128|seed0` c001_HOM | T>C@129 T/C 0.15 |
| 3 | noise_donor | HOM | TRUE_HOM | CONF_HET | HET_EDIT / PASS | `noise_donor|L3|seed3` c000_HOM | C>T@127 C/T 0.19 |
| 3 | noise_grna | HOM | TRUE_HOM | FALSE_HOM | HOM_SUBSTITUTION / FLAG | `noise_grna|L3|seed3` c000_HOM | clean single-peak substitution(s) vs WT: C>T@127 |
| 3 | noise_grna | WT | WT | WT_DROPOUT | WT / FLAG | `noise_grna|L3|seed3` c006_WT | clean WT match across the edit window (0% double peaks after the cut, 0% before it) |
| 3 | ratio_sweep | HOM | TRUE_HOM | UNCONF_HOM | HOM_EDIT / WARN | `ratio_sweep|L2|seed3` c020_HOM | C>T@127 T only |
| 3 | ratio_sweep | HOM | UNCONF_HOM | FALSE_HOM | HOM_EDIT / FLAG | `ratio_sweep|L2|seed4` c011_HOM | C>T@127 T only |
| 3 | noise_grna | HOM_INDEL | LOCUS_MISSING | NO_RESULT | NO_RESULT / NO_RESULT | `noise_grna|L4|seed7` c013_HOM_INDEL | error: no clean heterozygous anchor SNP found in WT (ratio >= 0.35, flank Q >= 30). The parental line may be h |
| 2 | noise_donor | HET | CONF_HET | HET_LOH | HET_EDIT / FLAG | `noise_donor|L3|seed0` c004_HET | C>T@127 C/T 0.70 |
| 2 | noise_donor | WT | WT | HET_LOH | HET_EDIT / FLAG | `noise_donor|L3|seed0` c006_WT | C>T@127 C/T 0.16 |
| 2 | indel_size | HOM_INDEL | LOCUS_MISSING | MIXED | INDEL_OR_MIXED / PASS | `indel_size|donor|seed0` c009_HOM_INDEL | unexpected base(s) vs WT and donor: G>T@111, G>C@112, C>T@113, G>C@114 ... |
| 2 | noise_grna | HET | CONF_HET | HET_LOH | HET_OR_MIXED_EDIT / FLAG | `noise_grna|L3|seed3` c004_HET | heterozygous substitution(s) vs WT: T/C@127 |
| 2 | edit_position | HOM_DROP | FALSE_HOM | HET_LOH | HET_EDIT / FLAG | `edit_position|L2|pos160|seed3` c003_HOM_DROP | G>A@161 G/A 0.16 |
| 2 | edit_fraction | EDIT_FRACTION | CONF_HET | HET_CHECK | HET_EDIT / WARN | `edit_fraction|L0|seed4` c012_EDIT_FRACTION | C>T@127 C/T 0.38 |
