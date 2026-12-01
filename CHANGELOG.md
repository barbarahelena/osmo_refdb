# Changelog

Chronological summary of osmo_refdb's development, from the initial
pipeline build through the current negative-pool quality follow-up work
on branch `cluster-negatives-cdhit`. Full rationale and evidence for
each item lives in `families.yaml`'s per-family `description` fields and
`README.md`; this file is a summary, not the source of truth.

## v5 release — QC infrastructure and pipeline foundations

Consolidated the project's accumulated pipeline work into its first real
checkpoint (`6f60d1a`):

- **QC infrastructure**: `01b`/`01c` flag/drop hard negatives that are
  secretly true positives (identity check against positives) and length
  outliers (fusion proteins/fragments); `06_calibrate_cutoffs.py` moved
  from a 99th-percentile-of-negatives heuristic to an F1-maximizing
  threshold sweep for HMM GA cutoffs, with a minimum-negative-sample-size
  guard; `06b_qc_scorecard.py` added a consolidated per-family review
  scorecard; `08b_calibrate_diamond_cutoffs.py` added per-family DIAMOND
  bitscore cutoffs (mirroring the HMM side, since a single flat
  `--min_identity` can't separate close paralogs); `09b_compute_read_truth.py`
  moved to CDS-overlap-based read truth instead of blanket per-construct
  labeling; `11_compute_metrics.py` added read-length-stratified metrics
  and the DIAMOND+HMM profile-mode cascade config.
- **New families**: galE, mazG, murB (Culligan et al. 2012 ISME J
  salt-tolerance locus), murB scoped `annotate_only`.
- **betL decoy fix**: betL's positive/negative score distributions
  overlapped almost completely with its named confusable paralogs
  betT/caiT — no threshold could separate them. Introduced
  `decoy_from_negatives`, adding betL's own QC'd negative pool to the
  DIAMOND db as excluded-from-output decoy references so the existing
  best-hit contest could win real betT/caiT reads away from mislabeled
  betL calls. Required splitting negatives into train/test
  (`03_split_train_test.py`) and independent per-family RNG seeding.
  Validated: betL DIAMOND F1 0.291→0.897.
- **ectA/ectB trim_gt experiment**: per-family trimAl gap-threshold
  override. Kept for ectA (F1 0.773→0.806); reverted for ectB after it
  made DIAMOND meaningfully worse — an early example of "tried, measured,
  reverted" discipline this project uses throughout.
- **Tooling**: `make_family_subset.py` + `FAMILIES_FILE` for testing a
  single family in minutes instead of a full ~90-minute rebuild;
  `real_genome_validation/` formalized checking gene calls against real,
  independently-annotated genomes rather than only synthetic
  UniProt-derived benchmarks.

## PR #6 — Task 1 gene panel (Firmicutes gap-filling)

Closed two confirmed gaps: Bacillota lacking a phylum-appropriate
specificity gene, and nhaA being functionally absent in Bacillota.

- **Task 1a** (`1780b9b`) — Firmicutes compatible-solute transporters:
  the *B. subtilis*-type glycine betaine/carnitine/choline ABC
  transporter systems (opuA/opuB/opuC, 9 subunit families). Updated
  proX's `negative_query` to cross-exclude the new opuAC/opuBC/opuCC
  symbols, since all four families share Pfam domain PF04069 as real,
  distinct true positives.
- **Task 1b** (`bbd6972`) — Mrp/Mnh Na+/H+ antiporter complex (mrpA-mrpG):
  Bacillota's functional substitute for nhaA. Introduced `pfam_model`
  (use a Pfam family's own curated HMM+GA cutoff directly, after
  per-gene InterPro specificity checks) and `fusion_partner`/
  `fusion_marker_pfam` (for gene pairs that occur as a single fused ORF
  in some lineages).
- **Task 1c** (`6b27254`) — gut-validated osmotic-stress subsystems:
  betA/betB (choline→glycine betaine oxidation), gshA/gshB/gor
  (glutathione biosynthesis), cspA-family cold shock proteins. Basis: Ng
  et al. 2023 (mBio), in vivo humanized-mouse data. cspA is the one
  family in this panel anchored on the bare Pfam accession
  (`xref:pfam-PF00313`) rather than a gene symbol, to capture every csp
  paralog per genome; introduced `max_positive_override` to cap its
  ~80,000-member fetch.
- **Task 1d** (`7eadb01`) — Trk/Ktr constitutive K+ uptake, an
  alternative route to the inducible Kdp system already covered by
  kdpA. Found a naming trap during research: the literal gene symbol
  "trkA" mostly does NOT refer to this system in Firmicutes — the real
  Firmicutes-lineage ortholog is consistently named ktrA/ktrB/ktrD
  instead.

**Bugs found and fixed while building out Task 1** (all same-day
follow-ups, issues #1-#5):

- `d175912` — **hmmpress SSI collision**: two families sharing a
  `pfam_model` accession (trkH/ktrB/ktrD → PF02386) produced
  byte-identical ACC lines and hmmpress failed outright. Fixed by
  rewriting ACC to the family name, same as NAME.
- `de60d2e` — **trkA/trkH vs. ktrA/ktrB/ktrD split**: originally folded
  ktrA/ktrB/ktrD in as gene-symbol synonyms of trkA/trkH (the betL
  pattern). Corrected to five separate families, matching how nhaA vs.
  mrpA-mrpG are already kept separate for the same antiporter function
  rather than merged.
- `66b100b` — **trkH/ktrB/ktrD zero HMM recall** (issue #2): all three
  adopted the same `pfam_model` accession, making their HMMs
  byte-identical — hmmscan couldn't discriminate between them at all,
  and the alphabetically-first family (ktrB) absorbed 100% of the shared
  signal via the best-hit tie-break. Confirmed in the v6 benchmark: trkH
  and ktrD scored exactly 0 true positives each despite normal DIAMOND
  recall on the same reads. Fixed by reverting to independently
  custom-built HMMs for all three; added `check_no_duplicate_pfam_models()`
  to fail fast if this happens again.
- `5602c06` — **fused-ORF pairing correction** (issue #3): Task 1b's
  spec text named mrpA+mrpD as a fused-ORF pair, from general
  recollection rather than verification, and was wrong. Direct UniProt
  search found no confirmed mrpA-mrpD fusion, but did find a different,
  real one: mrpA+mrpB, dispersed across Actinomycetota, Bacillota
  (specifically Paenibacillaceae), and some Alphaproteobacteria — with
  genus *Bacillus* itself never showing the fused form.
- `2e19d24` — **UniProt fetch order bias** (issue #4): capped fetches
  paginated UniProt in its default result order, which is not
  representative (confirmed: a plain cspA-style query put E. coli/B.
  subtilis in 8 of its first 10 hits) — systematically skewing every
  capped family's reference/calibration set toward heavily-sequenced lab
  organisms. Fixed via bounded oversampling on `sort=accession asc`
  order rather than exhaustive enumeration (which doesn't scale — ectA's
  negative pool alone has 311,116 UniProt members). Added
  `diversity_stats()` reporting so a regression like this shows up in
  the build's own output next time.
- `faeddd6` — **gshF addition** (issue #5): several common gut genera
  (Streptococcus, Enterococcus, Listeria, Clostridium) use a single
  bifunctional gshF/gshAB enzyme instead of separate gshA+gshB genes,
  which without a dedicated family showed a false "no glutathione
  biosynthesis" signal in exactly the genera gshA/gshB's evidence-tier
  claim depends on. Confirmed gshF is a genuinely distinct third enzyme
  family (different synthetase domain than gshB), not a literal fusion
  of gshA+gshB — modeled as an ordinary family, not `fusion_partner`.
- `eb60e97` — **heredoc backtick fix**: a markdown-style backtick in a
  Python comment embedded in a bash heredoc was interpreted as shell
  command substitution (harmless in practice, but a stray error in every
  `pfam_model` family's build log).

## PR #7 — mrpF/mrpG PhaF/yufB synonym fix

`8f1fbd5`: both families' descriptions documented a third gene-symbol
alias from the start (PhaF for mrpF, yufB for mrpG) but never actually
carried it into `positive_query`/`negative_query` — a straightforward
query bug, independent of the `pfam_model` adoption itself.

- mrpF: confirmed real and consequential — 142 PhaF-tagged genuine
  PF04066 entries were sitting in the "negative" pool. Fixing it gave a
  real, confirmed benchmark improvement (DIAMOND F1 0.244→0.329, HMM F1
  0.193→0.250).
- mrpG: added for consistency, but verified this does **not** explain
  mrpG's own 59% purity contamination the way PhaF explains mrpF's —
  every yufB-tagged entry already also carried the mrpG gene name on the
  same record. F1 barely moved, within noise.
- Both families' remaining negative-pool contamination was traced to the
  same root structural cause later formalized in this branch's Phase 3
  (see below): PF04066/PF03334 have few members genuinely distinct from
  mrpF/mrpG themselves.

## This branch (`fix-numbered-paralog-gaps`) — negative-pool quality follow-ups

PR #6's gene panel and PR #7's mrpF/mrpG fix surfaced a family of related
data-quality issues in how per-family hard-negative pools are built. The
sections below cover the investigation and fix work that followed.

### Investigation (Context)

Before any fix landed, evidence was pulled from the last clean `v6` build
(`releases/v6/refs/negative_purity_manifest.tsv`, flagged-sequence gene
lookups via UniProt) and one experiment was run live:

- **`max_negative_override` disproven.** Raising mrpF/mrpG's negative-fetch
  cap 1000→4000 gave 4-5x more *clean* negatives after purity filtering but
  made benchmark F1 measurably **worse** (mrpF DIAMOND F1 0.329→0.109). More
  volume from the same narrow Pfam pool dilutes with borderline/confusable
  cases rather than adding discriminative signal. Change reverted, finding
  documented instead (see Phase 3).
- Flagged-negative sequences for mrpB/mrpC/mrpE, gshB, otsA, mazG, mscL all
  traced to the same root cause: real orthologs UniProt never assigned a
  curated gene symbol to (bare locus tags), not a synonym gap or threshold
  problem — see Phase 3.
- Two real, cheap-to-fix gaps surfaced along the way: **numbered-paralog**
  gene symbols (`murB1`/`murB2`, `trkH1`/`trkH2`/etc.) missing from
  `positive_query` entirely — see Phase 2.
- proX/opuAC/opuBC/opuCC showed low purity-flag rates but poor precision —
  genuine cross-paralog confusion between four real, distinct genes — see
  Phase 4.

### Phase 1 — Cleanup

Discarded the `max_negative_override` experiment's code changes (kept the
finding, not the code). No behavior change.

### Phase 2 — Numbered-paralog gap fix (issue #8, PR #9)

- Started as a 6-family fix (murB, trkA, trkH, ktrA, ktrB, ktrD), each
  numbered variant verified per-accession against UniProt to confirm it
  maps to the correct sibling family.
- Subset-tested against `v6`: **not** a uniform win. murB/trkH improved;
  ktrA/ktrB/ktrD's swings were consistent with noise from small held-out
  test sets; **trkA regressed** (DIAMOND F1 0.920→0.879).
- trkA's regression was root-caused, not just observed: of 372 UniProt
  `trkA1`/`trkA2` entries, 82% (median 223aa) are short single-domain
  fragments already excluded by the existing length-outlier filter — the
  68 that survive are real, taxonomically diverse full-length orthologs
  whose diversity widens the DIAMOND reference cloud and costs specificity.
  Kept anyway (real genes, not an artifact); documented in `families.yaml`.
- **Expanded to a full systematic sweep** of all 43 families after
  discovering this bug class is near-universal, not rare: every
  single-token gene symbol in the panel has real, curated numbered
  variants in UniProt, from a handful (mazG: 9) up to hundreds (nhaA:
  304/389, galE: 678/530). Verified as real curated data via direct
  UniProt lookups, not a search-engine artifact. `cspA` is structurally
  exempt (anchored on the bare Pfam accession, not a gene symbol, by
  design).
- Added `<symbol>1`/`<symbol>2` variants to 36 of 43 families'
  `positive_query`/`negative_query`, including per-accession
  cross-contamination checks for every family sharing a Pfam accession
  with a sibling (proX/opuAC/opuBC/opuCC, opuAA/opuBA/opuCA,
  opuAB/opuBB/opuCB, mrpA/mrpD, gshA/gshF) — all checked clean.
- Given the scope (36/43 families), treated as a full rebuild (`releases/v7`)
  rather than a subset test, per the project convention of using a new
  version number for any full rebuild.

### Phase 3 — Structural negative-pool contamination (documentation)

Documented, for mrpB/mrpC/mrpE/gshA/gshB/gshF/otsA/mazG/mscL, that their
negative-pool contamination is structural (real, unlabeled orthologs from
the same Pfam family) and **not** fixable by more data — same principle as
the Phase 1 `max_negative_override` disproof, and as Phase 2's trkA
finding, just triggered from different directions.

- **`pfam_model` vindication**: for mrpB, mrpE, gshB (all flagged
  `pfam_ga_review_needed` in `cutoff_manifest.tsv`), this structural
  finding validates the original `pfam_model` adoption for a second,
  independent reason — a locally-calibrated negative set couldn't have
  been trusted here anyway, so deferring to Pfam's own GA cutoff is the
  reliable path.
- **Production disposition, checked individually rather than assumed
  uniform**: of the four families with no `pfam_model` fallback (otsA,
  mazG, mscL, gshA), `profile_cascade.tsv`'s DIAMOND→HMM fallback doesn't
  rescue any of them (HMM calibration draws on the same contaminated
  pool). Only **otsA** (DIAMOND precision 0.543) and, on the same
  criteria, **mrpC** (0.479, lower still) needed a scope change — set to
  `scope: annotate_only`. mazG (0.870) and mscL/gshA (0.927/0.905) are
  fine in practice; calibration still found a workable cutoff despite the
  noisy pool.
- Added a new README section, "Structural negative-pool contamination:
  when more data can't fix it," documenting the pattern for future family
  additions.

### Phase 4 — proX/opuAC/opuBC/opuCC decoy conversion (tried, disproven, reverted)

- Redesigned all four families to target each other as decoy sources
  (mirroring betL vs. betT/caiT) instead of drawing negatives from the
  broad, anonymous PF04069 pool, with `decoy_from_negatives: true` set on
  all four. Added a dedup check to `08a_build_decoy_refs.py` first
  (`load_all_positive_accessions()`, kept in the codebase) so a decoy set
  can't contain the exact same sequence as a real positive reference
  elsewhere in the combined DIAMOND db.
- **Subset-tested (`releases/v-test-phase4`) before merging — result was a
  catastrophic DIAMOND recall collapse for all four families**, not the
  modest recall cost anticipated: opuBC recall dropped to exactly 0.0;
  proX/opuAC/opuCC all fell under 0.08. Root-caused via
  `opuBC.positive.gene_counts.tsv`: opuBC's own genuine positive reads
  scored best against the *other* families' decoy entries, not opuBC's
  own thin (93-member) reference set.
- Mechanism: unlike betT/caiT (only superficially score-confusable with
  betL, genuinely distinguishable at the sequence level),
  proX/opuAC/opuBC/opuCC are close enough paralogs of *each other* that
  adding them back into the searchable pool as decoys lets them
  systematically outcompete a family's own thin reference set. The dedup
  fix addressed the specific collision it was designed for (same
  accession as both decoy and positive reference) but not this failure
  mode (genuinely similar, non-identical sequences winning on merit).
- **Reverted** to PR #6's cross-exclusion-only design for all four
  families; finding documented in each family's `families.yaml`
  description. The dedup fix itself is kept — it's a valid general
  safeguard for betL and any future `decoy_from_negatives` use, it just
  wasn't sufficient on its own here.
- No further action planned for proX/opuAC/opuBC/opuCC's remaining
  precision problem — it's now an open question without a known fix, not
  a pending decision.

### v7 full rebuild — verification result

Built and benchmarked all 43 families (`releases/v7`) against the last
clean `v6` build to verify the full sweep before committing.

- **Per family** (each weighted equally): DIAMOND 22 families improved
  (sum +0.817 F1) vs. 18 worsened (sum -0.413); HMM 25 improved
  (sum +0.706) vs. 17 worsened (sum -0.373). Net positive on both methods.
- **Read-volume-weighted** (pooling tp/fp/fn across all families, which
  better reflects real-world system performance): essentially **flat**.
  DIAMOND F1 0.823→0.821, HMM F1 0.684→0.684. DIAMOND caught 2,018 more
  true positives in absolute terms (real completeness gain, matching the
  sweep's actual goal) but picked up proportionally similar new false
  positives/negatives too.
- **Honest framing**: this is a completeness fix (captures real gene
  instances the panel was previously missing entirely), not a
  performance-optimization win — worth stating plainly rather than
  implying detection got "better" overall.
- **9 regressions above 0.03 F1** documented individually in
  `families.yaml` rather than chased: ectA (HMM), ktrA (DIAMOND), ktrD
  (HMM), mrpB (DIAMOND, -0.086, the largest), opuAB (HMM), opuCA (HMM),
  opuCB (both methods), trkA (DIAMOND, already known from Phase 2,
  confirmed at 0.920→0.887 in the full build vs. 0.920→0.879 in the
  earlier 6-family subset test).
- **Methodological finding**: a subset test isn't a fully reliable
  predictor of full-panel behavior — some families (ktrA, ktrD) showed
  different results in the full 43-family build than they did in the
  earlier 6-family subset test, because the full-panel build changes the
  combined DIAMOND/HMM database's composition beyond what a small subset
  can capture. Worth remembering for any future phase that relies on a
  subset test as a go/no-go signal.

### Phase 5 — trkH/ktrB/ktrD re-evaluation (PR #11)

Checked whether the numbered-paralog fix (Phase 2) or a decoy conversion
(Phase 4's approach) could address trkH/ktrB/ktrD's remaining negative-pool
contamination, per the plan's original Phase 5 framing.

- **Numbered-paralog fix didn't help**: purity-flag rates in v7 barely
  moved from v6 (trkH 27%→29%, ktrB 14.5%→15.5%, ktrD 2.4%→2.8% flagged)
  — confirms the same structural "unlabeled ortholog" pattern as Phase
  3's families, not a missing-symbol gap.
- **Decoy conversion ruled out**: trkH/ktrB/ktrD share PF02386 the same
  close-paralog way proX/opuAC/opuBC/opuCC shared PF04069 — exactly the
  clique shape Phase 4 showed catastrophically collapses DIAMOND recall.
- **No `pfam_model` fallback possible**: removing it from all three was
  the original fix for the byte-identical-HMM collision on this same
  trio (see PR #6's bug-fix history above).
- Both DIAMOND (0.265–0.293) and HMM (0.121–0.288) precision are low
  across all three, with no independent rescue via `profile_cascade.tsv`.
  ktrD's HMM is the worst in this cluster (0.121 precision, 0.904
  recall — calling almost everything positive), consistent with its
  already-noted small-n calibration risk (54 UniProt positives).
- Set `scope: annotate_only` on all three, same criteria as otsA/mrpC:
  removes the entire Trk/Ktr K+-uptake system from `osmotool profile`'s
  reported output (a bigger call than extending scope on 1-2 families,
  flagged and confirmed explicitly rather than applied by default) while
  keeping it built and searchable for `osmotool annotate` co-occurrence
  checks.
- Also backfilled a documentation gap: mrpC's `scope: annotate_only`
  change (from the prior commit) had been applied to `families.yaml` but
  never reflected in README's "Structural negative-pool contamination"
  section — fixed alongside trkH/ktrB/ktrD.

### Status at time of writing

- **Phase 1, 2, 3**: committed (`6d03487` on `fix-numbered-paralog-gaps`,
  on top of the original 6-family commit `69f80a4`), pushed, PR #9 and
  issue #8 updated with the final findings.
- **Phase 4**: disproven and reverted, documented in the same commit —
  proX/opuAC/opuBC/opuCC match PR #6's original cross-exclusion design.
- **Phase 5**: done — committed (`8b49d2d` on `phase5-trk-ktr-scope`),
  pushed, PR #11 open against `fix-numbered-paralog-gaps`.
- **Phase 6** (qc_scorecard-as-gate documentation for `pfam_model`): not
  yet started.

## This branch (`cluster-negatives-cdhit`) — negative-pool contamination & length-filter calibration

Branched off `main` after PR #13 merged. Two starting points: the branch's
namesake fix (CD-HIT wasn't deduplicating negatives, only positives, before
the train/test split) and a live question about whether the length-outlier
filter's median — computed from a *capped, sampled* negative fetch — was
itself part of why some families' negative pools perform poorly.

### CD-HIT clustering extended to negatives (`0038d82`)

`02_cluster_cdhit.sh` previously deduplicated only `*.positive.faa`.
Near-duplicate negatives splitting randomly across train/test lets a
`decoy_from_negatives` family's DIAMOND reference "see" a near-identical
sequence to one of its own benchmark negatives, inflating apparent decoy
performance — the same anti-leakage argument that already justified
clustering positives. Now clusters both labels for every family.

### Extra-positives merge step (`1e9c887`)

Added `01d_add_extra_positives.py`, wired in as build step 1d (between
length-outlier filtering and clustering): merges manually-curated hits from
a study's own assemblies (e.g. Bakta calls this repo's own detector missed
on mazG/mscS/trkA/trkH) into a family's positive set via
`extra_sequences/<family>.faa` (gitignored, local study data). Tested via
`families_bakta_test.yaml` against those four motivating families.

### Extra-positives merge + negatives-clustering: verified end-to-end (mazG/mscS/trkA/trkH)

Ran steps 1→1b→1c→1d→2 (fetch → purity filter → length filter → merge →
cluster) against `families_bakta_test.yaml`'s four motivating families in a
throwaway release dir, to confirm the merge step and the negatives-clustering
fix both behave as intended on real data before trusting them in a full
rebuild.

- Bakta-derived positives survive CD-HIT dedup at roughly a third to a half
  per family: mazG 162/455 (36%), mscS 111/254 (44%), trkA 279/821 (34%),
  trkH 119/253 (47%) — genuinely novel sequences at 90% identity, not just
  redundant restatements of what UniProt already had.
- Negative-set CD-HIT redundancy is much lower than positives' (1-9% vs.
  30-65%), consistent with a broad, taxonomically diverse hard-negative pool
  rather than one gene's own orthologs: mazG 140→138, mscS 615→590,
  trkA 551→499, trkH 694→667.

### cspA's 19% positive-length-outlier rate: real biology, not a fixable bug (diagnosis only)

Investigated why cspA's positive set (`pos_length=19%` in `qc_scorecard.tsv`)
flags far more than typical, since the panel-wide median-instability sweep
below doesn't cover the *positive* side or non-capped, `max_positive_override`
-sampled fetches like cspA's (5,000 of ~80,000 PF00313 members).

- 959/961 flagged sequences are too *long*, not fragments (flagged median
  154aa vs. kept median 68aa, up to 1,335aa). 86% (830/959) have no second
  Pfam domain annotated at all — not a fusion-partner case like mrpA/mrpB or
  otsA/otsB below — and the 129 that do have one show no common partner
  (DUF1294, ribosomal S30EA modulation, Excalibur Ca-binding, NYN, RNase,
  AhpC/TSA — a grab-bag). No dominant taxonomic skew either (Actinobacteria
  genera are ~20% of the no-second-domain group, spread thin otherwise).
- Conclusion: genuine, broadly-distributed long-form CSD-paralog biology
  that cspA's own `families.yaml` entry already says to capture ("expect
  multiple paralogs per genome... capture all matches") — the generic
  median-based length filter's default `max_ratio=1.5` is simply too tight
  for this family's real length heterogeneity, unlike the fusion
  contamination cases below, which are genuine data-quality problems.
- Calibrated what a fix would need: `max_ratio≈5.0` keeps 99.8% of cspA's
  positives (vs. 80.8% today), leaving only the 4 genuinely isolated extreme
  outliers (408-1,335aa) flagged. But `01c_check_length_outliers.py`'s
  `--max-ratio` is currently one global CLI flag applied to all 43 families,
  not a per-family override — acting on this would need a new
  `families.yaml` field (e.g. `length_max_ratio_override`), mirroring the
  `max_negative_override`/`max_positive_override` pattern already used
  elsewhere in this panel. **Not implemented** — diagnosis only.

### mrpA/mrpB: median instability disproven, real bug found instead (`5fd6e1f`)

Tested the original hypothesis — recalibrate a family's length-filter
median from a larger, uncapped fetch — on two documented bad performers.

- **mrpC**: negative-set median identical (102aa) whether fetched capped
  (n=1000) or fully uncapped (n=24,356). Not a length-filter problem — its
  low precision is the same "real orthologs UniProt never assigned a
  symbol to" structural contamination as Phase 3 documented for other
  families; ruled out as a length-filter fix target.
- **mrpB**: median *also* stable regardless of sample size (937–944aa) —
  but that stable number was itself wrong. Found ~68% of its negative pool
  was genuine mrpA+mrpB fused-ORF sequences under bare locus tags (same
  PF13244+PF20501+PF04039+PF00361+PF00662 architecture as mrpA's
  documented fusion cases, confirmed via direct UniProt lookup), invisible
  to the negative_query's gene-symbol exclusion and to 01c's
  positive-fetch-only fusion detection. Being the majority of the pool,
  they set the "normal" median, causing the filter to discard the true
  ~140aa hard negatives as outliers instead of the contamination.
- **Fix**: 01_fetch_refs.py now fetches Pfam domain evidence for the
  *negative* fetch too (previously positive-only) for `fusion_partner`
  families; 01c strips domain-confirmed fused-ORF sequences out of the
  negative pool *before* computing the median (length can't be used here
  — it's exactly what the contamination corrupts). 08d_build_fusion_refs.py
  picks these up as a bonus addition to the shared `mrpA_mrpB_fused`
  DIAMOND reference (they're genuine detection targets, not just
  decontaminated negatives). Confirmed: mrpB's negative median drops
  937aa→161aa; mrpA sees the same effect at smaller scale (~5%, since its
  negative anchor domain PF00361 is broader/more diluted). Regression
  -tested against all 84 other family/label combinations in the existing
  `v7` build — byte-identical.

### otsA/otsB: same bug found a second time (`fa6f229`)

Tested three more candidates (ktrA, otsB, opuCA) for median instability —
all three stable, ruling that out — but investigating *why* their medians
sat far from their own positive medians surfaced a second instance of the
mrpA/mrpB bug:

- **otsA/otsB**: ~41–59% of both families' negative pools are genuine
  bifunctional trehalose-phosphate synthase+phosphatase proteins
  (PF00982+PF02358 in one ORF, bare locus tags, some annotated
  "glucosylglycerol-phosphate synthase" — a closely related bifunctional
  enzyme with the same two-domain shape) — an undeclared analog of the
  mrpA/mrpB fusion, confirmed via direct UniProt lookup. Declared
  `fusion_partner`/`fusion_marker_pfam` for both, reusing the mrpA/mrpB
  mechanism with no code changes needed. Confirmed: otsA's negative median
  drops 724aa→487aa, otsB's drops 725aa→263aa (now matching its own
  positive median almost exactly).
- **ktrA**: dominant negative cluster is unrelated NhaP2/generic
  RCK-domain proteins sharing the broad PF02080 domain — genuine
  promiscuity, not a hidden fusion, no quick fix.
- **opuCA**: dominant cluster is `guaB`/IMP dehydrogenase, unrelated,
  sharing the broad CBS domain (PF00571) — same story, no quick fix.

### Pushing the fix upstream to query time (`4d8ca08`)

Negative queries for `fusion_partner` families now exclude the partner's
marker domain at fetch time (`NOT xref:pfam-<marker>`), not just post-hoc
— confirmed on mrpB: drops the raw population from 9,774 to 3,739, so the
same n=1000 fetch budget lands entirely on genuine hard negatives instead
of mostly-discarded contamination (previously only ~231/1000 survived).

Added a dedicated, uncapped combined-domain query per declared fusion pair
to comprehensively recover fusion candidates directly, replacing reliance
on incidentally spotting them. Getting the query right took two false
starts, both instructive:

- A naive "AND the two declared marker domains" breaks when a pair shares
  one marker value (mrpA/mrpB both declare PF13244) — substituting a
  family's own `negative_pfam` isn't safe either, since that domain can
  also be part of the *same* family's own standalone architecture
  (confirmed: `PF00361 AND PF13244` just re-matched ~8k ordinary mrpA
  orthologs, not fusions).
- Fixed by verifying each candidate domain empirically against each
  family's own already-fetched `positive.domains.tsv` (self-intrinsic to
  one side, foreign to the other) before combining them. Even that can't
  resolve every pair: mrpA is itself a large multi-domain protein (own
  median ~800aa) whose size range overlaps the fused-with-mrpB range
  (~940aa), so no domain pair can be verified safe for it — the dedicated
  fetch correctly skips that pair in favor of the already-validated
  incidental-discovery + post-hoc pre-filter. otsA/otsB's dedicated fetch
  works cleanly (1,390 candidates via `PF00982 AND PF02358`).
- Also fixed two stale-file bugs found while testing this (in both
  `01_fetch_refs.py` and `08d_build_fusion_refs.py`): a re-run that
  decides to skip a pair now deletes any dedicated-fetch/merged-fusion
  output left over from a previous (or buggy) run, instead of silently
  leaving it for the next step to trust.

### Full-panel sweep: mazG is the only genuine median-instability case (`c752e7e`)

Systematically checked every family whose negative fetch hits the default
1000-sequence cap (38 of 43) for capped-vs-larger-fetch median instability
— the original hypothesis this branch started from.

- **Result: mazG is the only case in the entire panel.** Negative-set
  median is 215aa at the default n=1000 cap vs. 116aa fetched at n=3000 —
  a real, sample-size-driven effect. Every other family tested moved by
  ~2% or less between those two fetch sizes (largest: cspA at 2.5%).
- Two families hit a transient UniProt read-timeout during the sweep
  (opuAB, opuBB) — re-fetched individually, both confirmed stable (~1%
  change) once recovered.
- **Fix, two parts** (fixing the median alone wasn't enough — see below):
  new `max_negative_override` field (mirrors the existing
  `max_positive_override` pattern) raises mazG's own fetch cap to 3000, so
  a normal build actually pulls enough sequences near the true center;
  confirmed that applying the correct 116aa median to the *old* capped
  1000-sequence fetch left only 5 survivable negatives, since that small
  sample barely contained anything near the true center in the first
  place. New `negative_median_override` field pins the value itself (01c
  reads it instead of recomputing), as protection against the value
  drifting if UniProt's underlying data changes over time. Together: 689
  well-calibrated negatives survive now, vs. 140 (wrong median) or 5
  (right median, too-small sample) before.
- Given only one family out of the whole panel needed this, it's
  implemented as a documented one-off (two families.yaml fields on mazG's
  entry), not a general mechanism.

### Screened mrpF/mrpG/gshA/gshB/trkH/ktrB/ktrD for the same fusion bug — none found

Checked whether any of the panel's other documented "structural
negative-pool contamination" families were actually an undeclared fusion
pair like otsA/otsB, using data already on hand (no new fetches needed):
compared each family's own negative-set median against its positive-set
median. The confirmed fusion cases showed the negative median dramatically
larger than the positive one (mrpB ~6.6x, otsB ~2.7x); all seven candidates
here sit within 0.92x–1.06x — mrpF 93/93aa, mrpG 119/121aa, gshA 481/521aa,
gshB 334/317aa, trkH 462/483aa, ktrB 482/454aa, ktrD 482/453aa. None show
the signature. Their documented contamination is most likely the plain
"real orthologs UniProt never assigned a symbol to" pattern from Phase 3,
with no quick fix available — consistent with mrpC's finding above.

### Environment note

Running a real build+benchmark (rather than just the fetch/filter steps)
needed packages missing from the `osmotool` conda environment relative to
`environment.yml`: `trimal`, `wgsim`, `biopython`, `scikit-learn`,
`insilicoseq`. Installed via conda-forge/bioconda into that environment
(all available there; no `pip`/PyPI access was needed). Separately, `mafft`
needs real system temp-directory access that this session's sandboxed
shell blocks by default — commands invoking it need the sandbox disabled
for that step specifically.

### Full v8 rebuild — benchmark validation, a real bug, and a partial revert (`16bf1d5`, `0151ed6`)

Built and benchmarked all 43 families (`releases/v8`) to confirm the
mrpA/mrpB/otsA/otsB/mazG fixes actually move DIAMOND F1/precision, not
just the calibration median as confirmed up to this point.

- **Found and fixed a real, pre-existing bug along the way, unrelated to
  this branch's own work**: the build itself completed cleanly through
  all 43 families, but the benchmark step failed — `osmotool profile`'s
  `DATABASE` argument is an unpacked release *directory* (it finds
  `osmo_refdb.dmnd`, `hmms/osmo_refdb.hmm`, etc. inside it by fixed
  names), while `run_pipeline.sh`/`10_run_benchmark.sh` were passing the
  `.dmnd` *file* path directly — an interface drift between this repo and
  `osmotool` that would have broken every future benchmark run. Fixed by
  passing the release directory itself; confirmed with a single-sample
  test before resuming the full benchmark.
- **Panel-wide (read-volume-weighted)**: essentially flat, as expected
  since only 5 of 43 families changed — DIAMOND F1 0.821→0.820, HMM
  0.684→0.690.
- **Per family**, the picture was mixed, not a clean win:
  - **mazG**: clear win, exactly as targeted — DIAMOND F1 0.855→0.883
    (precision 0.873→0.992, FP 1019→56), HMM F1 0.822→0.854.
  - **otsA**: real improvement — DIAMOND F1 0.655→0.700 (precision
    0.518→0.576), HMM F1 0.579→0.612.
  - **mrpA**: essentially flat — DIAMOND F1 0.714→0.701.
  - **otsB**: regressed — DIAMOND F1 0.829→0.773 (precision
    0.902→0.761), HMM precision 0.839→0.711.
  - **mrpB**: collapsed — DIAMOND F1 0.587→0.272 (precision
    0.888→**0.187**), recall actually rose slightly (0.438→0.498).
- **Root-caused the two regressions, not just reverted them**:
  `08b_calibrate_diamond_cutoffs.py` sets its cutoff from the negative
  set's own score distribution. The fusion-contamination sequences
  removed by this branch's fix, despite being conceptually wrong as
  ground truth, were genuinely domain-similar to these families'
  positives (real shared domain content, just fused to the partner's),
  so they forced a strict calibration threshold. Stripping them out left
  only very dissimilar "easy" negatives that don't constrain the cutoff
  enough — it drifted permissive and let through more false positives
  from elsewhere in the 43-family DIAMOND db (recall rising alongside a
  precision collapse is the signature of a loosened threshold, not a
  worse reference set). Same mechanism confirmed independently on both
  otsB and mrpB, at proportional severity to each one's contamination
  fraction (otsB ~59%, milder regression; mrpB ~68%, the collapse).
- **Partial revert**: removed `fusion_partner`/`fusion_marker_pfam` from
  mrpB and otsB specifically — back to their original `negative_query`,
  no negative-side pre-filter or query-time exclusion. mrpA/otsA's fixes
  are kept (confirmed via live fetch that each family's own
  decontamination runs independently of its partner's declaration, so
  reverting mrpB/otsB doesn't touch mrpA/otsA and vice versa). Accepted
  side effect on mrpB: this also disables its own positive-side
  oversized-candidate check (the code ties both to the same
  declaration) — mrpA's own positive-side check and taxonomic evidence
  are unaffected and still catch most such candidates.

### Revert confirmed on a 4-family subset rebuild; a real mrpA puzzle explained (`a6da7c6`)

Re-ran build+benchmark for just mrpA/mrpB/otsA/otsB (`releases/revert-confirm`)
to confirm the partial revert actually recovers mrpB/otsB rather than
trusting the code-level revert alone.

- **mrpB and otsB fully recovered, both edging past their original v7
  baseline**: mrpB DIAMOND precision 0.187→0.857 (F1 0.272→0.618, vs. v7's
  0.587), otsB precision 0.761→0.936 (F1 0.773→0.843, vs. v7's 0.829).
- **mrpA looked worse in this subset (DIAMOND F1 0.701→0.639) despite its
  own fix being unchanged — root-caused, not left as a mystery**: 3,330 of
  mrpB's 8,600 reverted-negative-set reads (38.7%) score as genuine `mrpA`
  hits, confirmed directly from `mrpB.negative.gene_counts.tsv`. This is
  mechanically correct, not a DIAMOND error: reverting mrpB restored the
  same mrpA+mrpB fusion contamination found earlier in this branch, and
  those sequences really do contain mrpA's own domain content. The
  benchmark's ground truth labels them "mrpB negative" (so a `mrpA` call
  counts as a false positive there), even though the call is sequence-
  content-correct. A side effect of reverting mrpB, not a flaw in mrpA's
  own kept fix.
- Otherwise a clean, apples-to-apples confirmation that each family's own
  decontamination runs independently of its partner's declaration, exactly
  as designed.

### Read-simulation reproducibility fix (`a6da7c6`)

While comparing runs, noticed the same family's total simulated-read count
wasn't even identical between two supposedly-comparable builds. Root
cause: neither `wgsim` (`-S`) nor InSilicoSeq (`--seed`) were ever passed
an explicit seed, so — unlike every other random draw in this pipeline —
the actual simulated reads (counts, sequencing errors, sampled positions)
differed between runs even against byte-identical held-out input
sequences. Fixed: each family/label's simulator call now gets a
deterministic seed drawn from `09_simulate_reads.py`'s own seeded rng.
Confirmed via a clean two-run comparison: byte-identical FASTQ output.
Live UniProt fetches remain a separate, unaddressed source of run-to-run
variation (accession sampling is seeded, but the underlying database can
change between runs done at different times).

### Status at time of writing

### Full `v8` rebuild redone with the partial revert + seed fix in place — final confirmation

The first `v8` rebuild (above) predated the mrpB/otsB partial revert and
the read-simulation seeding fix. Re-ran the complete 43-family build+
benchmark from scratch with both in place, to get one clean, final,
reproducible number for the whole branch's work rather than reasoning
from a subset test and a stale full-panel run.

- **Panel-wide (read-volume-weighted)**: genuine net improvement now,
  not the earlier flat/mixed result — DIAMOND F1 0.821→0.825, HMM
  0.684→0.693.
- **mazG, otsA**: unchanged clean wins (DIAMOND F1 0.855→0.879,
  0.655→0.699).
- **otsB**: fully recovered *and* edges past its v7 baseline in the full
  panel too (DIAMOND F1 0.829→**0.840**) — confirms the revert isn't a
  subset-only effect.
- **mrpA**: actually improved here (DIAMOND F1 0.714→**0.748**, better
  than even the original buggy-fix `v8`'s 0.701) — confirms the
  subset-test regression really was the subset-composition artifact
  diagnosed above (mrpB's contamination dominating a tiny 4-family read
  pool), not a real problem with mrpA's own kept fix at full-panel scale.
- **mrpB**: essentially back to its v7 baseline (DIAMOND F1 0.587→0.569,
  a 0.018 difference) — within normal fetch-to-fetch noise from live
  UniProt data drifting slightly between runs, not a residual issue. The
  revert did what it was supposed to.

This is the number to cite for this branch's net effect: five families
touched, three genuine wins (mazG, otsA, otsB), one improvement that only
showed up at full-panel scale (mrpA), one full recovery to baseline
(mrpB), and a real panel-wide improvement rather than the flat trade-off
the first attempt suggested.

### Status at time of writing

- CD-HIT negatives-clustering fix, extra-positives merge step, the
  mazG fix, the benchmark-path bug fix, the mrpA/otsA fixes (kept), the
  mrpB/otsB partial revert, and the read-simulation seeding fix are all
  **committed** on `cluster-negatives-cdhit`, not yet pushed or opened as
  a PR.
- **Full-panel benchmark validation is done** — the final `v8` rebuild
  (immediately above) confirms every fix and the revert on real 43-family
  numbers, not just the subset test or the pre-revert build. Nothing
  outstanding on the negative-pool contamination work itself.
- Extra-positives merge + negatives-clustering verified end-to-end against
  the four motivating families in a throwaway subset build (see above) —
  confirms the mechanism works on real data, not yet folded into a full
  43-family rebuild (the final `v8` rebuild used `families.yaml` directly,
  without an `extra_sequences/` directory present).
- cspA's positive-length-outlier mismatch is diagnosed and a fix calibrated
  (`max_ratio≈5.0`), but **not implemented** — needs a new per-family
  override field in `01c_check_length_outliers.py`/`families.yaml` that
  doesn't exist yet.
- `docs/FAMILIES_SUMMARY.md` is untracked in the working tree, predates
  this session's work, no action taken.
- Not yet done: pushing `cluster-negatives-cdhit` and opening a PR.

## This branch (`add-refseq-positives`) — RefSeq as a second positive source

Follow-up to the extra-positives merge above. Benchmarking the merged `v8`
build showed the Bakta-study merge alone doesn't close the recall gap it
targeted: reads simulated from the held-out (test-split) study-derived
sequences recall far worse than reads from ordinary UniProt sequences (e.g.
mazG DIAMOND 23.2% vs. 80.7%, trkH DIAMOND 6.5% vs. 66.2%) -- the merged
sequences are genuinely divergent from what the reference already had (the
same reason they survived CD-HIT clustering as non-redundant in the first
place), and divergence is exactly what a single calibrated score threshold
struggles to generalize to.

Researched how Bakta itself annotates these families successfully, for
comparison: its DIAMOND search runs at a much more permissive 80%
coverage/50% identity bar (vs. one calibrated per-family cutoff here), and
its reference corpus (UniRef90/UniRef50/IPS, built from clustering all of
UniProt+RefSeq) is far broader than any single gene-symbol-anchored UniProt
query. That pointed at RefSeq as a way to broaden the *positive* corpus --
a different lever than the already-disproven "fetch more negatives"
(`max_negative_override` on mrpF/mrpG, Phase 1) -- worth testing directly
rather than assuming.

### Feasibility check across 15 families

Confirmed mazG/mscS/trkA/trkH's UniProt positive populations are already
fully exhausted (fetched count == UniProt's live total for all four --
no fetch cap left to raise), so growing them further needs a source outside
UniProt's own gene-symbol curation. Ran a CD-HIT-2D novelty check (RefSeq
sample vs. the existing UniProt+study-merged pool, 90% identity) plus a
manual product-description spot-check, across those four and 11 more
families flagged earlier in this branch's negative-survival ranking:

- **9 families confirmed clean and worth adding**: mazG (41.0% novel, RefSeq
  population 45,441 vs. UniProt's 5,340), mscS (26.4%), trkA (25.2%), murB
  (32.8%, 74,987 vs. 12,332), mscL (42.8%), otsB (65.6%, largest novelty
  rate in the panel), otsA (29.8%), gshB (18.4%), mrpG (76.6%). All showed
  ~94-100% correct product-description annotation on the novel subset --
  no cross-contamination.
- **Skipped for low marginal value (clean but not worth it)**: trkH (4.4%
  novel), ktrB (12.8%, tiny 415-member RefSeq population to begin with),
  ktrD (0% novel -- RefSeq offers nothing this pool doesn't already have).
- **Skipped for gene-symbol collision (real contamination found, not
  hypothetical)**: mrpC -- only 32% of its "novel" RefSeq hits are
  genuinely mrpC (Na+/H+ antiporter subunit C); 45% are "MR/P fimbria
  usher protein MrpC" (a *Proteus* fimbrial gene) and 23% are "Crp/Fnr
  family transcriptional regulator MrpC" (a *Myxococcus* transcription
  factor) -- the bare symbol "MrpC" is shared by three unrelated gene
  families. mrpF -- a smaller-scale version via its own documented PhaF
  alias (PR #7), which also names an unrelated polyhydroxyalkanoate-granule
  protein in RefSeq. mrpB -- "DUF1883 domain-containing protein MrpB"
  confirmed (direct lookup) to be an unrelated small protein (DUF1883 +
  PPC + bacterial SH3-like domains, found in e.g. *C. difficile*), not a
  real mrpB variant. None of the three siblings extended past mrpG.

### Implementation (`pipeline/01e_add_refseq_positives.py`)

New opt-in `families.yaml` field, `refseq_gene_symbols`, set only on the 9
confirmed-clean families -- deliberately not a general mechanism, given the
collision risk found above. New build step 1e (between the extra-positives
merge and CD-HIT clustering) fetches NCBI RefSeq bacterial proteins tagged
with those gene symbols and merges them into the fetched positive set:

- Fetches the full matching UID list first (lightweight -- UIDs only) and
  draws a reproducible random sample from it, rather than trusting
  esearch's own non-randomized default order -- the same class of bias
  01_fetch_refs.py already had to fix for UniProt (issue #4).
- Skips RefSeq entries explicitly marked ", partial" at fetch time (a free
  fragment signal); everything else still goes through the normal
  length-outlier filter downstream.
- Retry-with-backoff on NCBI's eutils calls -- confirmed necessary, not
  speculative: hit a real transient 502 and two "response ended
  prematurely" errors during testing, all recovered cleanly on retry.
- Idempotent re-run (dedup by RefSeq accession), matching 01d's pattern.
- Verified end-to-end in a throwaway subset (`releases/refseq-test`,
  removed after): 7,350 RefSeq sequences merged across all 9 families
  (1,435-1,492 sampled per family from each family's ~1,500-target cap),
  clean sequence content (standard 20-aa alphabet, sane length ranges), no
  errors after the retry fix.

### Full build+benchmark validation, one family at a time (mrpG, otsA, mscS, otsB)

Ran single-family build+benchmark subsets (`make_family_subset.py`) with the
RefSeq merge active, each compared directly against its own `v8` baseline
(same code otherwise, since `v8` predates `01e` entirely) -- the actual test
the sequence-merge-level validation above couldn't answer on its own.

- **mrpG** (chosen as the worst v8 performer, F1 0.541/0.442, and the
  highest RefSeq novelty rate of the 9 at 76.6%): DIAMOND F1 0.541->0.465
  (worse), HMM F1 0.442->0.472 (barely better). Splitting recall by origin
  showed why this one didn't move much either way: RefSeq-origin recall
  wasn't dramatically worse than the rest for either method (DIAMOND 32.7%
  vs 39.3%, HMM 38.2% vs 42.0%) -- mrpG's badly-performing status turned out
  to be its already-documented `pfam_ga_review_needed` negative-pool
  calibration problem (Phase 3), not a positive-pool-narrowness problem, so
  growing the positive pool was the wrong lever for this specific family.
- **otsA** (next-worst cap-limited family without mrpG's calibration flag):
  DIAMOND F1 0.699->0.631 (worse), HMM F1 0.607->0.657 (genuinely better --
  both precision and recall improved). RefSeq-origin recall: DIAMOND 54.2%
  vs 77.8% (real gap), HMM 87.3% vs 86.5% (no gap, explains the clean HMM
  win).
- **mscS**: the one exception -- DIAMOND F1 0.495->0.512 (slightly better),
  HMM F1 0.455->0.505 (clearly better). Even here, HMM's gain came from a
  real recall edge on RefSeq-origin reads (77.8% vs 64.1%) that DIAMOND
  didn't share (57.9% vs 65.9%, still a deficit) -- DIAMOND's improvement
  came despite the dilution, not because RefSeq-origin sequences were
  suddenly easy for it too.
- **otsB** (highest RefSeq novelty rate, 65.6%): DIAMOND F1 0.840->0.717
  (worst regression yet, -0.123), HMM F1 0.662->0.668 (flat/noise).

**Consistent pattern across all 4**: HMM's F1 improved in every case (3
meaningfully, 1 negligibly); DIAMOND's F1 got worse in 3 of 4, including the
largest single regression seen anywhere in this branch's testing (otsB,
-0.123). The mechanism matches the Bakta-merge finding and the earlier
Bakta-methodology research: profile-based matching (HMM) tolerates the
added divergent sequences; identity-based best-hit search (DIAMOND) mostly
doesn't.

### Per-method reference split: full merge for HMM, UniProt-only for DIAMOND (`08_build_diamond_db.sh`)

Direct response to the pattern above, proposed and confirmed rather than
assumed: since HMM and DIAMOND consistently "need different things," build
each from a different input instead of forcing one merged pool to serve
both.

- `08_build_diamond_db.sh` now excludes `_study`/`_refseq`-tagged sequences
  from the DIAMOND reference specifically -- `positive.train.faa` itself is
  untouched (04_align_trim.sh already consumed the full file for HMM's
  alignment before this step runs), so nothing upstream needs to change.
  Extended to also exclude `01d`'s `_study` tag, not just `01e`'s `_refseq`
  one -- the same mechanism applies there (confirmed earlier: Bakta-origin
  recall for DIAMOND was even worse than RefSeq-origin's, e.g. mazG 23.2%
  vs 80.7%), even though the request that prompted this was RefSeq-specific.
- Negatives are untouched: there's no RefSeq/study-equivalent negative
  source (`01d`/`01e` only ever touch positives), so both methods still
  share the same UniProt-only negative pool -- nothing to split there yet.
- Implemented as a small `awk` filter (drop whole records by tag, keep
  everything else) rather than a new pipeline step, since `03`/`04` already
  read the unfiltered file correctly and only DIAMOND's own db-building
  step needed to diverge. Verified directly against real `v8` data
  (mazG's 2,629-sequence train set, 134 `_study`-tagged): filtered output
  is exactly the 2,495 non-`_study` records, byte-identical to the
  originals, nothing else disturbed.

### Full 43-family `refseq-split-baseline` rebuild -- panel-wide validation

Built and benchmarked all 43 families (`releases/refseq-split-baseline`)
against `v8-prerelease-backup` (the previous local build at the time, never
archived/published -- see the full `v8` rebuild section later in this file
for how it was eventually superseded), the same "validate the whole branch
before merging" discipline this project used for its own `v7` rebuild --
the single-family tests above show the mechanism works, but only a
full-panel build confirms it at the scale this will actually ship at.

- **Panel-wide (read-volume-weighted)**: essentially flat, as expected --
  DIAMOND F1 0.825->0.827, HMM F1 0.693->0.693. This branch's changes only
  touch 9 of 43 families, so a flat panel-wide number isn't a null result,
  it's the correct outcome when most of the panel is untouched.
- **The 9 RefSeq-enabled families, isolated** (the actual test): DIAMOND F1
  0.854->0.858 (+0.003), HMM F1 0.682->0.683 (+0.001), both combined
  read-volume-weighted across just these 9. Per-family, DIAMOND improved or
  stayed flat in all 9 (mazG +0.014, mscS +0.035, trkA +0.050, murB -0.001,
  mscL +0.009, otsB -0.003, otsA +0.003, gshB -0.001, mrpG +0.030) -- no
  regressions at all, a real change from the *unsplit* single-family tests
  above where otsA/otsB/mrpG all regressed (up to -0.123 for otsB). That
  regression recovery is the actual confirmation the DIAMOND/HMM split
  works, not just a plausible mechanism. HMM stayed mostly positive too (6
  of 9 improved, murB -0.019 the largest dip, otherwise noise-level).
- **9 other (non-RefSeq-enabled) families moved by more than 0.03 F1** in
  one direction or the other on one or both methods (ktrD, opuCB, opuBA,
  mrpC, opuCC, mrpB, ktrA, opuAA, opuCA, opuBB) -- none of these declare
  `refseq_gene_symbols` or have an `extra_sequences/` file, so nothing in
  this branch touches them directly. Consistent with this project's own
  documented finding (Phase 2's numbered-paralog sweep, `v7` rebuild
  notes): a full-panel build shifts the combined DIAMOND/HMM database's
  composition for every family, not just the ones a change directly
  targets, plus ordinary live-UniProt-data drift between fetches done on
  different days. Not chased further -- same "document, don't chase"
  discipline used throughout this project's history for unexplained
  full-panel drift below the scale of a real regression.

### Reproducibility audit: broken provenance, environment drift, and a real murB fix found along the way

Prompted by "this feels a bit all over the place" -- a fair read of a
branch that had accumulated a live-UniProt fetch, a live-NCBI fetch, an
ad-hoc hand-patched conda env, and several single-family throwaway builds.
Checked what was actually broken rather than just reorganizing.

- **UniProt release tracking was silently broken.** `get_uniprot_release()`
  hit `rest.uniprot.org/utils/release`, which 404s (confirmed directly) --
  every `manifest.tsv` row across `v7`/`v8-prerelease-backup`/`refseq-split-baseline` recorded `unknown` instead
  of the real release, defeating the field's whole purpose. Fixed to read
  the `X-UniProt-Release` response header off an ordinary search request
  instead (present even on the cheapest possible query, `size=0`) --
  verified live: returns `2026_02`.
- **RefSeq fetches had no provenance at all.** `01e`'s manifest didn't even
  have a fetch-date column. Added `date_fetched`, the practical equivalent
  of UniProt's release field given NCBI has no discrete RefSeq release
  number.
- **The environment used for every benchmark this branch ran was not the
  one this repo documents.** Everything (mrpG/otsA/mscS/otsB, the full
  `refseq-split-baseline` rebuild, the murB test below) ran through a pre-existing, hand-patched
  `osmotool` conda env, not a clean build from `environment.yml`. Built and
  verified the actual Docker image for the first time this session:
  `mafft` 7.526, `trimAl` 1.5.rev1, HMMER 3.4, DIAMOND 2.2.4, CD-HIT 4.8.1,
  `wgsim`, full Python stack, and `osmotool` all present and working --
  `pip show osmotool` confirms the exact pinned commit (`0.1.dev3+g4cbc3ba8d`
  matches the Dockerfile's `@4cbc3ba`). **Found a real discrepancy in the
  process**: the ad-hoc env's `osmotool` was a *different* commit
  (`0.3.1.dev2+gf1465475d.d20260727`, not `4cbc3ba`) -- every benchmark
  number produced on this branch so far used an unpinned, drifted build,
  not the one the project actually documents and pins for reproducibility.
  Numbers are still internally consistent (compared against each other and
  against `v8-prerelease-backup`, built the same way), but a future full
  rebuild through Docker is the one to treat as authoritative, not
  `refseq-split-baseline` as currently built.
- **Added `.dockerignore`** (didn't exist before): the Docker build context
  was transferring all of `releases/` -- 11GB down to ~16MB, unrelated to
  correctness but a real drag on ever actually using Docker day-to-day.

### murB: fixed for real, found while investigating the reproducibility audit above

Re-examining murB's `insufficient_negative_data` status (the worst in the
43-family panel, see the survival-rate ranking earlier in this branch)
surfaced that its negative anchor, PF02873 (MurB_C, the catalytic
C-terminal domain), is *too* MurB-specific to serve as a negative pool at
all -- 41 domain architectures, essentially gene-specific -- so
`xref:pfam-PF02873 NOT gene:murB` wasn't selecting confusable paralogs, it
was selecting real MurB orthologs UniProt never got around to curating a
gene symbol for (confirmed: 53 total UniProt candidates, 75% flagged by
01b as likely mislabeled true positives, 13 left standing, hence the
`insufficient_negative_data` flag). The same narrow-domain pattern used
elsewhere in this file (proP, gshB) doesn't fail this way because those
genes have real distinct paralogs sharing their narrow domain; murB, a
near-universal single-function housekeeping enzyme, doesn't.

- **Tested rather than assumed**: switched `negative_query`/`negative_pfam`
  to PF01565 (FAD_binding_4, the N-terminal domain MurB shares with a
  broad class of unrelated FAD-linked oxidoreductases) and ran a full
  single-family build+benchmark against `refseq-split-baseline`.
- **Calibration**: `insufficient_negative_data` (13 negatives, no workable
  cutoff) -> `clean_separation`, F1=1.000, cutoff=34.70, 61 usable
  negatives.
- **Real detection improvement, not just a calibration-status fix**:
  DIAMOND F1 0.936->0.941, HMM F1 0.705->**0.736** (recall 0.545->0.582,
  precision unchanged at ~1.0 for both methods -- a genuine gain on both
  axes, not a tradeoff).
- Kept anyway despite PF01565 being the "broad, promiscuous fold" pattern
  this file usually avoids (ectA/ectB/galE): every real MurB ortholog still
  carries PF02873 too, so 01b's purity filter still catches true positives
  pulled in under the broader anchor -- the promiscuity that would be a
  contamination risk elsewhere is exactly what supplies murB with negatives
  it never had access to before.

### osmotool Dockerfile pin was the stale side, not this branch's ad-hoc env

Follow-up on the "open item" above: checked the actual osmotool git history
(local checkout one directory up from this repo) instead of just flagging
the discrepancy and moving on.

- The Dockerfile's pin (`4cbc3ba`) was ~25 commits behind osmotool's
  current `main`. The ad-hoc env used for every benchmark on this branch
  (`f1465475d`) was only 2 commits behind current HEAD -- i.e. it was the
  Dockerfile pin that had drifted stale, not this branch's testing
  environment.
- One of those 25 commits (`c097a43`) fixed `quantifier.KNOWN_FAMILIES`
  from a hardcoded ~15-family list to the full v7 43-family panel --
  **mrpG, gshB, and trkA (this branch's own RefSeq/split test subjects)
  weren't in the old pin's known-family list at all.** A Docker build from
  the pre-bump Dockerfile would not have handled several of the families
  this branch actually validated.
- Bumped the Dockerfile's pin to `2826ebc` (current osmotool `main`,
  confirmed matching `origin/main`) and rebuilt. Verified: `osmotool
  --version` now correctly reports `0.4.0` (previously fell back to "see
  pyproject.toml" -- also fixed upstream in this commit range, not
  something broken in this repo), and the CLI's own `--help` no longer
  hardcodes the stale 15-family description. Rebuild was fast (~12s vs.
  the initial ~500s) confirming `.dockerignore` works as intended on a
  cache-hit build.

Net correction to the earlier framing: this branch's benchmark numbers
(mrpG/otsA/mscS/otsB, the full `refseq-split-baseline` rebuild, murB's
PF01565 test) were already run against an environment close to current osmotool, not a
drifted/wrong one -- the Dockerfile just hadn't caught up yet. No need to
re-run any of this branch's validation; the Docker image is now the one
that matches what was actually tested, not the other way around.

### mrpE: catastrophic F1 root-caused as a self-defeating benchmark, not a detection problem

Investigated as the worst-performing family still in default `profile` scope
(`refseq-split-baseline` `results/metrics/summary.tsv`: DIAMOND F1 0.262, HMM F1 0.196,
both driven by huge false-positive counts despite `qc_scorecard.tsv` showing
`hmm_status=pfam_ga_review_needed`, the same "structural, deferred to
Pfam's GA cutoff, considered fine" status already validated for mrpB/gshB).
That framing turned out to only justify the calibration-status flag, not
the real detection performance.

- **Root cause, confirmed live against UniProt, not assumed**: PF01899
  ("MNHE" in Pfam's own naming) has no Pfam clan or InterPro overlap
  (`set_info`/`overlaps_with` both null via the InterPro API) -- unlike
  murB's PF02873, there's no broader shared fold to re-anchor negatives on.
  A 500-entry live sample of the old negative pool (PF01899 minus
  gene:mrpE*, 9,839 total members vs. only 569 with a curated mrpE/mnhE
  symbol) showed ~99% are genuine MrpE/MnhE orthologs under a bare locus
  tag ("Na+/H+ antiporter subunit E", "Cation:proton antiporter", etc.) --
  the domain is essentially diagnostic for the gene, so the standard
  "same domain, no gene symbol" negative-pool recipe used everywhere else
  in this panel selects mislabeled true positives here, not hard
  negatives.
- **Confirmed via isolated single-family build+benchmark**
  (`make_family_subset.py`, same code both sides): swapping to a random,
  domain-unrestricted bacterial background (`taxonomy_id:2 NOT
  xref:pfam-PF01899`) dropped false positives to **zero** for both DIAMOND
  and HMM (precision 1.0/1.0) -- mrpE was never hard to detect; the old
  benchmark was measuring the negative pool's own label noise, not the
  model.
- **Recall gap addressed too**: removing `pfam_model: PF01899` (custom-
  built HMM, locally F1-calibrated instead of trusting Pfam's raw
  full-length-tuned GA cutoff) recovered real recall on top of the
  precision fix -- mrpE is a short protein (~150-250aa), so short
  simulated reads only cover a fragment of the domain and often legitimately
  scored below Pfam's 27.0-bit GA line. Local calibration (157.2 bits on
  whole-protein scoring) recovers more of them.
- **Combined result**: DIAMOND F1 0.239->0.75, HMM F1 0.19->0.704 (both
  isolated-build numbers, directly comparable pre/post since only
  `negative_query`/`pfam_model` changed). Adopted in `families.yaml`; see
  mrpE's entry for the full writeup, including the one known gap (PhaE,
  the sole real close paralog, is itself Pfam-integrated into PF01899 so
  it's excluded from the new negative pool same as everything else under
  the domain -- untested against that one specific confusable case).
- **Same mechanism confirmed present in mrpB and mrpF** via live UniProt
  sampling of their own negative pools (PF04039, PF04066): ~9,000-9,800
  candidates each, virtually all genuine MrpB/MrpF orthologs under a bare
  locus tag ("Monovalent cation/H+ antiporter subunit A/B/F", etc.), no
  real diversity. mrpG wasn't separately sampled but shares the same
  `pfam_model` + `pfam_ga_review_needed` shape. gshB, by contrast, looks
  genuinely different on inspection: its negative pool is small (246
  candidates, matching `qc_scorecard.tsv`) but shows real minority
  diversity (ATP-grasp domain proteins, a RimK-like ribosomal-protein-
  modification enzyme) alongside the majority mislabeled-gshB
  contamination -- not the same "domain is essentially the gene"
  situation, not redesigned. See the mrpB/mrpF/mrpG section below for how
  those three were actually fixed and validated.

### mrpB, mrpF, mrpG: same redesign as mrpE, validated as a group instead of in isolation

mrpE's isolated single-family test methodology (above) deliberately
controls for the "cross-family competition changes the numbers" confound
found earlier on ectB -- but it has its own blind spot, and mrpB's own
history already proved it's not hypothetical: mrpB's `families.yaml` entry
documents an earlier fix (removing fusion-contaminated sequences from its
negative pool, a much smaller decontamination than the redesign here) that
was tested via a full `v8` panel rebuild and caused DIAMOND precision to
collapse (0.888->0.187) -- `08b_calibrate_diamond_cutoffs.py` sets its
cutoff from the negative set's own score distribution, so "easier"
negatives calibrated a more permissive threshold that then admitted false
positives from *other* families in the full panel. An isolated
single-family test cannot detect that mechanism at all, since there's no
other family present for a false positive to come from -- which meant
mrpE's own fix (already adopted above) was validated against the wrong
kind of test for this specific risk.

- **Test design**: a 7-family subset (`make_family_subset.py --only
  mrpA,mrpB,mrpC,mrpD,mrpE,mrpF,mrpG`), built twice -- once with
  everything as currently committed (mrpE already fixed, mrpB/mrpF/mrpG
  still original), once with mrpB/mrpF/mrpG *also* redesigned the same
  way as mrpE (random background negative pool, `pfam_model` removed).
  mrpA/mrpC/mrpD kept unchanged in both builds specifically to provide
  real, biologically-related (same Mrp/Mnh complex) competing sequences
  in the DIAMOND db -- a sharper, cheaper probe for the specific
  calibration-drift risk than either total isolation or a full 90-minute
  43-family rebuild.
- **Result: the calibration-drift risk did not recur.** mrpB/mrpF/mrpG
  all went to exactly 0 false positives on both methods (mrpB DIAMOND
  19->0, HMM 718->0; mrpF DIAMOND 704->0, HMM 819->0; mrpG DIAMOND
  765->0, HMM 745->0), with large genuine F1 gains across all three
  (mrpB 0.649->0.675 DIAMOND / 0.248->0.692 HMM; mrpF 0.370->0.718 /
  0.273->0.743; mrpG 0.611->0.712 / 0.496->0.614). The unchanged sibling
  families showed no false-positive inflation: mrpA's numbers were
  identical between the two runs, mrpC/mrpD moved by under 0.04 F1 --
  matching this project's own documented "ordinary full-panel
  database-composition noise" (Phase 2 numbered-paralog sweep, `v7`
  notes), not the >0.4-F1 collapse pattern the earlier fusion-fix
  regression produced. Plausible reason the risk didn't recur here:
  mrpA/C/D are different Pfam domains entirely (PF00361, PF00420 vs.
  PF04039/PF04066/PF03334) with no real sequence homology to
  mrpB/F/G for a loosened cutoff to accidentally admit, unlike the
  fusion case, where the removed content was genuine shared PF04039
  sequence that had been anchoring the old threshold.
- **mrpE re-validated as a side effect**: this same 7-family test also
  exercises mrpE (previously isolation-only), with real mrpA/mrpC/mrpD
  competition present. Held up cleanly (F1 0.708->0.716 DIAMOND,
  0.69->0.727 HMM across the two 7-family runs) -- the isolation-only
  validation gap flagged above is now closed.
- Adopted in `families.yaml` for all three (mrpB, mrpF, mrpG); see each
  family's own entry for the full writeup. mrpG's redesign wasn't backed
  by mrpB/mrpF's volume of live-UniProt-sampling evidence going in (a
  reasonable bet based on its identical `pfam_model` +
  `pfam_ga_review_needed` shape, not independently confirmed the same
  way) -- but the 7-family benchmark result validates the outcome
  directly regardless.
- gshB's negative pool not touched -- confirmed structurally different
  (see above), the mrp-style redesign doesn't apply. Its `pfam_model` was
  a separate, real problem though -- see below.

### gshB: pfam_model removal recovers the biggest single-family F1 win on this branch

Panel re-ranked after the murB/mrpB/mrpE/mrpF/mrpG fixes above to find the
next priority. gshB stood out with a distinctive profile unlike any of the
mrp genes: HMM precision was already excellent (0.968) -- confirming its
negative pool (63% purity-flagged, the worst in the panel by that raw
number) was never actually the problem, consistent with the real minority
diversity found in it above -- but HMM recall was catastrophic (0.307) on
a large positive pool (7,756), ruling out data-thinness as an explanation
too.

- **Root cause**: gshB uses `pfam_model: PF02951`, the same setup already
  found to hurt mrpE's recall. gshB is a ~310aa protein; Pfam's GA cutoff
  is calibrated for full-length curated-sequence matches, not the short
  fragments 6-frame-translated simulated reads produce, so real positive
  reads were legitimately scoring below it. The reasoning that originally
  justified keeping `pfam_model` here ("a contaminated pool couldn't
  produce a reliable local calibration anyway, so deferring to Pfam's GA
  cutoff is the reliable path") is the identical logic already disproven
  on mrpE -- it validated the calibration-status flag, not the real F1.
- **Tested as a 4-family subset** (gshA, gshB, gshF, gor via
  `make_family_subset.py`), only gshB's `pfam_model` removed, siblings
  left unchanged as a cross-family check -- none share PF02951 with gshB,
  so little competition risk was expected going in, and none appeared:
  gshA/gshF/gor's numbers moved by single digits (noise) between the two
  runs, both before and after. DIAMOND unaffected in all four families
  (`pfam_model` only touches the HMM path).
- **Result**: HMM recall 0.307->0.827, precision 0.968->0.942 (small,
  acceptable cost), F1 0.466->0.880 -- the largest single-family F1 gain
  found on this branch, bigger than mrpE's own version of the same fix
  (0.19->0.704, which combined a negative-pool redesign with the
  `pfam_model` removal; gshB got most of its win from `pfam_model` alone).
  Adopted in `families.yaml`; negative_query and negative_pfam unchanged.

### opuBA: paralog best-hit competition root-caused; RefSeq expansion tried and reverted

Panel re-ranked again after gshB. opuBA stood out with yet another distinct
profile: HMM/DIAMOND precision already perfect (1.0/1.0), recall
catastrophic (0.099/0.29) -- ruling out both the mrp-style negative-pool
mechanism and the gshB-style `pfam_model` mechanism (opuBA uses neither).

- **Root cause, traced directly through `gene_counts.tsv`/
  `hmmscan.tblout`** rather than assumed: `11_compute_metrics.py`'s
  `best_hit_per_read()` assigns each read to whichever family scores
  highest across the *entire* combined database, with no cutoff involved
  in that count. Checked where opuBA's own true-positive reads actually
  go: the majority win best-hit against **opuCA's** model instead of
  opuBA's own (HMM: 140/230 hit reads to opuCA, 58 to opuAA, only 32 to
  opuBA; DIAMOND shows the same skew). Same category of problem as
  opuBC/opuAC (close-paralog competition) -- but unlike opuBC, no
  `decoy_from_negatives` setting caused it; opuAA/opuBA/opuCA are
  ordinary, always-co-present families, so there's no config to revert.
  opuBA's own UniProt-curated pool (157) is roughly half opuAA's (325)
  and opuCA's (358), a plausible reason it loses the competition more.
- **RefSeq expansion attempted** (same mechanism as 9 already-enabled
  families), verified with the established discipline first: a 500-entry
  live-NCBI sample showed 56.9% novelty at 90% identity (healthy) and a
  real but minor collision (4.8% explicitly titled "...ProV", a
  different gene) -- small enough to handle with a new, narrowly-scoped
  `refseq_exclude_products` filter added to `01e_add_refseq_positives.py`
  (substring-matches a RefSeq entry's product description, skips it at
  fetch time) rather than excluding the family outright the way
  mrpC/mrpF were for their own, larger collisions.
- **Verification sample turned out to be built from the wrong query,
  though** -- caught only after actually running it: `01e`'s own
  `build_query()` restricts to `srcdb_refseq[Properties]` (NCBI's curated
  non-redundant subset), matching only 236 entries for opuBA, not the
  ~2,500 the broader verification query found. Real fetch: 233 sequences
  appended, but CD-HIT clustering (90% identity, the same step every
  family's pool goes through) collapsed 232 of them into existing
  clusters -- only 1 was genuinely novel. The curated RefSeq subset
  already overlaps almost entirely with UniProt's own opuBA population;
  the broader verification population looked more novel specifically
  because it included redundant/less-curated entries CD-HIT discards
  regardless.
- **Result** (3-family opuAA/opuBA/opuCA subset build+benchmark,
  `make_family_subset.py`): DIAMOND flat (F1 0.459->0.463, one extra
  training sequence), **HMM regressed** (F1 0.289->0.167) -- consistent
  with a single added sequence perturbing the alignment/model build as
  noise, not supplying real signal. **Reverted** -- opuBA's `families.yaml`
  entry back to its original queries, with the full investigation
  documented there. The `refseq_exclude_products` mechanism itself is
  kept in `01e_add_refseq_positives.py` (generic, tested, currently
  unused by any family) for the next case that needs it, same reasoning
  the opuBC decoy-dedup fix was kept in `01_fetch_refs.py` after its own
  revert.
- **Lesson for next time**: verify RefSeq novelty/collision against
  `01e`'s own `build_query()` output directly, not an approximation of
  it -- the `srcdb_refseq[Properties]` restriction materially changes
  both population size and its overlap with UniProt.
- opuBA's real problem (paralog best-hit competition) remains unsolved,
  same open-question status as opuBC/opuAC.

### cspA: last remaining pfam_model family, small confirmed win

Audited the panel for any other family still using `pfam_model` after the
mrpE/gshB fixes above -- only cspA. Checked rather than assumed it would
behave the same way: precision already perfect (1.0/1.0 both methods),
recall showing the same shape of gap (HMM 0.627 vs. DIAMOND 0.681) as
mrpE/gshB had, and `qc_scorecard.tsv` showing the cleanest possible
starting point for this fix (`n_negative_scored=0`, zero overlap between
cspA's negative pool and its positives -- no redesign needed, just the
cutoff source).

- Isolated single-family build+benchmark (`make_family_subset.py`,
  `pfam_model` removed, `negative_query` unchanged) confirmed a real but
  modest gain: HMM F1 0.771->0.783 (recall 0.627->0.643), precision
  unchanged. Adopted -- no downside found.
- Notably smaller than mrpE's or especially gshB's version of the same
  fix. Plausible reason: cspA's positive set is deliberately broad by
  design (captures every csp paralog across all of Bacteria, not a single
  ortholog group, per the family's own Task 1 spec), so the custom-built
  HMM ends up close to Pfam's own long-established, well-curated CSD
  model anyway -- there wasn't much slack between the two cutoff sources
  to recover, unlike mrpE/gshB's single-ortholog-group models.
- `pfam_model` is now unset for all 43 families -- this lever is fully
  exploited across the panel, nothing left to audit here.

### mrpA/mrpD: HMM underperformance root-caused, a genuine mixed problem (not yet fixed)

Investigated why HMM trails DIAMOND by a wide margin for both families
(mrpA: HMM F1 0.382 vs. DIAMOND 0.736; mrpD: HMM F1 0.428 vs. DIAMOND
0.64) -- distinct from every fix above, confirmed by checking rather than
assuming it was the same mechanism.

- Best-hit competition is NOT the driver here (unlike opuBA): mrpA/mrpD
  correctly win ~94% of their own true-positive reads' best-hit calls.
- Traced the false positives directly (cross-referencing every other
  family's own `hmmscan.tblout` for hits landing on mrpA's/mrpD's model):
  they come overwhelmingly from **each other's own negative sets**
  (mrpA's FPs: 5,078 from mrpD.negative, 4,780 from mrpB.negative;
  mrpD's FPs: 6,593 from mrpA.negative, 1,965 from mrpB.negative), not
  from unrelated families scattered across the panel. The mrpB
  contribution is likely stale -- that `refseq-split-baseline` data predates this branch's
  own mrpB fix (mrpB's old negative pool was ~68% genuine mrpA+mrpB
  fusion sequences, which would legitimately score well against mrpA's
  model; not re-verified with a fresh build).
- A 200-entry live UniProt sample of the shared PF00361 negative pool
  (mrpA/mrpD's own domain) shows this is a genuine **mix**, unlike every
  fix above: ~56% are real, different, legitimately-hard-negative
  proteins (NADH-quinone oxidoreductase subunits L/M/N from Complex I,
  and DabB, both structurally related via a shared broad fold but
  functionally distinct -- exactly the "generic Complex I NuoL/M/N-type
  subunits" caution already written into mrpA's own family description),
  ~15% are genuinely mislabeled mrpA/mrpD orthologs under bare locus tags
  (the same structural-contamination pattern already fixed elsewhere),
  and the rest ambiguous from title alone.
- **Not fixed yet, deliberately**: a full random-background swap (the
  mrpB/E/F/G playbook) would work for the mislabeled-positive ~15% but
  would also discard the legitimate ~56% Nuo/DabB hard-negative content
  that mrpB/E/F/G's negative pools never had -- real risk of trading a
  precision win for a specificity loss against genuinely confusable
  Complex I subunits in real samples, unlike every prior fix on this
  branch. A more surgical fix (exclude only the specific
  mislabeled-positive product-description pattern from each other's
  negative pools, keep the Nuo/DabB content) was flagged as the more
  promising untried idea -- tried next (below), and it didn't work.

### mrpA/mrpD: surgical exclusion tried, made both methods worse -- reverted

Followed up on the surgical-exclusion idea flagged above, using the same
methodology just proven out on mscS.

- Built and live-verified an exclusion query targeting only the confirmed
  mislabeled-positive pattern (`NOT (protein_name:antiporter AND
  (protein_name:"subunit A" OR protein_name:"subunit D" OR
  protein_name:MnhA OR protein_name:MnhD))`) -- a 200-entry check of what
  it actually matched came back almost entirely genuine mislabeled mrpA/
  mrpD content (various subunit A/D and MnhA/MnhD phrasings, plus CPA3
  family classification), no legitimate Nuo-only entries caught by
  mistake. ~18.5% of the shared PF00361 pool excluded (13,174/71,137).
- Tested directly on mrpA's and mrpD's real `negative_query` (not a
  calibration-only side channel like mscS's `hmm_negative_query` -- the
  false positives here were confirmed to be real best-hit-competition
  losses, so a real fix needed to move the actual reads/model, and
  `hmm_negative_query` wouldn't have been the right tool for that).
  7-family mrpA-G subset build (`make_family_subset.py`), baseline vs.
  surgical.
- **Result: worse across the board**, both families, both methods --
  mrpA DIAMOND F1 0.695->0.666 (fp 1048->1228), mrpA HMM F1 0.383->0.359
  (fp 2980->3361), mrpD DIAMOND F1 0.629->0.601 (fp 1739->1924), mrpD HMM
  F1 0.419->0.386 (fp 3364->3657). False positives went UP, not down, in
  every row.
- **Why, most likely**: unlike mrpB/mrpE/mrpF/mrpG's full random-
  background swap -- where ~95-99% of the pool was contamination, so
  replacing all of it gave calibration an unambiguous, clean gap to
  anchor on -- this pool was already a genuine mix with substantial
  (~67%) legitimate hard-negative content. Removing only the highest-
  scoring, most positive-like subset (the mislabeled ~18.5%) while
  leaving the more distant Nuo/DabB majority in place plausibly let
  DIAMOND/HMM's score-distribution-based calibration drift toward a more
  permissive threshold fit to the now-easier remaining pool -- the same
  calibration-drift mechanism already seen on mrpB's fusion-fix history
  and mscS's own surgical test, but here hurting both methods at once
  instead of trading one for the other.
- **Not adopted.** Documented directly in mrpA's `families.yaml` entry so
  this isn't retried blindly. mrpA/mrpD's HMM underperformance remains
  genuinely open -- the lesson generalizes: partial/surgical cleaning of
  an already-mixed negative pool is not a smaller-scale version of the
  full-replacement fix that worked on near-totally-contaminated pools;
  it's a different, apparently unfavorable trade.

### mscS: surgical negative-pool exclusion, and the per-method-cutoff mechanism it uncovered

Investigated the same way as mrpA/mrpD above -- traced false positives
(negligible cross-panel contamination, confirming they come from within
mscS's own negative pool) and sampled it live: a genuine mix of real named
paralogs (kefA, ybdG, ykuT) and a large bare-locus-tag population whose
product description is literally "Mechanosensitive ion channel protein
MscS" -- mislabeled positives.

- **Surgical exclusion query** built and tested: `xref:pfam-PF00924 NOT
  gene:mscS* AND (protein_name:KefA OR protein_name:YbdG OR
  protein_name:YkuT OR NOT protein_name:MscS)` -- keeps the named
  paralogs, drops the bare-tag entries (54,533 -> 2,757 candidates).
- **Full swap first** (both DIAMOND and HMM calibrated + benchmarked on
  the surgical pool): HMM improved (F1 0.481->0.546) but **DIAMOND
  regressed** (F1 0.546->0.5) -- the same calibration-drift mechanism
  already documented on mrpB's fusion-fix history recurring in a new
  place: `08b_calibrate_diamond_cutoffs.py` sets its cutoff from the
  negative set's own distribution, and removing the (conceptually wrong
  but score-similar) bare-tag entries loosened it.
- **New mechanism built to avoid that trade**: `hmm_negative_query`, an
  opt-in families.yaml field (implemented in `01_fetch_refs.py` +
  `05_build_hmms.sh`) that lets a family's HMM calibration draw from a
  different negative pool than DIAMOND's -- the negative-side mirror of
  `08_build_diamond_db.sh`'s existing DIAMOND-specific positive-side split
  (`_study`/`_refseq` exclusion). Set on mscS to the surgical query above.
- **Verified the deployed mechanism directly, not assumed** -- and found
  it doesn't do what was expected: re-tested after wiring it in, result
  was byte-identical to the unfixed baseline. Root cause: `11_compute_
  metrics.py`'s summary.tsv (the metric every F1 number in this file
  comes from) is pure best-hit-per-read competition on raw hmmscan bit
  scores and never applies the calibrated GA cutoff at all (confirmed by
  reading `load_hmm_calls`/`best_hit_per_read`/`label_reads` directly).
  `hmm_negative_query` only feeds the GA-cutoff calibration, so it cannot
  move this metric for a family whose model and benchmark reads are
  otherwise unchanged.
- **Checked what production actually consumes** before deciding whether
  to keep it: `build_profile_cascade_config()`'s own docstring confirms
  osmotool's `profile`-mode DIAMOND+HMM cascade uses HMM's short-read-
  swept `best_threshold_summary.tsv` value, explicitly NOT the GA cutoff
  ("these are short reads, not full-length ORFs") -- so `profile` mode is
  provably unaffected by this fix either way. `annotate` mode, by
  contrast, does use the GA cutoff directly, on full-length ORFs -- the
  same data type this calibration actually scores. There, the fix is
  real: calibration-time whole-protein separation (`f1_at_cutoff` in
  `cutoff_manifest.tsv`) went from 0.697 to 0.815, cutoff shifted
  221.9->214.1 bits.
- **Decision: kept**, for `annotate` mode specifically -- a correctly-
  targeted, low-risk data-quality fix (removes genuine mislabeling from
  what HMM calibrates against) with no effect on `profile` mode either
  way. Not independently benchmark-verified for `annotate` mode's real
  accuracy, since this pipeline has no whole-ORF-level benchmark the way
  it has one for short reads -- flagged honestly in mscS's own
  `families.yaml` entry rather than overstating it as a measured win.
- **Reusable takeaway for the rest of this panel**: `hmm_negative_query`
  now exists as a real, tested mechanism for the next family that needs
  DIAMOND and HMM to disagree on what a hard negative is -- but it should
  only be reached for with a clear-eyed understanding that it changes
  `annotate`-mode behavior, not this repo's own short-read benchmark
  numbers or `profile`-mode production behavior.

### opuBB: fourth confirmed instance of the opuBC/opuAC/opuBA close-paralog problem

Final panel-audit check before considering the branch release-ready --
opuBB was the one remaining family with an unexamined "good precision,
poor recall" profile (DIAMOND 0.921/0.257) matching opuBA's own signature
before its root cause was found.

- Traced directly (`gene_counts.tsv`/`hmmscan.tblout`, not assumed): the
  majority of opuBB's own true-positive reads win best-hit against
  **opuCB's** model instead of its own (DIAMOND 62 vs. 35.5; HMM 119 vs.
  71) -- the identical close-paralog best-hit-competition mechanism
  already root-caused on opuBC/opuAC/opuBA, just in the permease-subunit
  trio (opuAB/opuBB/opuCB, PF00528) instead of the ATPase one
  (opuAA/opuBA/opuCA, PF00571).
- Same population pattern too: opuBB's UniProt-curated pool (187) is the
  thinnest of its trio (opuAB 342, opuCB 256) -- opuAB itself performs
  fine (F1 0.82-0.88), consistent with thin-pool competitive loss being
  the driver rather than a domain-wide problem.
- RefSeq expansion not attempted -- checked the curated population size
  first given opuBA's own attempt already failed from near-total
  redundancy with UniProt after clustering: opuBB's curated RefSeq
  population (141) is smaller than opuBA's was (236), making the same
  outcome likely enough not to spend a full build+benchmark test
  confirming it.
- Documented in opuBB's own `families.yaml` entry. Same open-question
  status as opuBC/opuAC/opuBA -- no fix available with tools tried so
  far. With this check done, every family flagged during this session's
  full-panel re-ranking has now been either fixed or root-caused and
  documented as a genuine dead end.

### Full 43-family `v8` rebuild -- panel-wide validation of every fix on this branch

Built and benchmarked the full panel (`releases/v8`) to confirm the 8
fixes above hold up at real full-panel scale, not just in the isolated/
small-group subset builds each was validated in individually -- the same
"validate the whole branch before shipping" discipline this project used
for `v7`/`refseq-split-baseline`. Named `v8` since the previous local `v8` build (from an
earlier session, `cluster-negatives-cdhit` branch) was never archived/
published (no `v8.tar.gz`, unlike `v5`/`v7`) -- moved aside to
`releases/v8-prerelease-backup` rather than deleted, in case it's still
wanted.

- **All 8 fixed families held up cleanly**, several with dramatic gains
  that match (and in some cases modestly exceed) their isolated-test
  numbers: mrpB HMM F1 0.249->0.779 (fp 713->0), mrpE HMM F1
  0.196->0.717 (fp 2311->0), mrpF HMM F1 0.271->0.718 (fp 790->0), mrpG
  HMM F1 0.484->0.619 (fp 758->0), gshB HMM F1 0.467->0.878 (fp mostly
  unchanged, precision held at 0.941), murB HMM F1 0.705->0.738, cspA
  HMM F1 0.756->0.789, mscS DIAMOND F1 0.53->0.541 / HMM F1
  0.465->0.501. Precision stayed at or near 1.0 for the mrp
  genes/murB/cspA even with all 42 other families' sequences competing
  in the same DIAMOND/HMM database -- confirms the isolated/small-group
  validation wasn't hiding a cross-family regression the way mrpB's own
  fusion-fix history warned it could.
- **Documented dead ends re-confirmed stable, not a testing artifact**:
  mrpA/mrpD, betB, and opuBC/opuAC/opuBA/opuBB all moved by only normal
  full-panel-composition drift (consistent with this project's own
  documented noise level for untouched families), nothing alarming --
  their open-question status stands.
- **Panel-wide (read-volume-weighted)**: DIAMOND F1 0.827->0.832, HMM F1
  0.693->0.722. A modest aggregate shift is the correct outcome given
  only 8 of 43 families changed and the other 35's much larger combined
  read volume dilutes the average -- the real story is in the 8
  families' own numbers above, not the panel-wide one.
- `releases/v8` is a local build only (`releases/` is gitignored) -- no
  further action needed to preserve it beyond this changelog entry,
  same as every prior release in this project's history.

### betL: L. plantarum QacT folded in; Lactobacillales "betT" removed from negatives

- **Gap**: L. plantarum's QacT (Glaasker et al. 1996-1998), a secondary,
  osmotically-activated glycine betaine/carnitine transporter, wasn't
  detected. It was characterized only as a transport activity and was
  never assigned to a gene. Its putative locus is lp_3324 (F9UTK3), the
  only BCCT (PF02028) secondary betaine/carnitine transporter in WCFS1.
  This assignment is inferred, not experimental.
- **Root cause**: v8 missed F9UTK3 on both methods. HMM scored it 345.7,
  below betL's GA of 564.8. DIAMOND's top hit was `betL_decoy` at 99.3%
  identity: its L. paraplantarum ortholog A0ABQ0NBH6 sat in betL's
  negative/decoy pool under an automated `betT` label. In Lactobacillales,
  `betT` turns out to be a generic BCCT label. All 5 such entries are
  unreviewed Secundi-/Lactiplantibacillus proteins named "glycine
  betaine/carnitine/choline transport protein", not E. coli's
  choline-specific BetT.
- **Change**: betL's `negative_query` now excludes taxonomy 186826
  (Lactobacillales), the same treatment as ectP/lcoP. This takes the
  negatives from 1193 to 1188, exactly those 5. `positive_query` adds
  F9UTK3 + A0ABQ0NBH6 by accession (896 -> 898). The ~55%-identity
  Secundilactobacillus homologs are left out of both sets.
- **Validation** (betL-only subsets, baseline = committed families.yaml vs.
  this change; `releases/betL-qact-baseline`, `releases/betL-qact`):
  - F9UTK3 itself: DIAMOND now detects it (top hit betL/A0ABQ0NBH6,
    bitscore 1048 vs. cutoff 931.1; baseline's best was 391, missed). HMM
    still misses it (361.0 vs. GA 560.4): one lactobacillal train sequence
    in ~588 doesn't move the profile.
  - Raw summary numbers dipped (DIAMOND F1 0.896->0.887, HMM
    0.731->0.718), but that comparison is confounded. Removing 5 negatives
    reshuffled the capped 1000-sequence negative sample, and adding one
    positive reseeded the split. Only 92/146 test positives and 18/84
    test negatives are shared between the two runs.
  - Scored on the shared held-out sequences only (in both test sets, so
    in neither train set): recall flat on both methods, but FPs rose.
    That rise traced to a single negative, A0ABS8G752 (Fluctibacter).
    The baseline's decoy sample happened to include a 100%-identical
    decoy (I2BCX2) that absorbed its reads; the new sample didn't. The
    read simulator also drew 142 reads from it vs. 16. With it excluded
    from both: DIAMOND F1 0.913 vs. 0.912 (FP 17 vs. 18), HMM 0.844 vs.
    0.860. No regression attributable to the change.
  - Side finding: the betL decoy depends on which paralogs land in the
    capped negative sample, so per-family F1 here carries ~0.01 of
    sampling noise. That's worth remembering when reading small betL
    deltas.
- **Benchmark scripts (`10_run_benchmark.sh`, `11_compute_metrics.py`)
  out of sync with current osmotool**: osmotool
  `ab3fb9e` (after v8) tags paired read IDs with `_R1`/`_R2` and enables
  the DIAMOND+HMM cascade by default. `10_run_benchmark.sh` doesn't pass
  `--no_cascade` (fails on a fresh release with no
  `profile_cascade.tsv` yet), and `11_compute_metrics.py`'s
  `load_diamond_calls` doesn't strip the tag, so every DIAMOND call
  misses the truth join (tp=0). Fixed: `10_run_benchmark.sh` passes
  `--no_cascade` when the installed osmotool supports it (the Dockerfile's
  `2826ebc` pin predates the flag and is already DIAMOND-only), and
  `load_diamond_calls` strips a trailing `_R1`/`_R2` after the `/1`/`/2`
  mate marker (a no-op for older osmotool output). Verified: re-running
  step 11 on the raw tagged output reproduces the hand-stripped numbers
  above exactly.

### Status at time of writing

- RefSeq merge (`01e`) and the per-method reference split
  (`08_build_diamond_db.sh`) are both implemented and validated at three
  levels: sequence-merge correctness, single-family build+benchmark (4
  families), and now a full 43-family panel rebuild (`refseq-split-baseline`, above) --
  confirming the split's benefit holds at the scale this will actually
  ship at, not just in isolation.
- UniProt/RefSeq provenance tracking fixed, Docker image verified working
  and its osmotool pin brought current, `.dockerignore` added, and
  murB/mrpE/mrpB/mrpF/mrpG's negative-pool fixes plus gshB's `pfam_model`
  removal all validated (mrpE alone in isolation then re-validated with
  mrpB/F/G as a 7-family group; the other three validated directly as a
  group; gshB validated as its own 4-family gsh group) and made permanent
  in `families.yaml` -- all committed on this branch. opuBC/opuAC
  re-examined and confirmed to be a different, already-exhausted problem
  (close-paralog competition, not negative-pool mislabeling) -- not
  touched. opuBA root-caused to the same close-paralog-competition
  category (loses best-hit against opuCA); a RefSeq expansion attempt was
  tried and reverted after the real fetch turned out almost entirely
  redundant with UniProt (only the verification sample looked novel, from
  a query that didn't match production). opuBA's underlying problem
  remains open, same status as opuBC/opuAC. cspA's `pfam_model` also
  removed (small, real HMM recall gain, no downside) -- no family in the
  panel uses `pfam_model` anymore. mrpA/mrpD root-caused to a genuine
  mixed problem (real Complex-I-subunit hard negatives alongside
  mislabeled-positive contamination in their shared PF00361 pool); a
  surgical exclusion of the mislabeled subset was tried and made both
  methods worse for both families (calibration drift, same mechanism as
  mrpB's fusion-fix history) -- reverted, documented, remains genuinely
  unfixed with what's been tried. betB confirmed unfixable with current tools (promiscuous domain, no
  narrower anchor, no single identifiable contamination pattern). mscS
  fixed for `annotate` mode via a new `hmm_negative_query` mechanism
  (per-family HMM-only negative pool, mirroring `08_build_diamond_db.sh`'s
  DIAMOND-specific positive-side split on the negative side) -- verified
  it does NOT affect `profile` mode or this repo's own short-read
  benchmark numbers (both use best-hit/swept-threshold logic that bypasses
  the GA cutoff this field feeds), kept anyway for its real, if
  unbenchmarked, `annotate`-mode calibration improvement. opuBB confirmed
  as a fourth instance of the opuBC/opuAC/opuBA close-paralog problem
  (loses best-hit against opuCB) -- same open-question status, documented,
  not touched. This closes out the full-panel re-ranking done this
  session: every family flagged as underperforming has now been either
  fixed or root-caused and confirmed as a genuine, documented dead end.
  Full 43-family `v8` rebuild confirms all 8 fixes hold up at real
  panel scale (see that section above) -- this branch is release-ready.
- Committed and pushed to `add-refseq-positives` (PR #15).
- `releases/v8` is the release build; `refseq-split-baseline` (the earlier
  mid-branch full-panel rebuild, superseded by `v8` above) and the
  murB/mrpG/otsA/mscS/otsB single-family test releases are local builds
  only (`releases/` is gitignored) -- no further action needed to
  preserve any of them beyond this changelog entry.

## This branch (`fix-negative-sampling`) -- benchmark negatives: leakage, sampling, and what counts as a false positive

Stacked on `marker-normalization` so one rebuild benchmarks both.

### Benchmark negatives held out from calibration (`9683622`)

Only decoy families (betL) split their negatives. Every other family set its
HMM GA and DIAMOND bitscore cutoffs on the full `negative.faa` and then
simulated benchmark negative reads from the same file, and `osmotool
profile` applies the 08b cutoffs during the benchmark. `03_split_train_test.py`
now splits every family's negatives: `negative.train` for calibration (05/06,
08b) and decoys (08a), `negative.test` for benchmark reads (09). Non-decoy
families hold out half (`--negative-test-fraction 0.5`); decoy families keep
`--test-fraction`. Checked against `releases/v8/refs`: all positive splits and
betL's negative split are byte-identical to v8's. Benchmark negative read
volume per family roughly halves, so `precision` is not directly comparable
to v8's.

### Capped fetches sampled from the whole population (`69ed10e`)

The old sampler drew from the first 5x cap accessions in accession order:
ectA's 1000 negatives came from the first 5000 of ~320k, and the
random-background negatives of mrpB/mrpE/mrpF/mrpG from the first 5000 of
~75.5 million. Populations up to 2M are now listed in full (cached per
release) and sampled uniformly; larger ones get a proportional stratified
sample over creation-year x length strata. Accession wildcard/range queries
don't exist in UniProt's API, so the stratified path is approximate within
each stratum.

### Cross-family and random-background false positives (this commit)

- `11_compute_metrics.py` only counted reads from a family's own constructs as
  its false positives; another panel gene's read called as this family was
  dropped. New `fp_cross` (other panel genes' real reads), `precision_panel`
  and `f1_panel`, as a diagnostic. The cascade flag stays on `precision`:
  osmotool's cascade only checks a read against the HMM of the family
  DIAMOND called, so a close paralog's read (same domain) passes it anyway.
  Flagging from `precision_panel` would have added opuBA and ktrA to the
  cascade for an error it can't fix. `--cascade-precision-metric
  precision_panel` is available but off.
- A first version counted every other-family read, which was misleading: on
  v8, ~99% of trkH's 12,191 cross-family calls were ktrB/ktrD *hard
  negatives*, draws from the same PF02386 pool as trkH's own (the three share
  one `negative_query`; so do proX/opuAC/opuBC/opuCC, trkA/ktrA, gshA/gshF).
  Those are reported as `fp_other_negatives` and kept out of precision.
- Re-scoring v8's own benchmark output with the new script reproduces v8's
  `tp/fp/fn/precision/recall/f1` exactly. The largest real drops (DIAMOND):
  opuBA 0.990 -> 0.375 (166 opuAA/opuCA reads against 100 TPs), opuBB 0.894
  -> 0.464, opuCB 0.849 -> 0.602, opuCA 0.896 -> 0.726, ktrA 1.000 -> 0.843
  (trkA reads). Almost all of this is confusion between close paralogs.
- New step 1f, `01f_build_random_background.py`: 5000 random bacterial
  proteins without any of the panel's Pfam domains, minus any >= 70%
  identical to a panel positive (01b's rule). Step 9 simulates them as
  family `random_bg`; step 11 reports `fp_background` and
  `background_fp_per_million` per family plus `background_fpr.tsv` /
  `background_fpr_by_family.tsv`. Background reads are kept out of every
  precision and out of the best-threshold sweep, since their volume is
  arbitrary. Tested live: 5000 sampled over 74 strata of a 72.7M population,
  9 dropped, ~7 min first run; 09/09b produce ~100k labelled background reads.

### Paralog groups and a mix-independent hard-negative rate

- New optional `paralog_group` in `families.yaml`, set on 19 families in 7
  groups: opu substrate-binding (proX, opuAC/BC/CC), opu ATPase
  (opuAA/BA/CA), opu permease (opuAB/BB/CB), Trk/Ktr channel
  (trkH, ktrB, ktrD), Trk/Ktr regulatory (trkA, ktrA), glutathione step 1
  (gshA, gshF), Mrp large subunit (mrpA, mrpD; the least certain grouping).
  `summary_by_group.tsv` scores each group as one unit with the same
  columns as `summary.tsv`, plus `within_group_swaps`.
- New `n_hard_negative_reads` and `hard_negative_fp_per_million`: precision
  depends on how many negatives are mixed in (fetch caps, split fractions),
  this rate doesn't. It also exposes something per-gene precision hides for
  sibling families: a hard negative from opuBA's sample called opuAA is
  neither opuBA's error nor opuAA's own negative, so no gene counts it.
- Re-scored v8 (DIAMOND): the opu ATPase group catches 3% of its hard
  negatives, so its gene-level weakness is mostly paralog confusion. The
  Trk/Ktr channel group catches 63% and glutathione step 1 37%: the
  documented negative-pool label noise (real unlabelled orthologs in the
  PF02386 / PF04262 pools), the situation mrpE was in before its
  random-background redesign. Grouping can't fix those; worth trying the
  mrpE-style redesign on them next.

### v9 build and follow-up fixes

The combined v9 build (with `marker-normalization`'s markers and teaA) ran
on 2026-11-06. Benchmark precision and F1 rose (DIAMOND median F1
0.732 -> 0.784), but mostly because half as many negative reads are mixed
in; the per-million hard-negative rates of the hard groups barely moved.
Rerunning the BacDive phenotype validation on v9 kept the headline result
(panel breadth vs NaCl max rho +0.364 -> +0.371) but showed genome-level
HMM cutoffs shifting for reasons that weren't biology:

- **Negative fetch cap 1000 -> 2000** (`01_fetch_refs.py --max-negative`).
  The calibration half of each negative pool was half v8's size; 2000 puts
  it back to roughly v8's whole pool. mazG's override goes 3000 -> 6000
  for the same reason.
- **opuAA/opuBA/opuCA `max_negative_override: 5000`.** Their PF00571 (CBS)
  pool is mostly proteins that never score against the ATPase HMMs; only
  28/12/8 calibration negatives scored, under the 30-negative guard, so
  all three fell back to max_negative+1 (opuCA in 0.80 -> 0.11 of BacDive
  genomes). The population-wide sampling also draws fewer close relatives
  than v8's accession-sorted sample did (opuAA: 184 of 708 scored in v8,
  28 of 343 in v9).
- **gshA restricted to PF04262.** The gshA symbol covers three unrelated
  glutamate-cysteine ligase families (PF04262 72%, PF08886 15%, PF04107
  10%); the mixed model only fit PF04262, a quarter of calibration
  positives scored level with the negatives, and the F1 sweep flipped from
  GA 263.9 (v8) to 11.3 (v9; gshA in 73% of BacDive genomes). A separate
  PF08886 family is a possible follow-up.

### Second v9 build (v9-r1, 2026-11-10) and the opu ATPase negative pool

With those three fixes, opuAA/BA/CA calibrated again (132/78/73 scored
calibration negatives) and gshA came back to 18% of BacDive genomes (v8:
18%), with HMM gshA<->gshF swaps in the benchmark down from 1436 to 118.
Benchmark precision fell back to v8's level now that the test half holds
v8-sized negative pools (DIAMOND micro-precision 0.831, v8 0.818), so
removing the calibration/benchmark overlap cost nothing measurable.

The opu ATPases were the remaining problem: opuBA was called in 64% of
BacDive genomes and 48% of salt-in strains (v8: 20% / 16%), and the
salt-in compatible-solute fraction rose 0.07 -> 0.13. Pfam-scanning the
proteins that passed an opu ATPase cutoff in a 484-genome sample showed
most were peptide ABC ATPases (OppD/OppF/DppD-type, C-terminal oligo_HPY
domain PF08352), which no opu ATPase positive carries:

- **opuAA/opuBA/opuCA negative pool: PF00571 OR PF08352.** Adds the
  peptide ABC ATPases to the CBS-domain pool (301k UniProt entries, about
  39% PF08352). PF08352 is also excluded from the random background now,
  like every other panel Pfam, so background FP rates shift slightly.

### Third v9 build (v9-r2, 2026-11-11) and an HMM decoy for opuBA

The wider pool did reach calibration (853/767/750 scored negatives) and
raised opuAA's GA (381.5 -> 413.4) and opuCA's (291.5 -> 325.3), but not
opuBA's (291.8 -> 295.1, F1 0.46): its 23 calibration positives overlap
the peptide ATPases in score, so no GA separates them.

- **HMM decoys** (`hmm_decoys` in families.yaml, new step
  `05b_build_hmm_decoys.py`). A decoy is an HMM of a confuser class. It
  goes into the pressed db, competes in osmotool annotate's best-hit
  contest, and is dropped from output through the exclusion lists (08c), so
  osmotool needs no change. Accessions already in any other refs set are
  dropped before building, so no benchmark read comes from a decoy
  training sequence.
- **`pepABC_decoy`**: 1500 sampled PF08352 proteins. On a 484-genome
  sample, scored with v9-r2's opu HMMs, it took all 744 PF08352 proteins
  and none of the 100 correctly called held-out opu positives (each
  >= 53 bits higher on its own model). opuBA prevalence went 0.72 -> 0.39
  (salt-out) and 0.73 -> 0.20 (salt-in); opuAA/opuCA barely changed.
- **11_compute_metrics.py**: a read whose best hit is a `*_decoy` label is
  now NO_CALL. Before, a background read best-hitting a decoy counted as a
  false positive. That didn't change v9-r2's tables (no DIAMOND decoy
  calls on background reads), but every peptide-ATPase read in the random
  background would have counted once the HMM decoy existed.

v9-r2's phenotype run (before the decoy) confirmed the split: opuCA in
salt-in strains fell 0.65 -> 0.15 (family rank 24 -> 20), but opuBA rose
to 0.73 in both salt-out and salt-in strains. The peptide ATPases that
opuCA's higher GA released went to opuBA's unchanged one.

### Fourth v9 build (`releases/v9`, 2026-11-11, `05d7595`) -- decoy verified

`pepABC_decoy`: 1500 fetched, 79 dropped as already in another refs set,
1364 clusters, LENG 287, GA 100. Calibration is unchanged (GA opuAA 413.1,
opuBA 294.6, opuCA 326.1); the decoy acts only in best-hit selection.

Genomes with a call (all / salt-out / salt-in, BacDive panel):

| | v9-r1 | v9-r2 | v9 |
|---|---|---|---|
| opuAA | 0.47 / 0.47 / 0.02 | 0.45 / 0.46 / 0.02 | 0.45 / 0.46 / 0.02 |
| opuBA | 0.65 / 0.65 / 0.48 | 0.73 / 0.73 / 0.73 | 0.41 / 0.41 / 0.20 |
| opuCA | 0.60 / 0.60 / 0.65 | 0.45 / 0.46 / 0.15 | 0.43 / 0.43 / 0.14 |
| any opu ATPase, salt-in | 0.77 | 0.77 | 0.31 |

Benchmark, HMM, `opu_atpase` paralog group (v9-r2 -> v9): FP 17985 ->
2254, precision 0.07 -> 0.38, F1 0.13 -> 0.49, TP 1358 -> 1358. opuBA
hard-negative FP 2827 -> 36 (precision 0.015 -> 0.53) for a loss of 2 TP
reads (43 -> 41); opuCA TP 259 -> 282. HMM random-background FP rate 9936
-> 8864 per million. DIAMOND rows are identical.

Phenotype validation (v9-r2 -> v9): breadth rho 0.367 -> 0.373, copies
0.272 -> 0.291, copies | size 0.459 -> 0.483; genus-blocked ridge CV,
osmo vs random panel, 0.643 vs 0.408; salt-in compatible solutes 0.12 ->
0.09 (salt-out archaea 0.08); opuCA rank 20 -> 15 (rho | base 0.18 ->
0.22). Median within-genus rho fell 0.185 -> 0.145, but the pooled
within-genus partial r is unchanged (0.117 -> 0.116) and v9-r1 had 0.159;
it is a median over 311 small genera.

**opuBA is still a weak marker.** With the peptide ATPases gone, its own
limits show: HMM recall 0.13 on held-out reads (0.14 in v9-r2; a GA
calibrated on 23 positives, F1 0.46), ~4100 random-background FP per
million reads, and presence rho -0.02 (rank 40 of 45). Its remaining
genome calls are likely other ABC ATPases without a peptide C-terminal
domain (bare ABC_tran), which a second decoy can't separate. Treat opuBA
calls with caution until it has more positives or a narrower definition.

### ktrB and opuAC: real recall gains since v9-pre

Two families gained genome calls with the new negative sampling, and
neither gain has been undone since. ktrB went from 0.18 of BacDive
genomes (v8) to 0.42 (v9-pre) and 0.43 (v9). opuAC went from 0.03 to
0.20 and then 0.15. Both jumps came with lower GA cutoffs at v9-pre:
ktrB 462.6 -> 327.0 (v9: 326.6) and opuAC 241.4 -> 189.4 (v9: 198.2).
That fits the whole-population negative sample drawing fewer close
relatives than v8's accession-sorted one, and v8's known unlabelled real
ktrB sequences in its negative pool.

The newly called genomes carry the operon partners, so the new calls are
real (v9 calls, 6634 shared strains):

| | newly called vs v8 | partner in new calls | partner where family absent |
|---|---|---|---|
| ktrB | 1643 (0 lost) | ktrA 0.96 | ktrA 0.03 |
| opuAC | 868 (36 lost) | opuAA 0.97, opuAB 0.99 | opuAA 0.36, opuAB 0.37 |

### Caveat: the salt-in control mostly measures archaea vs bacteria

80 of the 84 salt-in strains are haloarchaea. Non-salt-in archaea (n=29)
look the same on the panel: compatible-solute families are present at
0.09 in salt-in strains and 0.08 in salt-out archaea (0.33 across all
salt-out strains). Random Pfam families show the same drop (0.24 and
0.18 vs 0.43). So "solutes are low in salt-in strains" does not separate
the salt-in strategy from the panel's mostly bacterial references; the
salt-in numbers in this section should be read that way. Two families
keep firing in haloarchaea and have done so since v8: betB 0.56 and otsB
0.46, vs 0.03 in salt-out archaea. Both belong to large enzyme families
(aldehyde dehydrogenases, HAD phosphatases), so they are plausible false
positives. This hasn't been checked.

### Status

`releases/v9` is the current build (v9-r1 and v9-r2 kept for comparison).
Open: opuBA (above); the profile cascade's precision criterion is
mix-dependent; the mrpB DIAMOND cutoff; positive-side leakage; the PF08886
gshA family; betB/otsB calls in haloarchaea; an osmotool release tag and
Dockerfile pin bump.


## This branch (`pre-submission-fixes`) -- positive-side leakage, the cascade and annotate benchmarks, and the BacDive loose ends

Stacked on `fix-negative-sampling`, with `phenotype-validation` merged in.
2026-11-14/15.

### A third split: cutoffs are no longer set on benchmark positives

Three things were tuned on `positive.test`, the sequences the benchmark
scores: the HMM GA cutoffs (05/06), the DIAMOND bitscore cutoffs (08b) and
the profile cascade config (11: which families get an HMM check, and the
short-read HMM threshold each uses, chosen on the benchmark reads
themselves). The read benchmark's `diamond` and `hmm` rows never applied
any of them (best hit, raw scores), so v9's published read-level numbers
were not inflated by this. What it left without an honest estimate were the
two modes users run: `profile` with its default cascade, and `annotate`.

- `03_split_train_test.py` now writes `positive.calib`: half of the held-out
  20% (`--calib-fraction 0.5`), drawn with its own per-family RNG. Checked
  against `releases/v9/refs`: every `positive.train`, `negative.train` and
  `negative.test` is byte-identical, and calib + test equals v9's test set
  for all 44 families. In taxonomy mode whole genera go to one side.
- 05/06 and 08b calibrate on `positive.calib`. A family with fewer than 4
  held-out positives would fall back to `positive.test` with a warning;
  none does (smallest: ktrD, 4 calib / 5 test).
- `benchmark` runs steps 9-11 twice. First on calibration reads
  (`--split calib`: positive.calib + negative.train, output in
  `results/calib/`), which writes the cascade config. Then on the test
  reads, with the cascade on. Caveat: betL's negative.train is also its
  decoy set in the DIAMOND db, so its calibration precision is optimistic;
  it stays unflagged, as in v9.
- `REUSE_REFS_FROM=releases/v9` rebuilds from v9's fetched and clustered
  sequences and alignments.

### `releases/v10`: v9's models, recalibrated

Built with `REUSE_REFS_FROM=releases/v9`. `osmo_refdb.dmnd`,
`train_refs.faa` and both exclusion lists are byte-identical to v9, and
`hmms/osmo_refdb.hmm` is identical apart from GA and DATE lines. Only the
cutoffs and the cascade config differ. v9 itself is untouched (it is the
published release); whether v10 replaces it is open, see Status.

A first attempt realigned from the same sequences and got 18 of 44 HMMs
slightly different from v9's (model lengths off by 1 to 3 columns): MAFFT
`--auto --thread N` is not reproducible run to run. The rebuild therefore
reuses v9's alignments. A from-scratch build will not reproduce a release's
HMMs exactly unless MAFFT runs single-threaded; not changed here.

GA cutoffs moved for 35 of 44 families, calibrated on half as many
positives. Most by a few bits; the large ones:

| family | GA v9 | GA v10 | calib positives | why |
|---|---|---|---|---|
| ktrB | 326.6 | 509.8 | 95 -> 47 | F1 sweep against a negative pool with unlabelled real orthologs: no stable optimum |
| trkH | 238.0 | 403.3 | 141 -> 70 | same pool (PF02386) |
| gshA | 376.4 | 496.5 | 360 -> 180 | F1 sweep |
| kdpA | 457.1 | 530.3 | 849 -> 424 | no negative scores at all, so GA = lowest positive - 1 |
| betB | 558.0 | 629.8 | 311 -> 155 | F1 sweep |
| mrpD | 334.3 | 380.9 | 118 -> 59 | F1 sweep |
| galE | 232.0 | 276.4 | 1822 -> 911 | F1 sweep |

DIAMOND bitscore cutoffs changed for two families (ectC 94.5 -> 106.0, gor
252.4 -> 267.4). The cascade config flags 29 families (v9: 28; mscL is new),
with most thresholds within 5 bits of v9's. The largest shifts: trkH
(13.1 -> 44.0), opuAC (60.9 -> 33.8), opuCA (38.6 -> 51.5), opuCC (47.1 ->
58.9), ktrD (40.4 -> 51.3) and opuBA (43.2 -> 53.6).

### The cascade, benchmarked (`diamond_cascade`)

`10_run_benchmark.sh` now runs `osmotool profile` as users get it, cascade
on (`CASCADE=off` for the calibration pass). `--keep_aln` leaves the raw
DIAMOND alignments and the cascade's own hmmsearch table, from which
`11_compute_metrics.py` rebuilds the per-read cascade outcome with
osmotool's rule. The rebuilt calls reproduce osmotool's `gene_counts.tsv`
in all 3,388 sample x family cells. (Getting there needed step 11's best-hit
tie-break aligned with osmotool's: bitscore, then evalue, then sseqid. 37
cells differed by a few reads before; the calibration flags and thresholds
are unchanged by it.) `HMM` samples can run in parallel (`JOBS`).

v10, held-out test reads (112,956 positive reads). First run with osmotool
v0.7.0, then rerun in full with v0.8.0 after the Dockerfile pin was bumped
(2026-11-15): simulated reads, cascade config, every metrics table and
every annotate call are byte-identical between the two versions. The only
differences are v0.8.0's extra output lines (a zero row for teaA in
`gene_counts.tsv`, assembly-statistics header lines in annotate's). The
benchmark passes `--no_markers`: the reads come from single genes, so there
is no genome to normalise to.

| | DIAMOND alone | DIAMOND + cascade (default) | HMM alone |
|---|---|---|---|
| micro precision | 0.696 | 0.844 | 0.578 |
| micro recall | 0.841 | 0.744 | 0.744 |
| micro F1 | 0.762 | 0.791 | 0.651 |
| median family precision | 0.734 | 0.869 | 0.472 |
| median family recall | 0.746 | 0.556 | 0.708 |
| median family F1 | 0.684 | 0.675 | 0.573 |
| random-background FP per million reads | 2,304 | 641 | 7,642 |

- The cascade removes 63% of hard-negative false positives (41,428 ->
  15,540) and 72% of background ones, for 12% of true positives.
- The cost is uneven. In the 29 flagged families, recall goes 0.821 ->
  0.613 and F1 falls in 21, rises in 7. Eight lose more than half their
  recall: opuBA (0.21 -> 0.04), opuCA (0.53 -> 0.18), opuAC (0.74 -> 0.24),
  opuBC (0.29 -> 0.02), opuCC (0.45 -> 0.02), mrpA (0.81 -> 0.28), mrpD
  (0.86 -> 0.19), trkH (0.70 -> 0.19). The 15 unflagged families are
  untouched (precision 0.990, recall 0.860).
- The F1-optimal HMM threshold of a small or noisy family does not carry
  from calibration reads to test reads. The opu substrate-binding and Mrp
  large-subunit families would do better unflagged, or flagged with a
  lower threshold. Not changed here: it is a design decision.
- Precision is not comparable with v9's tables: v10 scores half as many
  positive reads against the same negatives (v9 DIAMOND micro precision
  0.826, recall 0.844). Recall and the per-million rates are comparable.

### Annotate mode, benchmarked (`11b_benchmark_annotate.py`)

New step 11b. Runs the real `osmotool annotate --proteins` on 8,495
held-out test positives, 29,236 held-out hard negatives and 4,992 random
background proteins, and reads per-protein calls from
`gene_coordinates.tsv` (each protein gets a Prodigal-style header on its
own contig, so the systems layer plays no part). Output in
`results/annotate/`.

v10, `--method hmm` (the default):

| | v10 cutoffs (calibrated on calib) | v9 cutoffs, same proteins (leaky) |
|---|---|---|
| micro precision | 0.921 | 0.874 |
| micro recall | 0.935 | 0.953 |
| median family F1 | 0.935 | 0.923 |
| median family recall | 0.927 | 0.958 |
| macro recall | 0.803 | 0.859 |
| hard negatives called as any family | 7.3% | 12.3% |
| background proteins called | 2 of 4,992 | 2 of 4,992 |

- 24 of 44 families have recall >= 0.9 and 25 have precision >= 0.9.
  Recall below 0.7: betL, proP, opuBA, opuCA, opuAC, opuBC, opuCC, betB,
  trkH, ktrB, ktrD.
- The leak inflated recall where the cutoff sits in an overlap: ktrB 0.958
  on the positives that set its cutoff, 0.292 on unseen ones; opuCA 0.643
  -> 0.321; trkH 0.803 -> 0.620; otsA 0.860 -> 0.711; betB 0.833 -> 0.692;
  opuBC 2 of 6 -> 0 of 6. For 22 families recall is identical under both
  sets of cutoffs.
- trkH/ktrB/ktrD precision (0.23/0.37/0.50) is against the PF02386 negative
  pool with its known unlabelled real orthologs, so it understates them.
- `--method diamond` with annotate's defaults: precision 1.000, recall
  0.495 (median family recall 0.34). The flat identity filter drops
  divergent held-out members; the HMM default is the right one.

### Nine reference genomes, rerun on v8, v9 and v10

`real_genome_validation/run_reference_genomes.sh` annotates osmotool's nine
test genomes; `check_reference_systems.py` compares the system calls with
`expected_systems.tsv` (33 expectations taken from osmotool's README, where
the original checks were on releases before v9). Run with osmotool v0.8.0.
All 33 hold on v8, v9 and v10: every characterised operon is called (mrp,
opuA, opuC, ect, otsBA, galE_murB_mazG in its source organism) and no
control fires.

- On v9 only: `opuB` is called complete in E. coli K-12 (v8: three
  subunits found, not colocalised; v10: two subunits, opuBA and opuBB, not
  called, because opuBC falls below the recalibrated cutoff). The locus is
  yehWXYZ/osmF
  (b2128-b2131), which RefSeq annotates as a glycine betaine ABC
  transporter: a real OpuB/OpuC-type homologue, low-affinity and not
  osmoprotective (Lang et al. 2015, Biochemistry 54:5735). Recorded as
  `info`, not as a failure. osmotool's README says opuB "never resolves in
  any species tested"; that is not true on v9, and true again on v10.
- v10 undoes v9's ktrB gains in S. aureus, L. monocytogenes and E.
  faecalis (GA 327 -> 510); the `ktr` system in B. subtilis is still
  called. H. volcanii loses its betB call.

### BacDive analysis: scripts, wording, and the salt-in control

- `pipeline/phenotype_validation/` is on this branch (merge of
  `phenotype-validation`, 11 commits). The scripts that produced the v9
  logs ran from a scratch worktree; the three still on disk there are
  identical to the branch tip. `run_annotate_cached.sh` (used for v9, kept
  only in the release folder) is now in the repo.
- "Pre-registered" is gone from scripts, logs and docs. The plan was
  committed locally (`6ecb9b5`, 2026-11-04 12:15) after a 43-strain pilot
  that already showed rho +0.38, and before the full sweep; it was never
  pushed or registered. It is now called prespecified, and the README's
  "Plan provenance" states what was fixed when and what the pilot had
  shown.
- Salt-in criteria are written down with references (README, "Salt-in
  assignment criteria"). Assigning by lineage (class Halobacteria, order
  Halanaerobiales, Salinibacter/Salisaeta) instead of the genus list moves
  no strain of the primary set.
- Within-domain control (`build_strategy_control.py`,
  `analyze_strategy_control.py`; README test 6b): 302 Halobacteria, 299
  other archaea, 20 salt-in bacteria, all BacDive strains with a genome
  whether or not they have a NaCl record. K+ uptake is enriched in salt-in
  lineages in both domains. Salt-in bacteria carry 4.9 fewer
  compatible-solute families than salt-out bacteria tolerating >= 15% NaCl
  and no detected ectABC, betAB or otsA; otsB is found in 9 of the 20.
  The contrast depends on the reference group: against salt-out Clostridia,
  the class of 16 of the 20, Halanaerobiales carry more solute families
  (3.75 against 2.32), not fewer. In archaea the solute half stays
  untestable. Post hoc, and labelled so.
- betB in haloarchaea (flagged as a likely false positive under v9): 0.61
  of Halobacteria on v9, 0.06 on v10. otsB stays at 0.45, with otsA in
  none.

BacDive on v10 (Set A, 6,264 strains): breadth rho +0.379 [+0.304,
+0.453] (v9 +0.373); adjusted for baselines +0.513; no random panel of
1,000 reaches the panel on any statistic; within-genus partial r +0.119;
mixed model +1.01 % NaCl per SD [0.82, 1.20]; ridge CV with genera held out
0.64 (random 0.41), families held out 0.61 (random 0.34). Prevalence
shifts follow the cutoffs: ktrB 0.43 -> 0.08, betB 0.66 -> 0.34, opuCA
0.43 -> 0.23, opuBA 0.41 -> 0.55 (opuAA/opuCA's higher cutoffs release
ATPases to it).

### NaCl-max predictor (`pipeline/nacl_model/`, `13_package_nacl_model.py`)

A model that predicts a strain's BacDive NaCl max from `osmotool annotate`
output alone, for osmotool to apply to unseen genomes. It is trained on the
v10 annotation of the 6,264 BacDive salt-out strains. `run_pipeline.sh
nacl_model v10` trains, explains and packages it into `releases/v10/nacl_model/`.

- **Model and features.** XGBoost regression on 46 features: total_proteins,
  GC, contig count, and 43 family copy counts.
  - Systems calls, breadth summaries and genome_mb added nothing in the
    ablations and were dropped.
  - genome_mb has a second problem: osmotool counts N's in genome_bp and the
    training data does not.
  - The interface is a JSON model plus `feature_schema.json`.
- **Performance.** Nested CV gives Spearman 0.686, MAE 2.52% NaCl and R²
  0.49 blocked by genus, and 0.641 / 2.73% / 0.39 blocked by family. That is
  level with the existing HistGradientBoosting CV and above ridge (0.639).
  XGBoost was chosen for its built-in TreeSHAP and its portable model file,
  not for accuracy.
- **Compressed range.** Predictions are squeezed toward the middle: true
  ≤1% strains average a 3.1% prediction, true >15% strains 13.2%. The
  output is a value with an 80% split-conformal interval (coverage 80%
  genus-blocked, 76% family-blocked) and no tolerance class.
- **What it weighs.** By SHAP the largest contributors are betL (+),
  total_proteins (−), kdpA (−), ectA/ectC (+), the trk/ktr K+ uptake genes
  (+) and the mrp genes (+). The ranking is stable across genus folds (ρ
  0.92–0.97). The full write-up is `releases/v10/nacl_model/README.md`.
- **Salt-in strains** are out of domain: median true 29.6%, median
  prediction 4.9%. A logistic salt-in detector flags them (genus-blocked
  precision 0.87, recall 0.96).
- **Parity.** osmotool 0.8.0 run from raw genomes on 20 training strains
  reproduces the training features exactly.
- **Reproducibility.** A refit with the same seed is byte-identical.
- **osmotool.** Branch `nacl-prediction` adds `annotate --predict_nacl` and
  a `predict-nacl` subcommand. On 29 genomes its output is byte-identical to
  `predict.py`.
- **xgboost version.** xgboost < 3.1 loads the model without error but
  misreads its base score, which shifts predictions by up to 5.4% NaCl.
  - Both osmotool and `predict.py` now require xgboost >= 3.1.
  - The release ships `self_check.json`, reference outputs that osmotool
    recomputes when it loads the model.
- **Dropped flag.** The `fragmented_systems` flag is gone. It fired on 75% of
  training genomes, mostly from galE_murB_mazG, and those genomes show no
  larger errors.

### Report levels, decided with the cascade on calibration reads

Profile results are now reported per unit: a family on its own (`gene`), a
paralog group summed into one row (`group`), or not at all (`none`). Before,
every family was reported on its own, however unreliable.

- **One denominator for gene and group.** Per-gene `precision` counted only
  the family's own hard negatives, while `summary_by_group.tsv` also counted
  the siblings'. `fp_all` = `fp` + `fp_cross` + `fp_other_negatives`, with
  `precision_all`/`f1_all`, counts every non-background read called as the
  unit at both levels.
- **Decided on calibration reads only.** 10c runs osmotool with every family
  flagged at a threshold nothing fails (`CASCADE=score`), which keeps every
  DIAMOND call and records its HMM score. Since the cascade only drops reads,
  a unit's numbers depend only on its own members' flags, so 11c scores every
  option per unit and decides level and cascade together (`decide_units`):
  the finest level reaching f1_all 0.5, each level with the better cascade
  option. The cascade is no longer set by "DIAMOND precision < 0.95": it is
  on only where it raises f1_all. That turned it off for otsB, mscL, galE,
  gshA, gshF and the opu/mrp/trk families on `none`, and on for proX.
- **Source and manifest.** `families.yaml` `report_level` holds the decision
  (26 gene, 1 group: opu_permease, 15 none; murB, otsA, mrpC, trkH, ktrB,
  ktrD via `scope: annotate_only`). The release ships
  `osmo_refdb.profile_report_levels.tsv` with the calibration numbers of
  every option per unit, next to `osmo_refdb.profile_cascade.tsv`. 11c warns
  when the rule and `families.yaml` disagree; on v10 they agree everywhere.
  otsA is the one case where the rule alone would report (calibration
  f1_all 0.573) and the scope keeps it out.
- **osmotool** (branch `report-levels`) reads the manifest and writes
  `<prefix>.unit_counts.tsv`, listing `none` units as `excluded` with NA,
  never 0. Step 11 checks it against the rebuilt per-read calls: 3742/3742
  sample x unit cells agree on v10.
- **Test split, scored once** (`results/metrics/summary_by_report_unit.tsv`,
  `diamond_cascade`). 27 units reported, median f1_all 0.77 (0.76 with the
  old cascade config on the same units). The gain is from the cascade being
  switched off where it cost recall: mscL 0.566 -> 0.767, otsB 0.680 ->
  0.795, proP 0.436 -> 0.494, gshF 0.615 -> 0.664. Two units chosen at
  calibration f1_all just above 0.5 land just below on test: proP (0.517 ->
  0.494) and betB (0.518 -> 0.487). Left as decided: moving them now would
  select on the test split. opu_permease as a group: 0.509.
- The pre-change v10 metrics are kept in
  `releases/v10/archive_pre_report_levels/`.

### More stable HMM cutoffs (bagged F1 optimum)

The calibrated GA of overlapping families jumped between builds that differed
by a few dozen calibration sequences: removing the study sequences moved trkH
from 403 to 504 bits and trkA from 91 to 272, while the genes' scores hardly
changed (on 159,560 real gut genes trkH went from 36 claimed genes to 0).

- **What was measured** (`pipeline/cutoff_stability.py`, real score files of v10,
  v10-taxsplit and v10-rebuild; 30 F1-swept families). Within one build the plain
  sweep is already steady (median interquartile range 2 bits under 80%
  subsampling). Between builds it is not: it moves 45.8 bits on average (median
  16.5) between the random-split and the genus-split build, and six families move
  more than 100. Plateau rules (the middle of the cutoffs within epsilon of the
  best F1) were no better and cost up to 0.019 F1 at epsilon 0.05.
- **What changed.** `06_calibrate_cutoffs.py` now takes the median over 1000
  seeded bootstrap resamples of the F1-optimal cutoff (positives and negatives
  resampled separately; Python's seeded `random`, so the cutoff is reproducible).
  Across the two builds it moves 42.7 bits on average (median 13.4) at a mean F1
  cost of 0.004 on the calibration data; on the four families the study-sequence
  removal changed it moves less in all four (trkH 100 -> 70, trkA 181 -> 40).
  `--cutoff-method sweep` gives the old rule. 15 of 44 GA cutoffs change on the
  rebuild's scores (trkA 271.7 -> 131.2).
- **What it does not fix.** Families whose F1 optimum really sits elsewhere when
  the calibration set changes (ktrB, trkH, mrpA) stay build-dependent; only more
  calibration positives (cross-fitted scores) would pin them. The manifest now
  records the plain sweep's cutoff, the bootstrap 10th-90th percentile range and
  `cutoff_range_wide` (range > a quarter of the cutoff): trkA, proX, opuAB, opuBB,
  mrpA, mrpC and gshA are flagged on the rebuild. The DIAMOND cutoffs (08b, a
  percentile of the negatives) are unchanged.
- Every cutoff downstream (annotate, the catalogue, the benchmark) is recomputed by
  the next build; v10's published numbers used the plain sweep.

### Status

`releases/v10` is a candidate, not a release: nothing is packaged or
uploaded. Open decisions:

- **Ship v10, or keep v9 and report v10 as its leak-free benchmark.** v10's
  numbers are honest for v10's cutoffs. Its cutoffs come from half the
  positives, and for families calibrated by F1 sweep on a noisy negative
  pool (ktrB, trkH, gshA, betB) they moved a lot, which says those cutoffs
  are unstable in either release.
- ~~Which families the cascade should flag.~~ Decided together with the
  report levels on calibration reads (above).
- **Catalog-based profiling** (osmotool `profile --catalog`, branch
  `catalog-profile`; `run_pipeline.sh catalog`, `11d_benchmark_catalog.py`):
  with the strains catalogued, median f1_all of the reported units 0.770 ->
  0.892 and background false positives 2083 -> 170 per million; without
  them the translated fallback keeps the v10 numbers. betL regresses (its
  full-length HMM cannot separate betT/caiT).
- **betL HMM decoy** (branch `betl-decoy`, test release `v10-betl-decoy`): an HMM
  decoy built from betL's betT/caiT negatives, with decoy-aware GA calibration.
  betL annotate F1 0.554 -> 0.841, catalogue betL (strains catalogued) 0.459 ->
  0.857; no other unit changes. Not adopted into v10 yet (the NaCl model uses
  betL).
- **Split stringency.** Test positives are a median 81% identical to their
  nearest training reference (CD-HIT 90%; 53% of them above 80%, 8% below
  60%). Annotate HMM recall falls from 0.97 (80-90%) to 0.76 (40-60%).
  Checked with a full-panel `SPLIT_MODE=taxonomy` build
  (`releases/v10-taxsplit`): annotate HMM F1
  0.928 -> 0.912, profile median f1_all 0.77 -> 0.75, with proX, gshF, betB
  and proP below 0.5 on unseen genera. v10 stays the primary benchmark and
  its report levels stay as decided.
- ktrB: v9's "real recall gains" rested on a cutoff that v10's calibration
  does not reproduce. The operon-partner evidence for v9's calls (ktrA in
  0.96) still stands, which argues the v9 cutoff was the better one and
  the F1 sweep is the problem.
- Still open from before: opuBA; the mrpB DIAMOND cutoff; the PF08886 gshA
  family; MAFFT reproducibility. (The Dockerfile pin is now v0.8.0.)

### Read simulation: one random stream per family (branch `rebuild-decoys-nostudy`)

`09_simulate_reads.py` used one random generator shared by all families in
`families.yaml` order. Changing one sequence in one family therefore changed
the simulated reads of every family after it. The local `v10-rebuild` dry run
showed it: only mazG, mscS, trkA and trkH had changed training sets, but the
calibration reads of all 32 families from mscS onward (64 of 64 read files)
differed from `v10-betl-decoy`, and so did 114 rows of
`summary_by_report_unit.tsv`. How much of those 114 is new random reads and
how much is real change was not separated.

Each (family, label) now draws from its own generator, seeded from `RANDOM_SEED`
and the family's name and label. Checked with two toy families: dropping one
sequence from family A leaves family B's reads byte-identical (the old script
changed them). Reads are no longer identical to any release built before this
change, and the canonical build is a fresh build anyway. After this a rebuild
with a changed family differs in the benchmark only where that family, or a
family that competes with it, changed.

### HPC: one Nextflow workflow instead of bash and sbatch scripts (branch `rebuild-decoys-nostudy`)

`hpc/nextflow/` replaces `hpc/launch.sh`, `hpc/slurm/` and the Apptainer recipe. It follows the nf-core
layout (`workflows/`, `subworkflows/local/`, `modules/local/<step>/`, `conf/base.config`,
`conf/modules.config`, a parameter schema) without the nf-schema plugin, conda or nf-test. Every step is a
SLURM job in a container of its own, declared in its module; nothing runs on a login node except the
`sbatch` that starts the head job. The gene file and the full catalog index use `storeDir`. The gate
(reading the catalog screen) is a stop between two invocations: `-resume --gate_passed true` continues.
Institutional profiles come from nf-core/configs, pinned to a commit. Checked with `-stub-run` under
Nextflow 25.04.6 and 26.10.6 only; no cluster run, and the container images are placeholders until they
are built (`hpc/containers/README.md`).

Found on the way: `environment.yml` had no classic `bwa`, which the full catalog index needs (added), and
the simulated reads of every family depended on all families before it (see the read-simulation entry above).

### osmotool 0.10.0: the catalog flags renamed (branch `osmotool-0.10-flags`)

osmotool 0.10.0 makes the catalog the default mode of `profile`. It replaced `--no_catalog` with
`--translated_only` and split `--catalog NAME|DIR` into `--habitat NAME` (one of the release's
`catalogs/`) and `--catalog_dir DIR` (a catalog built locally). It also refuses a database that ships
no catalog unless `--translated_only` is given. `run_benchmark.sh` looked for `--no_catalog` in
`profile --help`, found nothing and passed no flag, so `BENCHMARK_READS_CALIB` failed on the
benchmark's catalog-less train-only database.

- `run_benchmark.sh` passes `--translated_only`, falling back to `--no_catalog` with osmotool 0.9.x.
- `OSMOTOOL_PROFILE_RECALL`: `--translated_only`. `OSMOTOOL_PROFILE_RECALL_CATALOG` and
  `BENCHMARK_CATALOGMAP`: `--catalog_dir`. `OSMOTOOL_PROFILE` (`-entry profile_samples`): `--habitat`.
- The README lists the three options and says to check `profile --help` against the pipeline's flags
  whenever the osmotool image is bumped.

No benchmark numbers change: each call runs in the same mode as before, under the new flag names.

### Annotate report levels, decided on the calibration split (branch `annotate-report-levels`)

annotate reported all 44 families, and seven score F1 below 0.5 on the test split. Dropping them on
those numbers would choose them on the set that then scores the choice, so annotate now gets the
calibration pass that profile already had.

- **Two annotate benchmarks, like the reads.** `BENCHMARK_ANNOTATEPREP`, `OSMOTOOL_ANNOTATE` and
  `BENCHMARK_ANNOTATESCORE` run twice, as `_CALIB` and `_TEST` (`benchmark_annotate.py --split`). The
  calibration split is positive.calib against negative.train, the sequences the calibration reads come
  from, in `results/annotate_calib/`; the test split is unchanged in `results/annotate/`. The negatives
  follow the positives' split, not the old benchmark's negative.test: otherwise test sequences would
  decide the levels. The GA and DIAMOND cutoffs were calibrated on these same sequences, so the
  calibration numbers are optimistic (in-sample for the cutoffs), as for profile's calibration reads.
- **`f1_all` in annotate too.** `summary.tsv` and `summary_by_group.tsv` gain `fp_all`,
  `precision_all` and `f1_all` (and the group table a `paralog_group` column, next to `group`); no
  column was renamed. The group table already existed, without `f1_all`.
- **`osmo_refdb.annotate_report_levels.tsv`**, decided by the profile rule (`report_rule.py`, now shared
  by both benchmarks) on the calibration split, for `--method hmm`, at f1_all 0.5. osmotool does not read
  it yet. On v10's sequences (osmotool 0.10.0, run locally, not by the pipeline): 30 gene, opu_permease
  as a group (f1_all 0.667), 11 none: teaA, opuAC, opuBC, opuCC, opuBA, ktrD for too few positives;
  opuAA, opuCA, mrpD, trkH, ktrB below threshold. All seven families under F1 0.5 on test, and opuBC,
  are none. On plain `f1` instead of `f1_all`, opuAA, opuCA and mrpD would be reported.
- **A fixed `reason` in both manifests:** `meets_threshold`, `below_threshold`,
  `insufficient_evidence`, `out_of_scope`, `override`. The profile manifest's `reason` held free text;
  that text is now `reason_detail`, and `reason` is the code (murB: `out_of_scope`). New columns at the
  end: `reason_detail`, `rule_metric`, `threshold`, `n_eval_positives`, `min_eval_positives`. osmotool
  reads only `unit`, `report_level` and `members`. Optional `families.yaml` `report_level_reason`
  records why an override is there.
- **Minimum evidence** (`--min_eval_positives`, default 20 distinct positive calibration sequences; a
  group's summed): below it, a unit is none for `insufficient_evidence`, whatever it scored. In profile,
  `families.yaml` still decides, so this changes no profile output; on v10's calibration tables it turns
  teaA (15 sequences, f1_all 0.826) from agreeing with the rule into an `override`. `n_positive_sequences`
  is a new column of the read summaries.
- **Average precision on the test split**, per family and method, against the family's own hard
  negatives (`ap_vs_own_hard_negatives`, with `max_recall` and `ap_random_baseline`): reads
  (`results/metrics/average_precision.tsv`, reads in `average_precision_scores.tsv.gz`) and annotate
  (`results/annotate/average_precision.tsv`, proteins in `ap_scores.<method>.tsv`, from the alignments
  osmotool now keeps with `--keep_aln`; `verification.tsv` checks those best hits against osmotool's
  calls). A sequence not called as the family adds nothing, so AP is at most `max_recall`. For annotate
  hmm the ranking only reaches down to GA (`--cut_ga`).
- `PROVENANCE.json` hashes the new manifest and lists osmotool's version per step.

Checked: the new scorer reproduces every cell of v10's `results/annotate/` tables; the profile rule
replayed on v10's calibration tables gives v10's levels and cascade unchanged, apart from teaA's
reason; the stub run and `nf-test --tag stub` pass (profile `test,local`, tool versions shimmed, not in
the containers). Not run: the pipeline for real, so no read-level AP and no `n_positive_sequences` from
real reads yet.

### Report levels and cascade decided with bootstrap support (branch `decision-robustness`; release v11)

Both calibration decisions rested on point estimates. The cascade was switched on for any gain in
`f1_all`, and the level threshold was a bare `f1_all >= 0.5`. On v10 the cascade raised opu_permease's
calibration `f1_all` by 0.006 and lowered it on test (0.455 -> 0.407). Now each decision needs bootstrap
support.

- **Cluster bootstrap over the calibration evidence** (`compute_metrics.cluster_bootstrap`). It resamples
  source sequences, not reads, stratified by family and positive/hard negative, with one draw for every
  unit. The cascade comparison is paired. `benchmark_annotate.protein_bootstrap` is the same for
  proteins, in pure Python (1000 resamples of v10's 38,558 calibration proteins: 7.2 s, so no numpy
  in that container).
- **Cascade:** on only for a point gain of at least `--profile_min_cascade_gain` (0.01) that is
  positive in at least `--profile_decision_support` (0.9) of the paired resamples. On v10's calibration tables the minimum gain
  alone switches galE (+0.001), gshA (+0.002) and opu_permease (+0.006) off.
- **Level:** `f1_all` at least the mode's threshold (0.5) on the point estimate and in 0.9 of the
  resamples. Clearing
  on the point estimate only gives `none` with the new reason `unstable`. In annotate on v10's
  calibration proteins this moves mrpC (0.548, support 0.886) to `none`. In profile, families.yaml
  still sets every level, so the test can only turn a unit into an `override`.
- **Settings per mode.** Profile and annotate share the rule's machinery and its reasons, not its
  settings: reads and proteins are different benchmarks for different uses, each decided on its own
  calibration split. The parameters, all recorded in `PROVENANCE.json` (`inputs.decision_rule`):
  - profile: `profile_min_report_f1` (0.5; the old hard-coded `--min-f1`), `profile_min_eval_positives`
    (20), `profile_min_cascade_gain` (0.01), `profile_decision_support` (0.9) and
    `profile_decision_bootstrap` (1000; 0: point estimates alone);
  - annotate: `annotate_min_report_f1`, `annotate_min_eval_positives`, `annotate_decision_support` and
    `annotate_decision_bootstrap`, at the same defaults;
  - shared: `decision_bootstrap_seed` (42).

  `min_eval_positives` (above, not in a release) is split into the two `*_min_eval_positives`, and it
  was not in `PROVENANCE.json` before.
- **Manifest change (v11, not compatible with v10's columns past `min_eval_positives`):**
  - both report-level manifests gain `f1_all_p10`, `f1_all_p90`, `level_support`, `cascade_gain` and
    `cascade_gain_support` (NA in annotate);
  - `profile_cascade.tsv` gains `cascade_gain` and `cascade_gain_support`. osmotool (0.10.0 and the
    current tree) reads that file by column name and only `family`, `needs_cascade_check` and
    `hmm_short_read_threshold`, so extra columns are safe. It does not skip `#` lines, so that file
    still has no header comment;
  - the report-level manifests' header states the whole rule, that mode's settings and parameter names,
    and the seed.
- **`results/calib_metrics/decision_sensitivity.tsv`:** per unit, the level and cascade on point
  estimates alone (the cascade at bare sign), next to the rule's, with the gain and its support.
- **Tests** (`python -m unittest discover -s tests/python`):
  - the decision helpers at their boundaries;
  - the bootstrap's clusters add up to the summary tables;
  - the same seed gives the same manifest byte for byte, and the cascade comparison is paired;
  - `profile_decision_bootstrap = 0` with `profile_min_cascade_gain = 0` reproduces v10's two profile
    manifests cell for cell from v10's calibration tables (`tests/python/data/v10_calibration/`).

  `check_performance.py` checks the new columns and the provenance record.

Not run: the profile bootstrap on real calibration reads (v10 ships the tables, not the reads), so
which profile cascades lose support and which units become `unstable` is still open.

### Documentation restructured (branch `decision-robustness`)

- The README is a short overview: what osmo_refdb is, quick start, what the workflow does, and validation.
- `docs/build_options.md` lists every option with its default, and `docs/outputs.md` what each process
  publishes into the release folder.
- The `families.yaml` fields and how to add and test a family moved from the README to
  `docs/FAMILIES_SUMMARY.md`. The `families.yaml` descriptions that pointed to the README now point
  there. These are edits to `description` only, but they change the `--refs_store` key of otsA, mscL,
  mazG, mrpB, mrpC, gshA, trkH and of the shared fetch, so those are fetched again on the next build.
- `docs/validation_reports/` is no longer in the repository; references to it were removed.

### osmotool 0.10.1.1 (branch `osmotool-0.10.1.1`)

- Every osmotool step uses `docker.io/barbarahelena/osmotool:0.10.1.1` (was 0.10.0). Since 0.10.0 osmotool
  changed only help texts, `download-db` (adds v10) and `predict-nacl` (reads the release name from
  `PROVENANCE.json`); nothing the build runs behaves differently.
- The two images carry the same tools (DIAMOND 2.2.9, HMMER 3.4, Prodigal 2.6.3, OrfM 2.1.1, bwa-mem3
  0.18.0), so the database's own DIAMOND steps still match the version osmotool applies the cutoffs with.
- The modules' `environment.yml` said bwa-mem3 0.17.0; both images have 0.18.0, and the files now say so.

### Catalog decision in the profile report levels (branch `catalog-report-levels`)

- `osmo_refdb.profile_report_levels.tsv` has been decided on translated search alone, while `osmotool profile` settles reads with the gene catalog first. osmotool gave every `none` unit its catalog counts (status `catalog_only`). v10's catalog benchmark shows that this holds for some of them and not for others: murB, mrpA, otsA, mscS and mrpC reach 0.57 to 0.97 on catalog calls alone (scenario A), while the opu substrate-binding proteins and ATPases, mrpD and the trk/ktr channel have precision 0.01 to 0.29.
- The calibration reads are now also mapped, catalog calls only (`BENCHMARK_CATALOGMAP_CALIB`: `osmotool profile --catalog_only`), to the catalog benchmark's catalog A. It holds every sequence of the release, the calibration genes included, and is indexed as the release's catalog is. `BENCHMARK_METRICS_CALIB` scores those calls as method `catalog_only` and decides, per reporting unit, whether the reads the catalog settles for it can be reported. It uses the level test and the minimum evidence on the unit by itself, with the `profile_*` settings and on the same bootstrap resamples as the report level.
- New manifest columns: `catalog_reported` (`yes`, `no`; `NA` without a catalog run), `catalog_reason` (the rule's vocabulary), the catalog calls' `catalog_tp`, `catalog_fp_all`, `catalog_fn`, `catalog_precision_all`, `catalog_recall`, `catalog_f1_all`, `catalog_level_support`, and `catalog_reason_detail`. They are decided for every unit, whatever its `report_level`, and change neither the level nor the cascade. `decision_sensitivity.tsv` gets `catalog_point`, `catalog_rule`, `catalog_differs` and `catalog_level_support`.
- The catalog calls are one more configuration of the same bootstrap draws, so the existing resamples, levels and cascade are unchanged (tested). The catalog A build now runs before the calibration decision, so the test read benchmark starts after it.
- osmotool does not read the new columns yet. Its TODO (§5) lists what it needs: `catalog_only` only for `catalog_reported` `yes`, and a choice for `gene` and `group` units that fail.
- `catalog_decisions` and `catalog_only_calls` moved from `catalog_benchmark.py` into `compute_metrics.py`, which both now use.
- What osmotool does with a unit on `catalog_reported` `no`, whatever its `report_level`: it doesn't accept the catalog's call for a read the catalog calls as one of the unit's members, or finds ambiguous with one, and sends that read to translated search instead, as if the catalog had not matched it. The read is then missing from `catalog_hits.tsv`. The test catalog benchmark and the real-genome read-recall check already give such a read its translated call, and the release's `db` carries the manifest, so they follow osmotool once its image is bumped. The calibration map gets `db_calib`, which has no manifest, so the decision is made on every catalog call.

Not run: the catalog decision on real calibration reads, so which units pass is not known for v11 until the build has run. v10's test-read numbers above are the expectation.

### osmotool 0.11.1

- Every osmotool step uses `docker.io/barbarahelena/osmotool:0.11.1` (was 0.10.1.1).
- 0.11.0 reads `catalog_reported`. A unit on `no` gets no catalog counts: the reads the catalog would assign to it go to translated search instead. A `none` unit gets catalog counts only on `yes`. A manifest without the column gives its `none` units no catalog counts. In the build this changes only runs on the release's `db`, which carries the profile manifest: the test catalog benchmark and the real-genome checks with the catalog. The calibration runs use `db_calib`, without the manifest, so the levels, the cascade and `catalog_reported` are decided as before.
- 0.11.1 reads `osmo_refdb.annotate_report_levels.tsv`: `annotate --method hmm` also writes `<prefix>.unit_counts.tsv`, and `gene_counts.tsv`, `systems.tsv` and `gene_coordinates.tsv` are unchanged. No annotate step in the build sees that manifest (they get `RELEASE_BUILD.out.db`, which holds the profile files only), so nothing in the build changes. Users of a published release get the file.
- The image carries the same tools as 0.10.1.1 (DIAMOND 2.2.9, HMMER 3.4, Prodigal 2.6.3, OrfM 2.1.1, bwa-mem3 0.18.0, Python 3.11.18), read from the image.

### Report levels from the rule alone; scope for what a read profile cannot show (branch `report-levels-from-rule`)

- **`report_level` is no longer set in `families.yaml`.** Every family set it, to the rule's levels when the field was added (v10, point estimates). The rule's levels then moved and the file did not. In v11's profile manifest five units were `override` with no `report_level_reason`:

  | Unit | `families.yaml` | Rule (v11 calibration reads) |
  |---|---|---|
  | teaA | gene | none: 15 positive calibration sequences (< 20) |
  | proX | gene | none: f1_all 0.527, support 0.722 |
  | proP | gene | none: f1_all 0.519, support 0.708 |
  | betB | gene | none: f1_all 0.490, support 0.322 |
  | opu_permease | group | opuAB gene (0.685); opuBB, opuCB none (group 0.487) |

  betB and opu_permease already disagreed in v10's release manifest. On the test reads, proP and betB were below 0.5 in v10 (0.494, 0.487), and proX, proP and betB in the genus-split build. The rule now decides every level at each build. `report_level` stays as an override, and `BENCHMARK_METRICS_CALIB` stops the build on one that differs from the rule with no `report_level_reason` (`compute_metrics.unexplained_overrides`, tested on v10's tables). It used to warn.
- **`--profile_min_eval_positives` and `--annotate_min_eval_positives` 20 -> 5.** The bootstrap does not catch a unit whose few positives are all called correctly, since every resample is then perfect too; the minimum is for that case. With all n found, the one-sided 95% lower bound on recall is 0.05^(1/n): 0.55 at n = 5, 0.37 at n = 3. On v11 the minimum of 20 decided one unit, teaA (15 positives, f1_all 0.83 on reads, 1.00 on proteins). opuAC, opuBC, opuCC and opuBA (6 to 15 positives) fail on f1_all anyway; ktrD (4) stays `insufficient_evidence`.
- **`scope: annotate_only` is for a family whose read abundance says nothing about osmoadaptation, not for detection performance.** It moves from otsA, mrpC, trkH, ktrB and ktrD (set on DIAMOND precision from the v6/v7 test reads; the rule now decides them) to galE, mazG, murB (the Culligan et al. 2012 locus: three genes together in one genome, which a read profile cannot show) and cspA (in 97% of genomes). Prevalence in the v11 NaCl model's 6,334 training genomes, at most 3% NaCl / at least 10% NaCl: murB 99% / 95%, cspA 95% / 99%, galE 93% / 82%, mazG 74% / 74%. All four pass the rule on the calibration reads (f1_all 0.80 to 0.93). `osmotool annotate` reports all of them as before, and the NaCl model, built from annotate's `gene_counts.tsv`, is unchanged.
- **Expected profile units**, read from v11's manifest columns (`calibration_level`, `level_support`, `n_eval_positives`), not rerun: teaA, otsA and opuAB reported; proX, proP, betB, opuBB and opuCB `none` (proX, proP and betB still get their catalog-settled reads: `catalog_reported` `yes`, catalog f1_all 0.61, 0.60, 0.86); galE, mazG and cspA out of scope; mrpC, trkH, ktrB and ktrD `none` from the rule instead of the scope, with `catalog_reported` `no`, so osmotool reports nothing for them, as before. In annotate only teaA changes (to `gene`). Unit `opu_permease` is replaced by `opuAB`.
- **`catalog_reported` is `NA` for a family out of scope** (`catalog_reason` `out_of_scope`; the catalog numbers stay). osmotool drops an excluded family's counts, the catalog's included, but on `yes` it still lists the unit as `catalog_only`, with a catalog count of 0. v11's real-genome check shows it: in `ecoli_k12.catalog.unit_counts.tsv` murB and otsA, both in E. coli K-12, are `catalog_only` with 0.0, which reads as absent. On `NA` osmotool 0.11.1 lists the unit as `excluded` with NA, and NA is not `no`, so the catalog still settles the family's reads (they do not fall through to translated search). `check_performance.py` expects `NA` on out-of-scope rows.
- The test panel (`assets/test/families.yaml`) no longer sets `report_level` either; its five families were all `gene`, and the `real` test, not run on this branch, will show if the rule gives otherwise on its small inputs.
- Every family's `families.yaml` entry changed, and the `--refs_store` key is a hash of the entry, so a build with `--refs_store` fetches every family again.

### Real-genome read truth: each mate at its own end of the fragment (branch `fix-read-truth-mates`)

- `real_read_truth.py` read wgsim's two name coordinates as the start of mate 1 and mate 2. They are the fragment's outer ends, the same in both mates' names, and which mate is read from which end is drawn per pair (on E. coli K-12's 20,000 pairs, mate 1 sits at the left end in 1,011 of 2,000 checked and at the right end in 963). Mate 1 was therefore placed right about half the time and mate 2 never: it was put after the fragment. Mates inside a gene were unaffected; mates near a gene's ends were labelled by the wrong stretch of genome.
- The truth now places each mate by comparing its sequence with the genome at both ends (forward at the fragment's start, reverse complement at its end) and taking the end with fewer mismatches. `VALIDATION_READRECALL` gets the genome the reads were simulated from; `--read-length` is gone (each read's own length is used).
- On v11's K-12 reads, 34 of the 77 mates labelled with a target family change label (79 after the fix), and the published `ecoli_k12.real_recall_comparison.tsv` understated every method. DIAMOND recall becomes 1.0 for kdpA, mscL, nhaA, otsB, proP and proX (mscL 0.4 -> 1.0, otsB 0.714 -> 1.0, nhaA precision 0.778 -> 1.0); the catalog path's recall barely moves (kdpA 0.417, nhaA 0.25 -> 0.222), so its losses are real. Seven of the eight mates the catalog dropped on genes without an HMM hit were mates from outside the target gene.
- `tests/python/test_real_read_truth.py` covers the placement.

### Mixed-strain catalog study (branch `mixed-strain-catalog-study`)

- **`studies/mixed_strain_catalog/`**: one simulated sample (wgsim, 2x per genome, 362,292 pairs) pooling 12 real genomes grouped by measured catalog coverage (in the catalog, partly, absent but same genus as a catalogued strain, absent and distant), scored per group for DIAMOND alone and for the catalog path under three settle rules. It is not part of the pipeline; `run_study.sh` runs it in minutes with the osmotool 0.11.1 and `osmo_refdb:bwa` images, outputs in `work/` (not tracked). Its `verify` step matches the current rule against `osmotool profile --catalog` on all 58,766 settled mates.
- **Why**: on v11's E. coli K-12 recall check, 34 of 77 panel mates (as v11 reported it, with the read truth before the fix above) were ambiguous under the catalog path and got no call. Every competing placement was a short GMGC gene of the same family, labelled homolog only because it is a fragment (HMM coverage 0.23 to 0.56, bits per covered HMM position as for full-length genes).
- **Result** (shipped neighbours index): for strains in the catalog, recall is 0.54 under osmotool 0.11.1's rule, 0.70 when ambiguous reads go to DIAMOND and 0.68 for DIAMOND alone, with 619, 623 and 1,685 false calls. Strains not in the catalog, related or not, are unaffected: the catalog settles 604 of ~350,000 of their reads. Counting fragment homologs as their family adds 18 correct reads for 21 false calls among catalogued strains and is not taken up. Ambiguous-to-DIAMOND is implemented in osmotool (barbarahelena/osmotool#24).

### osmotool 0.12.0 (branch `osmotool-0.12.0`)

- Every osmotool step uses `docker.io/barbarahelena/osmotool:0.12.0` (was 0.11.1). The image carries the same tools as 0.11.1 (DIAMOND 2.2.9, HMMER 3.4, Prodigal 2.6.3, OrfM 2.1.1, bwa-mem3 0.18.0, Python 3.11.18, numpy 2.4.6, pandas 3.1.1, xgboost 3.4.2), read from the image.
- 0.12.0 changes one thing: in `profile` with translated search, a read whose valid catalog placements disagree (ambiguous) is no longer settled with no call; it goes to translated search. With `--catalog_only` it is settled as before. Measured on real reads in `studies/mixed_strain_catalog` (osmotool barbarahelena/osmotool#24).
- In the build this changes the runs with the catalog and translated search: the real-genome read recall with the catalog (`OSMOTOOL_PROFILE_RECALL_CATALOG`; `compare_real_recall.py` already takes an unsettled read's DIAMOND hit from the run's blastx) and the catalog benchmark's `catalog_A`/`catalog_B` methods. The calibration catalog runs are `--catalog_only`, so `catalog_reported` and the report levels are decided as before, as are the `catalog_only_*` methods.
- `catalog_benchmark.py`'s `hybrid_calls` rebuilds profile --catalog from `--catalog_only` runs, which still list ambiguous reads as settled. With fallback it now gives them their translated call. Checked on wgsim reads from three catalogued genomes (E. coli K-12, Christensenella minuta, Enterococcus avium; 231 ambiguous mates) with the 0.12.0 image: the old rebuild disagrees with `profile --catalog`'s `raw_count` in 22 of 117 sample x family cells, the new one in none. `tests/python/test_catalog_benchmark.py` covers it.

### Mixed-strain study: the full catalog index on a SLURM cluster (branch `study-full-catalog`)

- `studies/mixed_strain_catalog/hpc/` runs the study twice on a SLURM cluster with Apptainer, on the same reads: with v11's shipped neighbours index (1,460,140 genes) and with a full index of all 13,788,251 GMGC genes. `prepare.sh` (login node) pulls the images, fetches the gene file if missing and the genomes; `submit.sh` submits `study.sbatch` (shipped index) and `full.sbatch` (full index, after it); `compare_indexes.py` writes the two side by side.
- `run_study.sh` gains an `index` step (`osmotool index-catalog`, after checking the gene file's sha256 against the catalog's `catalog.json`; peak memory recorded with GNU time) and `WGSIM_RUN`, `BWA_RUN` and `PYTHON_RUN` for running each tool in its own container. `expected.md5` holds the checksums of the reads and truth the README's results come from.
- The full index's memory (240 GB requested) and time are not measured at this size; the job records them. Checked locally with Docker on the 6,531-gene test slice and by rerunning `truth`, `score` and `verify` in the osmotool image (byte-identical outputs); the SLURM and Apptainer parts have not run.
- The study README is no longer hard-wrapped.

### osmotool 0.12.5: OpuB and OpuC as one system (branch `osmotool-0.12.5`)

- Every osmotool step uses `docker.io/barbarahelena/osmotool:0.12.5` (was 0.12.0). 0.12.5 changes only osmotool's own code (`systems.py`, the output notes, docs and tests; barbarahelena/osmotool#25), so the `environment.yml` tool versions are carried over from 0.12.0, not read again from the image.
- `osmotool annotate` replaces the `opuB` and `opuC` systems with one, `opuB_opuC`: an ATPase (opuBA or opuCA), a permease (opuBB or opuCB) and a substrate-binding protein (opuBC or opuCC) together on one contig. The HMMs can't tell OpuB from OpuC subunits (v11's annotate report levels already report opuBA, opuBC, opuCA and opuCC at no level), so which of the two systems a genome got followed single label flips. On v11, E. faecalis V583's operon, called `opuC` on v9, was called `opuB` because one ATPase label flipped: the one FAIL in v11's `reference_systems_check.txt` (32/33 met). B. subtilis 168's opuB operon was called `opuC`, which no expectation caught.
- 0.12.5 also drops the opu substrate-binding paralog rescue (opuBC<->opuCC is now an either/or slot; no opuA call on the reference genomes used a rescue), and `subunit_count` counts one subunit per mandatory slot.
- `assets/real_genome_validation/expected_systems.tsv`: the opuC rows become `opuB_opuC` rows, present in B. subtilis 168 (it carries both opuBA-BD and opuCA-CD; the system reports presence, not copy number), S. aureus, L. monocytogenes and E. faecalis (ORFs 830-833 on NC_004668.1). E. coli K-12's opuB `info` row and opuC `absent` control merge into one `opuB_opuC` `info` row, with the yehWXYZ/osmF note kept (a true OpuB/OpuC-type homologue, low affinity and not osmoprotective; Lang et al. 2015). No new expectations for the other genomes; the check lists unexpected calls. 32 scored expectations (was 33) and one `info`.
- `check_reference_systems.py` names no systems and its 16-character system column fits `opuB_opuC`; only its docstring changed (the TSV is written next to the last release's output, not the first).
- This is a reporting change only: `families.yaml`, the HMMs, the cutoffs and the report levels are unchanged. The NaCl model's features don't use systems (default groups `base` and `families`), so it doesn't change either.
- osmotool's 0.12.5 test on the nine reference genomes: `opuB_opuC` present in B. subtilis, L. monocytogenes, S. aureus and E. faecalis, absent in the other five (E. coli K-12: 2 of 3 subunits, no binding protein). Against the new table that is 32/32 met. The build's own `reference_systems_check.txt` comes from the next build.

### NaCl model on annotate's reporting units (branch `nacl-reported-units`)

- **The NaCl model reads only what `osmotool annotate` reports.** It was trained on all 44 per-family counts, whatever annotate's report levels said. In v11's model, SHAP ranks 11, 12 and 14 (opuCB, opuBB, mrpD) and 16–19 (opuAA, opuAC, trkH) are families annotate doesn't report per gene. Those panels read each feature as a gene ("mrpD raises the prediction"), while annotate's own benchmark says those labels can't be called reliably. And `predict-nacl` used counts that `unit_counts.tsv` tells users not to trust.
- `train.py --annotate-report-levels` (NACL_MODEL gets the release's `osmo_refdb.annotate_report_levels.tsv`): a unit at level `gene` is a family feature; a unit at level `group` is one feature, the sum of its members' `raw_count`; a family at level `none` is left out. The breadth summaries, used by the salt-in detector, are recounted over the families read. The training table gets the group columns.
- On v11: 34 features instead of 47. Dropped: opuAA, opuAC, opuBA, opuBC, opuCA, opuCC, mrpC, mrpD, trkH, ktrB, ktrD (level `none`) and opuAB, opuBB, opuCB, replaced by `opu_permease` (level `group`; present in 70% of Set A, Spearman 0.17 with NaCl max). galE, murB and mazG stay: annotate reports them. Systems were considered as a replacement and not adopted.
- `feature_schema.json` gets `family_groups`, `families_not_reported` and the report levels' sha256. With a group it is schema version 2, which needs osmotool >= 0.12.6 (barbarahelena/osmotool#26); an older osmotool refuses the model instead of reading the group as missing. `min_osmotool_version_inference` is 0.12.6 (`train.py` `MIN_OSMOTOOL_GROUPS`).
- `features.py` (`read_report_levels`, `group_features`), `predict.py` and the model card follow. `tests/python/test_nacl_features.py` covers them on v11's report levels.
- Every osmotool step uses `docker.io/barbarahelena/osmotool:0.12.6` (was 0.12.5). 0.12.6 changes only `predict-nacl` (schema 2, barbarahelena/osmotool#26), which the build doesn't run, so annotate, profile and build-catalog outputs are unchanged. The tool versions are carried over from 0.12.0.
- The BacDive phenotype analyses (`BACDIVE_ANALYZE`) and their figures still use all families.
- Retrained in the v11 `--bacdive_full` build (osmotool 0.12.6). Nested CV Spearman, genus-blocked 0.671 (47-feature v11 model 0.674), family-blocked 0.654 (0.654); MAE 2.55 / 2.68. `opu_permease` is SHAP rank 3 (fold ranks 3–5). The salt-in detector's threshold, picked by `train.py`, is 0.7 (precision 0.88, recall 0.96). osmotool 0.12.6 `predict-nacl` applies the model to the real-genome validation genomes. `docs/nacl_model.md` has the v11 results.
- No ridge model in the NaCl model's outputs. `train.py` drops the ridge CV baseline (0.624 genus-blocked, below the HGB baseline's 0.662), and `explain.py` drops `ridge_coefficients.tsv` and the ridge/SHAP sign agreement in the model card. The BacDive validation's per-family correlations (`rho`, `rho_given_baselines`, `within_genus_r` from `family_ranking.tsv`), which sat in that file, are now columns of `explain/shap_importance.tsv`. The model itself doesn't change. The BacDive phenotype analysis's own ridge CV (`analyze_extended.py`) stays.
