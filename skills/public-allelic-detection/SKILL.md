---
name: public-allelic-detection
description: Count alleles at a human SNV in public ATAC, RNA or ChIP libraries, or screen RNA chromosome arms for allelic dosage shifts. Use for regional access, a focal k-mer shortlist, a transfer estimate and assay-aware reports.
---

Use the installed `allelic` CLI from this repository. The tutorial and sample manifests are in the repository root under `TUTORIAL.md` and `examples/cached/`.

For a focal SNV, record the native assembly, contig and reference allele. Run `allelic scan` with the alignment and index when available. Supply a called-cell list for cell-resolved data. Keep IP, input, donor and replicate identities in the manifest. For raw-only runs, use cached sequence-index evidence, cached unitigs, or the `probes` and `import-hosted` commands. Report which runs had a hit and which had no usable evidence.

Logan has three modes; see `LOGAN_WORKFLOW.md`. In hosted mode (Logan v1, SRA through 10 December 2023), a person submits probes in the Logan-Search dashboard. Logan publishes no API or rate limits, so never automate the dashboard or call its endpoints. Prepare `hosted-queue` and record results with `hosted-ledger`. In local mode, run `logan-plan` (header checks only), then `logan-scan` and `logan-collect` to stream Logan v1.2 unitig files. Use `adapters/uger-logan` on Broad UGER, or `adapters/aws-batch-logan` without a cluster. Show the plan's runs, bytes and missing objects before scanning. A plan above the scan budget needs a receipt from `approve-logan`. Only the user types its confirmation phrase. Treat a missing object as unresolved, not as a negative, and a failed run as unscanned.

For an RNA arm query, select the sample from its metadata. Use `arm-panel`, `arm-count` and `arm-report`. Record the baseline and whether ascertainment used split RNA molecules, matched DNA or proxy DNA. Skip k-mer screening for this mode.

Show the selected runs, compressed bytes and unknown sizes from `raw-plan.json` before raw acquisition. Let the user review the adapter and configuration and explicitly approve this plan. An agent must never supply the confirmation phrase on the user's behalf. Use the matching receipt with `allelic align`. A changed plan requires fresh user approval.

Report counts and coverage failures separately. Treat allele fractions from one donor or one IP as observations. State whether genotype evidence, mapping-bias checks and matched controls support any biological inference.
