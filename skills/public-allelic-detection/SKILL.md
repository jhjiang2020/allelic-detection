---
name: public-allelic-detection
description: Count alleles at a human SNV in public ATAC, RNA or ChIP libraries, or screen RNA chromosome arms for allelic dosage shifts. Use for regional access, a focal k-mer shortlist, a transfer estimate and assay-aware reports.
---

Use the installed `allelic` CLI from this repository. The tutorial and sample manifests are in the repository root under `TUTORIAL.md` and `examples/cached/`.

For a focal SNV, record the native assembly, contig and reference allele. Run `allelic scan` with the alignment and index when available. Supply a called-cell list for cell-resolved data. Keep IP, input, donor and replicate identities in the manifest. For raw-only runs, use cached sequence-index evidence, cached unitigs, or the `probes` and `import-hosted` commands. Report which runs had a hit and which had no usable evidence.

For an RNA arm query, select the sample from its metadata. Use `arm-panel`, `arm-count` and `arm-report`. Record the baseline and whether ascertainment used split RNA molecules, matched DNA or proxy DNA. Skip k-mer screening for this mode.

Show the selected runs, compressed bytes and unknown sizes from `raw-plan.json` before raw acquisition. Let the user review the adapter and configuration and explicitly approve this plan. An agent must never supply the confirmation phrase on the user's behalf. Use the matching receipt with `allelic align`. A changed plan requires fresh user approval.

Report counts and coverage failures separately. Treat allele fractions from one donor or one IP as observations. State whether genotype evidence, mapping-bias checks and matched controls support any biological inference.
