# GeneArbiter 0.4.1 Windows User Guide

GeneArbiter arbitrates candidate gene models within a fixed, auditable engineering workflow by combining an existing genome annotation, candidate annotations, and optional biological evidence. It outputs a downstream-ready clean GFF3, a compact provenance trace GFF3, and a compact ID mapping table.

## Launch

1. Extract the downloaded ZIP archive completely to a local folder.
2. Keep `GeneArbiter.exe`, `genearbiter-worker.exe`, and `_internal` together in the same directory.
3. Double-click `GeneArbiter.exe`.

This standalone bundle already includes Python and all required runtime libraries, so no separate Python installation is needed. It targets 64-bit Windows 10/11. Because this is an unsigned research application, Windows SmartScreen may display a prompt on first launch; verify the download source and published SHA256 checksum before running.

## Inputs

- **Current Annotation GFF3** (required): The complete genome-wide annotation backbone to be revised.
- **Candidate GFF3 Files** (required, 1–3 files): Listed top-to-bottom as a tie-breaking source priority when evidence is close.
- **Reference Genome FASTA** (optional, recommended): Used for candidate CDS sequence and coding quality checks.
- **RNA Splice Junctions** (optional): `merged_splice_junctions.tsv`.
- **Homologous Protein** (optional): miniprot/Spaln-style alignment GFF3/GTF.
- **Long-Read Directory** (optional): GeneArbiter long-read summary directory.
- **DeepSeek API Key** (required): Passed only to the worker process for the current run.
- **Model**: `DeepSeek Chat (Standard)` or `DeepSeek Reasoner (Thinking)`.
- **Concurrent Requests**: Controls concurrent API requests (not CPU threads).
- **New Output Directory** (required): Must be a new directory that does not already exist.

All GFF3 files, evidence files, and the optional FASTA must come from the same genome assembly with consistent chromosome names and coordinate systems. Candidate order is only used as a tie-breaker when evidence is close and never overrides clear biological evidence.

## Evidence Formats

The RNA splice junction TSV must include at least the following columns:

```text
chrom
intron_start_1based
intron_end_1based
strand
junction_read_count
sample_support_count
supporting_samples
```

RNA intron coordinates use 1-based closed intervals. Primary features in the homologous protein GFF/GTF should be `mRNA`, `match`, `protein_match`, or `cDNA_match`; including `Target` and `Identity` attributes is recommended.

GeneArbiter can still run without a genome FASTA, but candidate CDS sequence and coding quality checks will be skipped. It can also run without RNA, protein, or long-read evidence, though biological support will be limited and results should be reviewed carefully.

## Running & Outputs

After filling in the inputs, click **Run GeneArbiter**. You can expand the run log during execution to monitor each stage. Do not move input files or disconnect from the network while a run is active.

Upon completion, the selected output directory contains:

```text
results/
  annotation.clean.gff3
  annotation.trace.gff3
  id_mapping.tsv.gz
  run_summary.txt

work/
  Full audit intermediate files and per-step logs
```

- `annotation.clean.gff3`: Clean structural annotation ready for downstream analyses.
- `annotation.trace.gff3`: Shares the exact structures and IDs of the clean GFF3, with compact provenance attributes at the gene and transcript levels.
- `id_mapping.tsv.gz`: Records current lineages and selected origins for changed models without repeating unchanged IDs.
- `run_summary.txt`: Summarizes run status, model profile, and output locations.

## API Key & Privacy

Your API key is never written to GeneArbiter configuration files, logs, or output files. Only arbitration cards requiring model decisions are sent to the selected DeepSeek API; GeneArbiter never uploads full genome FASTA sequences and does not allow the model to invent new genomic coordinates. If an API call fails, the run stops with an error rather than silently falling back to internal test rules.

## Scope of Use

GeneArbiter produces evidence-constrained annotation revisions rather than independent ground truth or accuracy guarantees. For formal research use, inspect the run logs, trace GFF3, and ID mapping alongside your project's own quality control and biological validation.
