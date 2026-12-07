# GeneArbiter Windows GUI Build Source

This is the compact Windows desktop GUI build package for GeneArbiter 0.4.1. The GUI only collects user inputs and invokes the bundled GeneArbiter core; candidate building, evidence interpretation, model response validation, ID reconciliation, and GFF3 release are all handled by the bundled core package.

## Interface Scope

- Single-page desktop interface titled **GeneArbiter**, with a top-right dog-ear `?` button opening the input format guide.
- One current/backbone GFF3 and 1–3 reorderable candidate GFF3 files.
- Optional reference genome FASTA, RNA splice junction TSV, homologous protein GFF/GTF, and long-read summary directory.
- Exposes the bundled DeepSeek profiles: `DeepSeek Chat (Standard)` and `DeepSeek Reasoner (Thinking)`.
- Temperature is fixed at 0; fixed engineering arbitration rules are enforced internally.
- API key is passed only through the worker process environment and is never written to configuration files, logs, or outputs.
- Outputs `annotation.clean.gff3`, `annotation.trace.gff3`, `id_mapping.tsv.gz`, and `run_summary.txt`.

The internal `local_rule` profile is only used for offline build smoke testing; it is not exposed in the GUI and never silently replaces the API on failure.

## Building on Windows

Use Windows 10/11 with x64 Python 3.11 or 3.12. This folder contains the complete build source. The first build requires internet access to install `PySide6`, `PyInstaller`, and `PyYAML` from PyPI.

1. Copy or extract this source folder to a short ASCII path, e.g. `C:\GeneArbiterBuild`.
2. Open PowerShell in that directory.
3. Run:

```powershell
Set-ExecutionPolicy -Scope Process Bypass
.\build_windows.ps1
```

The build script will:

1. Create an isolated virtual environment `.venv-windows`.
2. Install build dependencies.
3. Run GUI input-model unit tests and bytecode compilation checks.
4. Build `GeneArbiter.exe` and internal `genearbiter-worker.exe`.
5. Remove the unused Qt Virtual Keyboard component and run GUI startup, worker startup, and a tiny offline workflow.
6. Include the project license, [third-party notices](THIRD_PARTY_NOTICES.md), and dependency versions.
7. Package `release\GeneArbiter-Windows-x64-0.4.1.zip` and its `.sha256` checksum.

End users simply extract the Windows ZIP archive, keep the entire `GeneArbiter` folder intact, and double-click `GeneArbiter.exe`. Do not move the executable out of its folder, as it depends on the adjacent worker executable and `_internal` runtime libraries.

## Input Constraints

- The current GFF3 is the complete annotation backbone to revise.
- Candidate GFF3 order is used as a tie-breaker only when evidence is close.
- All GFF3 files, evidence files, and optional FASTA must correspond to the same genome assembly and coordinate system.
- FASTA is optional; omitting it skips candidate CDS sequence and coding quality checks.
- RNA splice junction TSV requires at least:

```text
chrom  intron_start_1based  intron_end_1based  strand
junction_read_count  sample_support_count  supporting_samples
```

- Protein evidence accepts miniprot/Spaln-style GFF3/GTF files (`Target` and `Identity` attributes recommended).
- Long-read evidence expects the GeneArbiter summary directory rather than individual intermediate TSV files.
- The output directory must be a new path that does not yet exist.

## Outputs

After a successful run, public outputs are written to `<output_dir>/results/`:

```text
annotation.clean.gff3
annotation.trace.gff3
id_mapping.tsv.gz
run_summary.txt
```

Full audit intermediates and per-step logs are saved under `<output_dir>/work/`.
