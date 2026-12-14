# Reproducing the benchmark

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


Each dataset README identifies the original inputs and design. `scripts/` holds reviewed copies of the successful local analysis code. Scripts may use workstation-specific paths and require configuration; do not substitute default parameters for recorded ones. Obtain public reads using the listed SRA accessions and appropriate download tools (SRA Toolkit or ENA); obtain the exact reference releases identified in the methods and scripts. Do not distribute private inputs. For Mouse_METTL3, public accession/data availability has not been verified.

Use the recorded versions, reference release, alignment flags, strand conventions, filters, sample grouping, replicate definitions and statistical models. Preserve exact original run parameters. Do not mistake a source-code commit or version label for the identity of a frozen binary. Record per-run executable checksum and source commit/diff, reference checksums, environment and run commands locally. Only public-safe textual descriptions and scripts are included here. Do not commit FASTQ, BAM/SAM/CRAM, GTF/FASTA, index files, count matrices, result tables, logs with private paths, figures, patient identifiers or compiled artifacts.

For PAS-seq, the validated alignment script supersedes the initial failing alignment stage; use the successful trimming portion of the original preprocess script only. Validate input counts against the trim report and require nonempty alignments. See the dataset README and methods. Use the final installed LAPA compatibility patches and exact environment; do not treat originally delivered templates as proof of execution.

Development checks: complete `mvn clean verify` after every source change. Run `tests/run_tests.sh` and confirm its final success marker as well as cross-mode regression tests. The heterogeneous DM calibration failure is separate from engineering test success and must remain documented. No tag relocation or silent replacement of existing binary assets.
