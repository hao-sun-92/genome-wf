# tiny_dataset — Smoke Test Dataset

This directory provides the input data for the end-to-end smoke test of genome_wf / analysis_wf.
**All sequences are synthetic** and contain no real (unpublished) data, so it is safe to include in a public repository.

## Contents

| File | Description |
|---|---|
| `make_synthetic_genomes.py` | Generates 5 synthetic genomes (species group SYN1-SYN4 + outgroup SYN_OUT, ~350 kb each) |
| `genomes/` | Generated FASTA files (created by running the generator script; not shipped with the repository, can be regenerated at any time) |
| `metadata.csv` | Representative genome metadata (columns Genome, Is_Rep; all 1s means all genomes participate in the analysis) |
| `calibration.tsv` | Molecular clock calibration example (outgroup / mrca / root, loose priors, used only in full mode) |

## Design Notes

- Genomes are built from ~220 shared gene families + per-genome unique genes + random spacers
- Within-family substitution rates increase with "evolutionary distance" (within species group 3% → between groups 6% → outgroup 12%)
- Genes carry typical bacterial structure (ATG start, stop codons, AGGAGG RBS) so Prodigal can predict them normally
- Families are shared across genomes, ensuring usable signal for OrthoFinder / fastANI / MAFFT / IQ-TREE

## Usage

Generate the genomes (deterministic, seed=42 for reproducibility):

```bash
python test/tiny_dataset/make_synthetic_genomes.py --outdir test/tiny_dataset/genomes
```

One-shot smoke test (conda environments must already be installed via install.sh):

```bash
bash test/run_smoke_test.sh          # quick: self-check + Step 1-3 + result assertions
bash test/run_smoke_test.sh full     # full: quick + OrthoFinder/MAFFT/IQ-TREE
```

On Windows, use `test\run_smoke_test.bat` instead.

Run the full chain on real data (data never leaves the local machine):

```bash
python genome_wf.py -i <real genome directory> -o <output directory> --metadata <metadata.csv> --run-analysis
```
