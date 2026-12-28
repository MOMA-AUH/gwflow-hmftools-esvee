# gwflow-hmftools-esvee

Supply EsveeAnnotations to use cohort panels, hotspot, repeat-mask, and unmapping resources. A decoy BWA image is optional.

Run ESVEE 2.0.1 on a paired Illumina whole genome with GRCh38. Supply
coordinate-sorted BAMs, indexes, and distinct names matching all read groups.
See [the workflow](example/workflow.py). The task retains `somatic_vcf`,
`germline_vcf`, and `unfiltered_vcf`, each with a matching `_tbi` output.
Use `discordant_stats` for the paired read statistics collected during
ESVEE preparation. The TSV uses the tumor sample name.

For real data, pass `genome_image` to `EsveeReference` with a BWA-MEM
`.img` built for the identical FASTA and contig order. If omitted, the
task builds it in its working directory. Budget extra memory, time, and
disk space for indexing. Use standard GRCh38 chromosome ordering. ESVEE
uses contig order to interpret alignments.

Use matching BED and BEDPE panels, a hotspot BEDPE, RepeatMasker
annotations, and an unmapping TSV with the reference build. Review filters. Scientific agreement with the upstream
pipeline has not been evaluated.

## Install for a workflow

Use the release Conda command on Linux x86-64 with Apptainer. Configure
`GWFLOW_IMAGE_CACHE` as a shared writable directory if needed. Local builds
require an absolute `image` path to the SIF. Set cores, memory, and walltime
in resources.

## Validate

Run `python -m unittest discover -s tests/unit` with the package installed.
Run `python prepare.py` from example with Samtools 1.25. Start
`gwflow -b local workers -n 2 --max-memory 4g` in another terminal there.
Run `gwflow -b local run` and `gwflow -b local wait`. The simulated tumor
contains a deletion between chr1 positions 70000 and 70251.
See [release instructions](docs/releasing.md) for native validation.
