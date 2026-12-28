import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import BamSample

from .inputs import EsveeAnnotations, EsveeReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


_BUILD_IMAGE = """import org.broadinstitute.hellbender.utils.bwa.BwaMemIndex;

class BuildImage {
    public static void main(String[] args) {
        BwaMemIndex.createIndexImageFromFastaFile(args[0], args[0] + ".img");
    }
}
"""


@task_template
def esvee(*, tumor: BamSample, normal: BamSample, reference: EsveeReference,
          resources: Mapping, annotations: EsveeAnnotations | None = None,
         image: str | Path | None = None) -> Task:
    """Call paired structural variants with ESVEE and retain indexed VCFs and discordant read statistics."""
    if not isinstance(tumor, BamSample) or not isinstance(normal, BamSample):
        raise TypeError("tumor and normal must be BamSample instances")
    if not isinstance(reference, EsveeReference):
        raise TypeError("reference must be an EsveeReference")
    if tumor.sample_name == normal.sample_name:
        raise ValueError("Sample names must be distinct")
    if any(len(s.sample_name + ".esvee.prep.fragment_length.tsv") > 255 for s in (tumor, normal)):
        raise ValueError("ESVEE filename exceeds 255 bytes")
    options, heap = job_budget(resources)
    staged = {
        "tumor.bam": tumor.bam, "tumor.bam.bai": tumor.bai,
        "normal.bam": normal.bam, "normal.bam.bai": normal.bai,
        "reference.fa": reference.fasta, "reference.fa.fai": reference.fai,
        "reference.dict": reference.sequence_dict,
    }
    run = ["micromamba", "run", "-p", _PREFIX]
    checks = files(__package__).joinpath("preflight.py").read_text()
    steps = [shlex.join([*run, "python", "-Ic", checks, tumor.sample_name, normal.sample_name])]
    if reference.genome_image is None:
        # Use the same JNI library to build and read the index image.
        steps.append("printf '%s' " + shlex.quote(_BUILD_IMAGE) + " > BuildImage.java")
        steps.append(shlex.join([*run, "java", f"-Xmx{heap}m", "-cp",
                                 f"{_PREFIX}/share/hmftools-esvee-2.0.1-2/esvee.jar",
                                 "BuildImage.java", "reference.fa"]))
    else:
        staged["reference.fa.img"] = reference.genome_image
    outputs = {"discordant_stats": f"{tumor.sample_name}.esvee.prep.disc_stats.tsv"}
    for kind in ("somatic", "germline", "unfiltered"):
        name = f"{tumor.sample_name}.esvee.{kind}.vcf.gz"
        outputs[kind + "_vcf"] = name
        outputs[kind + "_tbi"] = name + ".tbi"
    extra = []
    if annotations is not None:
        if not isinstance(annotations, EsveeAnnotations):
            raise TypeError("annotations must be EsveeAnnotations")
        files_to_stage = [
            ("-pon_sgl_file", "pon.bed", annotations.pon_breakends),
            ("-pon_sv_file", "pon.bedpe", annotations.pon_breakpoints),
            ("-known_hotspot_file", "hotspots.bedpe", annotations.known_hotspots),
            ("-repeat_mask_file", "repeats.fa", annotations.repeat_mask),
            ("-unmap_regions", "unmap.tsv", annotations.unmap_regions),
            ("-decoy_genome", "decoy.img", annotations.decoy_image),
        ]
        for option, name, path in files_to_stage:
            if path is not None:
                if str(path).endswith(".gz"):
                    name += ".gz"
                staged[name] = path
                extra.extend([option, name])
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    steps.append(shlex.join([
        *run, "esvee", f"-Xmx{heap}m", "-tumor", tumor.sample_name, "-tumor_bam", "tumor.bam",
        "-reference", normal.sample_name, "-reference_bam", "normal.bam",
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-bamtool", f"{_PREFIX}/bin/sambamba", "-sequencing_type", "ILLUMINA",
        *extra, "-threads", str(options["cores"]), "-esvee_prep_dir", "./", "-output_dir", "./",
    ]))
    target << " && ".join(steps)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
