import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_esvee import BamSample, EsveeAnnotations, EsveeReference, esvee

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
analysis = gwf.task(
    esvee(
        tumor=BamSample("Case-T", "data/Case-T.bam", "data/Case-T.bam.bai"),
        normal=BamSample("Case-N", "data/Case-N.bam", "data/Case-N.bam.bai"),
        reference=EsveeReference("data/reference.fa", "data/reference.fa.fai", "data/reference.dict"),
        annotations=EsveeAnnotations(
            "data/pon.bed", "data/pon.bedpe", "data/hotspots.bedpe",
            "data/repeats.fa", "data/unmap.tsv",
        ),
        resources=profile["resources"],
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    key="example",
    result_dir="esvee",
)
discordant_stats = analysis.outputs["discordant_stats"]
