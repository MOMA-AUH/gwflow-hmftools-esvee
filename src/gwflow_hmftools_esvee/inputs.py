from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class EsveeReference:
    """GRCh38 reference and optional prebuilt BWA-MEM index image."""

    fasta: str | Path
    fai: str | Path
    sequence_dict: str | Path
    genome_image: str | Path | None = None

    def __post_init__(self):
        for name in ("fasta", "fai", "sequence_dict", "genome_image"):
            value = getattr(self, name)
            if value is None and name == "genome_image":
                continue
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{name} requires a file path")


@dataclass(frozen=True)
class EsveeAnnotations:
    """Build-matched GRCh38 annotation files."""

    pon_breakends: str | Path
    pon_breakpoints: str | Path
    known_hotspots: str | Path
    repeat_mask: str | Path
    unmap_regions: str | Path
    decoy_image: str | Path | None = None

    def __post_init__(self):
        for name, value in vars(self).items():
            if name == "decoy_image" and value is None:
                continue
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{name} requires a file path")
