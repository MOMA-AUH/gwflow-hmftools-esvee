"""Generate two indexed alignments containing a tumor-specific deletion."""
from pathlib import Path
from random import Random
import subprocess

data = Path("data")
data.mkdir()
rng = Random(21)
seq = "".join(rng.choices("ACGT", k=101000))
ref = data / "reference.fa"
ref.write_text(">chr1\n" + seq + "\n")
subprocess.run(["samtools", "faidx", ref], check=True)
subprocess.run(["samtools", "dict", "-o", data / "reference.dict", ref], check=True)
for sample in ("Case-T", "Case-N"):
    sam = data / f"{sample}.sam"
    with sam.open("w") as out:
        print("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:101000", file=out)
        print(f"@RG\tID:one\tSM:{sample}\tPL:ILLUMINA", file=out)
        # Twenty distinct fragments spanning a 250-base deletion in the tumor.
        for i in range(40):
            start = 69940 - i
            split = 70001 - start
            deletion = 250 if sample == "Case-T" and i < 20 else 0
            mate = start + 200 + deletion
            left = seq[start-1:70000] + seq[70000+deletion:70000+deletion+150-split]
            cigar = f"{split}M250D{150-split}M" if deletion else "150M"
            print(f"sv{i}", 99, "chr1", start, 60, cigar, "=", mate, 350+deletion,
                  left, "I"*150, "RG:Z:one", f"NM:i:{deletion}", sep="\t", file=out)
            print(f"sv{i}", 147, "chr1", mate, 60, "150M", "=", start, -350-deletion,
                  seq[mate-1:mate+149], "I"*150, "RG:Z:one", "NM:i:0", sep="\t", file=out)
    bam = sam.with_suffix(".bam")
    subprocess.run(["samtools", "sort", "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    sam.unlink()


# Test-only regions away from the simulated deletion.
(data / "pon.bed").write_text("chr1\t500\t501\t.\t5\t+\n")
(data / "pon.bedpe").write_text("chr1\t500\t501\tchr1\t800\t801\t.\t5\t+\t-\n")
(data / "hotspots.bedpe").write_text("chr1\t500\t501\tchr1\t800\t801\tTEST1_TEST2\t0\t+\t-\n")
(data / "unmap.tsv").write_text("Chromosome\tPosStart\tPosEnd\tMaxDepth\nchr1\t2000\t2100\t500\n")
(data / "repeats.fa").write_text("SW\nscore\n\n100 0 0 0 chr1 3000 3050 (0) + TEST LINE 1 50 (0) 1\n")
