import unittest

from gwflow_hmftools_esvee import BamSample, EsveeReference, esvee


def build(**changes):
    args = dict(tumor=BamSample("T", "a", "ai"), normal=BamSample("N", "b", "bi"),
                reference=EsveeReference("ref", "fai", "dict", "img"),
                resources=dict(cores=2, memory="4g", walltime="00:20:00"), image="/esvee.sif")
    return esvee(**(args | changes))


class EsveeTests(unittest.TestCase):
    def test_panel_and_decoy_inputs(self):
        from gwflow_hmftools_esvee import EsveeAnnotations
        annotations = EsveeAnnotations("sgl.gz", "sv.gz", "hot", "mask.gz", "unmap", "decoy")
        target = build(annotations=annotations).targets["process"]
        self.assertIn("-decoy_genome decoy.img", target.spec)
        self.assertEqual(target.stage_as["pon.bedpe.gz"], "sv.gz")
        self.assertEqual(target.stage_as["hotspots.bedpe"], "hot")
        self.assertIn("-repeat_mask_file repeats.fa.gz", target.spec)

    def test_paired_calls(self):
        task = build()
        target = task.targets["process"]
        self.assertCountEqual(target.inputs, ["a", "ai", "b", "bi", "ref", "fai", "dict", "img"])
        self.assertEqual(target.stage_as["reference.fa.img"], "img")
        self.assertEqual(set(task.retained), {f"{kind}_{ext}" for kind in ("somatic", "germline", "unfiltered")
                                               for ext in ("vcf", "tbi")} | {"discordant_stats"})
        self.assertIn("T.esvee.prep.disc_stats.tsv", target.outputs)
        self.assertNotIn("BuildImage.java", target.spec)
        generated = build(reference=EsveeReference("ref", "fai", "dict")).targets["process"]
        self.assertIn("BuildImage.java", generated.spec)

    def test_invalid_inputs(self):
        for args in (dict(tumor=None), dict(normal=BamSample("T", "b", "bi")), dict(resources={}),
                     dict(image="relative"), dict(reference=None)):
            with self.subTest(args=args), self.assertRaises((ValueError, TypeError)):
                build(**args)
