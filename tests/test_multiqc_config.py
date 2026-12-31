#!/usr/bin/env python3
"""multiqc_config.yaml must unify General Statistics sample names.

The fastp / samtools / bcftools modules derive sample names
from log filenames, which carry module suffixes (and fastp names can
carry an Illumina lane suffix). Without cleaning, one sample appears as
three General Statistics rows. The ``extra_fn_clean_exts`` rules in
minMutFinder-nf/multiqc_config.yaml strip those suffixes; this test
applies the rules (in order, per module) to the sample names seen in a
real report and to the filenames the current pipeline generates, and
asserts they collapse to one row per sample while distinct samples
stay distinct. Rules are scoped by MultiQC module id (``fastp``,
``samtools``, ``bcftools``).
"""
import re
import unittest
from pathlib import Path

import yaml

CONFIG = Path(__file__).resolve().parent.parent / "minMutFinder-nf" / "multiqc_config.yaml"

# The 48 General Statistics rows from a real report (16 samples x 3).
REPORT_SAMPLES = [
    "2728B_S2", "2728B_prot_variants", "2728B_samtools_stats",
    "2728_S30", "2728_prot_variants", "2728_samtools_stats",
    "2730B_S3", "2730B_prot_variants", "2730B_samtools_stats",
    "2730_S31", "2730_prot_variants", "2730_samtools_stats",
    "2731B_S4", "2731B_prot_variants", "2731B_samtools_stats",
    "2731_S32", "2731_prot_variants", "2731_samtools_stats",
    "2868B_S6", "2868B_prot_variants", "2868B_samtools_stats",
    "2868_S33", "2868_prot_variants", "2868_samtools_stats",
    "2870B_S7", "2870B_prot_variants", "2870B_samtools_stats",
    "2870_S34", "2870_prot_variants", "2870_samtools_stats",
    "2960B_S5", "2960B_prot_variants", "2960B_samtools_stats",
    "2960_S35", "2960_prot_variants", "2960_samtools_stats",
    "CMV2B_S1", "CMV2B_prot_variants", "CMV2B_samtools_stats",
    "CMV2_S29", "CMV2_prot_variants", "CMV2_samtools_stats",
    "NegB_S8", "NegB_prot_variants", "NegB_samtools_stats",
    "Neg_S36", "Neg_prot_variants", "Neg_samtools_stats",
]

# Which module produced each row, by its suffix (the only way to tell
# from the sample name alone; matches the filename origins in
# from_fq_to_vcf.nf / multiqc.nf). Returned as the MultiQC module id,
# which is what multiqc_config.yaml's ``extra_fn_clean_exts[].module``
# keys use ("fastp", "samtools", "bcftools" — not the suffix names).
def module_of(name: str) -> str:
    if name.endswith("_fastp") or re.search(r"_S\d+$", name):
        return "fastp"
    if name.endswith("_samtools_stats"):
        return "samtools"
    if name.endswith(("_bcftools_stats", "_prot_variants")):
        return "bcftools"
    raise AssertionError(f"no module for {name!r}")


def clean(name: str, rules: list[dict]) -> str:
    """Apply the module's regex rules in order, as MultiQC does.

    The module is resolved once from the original name (a later rule
    may clean a name that no longer carries a recognizable suffix)."""
    module = module_of(name)
    for rule in rules:
        if rule.get("module") == module:
            name = re.sub(rule["pattern"], "", name)
    return name


class MultiqcConfigTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = yaml.safe_load(CONFIG.read_text(encoding="utf-8"))
        cls.rules = cls.config["extra_fn_clean_exts"]

    def test_rules_present_and_scoped(self):
        self.assertTrue(self.rules)
        for rule in self.rules:
            self.assertEqual(rule["type"], "regex")
            self.assertIn(rule["module"], {"fastp", "samtools", "bcftools"})
        modules = {r["module"] for r in self.rules}
        self.assertEqual(modules, {"fastp", "samtools", "bcftools"})

    def test_report_samples_collapse_to_16(self):
        cleaned = [clean(s, self.rules) for s in REPORT_SAMPLES]
        self.assertEqual(len(set(cleaned)), 16, sorted(set(cleaned)))
        # Every sample's three rows land on the same base name.
        from collections import Counter

        self.assertEqual(Counter(cleaned).most_common(1)[0][1], 3)
        self.assertTrue(all(v == 3 for v in Counter(cleaned).values()))

    def test_current_code_filenames_collapse(self):
        cases = {
            "2728B_fastp": "2728B",
            "2728B_S2_fastp": "2728B",  # lane suffix + module suffix
            "2728B_samtools_stats": "2728B",
            "2728B_bcftools_stats": "2728B",
            "2728B_prot_variants": "2728B",  # legacy bcftools naming
        }
        for raw, expected in cases.items():
            self.assertEqual(clean(raw, self.rules), expected, raw)

    def test_distinct_samples_stay_distinct(self):
        self.assertNotEqual(clean("2728B_S2", self.rules), clean("2728_S30", self.rules))
        self.assertEqual(clean("2728B_S2", self.rules), "2728B")
        self.assertEqual(clean("2728_S30", self.rules), "2728")


if __name__ == "__main__":
    unittest.main()
