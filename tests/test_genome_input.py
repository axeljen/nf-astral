import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class GenomeInputTest(unittest.TestCase):
    def run_windows(self, root, genome=None, random=False):
        # Exercise the actual workflow through window generation, without tree inference.
        source = (ROOT / "main.nf").read_text()
        source = source.split(
            "    // ---- per-sample consensus genome (computed once per sample) ----"
        )[0]
        source = source.replace("from './modules/", f"from '{ROOT}/modules/")
        source += """
    ch_windows.map { chrom, start, end, window_id ->
        "${chrom}\\t${start}\\t${end}\\t${window_id}"
    }.collectFile(name: 'observed.bed', newLine: true, storeDir: workflow.launchDir)
    PREPARE_MASK.out.noncallable.subscribe { sample, bed ->
        bed.copyTo(file("${sample}.observed.bed"))
    }
}
"""
        (root / "main.nf").write_text(source)
        (root / "reference.fa").write_text(
            ">scaffold_1\n" + "A" * 100 + "\n>scaffold_2\n" + "C" * 100 + "\n"
        )
        (root / "callable.bed").write_text(
            "scaffold_1\t0\t50\nscaffold_2\t0\t50\n"
        )
        (root / "samples.csv").write_text("sample,mask\nsample,callable.bed\n")
        (root / "selected.genome").write_text("scaffold_2\t100\n")
        config = root / "nextflow.config"
        config.write_text(f"""
includeConfig '{ROOT / "nextflow.config"}'
singularity.enabled = false
process.executor = 'local'
process.container = null
process.scratch = false
params.reference = 'reference.fa'
params.vcf = 'unused.vcf'
params.samplesheet = 'samples.csv'
params.window_size = 20
params.window_step = 50
params.min_length = 1
""")
        command = ["nextflow", "-C", str(config), "run", "main.nf"]
        if genome is not None:
            command += ["--scaffolds", genome]
        if random:
            command += ["--window_number", "8"]
        return subprocess.run(
            command,
            cwd=root,
            env=dict(os.environ, NXF_OFFLINE="true", NXF_ANSI_LOG="false"),
            capture_output=True,
            text=True,
            timeout=180,
        )

    def test_selected_scaffolds_and_reference_fallback(self):
        for random in (False, True):
            for genome in (None, "selected.genome"):
                with self.subTest(random=random, genome=genome):
                    with tempfile.TemporaryDirectory(prefix="nf-astral-genome-") as directory:
                        root = Path(directory)
                        result = self.run_windows(root, genome, random)
                        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                        rows = [
                            line.split("\t")
                            for line in (root / "observed.bed").read_text().splitlines()
                        ]
                        self.assertTrue(rows)
                        expected_scaffolds = {"scaffold_2"} if genome else {
                            "scaffold_1", "scaffold_2"
                        }
                        self.assertTrue({row[0] for row in rows} <= expected_scaffolds)
                        self.assertEqual(len(rows), 8 if random else (2 if genome else 4))
                        if not random:
                            self.assertEqual({row[0] for row in rows}, expected_scaffolds)
                        for chrom, start, end, window_id in rows:
                            self.assertEqual(int(end) - int(start), 20)
                            self.assertLessEqual(int(end), 100)
                            self.assertEqual(window_id, f"{chrom}_{start}_{end}")
                        self.assertEqual(
                            (root / "sample.observed.bed").read_text(),
                            "scaffold_1\t50\t100\nscaffold_2\t50\t100\n",
                        )

    def test_missing_genome_fails(self):
        with tempfile.TemporaryDirectory(prefix="nf-astral-genome-") as directory:
            result = self.run_windows(Path(directory), "missing.genome")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing.genome", result.stdout + result.stderr)
            self.assertIn("No such file", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
