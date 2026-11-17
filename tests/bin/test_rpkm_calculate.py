#!/usr/bin/env python3

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "bin" / "rpkm_calculate.py"
HEADER = "sample\tqseqid\tsseqid\tstitle\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tqlen\tslen\tpercent_query_aligned\tpercent_subject_aligned\n"


def blast_rows(sample, subject, slen, n):
    return "".join(
        f"{sample}\tread{i}\t{subject}\t{subject}\t100\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\t150\t{slen}\t0.333\t0.167\n"
        for i in range(n)
    )


def read_tsv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class RpkmCalculateTest(unittest.TestCase):
    def test_singlem_normalisation_and_zero_filled_gene_tables(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            singlem_dir = tmp / "singlem"
            singlem_dir.mkdir()
            marker_lengths = tmp / "marker_lengths.tsv"
            gene_blast = tmp / "gene_blast.tsv"
            outdir = tmp / "out"
            counts_file = tmp / "counts.tsv"
            counts_file.write_text("sample\tnum_reads\nS1\t1000000\nS2\t1000000\n")

            marker_lengths.write_text(
                "Gene\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
                "S3.marker\t1\t300\t100\t100\t100\n"
            )
            (singlem_dir / "S3.marker_blast.tsv").write_text(
                HEADER
                + "S1\tread1\tmarker_hit\tmarker\t100\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\t150\t300\t0.333\t0.167\n"
                + "S1\tread2\tmarker_hit\tmarker\t100\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\t150\t300\t0.333\t0.167\n"
                + "S2\tread3\tmarker_hit\tmarker\t100\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\t150\t300\t0.333\t0.167\n"
            )
            gene_blast.write_text(
                HEADER
                + "S1\tread1\tgeneA\tgeneA\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t150\t300\t0.600\t0.300\n"
                + "S1\tread2\tgeneA\tgeneA\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t150\t300\t0.600\t0.300\n"
                + "S2\tread3\tgeneB\tgeneB\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t150\t300\t0.600\t0.300\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--singlem-blast-dir",
                    str(singlem_dir),
                    "--marker-lengths",
                    str(marker_lengths),
                    "--gene-blast",
                    str(gene_blast),
                    "--read-counts",
                    str(counts_file),
                    "--outdir",
                    str(outdir),
                ],
                check=True,
            )

            means = read_tsv(outdir / "singlem_rpkm_means.tsv")
            self.assertEqual({row["sample"] for row in means}, {"S1", "S2"})
            self.assertGreater(float(means[0]["Mean_rpkm"]), 0)

            counts = read_tsv(outdir / "gene_catalogue_mapped_reads_per_gene.tsv")
            by_gene = {row["Gene_ID"]: row for row in counts}
            self.assertEqual(by_gene["geneA"]["S1"], "2")
            self.assertEqual(by_gene["geneA"]["S2"], "0")
            self.assertEqual(by_gene["geneB"]["S1"], "0")
            self.assertEqual(by_gene["geneB"]["S2"], "1")

            normalised = read_tsv(outdir / "gene_catalogue_rpkm_per_gene_normalised.tsv")
            self.assertEqual({row["Gene_ID"] for row in normalised}, {"geneA", "geneB"})

    def test_singlem_blast_symlinked_directories_are_followed(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            real_singlem_dir = tmp / "real_singlem" / "S1.singlem_marker_blast"
            staged_singlem_dir = tmp / "staged_singlem"
            real_singlem_dir.mkdir(parents=True)
            staged_singlem_dir.mkdir()
            marker_lengths = tmp / "marker_lengths.tsv"
            gene_blast = tmp / "gene_blast.tsv"
            outdir = tmp / "out"
            counts_file = tmp / "counts.tsv"
            counts_file.write_text("sample\tnum_reads\nS1\t1000000\nS2\t1000000\n")

            marker_lengths.write_text(
                "Gene\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
                "S3.marker\t1\t300\t100\t100\t100\n"
            )
            (real_singlem_dir / "S3.marker_blast.tsv").write_text(
                HEADER
                + "S1\tread1\tmarker_hit\tmarker\t100\t50\t0\t0\t1\t50\t1\t50\t1e-20\t100\t150\t300\t0.333\t0.167\n"
            )
            os.symlink(real_singlem_dir, staged_singlem_dir / "S1.singlem_marker_blast")
            gene_blast.write_text(
                HEADER
                + "S1\tread1\tgeneA\tgeneA\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t150\t300\t0.600\t0.300\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--singlem-blast-dir",
                    str(staged_singlem_dir),
                    "--marker-lengths",
                    str(marker_lengths),
                    "--gene-blast",
                    str(gene_blast),
                    "--read-counts",
                    str(counts_file),
                    "--outdir",
                    str(outdir),
                ],
                check=True,
            )

            means = read_tsv(outdir / "singlem_rpkm_means.tsv")
            self.assertEqual(means[0]["sample"], "S1")
            self.assertGreater(float(means[0]["Mean_rpkm"]), 0)

    def test_fails_when_gene_hits_have_no_singlem_normalizer(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            singlem_dir = tmp / "singlem"
            singlem_dir.mkdir()
            marker_lengths = tmp / "marker_lengths.tsv"
            gene_blast = tmp / "gene_blast.tsv"
            outdir = tmp / "out"
            counts_file = tmp / "counts.tsv"
            counts_file.write_text("sample\tnum_reads\nS1\t1000000\nS2\t1000000\n")

            marker_lengths.write_text(
                "Gene\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
                "S3.marker\t1\t300\t100\t100\t100\n"
            )
            (singlem_dir / "S3.marker_blast.tsv").write_text(HEADER)
            gene_blast.write_text(
                HEADER
                + "S1\tread1\tgeneA\tgeneA\t100\t90\t0\t0\t1\t90\t1\t90\t1e-20\t100\t150\t300\t0.600\t0.300\n"
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--singlem-blast-dir",
                    str(singlem_dir),
                    "--marker-lengths",
                    str(marker_lengths),
                    "--gene-blast",
                    str(gene_blast),
                    "--read-counts",
                    str(counts_file),
                    "--outdir",
                    str(outdir),
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No positive SingleM marker RPKM normalizer", result.stderr)

    def run_known_mix(self, tmp, num_reads):
        """Two markers (100 and 200 aa) and genes of 150 aa at 1 and 2 copies.

        Coverage is 1000 reads per kb of coding sequence for every single-copy
        feature, so the single-copy gene must come out at 100 and the two-copy
        gene at 200, whatever N is.
        """
        singlem_dir = tmp / "singlem"
        singlem_dir.mkdir()
        marker_lengths = tmp / "marker_lengths.tsv"
        gene_blast = tmp / "gene_blast.tsv"
        counts_file = tmp / "counts.tsv"
        outdir = tmp / "out"

        marker_lengths.write_text(
            "Gene\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
            "S3.m1\t1\t100\t100\t100\t100\n"
            "S3.m2\t1\t200\t200\t200\t200\n"
        )
        (singlem_dir / "S3.m1_blast.tsv").write_text(HEADER + blast_rows("S1", "m1", 100, 300))
        (singlem_dir / "S3.m2_blast.tsv").write_text(HEADER + blast_rows("S1", "m2", 200, 600))
        gene_blast.write_text(
            HEADER + blast_rows("S1", "oneCopy", 150, 450) + blast_rows("S1", "twoCopies", 150, 900)
        )
        counts_file.write_text(f"sample\tnum_reads\nS1\t{num_reads}\n")

        subprocess.run(
            [
                sys.executable, str(SCRIPT),
                "--singlem-blast-dir", str(singlem_dir),
                "--marker-lengths", str(marker_lengths),
                "--gene-blast", str(gene_blast),
                "--read-counts", str(counts_file),
                "--outdir", str(outdir),
            ],
            check=True,
        )
        normalised = {r["Gene_ID"]: float(r["S1"]) for r in read_tsv(outdir / "gene_catalogue_rpkm_per_gene_normalised.tsv")}
        means = float(read_tsv(outdir / "singlem_rpkm_means.tsv")[0]["Mean_rpkm"])
        totals = read_tsv(outdir / "rpkm_sample_totals.tsv")
        return normalised, means, totals

    def test_single_copy_gene_is_100_and_two_copies_200_independent_of_n(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            normalised, mean_a, totals = self.run_known_mix(Path(tmpdir), 1_000_000)
        with tempfile.TemporaryDirectory() as tmpdir:
            normalised_b, mean_b, _ = self.run_known_mix(Path(tmpdir), 2_500_000)

        self.assertAlmostEqual(normalised["oneCopy"], 100.0, places=6)
        self.assertAlmostEqual(normalised["twoCopies"], 200.0, places=6)
        self.assertAlmostEqual(normalised_b["oneCopy"], 100.0, places=6)
        self.assertAlmostEqual(normalised_b["twoCopies"], 200.0, places=6)
        # Marker RPKM does depend on N (it is a per-million unit); the ratio does not.
        self.assertAlmostEqual(mean_a, 1000.0, places=6)
        self.assertAlmostEqual(mean_b, 400.0, places=6)

        self.assertEqual(
            totals,
            [{
                "sample": "S1",
                "N_reads": "1000000",
                "C_gene_hit_reads": "1350",
                "T_marker_hit_reads": "900",
                "markers_detected": "2",
            }],
        )

    def test_fails_when_a_sample_has_no_read_count(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            singlem_dir = tmp / "singlem"
            singlem_dir.mkdir()
            marker_lengths = tmp / "marker_lengths.tsv"
            gene_blast = tmp / "gene_blast.tsv"
            counts_file = tmp / "counts.tsv"
            marker_lengths.write_text(
                "Gene\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\n"
                "S3.m1\t1\t100\t100\t100\t100\n"
            )
            (singlem_dir / "S3.m1_blast.tsv").write_text(HEADER + blast_rows("S1", "m1", 100, 3))
            gene_blast.write_text(HEADER + blast_rows("S1", "geneA", 150, 3))
            counts_file.write_text("sample\tnum_reads\nOTHER\t1000000\n")

            result = subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--singlem-blast-dir", str(singlem_dir),
                    "--marker-lengths", str(marker_lengths),
                    "--gene-blast", str(gene_blast),
                    "--read-counts", str(counts_file),
                    "--outdir", str(tmp / "out"),
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No positive read count", result.stderr)
            self.assertIn("S1", result.stderr)


if __name__ == "__main__":
    unittest.main()
