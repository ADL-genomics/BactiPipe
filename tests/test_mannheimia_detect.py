"""Presence/truncation policy and integration regression checks."""
import csv
import contextlib
import io
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bactipipe.scripts import traits_mannheimia as mh, traits_report, traits_vf, run_traits
from bactipipe.scripts.traits_organisms import has_curated_mannheimia
from bactipipe.scripts.traits_presentation import summary_vf_rows, PDF_STATUS_MARKS


def hit(length=504, start=1, end=None, identity=99, missing=0, ref_id="ref"):
    end = end or length
    span = end - start + 1
    return dict(qseqid=ref_id, sseqid="contig1", pident=str(identity), qlen=str(length),
                qstart=str(start), qend=str(end), sstart="1000", send=str(999 + span - missing),
                qseq="A" * span, sseq="A" * (span - missing) + "-" * missing, bitscore="900")


def reference(length=504, gene="lktC", ref_id="ref"):
    return dict(id=ref_id, gene=gene, length=length, category="Toxins", note="Leukotoxin",
                accession="test.1")


class MannheimiaTests(unittest.TestCase):
    def test_capsule_summary_hides_component_genes_but_retains_details(self):
        _, _, refs = mh.load_database()
        # Preserve the historical capsule-only report contract independently
        # of the expanded panel in newer database releases.
        refs = {k: r for k, r in refs.items() if r['gene'] not in
                {'adhesin_G', 'iga1', 'genotype1_B1_marker', 'genotype2_G_marker'}}
        rows = mh.summarize_alignments([], refs, sample="S", min_id=90, min_cov=60)
        marker = next(r for r in rows if r["gene"] == "capsule_A1_marker")
        marker.update(status=mh.FULL, identity="99.9", coverage="100")
        original = json.dumps(rows, sort_keys=True)
        summary = summary_vf_rows(rows)
        self.assertEqual({r["gene"] for r in summary}, {"lktA", "lktB", "lktC", "lktD", "Predicted capsule type"})
        self.assertEqual(summary[-1]["result"], "A1")
        self.assertEqual(original, json.dumps(rows, sort_keys=True))
        with tempfile.TemporaryDirectory() as tmp:
            merged = {"S": {"vf": rows, "amr": []}}
            matrix = Path(traits_report.write_consolidated_tsv(merged, tmp, "matrix.tsv")).read_text()
            self.assertIn("Predicted capsule type", matrix)
            self.assertIn("\tA1\n", matrix)
            self.assertNotIn("capsule_A1_", matrix)
            self.assertNotIn("\twza\t", matrix)
            traits_report.write_sample_tsvs("S", merged["S"], tmp)
            self.assertIn("capsule_A1_marker", (Path(tmp)/"S.vf.tsv").read_text())
            _, grouped = traits_report._vf_rows_from_merged(merged, ["S"])
            self.assertEqual(grouped["Capsule"][0][-1], "A1")

    def test_capsule_summary_not_detected_ambiguous_and_grouped_types(self):
        row = dict(gene="capsule_A14_A16_marker", status=mh.FULL, identity="99", coverage="100",
                   database="mannheimia_vf/draft-002", cohort_id="C")
        self.assertEqual(summary_vf_rows([row])[-1]["result"], "A14/A16")
        self.assertEqual(summary_vf_rows([row])[-1]["cohort_id"], "C")
        for change in ({"status": mh.PARTIAL}, {"identity": "94"}, {"status": mh.ABSENT, "identity": "", "coverage": ""}):
            self.assertEqual(summary_vf_rows([{**row, **change}])[-1]["result"], "ND")
        self.assertEqual(summary_vf_rows([row, {**row, "gene": "capsule_A1_marker"}])[-1]["result"], "Ambiguous")
        legacy = [dict(gene="wza", database="vfdb", category="Protectins")]
        self.assertEqual(summary_vf_rows(legacy), legacy)
        self.assertEqual(summary_vf_rows([]), [])
        self.assertEqual(PDF_STATUS_MARKS[mh.ABSENT], "-")

    def test_failed_blast_is_not_reported_as_absence(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = Path(tmp)/"raw/mannheimia_vf/S/result.json"
            result.parent.mkdir(parents=True)
            result.write_text('{"genes": []}')
            with patch.object(mh.subprocess, "run", side_effect=subprocess.CalledProcessError(1, "blastn")):
                with self.assertRaises(subprocess.CalledProcessError):
                    mh.run_mannheimia(sample="S", fasta="missing", out_root=tmp, min_id=90, min_cov=60,
                                      logger_fn=lambda *args: None)
            self.assertFalse(result.exists())

    def test_default_amr_fallback_and_amr_only_mode(self):
        from bactipipe.scripts import traits_db
        for extra in ([], ["--amr-only"]):
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root/"S.fasta").write_text(">S\nACGT\n")
                (root/"sheet.tsv").write_text("S\tS\ttest\n")
                with patch.object(run_traits, "_list_amrfinder_organisms", return_value=["Salmonella"]), \
                     patch.object(run_traits.mp, "Pool") as pool, \
                     patch.object(traits_db, "ensure_and_collect_versions", return_value={}), \
                     patch.object(run_traits.subprocess, "check_output", return_value="blastn: test\n"), \
                     contextlib.redirect_stdout(io.StringIO()):
                    pool.return_value.map.return_value = [("S", "S", "test", {"amr": [], "vf": []})]
                    run_traits.main(["--analyst", "test", "--genomes-dir", tmp, "--sample-sheet", str(root/"sheet.tsv"),
                                     "--organism", "Mannheimia haemolytica", "--run-name", "test",
                                     "--outdir", str(root/"out"), "--no-pdf", *extra])
                params = json.loads((root/"out/analysis_result.json").read_text())["parameters"]
                self.assertTrue(params["abricate_ncbi"])
                self.assertFalse(params["amrfinder"])
                self.assertFalse(params["virulencefinder"])
                self.assertFalse(params["abricate_vfdb"])
                self.assertEqual(bool(params["mannheimia_vf"]), not bool(extra))

    def test_database_is_complete_checksummed_and_candidates_are_not_reported(self):
        _, manifest, refs = mh.load_database()
        self.assertEqual(manifest["release"], "1.1.0")
        self.assertEqual(manifest["release_status"], "stable")
        self.assertEqual(manifest["reference_count"], len(refs))
        self.assertEqual(len(refs), 116)
        rows = mh.summarize_alignments([], refs, sample="S", min_id=90, min_cov=60)
        self.assertEqual(len(rows), 30)
        self.assertTrue(all(row["status"] == mh.ABSENT for row in rows))
        self.assertFalse(any("candidate" in row["gene"] for row in rows))
        self.assertEqual({row["database"] for row in rows}, {"mannheimia_vf/1.1.0"})
        historical = mh.summarize_alignments([], refs, sample="S", min_id=90, min_cov=60,
                                             database_release="draft-002")
        self.assertEqual({row["database"] for row in historical}, {"mannheimia_vf/draft-002"})

    def test_full_reverse_and_small_boundary_difference(self):
        alignment = hit(end=501)
        alignment.update(sstart="1500", send="1000")
        rows = mh.summarize_alignments([alignment], {"ref": reference()}, sample="S", min_id=90, min_cov=60)
        self.assertEqual(rows[0]["status"], mh.FULL)
        self.assertEqual(rows[0]["strand"], "-")
        self.assertEqual(rows[0]["length"], 501)

    def test_terminal_truncation_deletion_and_ambiguous_sequence(self):
        for alignment in (hit(start=30), hit(end=470), hit(missing=60)):
            self.assertEqual(mh.assess_alignment(alignment, reference())["status"], mh.PARTIAL)
        alignment = hit()
        alignment["sseq"] = "N" * 100 + "A" * 404
        self.assertEqual(mh.assess_alignment(alignment, reference())["status"], mh.PARTIAL)

    def test_short_lktC_annotations_do_not_establish_full_length(self):
        for length in (405, 456):
            self.assertEqual(mh.assess_alignment(hit(length=length), reference(length))["status"], mh.PARTIAL)
        for length in (501, 504):
            self.assertEqual(mh.assess_alignment(hit(length=length), reference(length))["status"], mh.FULL)

    def test_identity_coverage_thresholds_and_split_hits(self):
        refs = {"ref": reference()}
        for alignment in (hit(identity=89), hit(end=200)):
            rows = mh.summarize_alignments([alignment], refs, sample="S", min_id=90, min_cov=60)
            self.assertEqual(rows[0]["status"], mh.ABSENT)
        # Do not join separate contigs into a full gene.
        rows = mh.summarize_alignments([hit(end=350), hit(start=150)], refs, sample="S", min_id=90, min_cov=60)
        self.assertEqual(rows[0]["status"], mh.PARTIAL)
        rows = mh.summarize_alignments([hit(end=252), hit(start=253)], refs, sample="S", min_id=90, min_cov=60)
        self.assertEqual(rows[0]["status"], mh.PARTIAL)
        self.assertEqual(rows[0]["coverage"], 100)
        rows = mh.summarize_alignments([hit(end=252), hit(end=252)], refs, sample="S", min_id=90, min_cov=60)
        self.assertEqual(rows[0]["status"], mh.ABSENT)

    def test_full_allele_takes_precedence_over_short_annotation(self):
        refs = {"short": reference(405, ref_id="short"), "ref": reference()}
        rows = mh.summarize_alignments([hit(length=405, identity=100, ref_id="short"), hit()],
                                      refs, sample="S", min_id=90, min_cov=60)
        self.assertEqual(rows[0]["status"], mh.FULL)
        self.assertEqual(rows[0]["reference_length"], 504)

    def test_capsule_threshold_and_conflicting_types(self):
        rows = [dict(gene="capsule_A1_marker", status=mh.FULL, identity=94, coverage=100)]
        self.assertEqual(mh.capsule_call(rows)["status"], "unresolved")
        rows[0]["identity"] = 99
        self.assertEqual(mh.capsule_call(rows)["types"], ["A1"])
        rows.append(dict(gene="capsule_A6_marker", status=mh.FULL, identity=99, coverage=100))
        self.assertEqual(mh.capsule_call(rows)["status"], "unresolved")

    def test_species_routing_and_menu(self):
        self.assertTrue(has_curated_mannheimia("Mannheimia haemolytica"))
        self.assertTrue(has_curated_mannheimia("mannheimia_haemolytica"))
        self.assertFalse(has_curated_mannheimia("Mannheimia"))
        self.assertFalse(has_curated_mannheimia("Mannheimia glucosida"))
        self.assertIn("M_haemolytica", run_traits._format_organism_list([]))
        with patch.object(mh, "run_mannheimia", return_value=[]) as curated:
            traits_vf.run_vf_for_sample(sample="S", fasta="f", out_root="out", min_id=90, min_cov=60,
                enable_vfinder=False, enable_vfdb=False, enable_ecoli_vf=False,
                threads=1, logger_fn=lambda *args: None, db_root="", organism="Mannheimia haemolytica")
        curated.assert_called_once()

    def test_report_states_survive_all_exports_and_legacy_schema(self):
        rows = [dict(sample="S", gene=gene, category="Toxins", note="Test", status=status)
                for gene, status in zip(("lktA", "lktB", "lktC"), (mh.FULL, mh.PARTIAL, mh.ABSENT))]
        merged = {"S": {"amr": [], "vf": rows}}
        with tempfile.TemporaryDirectory() as tmp:
            traits_report.write_sample_tsvs("S", merged["S"], tmp)
            traits_report.write_run_summary(merged, tmp)
            matrix = traits_report.write_consolidated_tsv(merged, tmp, "matrix.tsv")
            for filename in ("S.vf.tsv", "S.summary.tsv", "run.summary.tsv", matrix):
                text = (Path(tmp) / filename).read_text()
                for status in (mh.FULL, mh.PARTIAL, mh.ABSENT):
                    self.assertIn(status, text)
            _, grouped = traits_report._vf_rows_from_merged(merged, ["S"])
            self.assertEqual([r[-1] for r in grouped["Toxins"]], [mh.FULL, mh.PARTIAL, mh.ABSENT])
            legacy = {"amr": [], "vf": [dict(gene="legacy", category="Toxins")]}
            traits_report.write_sample_tsvs("old", legacy, tmp)
            self.assertNotIn("status", (Path(tmp) / "old.vf.tsv").read_text().splitlines()[0])
            traits_report.write_run_summary({"old": legacy}, tmp)
            self.assertNotIn("status", (Path(tmp) / "run.summary.tsv").read_text().splitlines()[0])


if __name__ == "__main__":
    unittest.main()
