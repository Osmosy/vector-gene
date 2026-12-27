"""Свежесть данных: выпуски сверяются с сервером, старые и смешанные числа не проходят. Сеть не нужна."""

import datetime
import hashlib
import json
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "scripts"))
import synth  # noqa: E402,F401
import check_report  # noqa: E402
import fetch_refs  # noqa: E402
import freshness  # noqa: E402
import report  # noqa: E402
import validate_docs  # noqa: E402

TODAY = datetime.date(2026, 12, 27)


class Age(unittest.TestCase):
    def test_date_formats(self):
        for text in ("2026-12-21", "20261221", "2026-12-21-15-25", "21.12.2026", "выпуск от 21.12.2026"):
            self.assertEqual(freshness.parse(text), datetime.date(2026, 12, 21), text)
        for text in ("", None, "v3.5.1", "2026-13-40", "99.99.2026"):
            self.assertIsNone(freshness.parse(text), text)

    def test_old_and_unknown_releases_are_problems(self):
        self.assertEqual(freshness.problem("ClinVar", "2026-12-21", TODAY), "")
        self.assertIn("дн.", freshness.problem("ClinVar", "2020-12-19", TODAY))
        self.assertIn("неизвестна", freshness.problem("ClinVar", None, TODAY))


class Server(unittest.TestCase):
    """Копия на диске против метки на сервере."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        patch = mock.patch.object(fetch_refs, "CACHE", self.dir)
        patch.start()
        self.addCleanup(patch.stop)

    def put(self, name, text="данные"):
        path = self.dir / fetch_refs.SOURCES[name]["file"]
        path.mkdir() if fetch_refs.SOURCES[name].get("git") else path.write_text(text, encoding="utf-8")
        return path

    def state(self, name, stamp, manifest=None):
        side = {"side_effect": stamp} if isinstance(stamp, Exception) else {"return_value": stamp}
        with mock.patch.object(fetch_refs, "remote_stamp", **side):
            return fetch_refs.state(name, manifest or {})[0]

    def test_states(self):
        self.assertEqual(self.state("clinvar", "x"), "missing")
        md5 = hashlib.md5(self.put("clinvar").read_bytes()).hexdigest()
        self.assertEqual(self.state("clinvar", md5), "fresh")          # старый manifest без метки
        self.assertEqual(self.state("clinvar", "другая"), "stale")
        self.assertEqual(self.state("clinvar", OSError("нет сети")), "unknown")
        self.put("gwas")
        self.assertEqual(self.state("gwas", "Mon", {"gwas": {"stamp": "Mon"}}), "fresh")
        self.assertEqual(self.state("gwas", "Tue", {"gwas": {"stamp": "Mon"}}), "stale")

    def test_silent_server_falls_back_to_age(self):
        self.put("gencc")
        day = 86400
        self.assertEqual(self.state("gencc", "", {"gencc": {"time": time.time() - day}}), "fresh")
        self.assertEqual(self.state("gencc", "", {"gencc": {"time": time.time() - 8 * day}}), "stale")

    def test_newer_pharmcat_is_reported_but_not_installed(self):
        self.put("pharmcat")
        self.assertEqual(self.state("pharmcat", fetch_refs.PHARMCAT_TAG), "fresh")
        self.assertEqual(self.state("pharmcat", "v99.0.0"), "stale")
        with mock.patch.object(fetch_refs, "remote_stamp", return_value="v99.0.0"), \
                mock.patch.object(fetch_refs.subprocess, "run") as run, mock.patch("builtins.print"):
            fetch_refs.fetch("pharmcat", False, {})
        run.assert_not_called()

    def test_newest_tag_is_numeric(self):
        out = "".join(f"abc\trefs/tags/{t}\n" for t in ("v3.9.0", "v3.10.0", "v3.10.0^{}", "v4.0.0-rc1", "test"))
        with mock.patch.object(fetch_refs.subprocess, "run", return_value=mock.Mock(stdout=out)):
            self.assertEqual(fetch_refs.newest_tag("https://example.org"), "v3.10.0")

    def test_new_release_replaces_the_copy_and_failure_keeps_it(self):
        path = self.put("gwas", "старое")
        manifest = {"gwas": {"stamp": "Mon"}}

        def load(url, dest):
            dest.write_text("новое", encoding="utf-8")

        with mock.patch.object(fetch_refs, "remote_stamp", side_effect=OSError("нет сети")), \
                mock.patch.object(fetch_refs, "get", side_effect=load) as get, mock.patch("builtins.print"):
            fetch_refs.fetch("gwas", False, manifest)
            get.assert_not_called()
        self.assertEqual(path.read_text(encoding="utf-8"), "старое")
        with mock.patch.object(fetch_refs, "remote_stamp", return_value="Tue"), \
                mock.patch.object(fetch_refs, "get", side_effect=load), mock.patch("builtins.print"):
            fetch_refs.fetch("gwas", False, manifest)
        self.assertEqual((path.read_text(encoding="utf-8"), manifest["gwas"]["stamp"]), ("новое", "Tue"))

    def test_check_downloads_nothing(self):
        self.put("gwas")
        with mock.patch.object(fetch_refs, "remote_stamp", return_value="Tue"), \
                mock.patch.object(fetch_refs, "get") as get, mock.patch("builtins.print"):
            self.assertEqual(fetch_refs.check(["gwas"], {"gwas": {"stamp": "Mon"}}), 1)
            self.assertEqual(fetch_refs.check(["gwas"], {"gwas": {"stamp": "Tue"}}), 0)
        get.assert_not_called()


class Report(unittest.TestCase):
    def build(self, used, covered):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            files = {"intake.json": {"source": "synthetic.vcf", "platform": "chip", "build": "GRCh37", "total": 10,
                                     "call_rate": 0.99, "sex": {"verdict": "XY"}, "notes": []},
                     "screening.json": {"clinvar": {"fileDate": used}, "findings": [], "stats": {}},
                     "coverage.json": {"clinvar": {"fileDate": covered}, "genes": [], "variants": []}}
            for name, data in files.items():
                (d / name).write_text(json.dumps(data), encoding="utf-8")
            data = report.Data(d, d, False)
            return report.report_md(data, "2026-12-27"), report.doctor_html(data, "2026-12-27")

    def test_old_release_is_the_first_line(self):
        for text in self.build("2020-12-19", "2020-12-19"):
            self.assertIn("Данные устарели: ClinVar: выпуск 2020-12-19", text)
        self.assertTrue(self.build("2020-12-19", "2020-12-19")[0].startswith("> **Данные устарели"))

    def test_mixed_releases_are_named(self):
        now = datetime.date.today()
        fresh, other = now.isoformat(), (now - datetime.timedelta(days=7)).isoformat()
        self.assertIn(f"а покрытие по {other}", self.build(fresh, other)[0])
        self.assertNotIn("Данные устарели", self.build(fresh, fresh)[0])


class Text(unittest.TestCase):
    def why(self, *lines):
        return " ".join(x for _, x in check_report.check_releases(list(enumerate(lines, 1)), TODAY))

    def test_mixed_releases_in_one_document(self):
        text = self.why("Находки: ClinVar от 21.12.2026.", "Таблица: записи ClinVar, выпуск от 14.09.2026.")
        self.assertIn("2026-09-14, 2026-12-21", text)
        self.assertIn("2020-12", self.why("ClinVar, выпуск 2026-12-21", "по выпуску ClinVar от декабря 2020 года"))

    def test_one_release_in_different_words_passes(self):
        self.assertEqual(self.why("ClinVar, выпуск 2026-12-21", "ClinVar от 21.12.2026", "ClinVar за декабрь 2026"), "")
        self.assertEqual(self.why("ClinVar от 21.12.2026", "Для сравнения: в ClinVar от 14.09.2026 было меньше"), "")
        self.assertEqual(self.why("База ClinVar без даты", "Отчёт от 14.09.2026"), "")

    def test_old_release_alone(self):
        self.assertIn("уже", self.why("ClinVar, выпуск 2020-12-19"))


class Sources(unittest.TestCase):
    def test_every_site_is_described(self):
        self.assertEqual(validate_docs.check_sources(ROOT), [])

    def test_undescribed_site_is_an_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "docs").mkdir()
            (d / "skills/vector/x").mkdir(parents=True)
            (d / "docs/SOURCES.md").write_text("https://www.known.example.org/a", encoding="utf-8")
            (d / "skills/vector/x/SKILL.md").write_text("https://known.example.org https://new.example.com/b", encoding="utf-8")
            self.assertEqual(len(validate_docs.check_sources(d)), 1)
            self.assertIn("new.example.com", validate_docs.check_sources(d)[0])


if __name__ == "__main__":
    unittest.main()
