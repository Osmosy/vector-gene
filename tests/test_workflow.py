"""Порядок работы для агентов: команды существуют, шаги согласованы, шаблон не протекает."""

import json
import re
import shlex
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import new_patient  # noqa: E402

WORKFLOW = (ROOT / "WORKFLOW.md").read_text(encoding="utf-8")


def commands() -> list[list[str]]:
    """Вызовы скриптов этого репозитория из блоков bash."""
    out = []
    for block in re.findall(r"```bash\n(.*?)```", WORKFLOW, re.S):
        for line in block.replace("\\\n", " ").splitlines():
            if re.match(r"(uv run|python3) \S+\.py", line):
                out.append(shlex.split(line))
    return out


class Commands(unittest.TestCase):
    def test_scripts_and_flags_exist(self):
        found = commands()
        self.assertGreaterEqual(len(found), 12)
        for words in found:
            path = next(w for w in words if w.endswith(".py"))
            self.assertTrue((ROOT / path).is_file(), path)
            source = (ROOT / path).read_text(encoding="utf-8")
            for flag in (w for w in words if w.startswith("--")):
                known = re.search(rf"""['"]{re.escape(flag)}['"]""", source)
                self.assertTrue(known, f"{path}: нет ключа {flag}")

    def test_mentioned_flags_exist(self):
        report = (ROOT / "skills/vector/genome_report/scripts/report.py").read_text(encoding="utf-8")
        for flag in ("--consent-sensitive", "--force"):
            self.assertIn(flag, WORKFLOW)
            self.assertTrue(f'"{flag}"' in report, flag)


class Steps(unittest.TestCase):
    def test_steps_match_journal(self):
        steps = re.findall(r"^## Шаг (\d+)\. (.+)$", WORKFLOW, re.M)
        self.assertEqual([int(n) for n, _ in steps], list(range(1, len(new_patient.STEPS) + 1)))
        for (_, title), name in zip(steps, new_patient.STEPS):
            self.assertTrue(title.startswith(name), f"{title} / {name}")

    def test_every_step_says_when_it_is_done(self):
        for part in re.split(r"^## Шаг ", WORKFLOW, flags=re.M)[1:]:
            self.assertIn("**Готово:**", part, part[:40])


class Entry(unittest.TestCase):
    def test_all_agents_read_the_same_file(self):
        self.assertEqual((ROOT / "CLAUDE.md").read_text(encoding="utf-8").strip(), "@AGENTS.md")
        gemini = json.loads((ROOT / ".gemini/settings.json").read_text(encoding="utf-8"))
        self.assertIn("AGENTS.md", gemini["context"]["fileName"])
        self.assertIn("(WORKFLOW.md)", (ROOT / "AGENTS.md").read_text(encoding="utf-8"))


class NewPatient(unittest.TestCase):
    def test_structure_without_invented_data(self):
        example = ROOT / "data/patient.example"
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "patient"
            new_patient.create(example, target)
            names = {p.relative_to(target) for p in target.rglob("*.md")}
            self.assertEqual(names, {p.relative_to(example) for p in example.rglob("*.md")})
            self.assertTrue((target / "genetic/raw").is_dir() and (target / "reports").is_dir())
            for path in target.rglob("*.md"):
                text = path.read_text(encoding="utf-8")
                self.assertNotIn("SYNTHETIC", text, path.name)
                if path.name == "TODO.md":
                    continue
                rows = [ln for ln in text.splitlines() if ln.startswith("|")]
                tables = sum(bool(re.fullmatch(r"\|[\s:|-]+\|", ln)) for ln in rows)
                self.assertEqual(len(rows), 2 * tables, f"{path.name}: в таблице остались строки шаблона")
                self.assertNotRegex(text, r"rs\d+", path.name)

    def test_existing_folder_is_not_touched(self):
        with tempfile.TemporaryDirectory() as tmp:
            note = Path(tmp) / "MEDS.md"
            note.write_text("запись человека", encoding="utf-8")
            with self.assertRaises(SystemExit):
                new_patient.create(ROOT / "data/patient.example", Path(tmp))
            self.assertEqual(note.read_text(encoding="utf-8"), "запись человека")


if __name__ == "__main__":
    unittest.main()
