"""Правила интерпретации записей ClinVar."""

import unittest

import synth  # noqa: F401  (пути к модулям)
import rules

P2 = "criteria_provided,_multiple_submitters,_no_conflicts"


def classify(**kw):
    base = dict(clnsig="Pathogenic", revstat=P2, chrom="1", copies=1, n_alleles=2, moi={"AR"}, af=0.001)
    return rules.classify(**{**base, **kw})


class ClinVarFields(unittest.TestCase):
    def test_stars(self):
        self.assertEqual(rules.stars("practice_guideline"), 4)
        self.assertEqual(rules.stars("reviewed_by_expert_panel"), 3)
        self.assertEqual(rules.stars(P2), 2)
        self.assertEqual(rules.stars("no_assertion_criteria_provided"), 0)
        self.assertEqual(rules.stars("criteria_provided,_conflicting_classification|no_classification_provided"), 0)

    def test_old_and_new_spelling(self):
        for s in ("Conflicting_classifications_of_pathogenicity", "Conflicting_interpretations_of_pathogenicity",
                  "Conflicting_classifications_of_pathogenicity|risk_factor",
                  "Conflicting_interpretations_of_pathogenicity,_other"):
            p = rules.parse_significance(s)
            self.assertTrue(p["conflicting"], s)
            self.assertFalse(p["pathogenic"], s)

    def test_low_penetrance_is_not_plain_pathogenic(self):
        for s in ("Pathogenic,_low_penetrance", "Likely_pathogenic,low_penetrance", "Established_risk_allele"):
            p = rules.parse_significance(s)
            self.assertEqual((p["pathogenic"], p["low"]), (False, True), s)
        self.assertTrue(rules.parse_significance("Pathogenic/Likely_pathogenic/Pathogenic,_low_penetrance")["pathogenic"])

    def test_benign_and_vus_are_skipped(self):
        for s in ("Benign", "Likely_benign", "Benign/Likely_benign", "Uncertain_significance", "drug_response"):
            self.assertFalse(rules.relevant(s, ""), s)

    def test_conflict_matters_only_with_a_pathogenic_vote(self):
        c = "Conflicting_classifications_of_pathogenicity"
        self.assertFalse(rules.relevant(c, "Uncertain_significance_(1)|Likely_benign_(2)"))
        self.assertTrue(rules.relevant(c, "Pathogenic(1)|Uncertain_significance(2)"))
        self.assertTrue(rules.relevant(c, "Likely_pathogenic_(8)|Uncertain_significance_(4)"))


class Tiers(unittest.TestCase):
    def test_recessive(self):
        self.assertEqual(classify()["tier"], "carrier")
        self.assertEqual(classify(copies=2)["tier"], "matches")
        self.assertEqual(classify(other_hits=1)["tier"], "check")

    def test_dominant(self):
        self.assertEqual(classify(moi={"AD"})["tier"], "matches")

    def test_ambiguous_or_unknown_inheritance_is_not_guessed(self):
        self.assertEqual(classify(moi={"AD", "AR"})["tier"], "check")
        self.assertEqual(classify(moi=set())["tier"], "check")

    def test_x_linked_depends_on_sex(self):
        x = dict(chrom="X", moi={"XL"})
        self.assertEqual(classify(**x, sex="XX")["tier"], "carrier")
        self.assertEqual(classify(**x, sex="XY", copies=2)["tier"], "matches")
        self.assertEqual(classify(**x)["tier"], "check")

    def test_conflicting_never_becomes_pathogenic(self):
        r = classify(clnsig="Conflicting_classifications_of_pathogenicity", moi={"AD"},
                     conf="Pathogenic_(6)|Uncertain_significance_(4)")
        self.assertEqual(r["tier"], "conflicting")
        self.assertIn("Pathogenic — 6", r["why"][0])

    def test_zero_stars_and_low_penetrance(self):
        self.assertEqual(classify(revstat="no_assertion_criteria_provided")["tier"], "weak")
        self.assertEqual(classify(clnsig="Likely_risk_allele")["tier"], "low_penetrance")

    def test_zero_stars_come_before_conflicts(self):
        r = classify(clnsig="Conflicting_classifications_of_pathogenicity", conf="Benign_(1)|Pathogenic_(1)",
                     revstat="no_assertion_criteria_provided")
        self.assertEqual(r["tier"], "weak")

    def test_mixed_pathogenic_and_risk_is_not_a_plain_match(self):
        for sig in ("Pathogenic/Likely_pathogenic,_risk_factor", "Pathogenic/Pathogenic,_low_penetrance"):
            r = classify(clnsig=sig, moi={"AD"})
            self.assertEqual(r["tier"], "check", sig)
            self.assertTrue(any("пенетрантность" in w for w in r["why"]))
            self.assertEqual(classify(clnsig=sig)["tier"], "carrier", sig)

    def test_common_marker_is_not_a_finding(self):
        self.assertEqual(classify(clnsig="risk_factor", af=0.3, revstat="")["tier"], "common")
        # Но у подтверждённого патогенного варианта частота лишь повод для замечания.
        r = classify(af=0.06)
        self.assertEqual(r["tier"], "carrier")
        self.assertTrue(any("необычно высока" in w for w in r["why"]))

    def test_chip_findings_need_confirmation(self):
        self.assertTrue(classify()["confirm"])
        self.assertIn(rules.CHIP_RARE, classify(af=1e-6)["confirm"])
        self.assertIn(rules.CHIP_UNKNOWN, classify(af=None)["confirm"])
        self.assertFalse(classify(platform="sequencing")["confirm"])


if __name__ == "__main__":
    unittest.main()
