"""Unit tests for MIC parsing and label derivation.

These cover the cases that would silently corrupt every label in the study:
the CLSI/EUCAST R-boundary operator, and censored values that span a cut-off.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from preprocessing.labels import (  # noqa: E402
    derive_category, map_deposited, normalise_standard, parse_mic,
)


def mic(v, s=""):
    m, reason = parse_mic(str(v), s, "mg/L")
    assert m is not None, reason
    return m


# --- the operator difference between standard bodies -----------------------

def test_clsi_r_boundary_is_inclusive():
    # CLSI: S <= 2, I = 4, R >= 8. An MIC of exactly 8 is Resistant.
    assert derive_category(mic(8), 2, 8, "CLSI")[0] == "R"
    assert derive_category(mic(4), 2, 8, "CLSI")[0] == "I"
    assert derive_category(mic(2), 2, 8, "CLSI")[0] == "S"


def test_eucast_r_boundary_is_exclusive():
    # EUCAST: S <= 1, R > 4. An MIC of exactly 4 is Intermediate, not Resistant.
    assert derive_category(mic(4), 1, 4, "EUCAST")[0] == "I"
    assert derive_category(mic(8), 1, 4, "EUCAST")[0] == "R"
    assert derive_category(mic(1), 1, 4, "EUCAST")[0] == "S"


def test_same_numbers_different_body_can_differ():
    """The whole point: identical breakpoints, identical MIC, different label."""
    assert derive_category(mic(4), 1, 4, "CLSI")[0] == "R"
    assert derive_category(mic(4), 1, 4, "EUCAST")[0] == "I"


# --- censoring --------------------------------------------------------------

def test_censored_below_is_susceptible_when_interval_fits():
    # '<= 0.25' against S <= 2: every admitted value is <= 2.
    assert derive_category(mic(0.25, "<="), 2, 8, "CLSI")[0] == "S"


def test_censored_below_spanning_breakpoint_is_unclassifiable():
    # '<= 4' against S <= 2: true MIC could be 0.5 (S) or 4 (I). Must refuse.
    cat, reason = derive_category(mic(4, "<="), 2, 8, "CLSI")
    assert cat is None
    assert "censored_spans_breakpoint" in reason


def test_censored_above_is_resistant_when_beyond_cutoff():
    # '> 8' against R >= 8: every admitted value is Resistant.
    assert derive_category(mic(8, ">"), 2, 8, "CLSI")[0] == "R"
    # '>= 16' likewise.
    assert derive_category(mic(16, ">="), 2, 8, "CLSI")[0] == "R"


def test_censored_above_below_cutoff_is_unclassifiable():
    # '> 2' against S <= 2, R >= 8: could be 4 (I) or 64 (R). Must refuse.
    cat, reason = derive_category(mic(2, ">"), 2, 8, "CLSI")
    assert cat is None
    assert "censored" in reason


def test_eucast_censored_at_r_boundary():
    # '> 4' under EUCAST R > 4: every admitted value exceeds 4 -> Resistant.
    assert derive_category(mic(4, ">"), 1, 4, "EUCAST")[0] == "R"


# --- parsing ----------------------------------------------------------------

def test_sign_embedded_in_value_is_recovered():
    m, reason = parse_mic("<=0.5", "", "mg/L")
    assert reason == "ok" and m.sign == "<=" and m.value == 0.5


def test_non_mgl_unit_refused():
    assert parse_mic("18", "", "mm")[0] is None       # disk zone diameter
    assert parse_mic("2", "", "")[0] is None


def test_bad_values_refused():
    assert parse_mic("", "", "mg/L")[0] is None
    assert parse_mic("abc", "", "mg/L")[0] is None
    assert parse_mic("0", "", "mg/L")[0] is None


# --- deposited phenotype vocabulary ----------------------------------------

def test_nonsusceptible_is_not_collapsed_to_resistant():
    """'Nonsusceptible' means I-or-R; calling it R invents precision."""
    assert map_deposited("Nonsusceptible")[0] == "NS"
    assert map_deposited("Resistant")[0] == "R"


def test_unmapped_phenotype_is_reported_not_guessed():
    cat, reason = map_deposited("Probably resistant")
    assert cat is None and "unmapped_phenotype" in reason


# --- testing_standard normalisation ----------------------------------------

def test_case_variants_normalise_together():
    assert normalise_standard("CLSI")[0] == "CLSI"
    assert normalise_standard("clsi")[0] == "CLSI"
    assert normalise_standard("EUCAST")[0] == "EUCAST"
    assert normalise_standard("eucast")[0] == "EUCAST"


def test_site_qualified_clsi_keeps_its_site():
    body, site, _ = normalise_standard("clsi_non-meningitis")
    assert body == "CLSI" and site == "non_meningitis"
    body, site, _ = normalise_standard("clsi_meningitis")
    assert body == "CLSI" and site == "meningitis"


def test_records_naming_both_bodies_are_not_attributed():
    for s in ("CLSI, EUCAST", "EUCAST, CLSI", "EUCAST,CLSI", "EUCAST and CLSI"):
        body, _, note = normalise_standard(s)
        assert body is None and note == "names_both_bodies", s


def test_surveillance_protocols_are_not_treated_as_clsi():
    """AGSP and CDC GISP use their own criteria, not CLSI breakpoints."""
    for s in ("Australian Gonococcal Surveillance Programme (AGSP)",
              "CDC Gonococcal Isolate Surveillance Project (GISP) protocol",
              "CDC GISP Protocol"):
        body, _, note = normalise_standard(s)
        assert body is None, s
        assert note.startswith("non_standard_protocol"), (s, note)


def test_sequencing_platform_in_standard_field_is_not_a_standard():
    """BV-BRC carries 'Illumina NovaSeq PE150' in testing_standard."""
    body, _, note = normalise_standard("Illumina NovaSeq PE150")
    assert body is None and note.startswith("unrecognised")


def test_empty_standard():
    assert normalise_standard("")[0] is None
    assert normalise_standard("")[2] == "empty"


def test_disk_diffusion_is_rejected_even_when_unit_claims_mgL():
    """A zone diameter must never be parsed as an MIC.

    28,728 records in the archive carry laboratory_typing_method
    'Disk diffusion' AND measurement_unit 'mg/L', holding a zone diameter in
    millimetres. Read as an MIC a ciprofloxacin value of 31 is extreme
    resistance; as a zone it is plainly susceptible, so admitting these inverts
    the label. The method must be checked before the unit.
    """
    from preprocessing.labels import parse_mic, is_mic_method

    mic, reason = parse_mic("31", "", "mg/L", "Disk diffusion")
    assert mic is None
    assert reason.startswith("not_an_mic_method")

    mic, reason = parse_mic("24.5", "", "mg/L", "measurement_unit_mm")
    assert mic is None

    # Genuine MIC methods must still pass, including gradient diffusion, which
    # is a diffusion method that nonetheless reads a true MIC.
    for method in ("Broth dilution", "MIC", "Agar dilution", "Etest", ""):
        mic, reason = parse_mic("0.25", "", "mg/L", method)
        assert mic is not None, f"{method} should yield an MIC, got {reason}"

    assert is_mic_method("Broth dilution")
    assert not is_mic_method("disk diffusion")
    assert not is_mic_method("DISK DIFFUSION")
