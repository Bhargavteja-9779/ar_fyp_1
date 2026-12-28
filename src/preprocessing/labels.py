"""
ResistNet -- MIC parsing and label derivation.

This module turns a deposited AST record into a category under an explicitly
named convention. It is the mechanism the whole study rests on, so every
interpretive decision is a named, inspectable parameter rather than a buried
default.

TWO STANDARD BODIES, TWO COMPARISON OPERATORS
  CLSI publishes breakpoints as "S <= x, R >= z" and EUCAST as
  "S <= x, R > y". The operator at the R boundary therefore DIFFERS between
  bodies, and applying the wrong one moves every isolate sitting exactly on the
  R breakpoint. For EUCAST S <= 1 / R > 4, an MIC of 4 is Intermediate; under a
  CLSI-style reading of the same numbers it would be Resistant.

  This is encoded explicitly in R_OPERATOR and flagged as an interpretation to
  be verified against the primary standards, which could not be retrieved in
  this environment (see data/reference/breakpoints_provenance.json).

CENSORED MEASUREMENTS
  Roughly two thirds of dual-labelled records carry a sign (<=, <, >, >=). A
  censored value is classifiable only when the whole censored interval falls on
  one side of the relevant cut-off. '<= 0.25' against S <= 2 is Susceptible,
  because every value it admits is <= 2. '<= 4' against S <= 2 is NOT
  classifiable: the true MIC may be 0.5 (S) or 4 (R). Guessing here would
  manufacture labels, so such records are returned as None with a reason.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

Category = Literal["S", "I", "R"]

#: R-boundary operator by standard body. See the module docstring.
R_OPERATOR = {"CLSI": "ge", "EUCAST": "gt"}

#: Deposited phenotype strings -> category. Values outside this map are not
#: guessed; they are reported as unmapped so the count is visible.
PHENOTYPE_MAP = {
    "susceptible": "S",
    "resistant": "R",
    "intermediate": "I",
    # 'Nonsusceptible' means "not S", i.e. I or R pooled. It is NOT R, and
    # collapsing it to R would invent precision the record does not carry.
    "nonsusceptible": "NS",
    "reduced susceptibility": "NS",
    "susceptible-dose dependent": "SDD",
    "ri": "NS",
    "ir": "NS",
}


@dataclass(frozen=True)
class MIC:
    """A parsed MIC: the numeric value and its censoring sign."""
    value: float
    sign: str  # one of '', '=', '<=', '<', '>', '>='

    @property
    def censored(self) -> bool:
        return self.sign in ("<=", "<", ">", ">=")

    def interval(self) -> tuple[float, bool, float, bool]:
        """The set of true MICs this record admits.

        Returns (lo, lo_inclusive, hi, hi_inclusive). An uncensored record
        admits exactly one value, so lo == hi and both ends are inclusive --
        an earlier version returned a lower bound of 0.0 for uncensored
        records, which stopped every exact-value Resistant call from firing.
        """
        v = self.value
        if self.sign in ("", "="):
            return v, True, v, True
        if self.sign == "<=":
            return 0.0, False, v, True
        if self.sign == "<":
            return 0.0, False, v, False
        if self.sign == ">=":
            return v, True, float("inf"), False
        if self.sign == ">":
            return v, False, float("inf"), False
        raise ValueError(f"unknown sign {self.sign!r}")


#: Testing methods that do NOT produce a minimum inhibitory concentration,
#: whatever the record's measurement_unit field claims.
#:
#: This denylist exists because the unit field cannot be trusted. 28,728 disk
#: diffusion records in this archive carry measurement_unit = "mg/L" while
#: holding a ZONE DIAMETER IN MILLIMETRES. Their values have median 26 and
#: maximum 45; true MIC records for the same antibiotic have median 2. Read as
#: an MIC, a ciprofloxacin value of 31 is extreme resistance; as a zone it is
#: plainly susceptible. Admitting them INVERTS the label on exactly the isolates
#: they describe.
#:
#: "measurement_unit_mm" appears in the METHOD field of 232 records and states
#: the unit outright; its values have median 24.5.
#:
#: Gradient diffusion (Etest) is deliberately NOT here: it is a diffusion method
#: but it reads a genuine MIC in mg/L.
NON_MIC_METHODS = {"disk diffusion", "measurement_unit_mm", "disc diffusion"}


def is_mic_method(method: str) -> bool:
    """False if this testing method cannot have produced an MIC in mg/L."""
    return (method or "").strip().lower() not in NON_MIC_METHODS


def parse_mic(value: str, sign: str, unit: str,
              method: str = "") -> tuple[MIC | None, str]:
    """Parse a deposited measurement. Returns (MIC or None, reason).

    `method` is checked BEFORE `unit`, because the unit field is the one that
    is wrong in the archive: see NON_MIC_METHODS.
    """
    if not is_mic_method(method):
        return None, f"not_an_mic_method:{method.strip().lower()}"
    if unit != "mg/L":
        return None, f"unit_not_mgL:{unit or 'empty'}"
    v = (value or "").strip()
    if not v:
        return None, "no_measurement_value"
    s = (sign or "").strip()
    # Some records carry the sign inside the value instead of the sign field.
    for pre in ("<=", ">=", "<", ">", "="):
        if v.startswith(pre):
            s = s or pre
            v = v[len(pre):].strip()
            break
    try:
        f = float(v)
    except ValueError:
        return None, f"unparseable_value:{v[:20]}"
    if f <= 0:
        return None, f"nonpositive_value:{f}"
    return MIC(f, s), "ok"


def derive_category(mic: MIC, bp_s: float, bp_r: float,
                    body: str) -> tuple[Category | None, str]:
    """Interpret an MIC under one breakpoint pair.

    Returns (category or None, reason). None means the censored interval spans
    a cut-off, so the record cannot be classified without guessing.
    """
    op = R_OPERATOR.get(body.upper())
    if op is None:
        return None, f"unknown_standard_body:{body}"
    if bp_s > bp_r:
        return None, f"invalid_breakpoints:S{bp_s}>R{bp_r}"

    lo, lo_inc, hi, _hi_inc = mic.interval()

    # Susceptible iff every admitted value is <= bp_s. hi is the supremum, so
    # hi <= bp_s suffices whether or not the top end is inclusive.
    if hi <= bp_s:
        return "S", "ok"

    # Resistant iff every admitted value satisfies the body's R condition.
    #   CLSI  (ge): all x >= bp_r  <=>  lo >= bp_r
    #   EUCAST(gt): all x >  bp_r  <=>  lo > bp_r, or lo == bp_r when the
    #                                   lower end is exclusive
    if op == "ge":
        all_r = lo >= bp_r
    else:
        all_r = lo > bp_r or (lo >= bp_r and not lo_inc)
    if all_r:
        return "R", "ok"

    # Intermediate iff every admitted value is above bp_s and none reaches the
    # R condition.
    above_s = lo > bp_s or (lo >= bp_s and not lo_inc)
    none_r = hi < bp_r if op == "ge" else hi <= bp_r
    if above_s and none_r:
        return "I", "ok"

    if mic.censored:
        return None, f"censored_spans_breakpoint:{mic.sign}{mic.value}_S{bp_s}_R{bp_r}"
    return None, f"unclassifiable:{mic.sign}{mic.value}_S{bp_s}_R{bp_r}"


def map_deposited(phenotype: str) -> tuple[str | None, str]:
    """Map a deposited phenotype string to a category token."""
    key = (phenotype or "").strip().lower()
    if not key:
        return None, "empty_phenotype"
    cat = PHENOTYPE_MAP.get(key)
    if cat is None:
        return None, f"unmapped_phenotype:{phenotype[:30]}"
    return cat, "ok"


def normalise_standard(raw: str) -> tuple[str | None, str | None, str]:
    """Normalise a deposited testing_standard string.

    Returns (body, site, note). body is 'CLSI', 'EUCAST' or None when the
    record names neither -- including surveillance-programme protocols, which
    are their own criteria and are NOT silently treated as CLSI.
    """
    s = (raw or "").strip()
    if not s:
        return None, None, "empty"
    low = s.lower()
    # Site-qualified CLSI variants, deposited as distinct strings.
    if low.startswith("clsi_"):
        site = low.split("_", 1)[1].replace("-", "_")
        return "CLSI", site, f"site_qualified:{site}"
    # Records naming both bodies cannot be attributed to one.
    has_c, has_e = "clsi" in low, "eucast" in low
    if has_c and has_e:
        return None, None, "names_both_bodies"
    if has_c:
        return "CLSI", None, "clsi"
    if has_e:
        return "EUCAST", None, "eucast"
    # Surveillance programmes and society methods: not CLSI/EUCAST breakpoints.
    for marker in ("agsp", "gonococcal surveillance", "gisp", "bsac",
                   "société", "societe", "sfm", "din", "nccls", "ast-n",
                   "this publication"):
        if marker in low:
            return None, None, f"non_standard_protocol:{s[:40]}"
    return None, None, f"unrecognised:{s[:40]}"
