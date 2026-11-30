# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Species canonicalization, category constants, and viral flagging helpers
for :mod:`tcrsift.annotate`."""

from __future__ import annotations

import re

import pandas as pd

# Known viral species patterns for flagging
VIRAL_SPECIES_PATTERNS = [
    "cmv",
    "cytomegalovirus",
    "mcmv",
    "ebv",
    "epstein-barr",
    "epstein barr",
    "hiv",
    "human immunodeficiency",
    "htlv",
    "flu",
    "influenza",
    "sars",
    "coronavirus",
    "herpes",
    "hsv",
    "hpv",
    "papilloma",
    "hepatitis",
    "hbv",
    "hcv",
    "dengue",
    "zika",
    "yellow fever",
    "west nile",
    "lcmv",
    "lymphocytic choriomeningitis",
    "mammarenavirus choriomeningitidis",
    "vesicular stomatitis",
    "vsv",
    "sendai",
    "murine respirovirus",
    "respirovirus",
    "vaccinia",
    "ectromelia",
    "murine leukemia",
    "mulv",
    "polyomavirus",
    "adenovirus",
    "norovirus",
    "rotavirus",
    "parvovirus",
]

# Tumor-associated self antigens. Patterns are case-insensitive regex
# fragments matched against antigen_gene / Source Molecule, anchored at
# word boundaries (``\b``) so short tokens like ``wt1`` / ``her2`` /
# ``tert`` / ``psa`` / ``dct`` only fire on standalone occurrences.
TUMOR_SELF_ANTIGEN_PATTERNS = [
    r"\bmart-?1\b",
    r"\bmlana\b",
    r"\bmelan-?a\b",
    r"\bny[- _]eso[- _]?1?\b",
    r"\bctag1[ab]?\b",
    r"\bctag2\b",
    r"\blage[- _]?[12]\b",
    r"\bcancer[/-]?testis\b",
    r"\bmage[- _]?[abc]\d*\b",
    r"\bgp100\b",
    r"\bpmel\b",
    r"\btyrosinase\b",
    r"\bdct\b",
    r"\bdopachrome tautomerase\b",
    r"\btrp[- _]?[12]\b",
    r"\btyrp[12]\b",
    r"\bceacam5\b",
    r"\bcarcinoembryonic antigen(?:\b|[- ]related cell adhesion molecule 5\b)",
    r"\bwt1\b",
    r"\bwilms\b",
    r"\btelomerase\b",
    r"\bh?tert\b",
    r"\bny-?br-?1\b",
    r"\bher2\b",
    r"\berbb2\b",
    r"\bsurvivin\b",
    r"\bbirc5\b",
    r"\bpsa\b",
    r"\bklk3\b",
    r"\bprostate[- ]specific antigen\b",
    r"\bssx2\b",
    r"\bprame\b",
    r"\bfolh1\b",
    r"\bpsma\b",
    r"\bmsln\b",
    r"\bmesothelin\b",
    r"\bafp\b",
    r"\balpha[- ]fetoprotein\b",
]

# Bacterial species patterns — used to derive db_category="bacterial".
# Kept separate from VIRAL_SPECIES_PATTERNS so the existing is_viral
# heuristic stays unchanged.
BACTERIAL_SPECIES_PATTERNS = [
    "mycobacterium",
    "tuberculosis",
    "staphylococcus",
    "streptococcus",
    "listeria",
    "salmonella",
    "escherichia coli",
    "borrelia",
    "bacillus",
    "clostridium",
    "neisseria",
    "helicobacter",
    "chlamydia",
    "treponema",
    "haemophilus",
    "pseudomonas",
    "vibrio",
]

UNKNOWN_SPECIES_TOKENS = {
    "unknown",
    "unk",
    "na",
    "nan",
    "none",
    "notapplicable",
    "notavailable",
    "unclassified",
    "unspecified",
}

# Exact aliases keyed by lowercased alphanumeric text. This catches spelling,
# separator, and source-specific compact forms (e.g. VDJdb's HomoSapiens).
CANONICAL_SPECIES_ALIASES: dict[str, str] = {
    "human": "Homo sapiens",
    "homosapiens": "Homo sapiens",
    "homosapienshuman": "Homo sapiens",
    "mouse": "Mus musculus",
    "mice": "Mus musculus",
    "murine": "Mus musculus",
    "musmusculus": "Mus musculus",
    "rat": "Rattus norvegicus",
    "rattusnorvegicus": "Rattus norvegicus",
    "rhesusmacaque": "Macaca mulatta",
    "macacamulatta": "Macaca mulatta",
    "cynomolgusmacaque": "Macaca fascicularis",
    "macacafascicularis": "Macaca fascicularis",
    "pig": "Sus scrofa",
    "swine": "Sus scrofa",
    "susscrofa": "Sus scrofa",
    "cow": "Bos taurus",
    "cattle": "Bos taurus",
    "bostaurus": "Bos taurus",
    "cmv": "CMV",
    "hcmv": "CMV",
    "humancmv": "CMV",
    "humancytomegalovirus": "CMV",
    "humanherpesvirus5": "CMV",
    "hhv5": "CMV",
    "mcmv": "Mouse CMV",
    "mousecmv": "Mouse CMV",
    "murinecmv": "Mouse CMV",
    "mousecytomegalovirus": "Mouse CMV",
    "muridbetaherpesvirus1": "Mouse CMV",
    "ebv": "EBV",
    "epsteinbarr": "EBV",
    "epsteinbarrvirus": "EBV",
    "humanherpesvirus4": "EBV",
    "hhv4": "EBV",
    "hiv": "HIV",
    "humanimmunodeficiencyvirus": "HIV",
    "hiv1": "HIV-1",
    "humanimmunodeficiencyvirus1": "HIV-1",
    "hiv2": "HIV-2",
    "humanimmunodeficiencyvirus2": "HIV-2",
    "htlv1": "HTLV-1",
    "humantlymphotropicvirus1": "HTLV-1",
    "humantcellleukemiavirus1": "HTLV-1",
    "sarscov2": "SARS-CoV-2",
    "severeacuterespiratorysyndromecoronavirus2": "SARS-CoV-2",
    "2019ncov": "SARS-CoV-2",
    "sarscov": "SARS-CoV-1",
    "severeacuterespiratorysyndromecoronavirus": "SARS-CoV-1",
    "influenza": "Influenza",
    "flu": "Influenza",
    "influenzaa": "Influenza A",
    "influenzaavirus": "Influenza A",
    "influenzaavirusa": "Influenza A",
    "influenzab": "Influenza B",
    "influenzabvirus": "Influenza B",
    "hsv1": "HSV-1",
    "herpessimplexvirus1": "HSV-1",
    "humanherpesvirus1": "HSV-1",
    "hsv2": "HSV-2",
    "herpessimplexvirus2": "HSV-2",
    "humanherpesvirus2": "HSV-2",
    "hpv": "HPV",
    "humanpapillomavirus": "HPV",
    "hbv": "HBV",
    "hepatitisb": "HBV",
    "hepatitisbvirus": "HBV",
    "hcv": "HCV",
    "hepatitisc": "HCV",
    "hepatitiscvirus": "HCV",
    "dengue": "Dengue virus",
    "denguevirus": "Dengue virus",
    "zika": "Zika virus",
    "zikavirus": "Zika virus",
    "yellowfever": "Yellow fever virus",
    "yellowfevervirus": "Yellow fever virus",
    "gallusgallus": "Gallus gallus",
    "chicken": "Gallus gallus",
    "lcmv": "LCMV",
    "lymphocyticchoriomeningitisvirus": "LCMV",
    "lymphocyticchoriomeningitismammarenavirus": "LCMV",
    "mammarenaviruschoriomeningitidis": "LCMV",
    "sendai": "Sendai virus",
    "sendaivirus": "Sendai virus",
    "murinerespirovirus": "Sendai virus",
    "vsv": "VSV",
    "vesicularstomatitisvirus": "VSV",
    "vesicularstomatitisindianavirus": "VSV",
    "vaccinia": "Vaccinia virus",
    "vacciniavirus": "Vaccinia virus",
    "ectromelia": "Ectromelia virus",
    "ectromeliavirus": "Ectromelia virus",
    "mulv": "MuLV",
    "murineleukemiavirus": "MuLV",
    "friendmurineleukemiavirus": "MuLV",
    "moloneymurineleukemiavirus": "MuLV",
    "mousepolyomavirus": "Mouse polyomavirus",
}

# Substring aliases are ordered most-specific first so strains and longer
# source names collapse before their broader family names.
CANONICAL_SPECIES_CONTAINS: tuple[tuple[str, str], ...] = (
    ("severeacuterespiratorysyndromecoronavirus2", "SARS-CoV-2"),
    ("sarscov2", "SARS-CoV-2"),
    ("2019ncov", "SARS-CoV-2"),
    ("mousecytomegalovirus", "Mouse CMV"),
    ("murinecytomegalovirus", "Mouse CMV"),
    ("muridbetaherpesvirus1", "Mouse CMV"),
    ("humancytomegalovirus", "CMV"),
    ("humanherpesvirus5", "CMV"),
    ("cytomegalovirus", "CMV"),
    ("epsteinbarrvirus", "EBV"),
    ("epsteinbarr", "EBV"),
    ("humanherpesvirus4", "EBV"),
    ("humanimmunodeficiencyvirus1", "HIV-1"),
    ("humanimmunodeficiencyvirus2", "HIV-2"),
    ("humanimmunodeficiencyvirus", "HIV"),
    ("sarscov", "SARS-CoV-1"),
    ("influenzaavirusb", "Influenza B"),
    ("influenzab", "Influenza B"),
    ("influenzaavirusa", "Influenza A"),
    ("influenzaa", "Influenza A"),
    ("influenza", "Influenza"),
    ("herpessimplexvirus1", "HSV-1"),
    ("herpessimplexvirus2", "HSV-2"),
    ("humanpapillomavirus", "HPV"),
    ("hepatitisbvirus", "HBV"),
    ("hepatitiscvirus", "HCV"),
    ("denguevirus", "Dengue virus"),
    ("zikavirus", "Zika virus"),
    ("yellowfevervirus", "Yellow fever virus"),
    ("lymphocyticchoriomeningitis", "LCMV"),
    ("mammarenaviruschoriomeningitidis", "LCMV"),
    ("vesicularstomatitis", "VSV"),
    ("sendaivirus", "Sendai virus"),
    ("murinerespirovirus", "Sendai virus"),
    ("vacciniavirus", "Vaccinia virus"),
    ("ectromeliavirus", "Ectromelia virus"),
    ("murineleukemiavirus", "MuLV"),
    ("gallusgallus", "Gallus gallus"),
    ("musmusculus", "Mus musculus"),
    ("homosapiens", "Homo sapiens"),
    ("c57bl", "Mus musculus"),
    ("balbc", "Mus musculus"),
    ("dba2", "Mus musculus"),
    ("fvbn", "Mus musculus"),
    ("129sv", "Mus musculus"),
    ("sjlj", "Mus musculus"),
    ("nodshi", "Mus musculus"),
)

CATEGORY_VIRAL = "viral"
CATEGORY_BACTERIAL = "bacterial"
CATEGORY_SELF = "self"
CATEGORY_TUMOR_SELF = "tumor_self"
CATEGORY_OTHER = "other"
CATEGORY_UNKNOWN = "unknown"
# Set on a single clone when its DB matches disagree on category
# (e.g. one match says ``viral``, another says ``tumor_self``). Rather
# than pick one mode arbitrarily we expose the disagreement (#83).
CATEGORY_CONTRADICTORY = "contradictory"
DB_CATEGORY_DETAIL_CONTRADICTORY_DOMINANT = "contradictory_dominant"


def _species_alias_key(value: str) -> str:
    """Collapse punctuation/case so source-specific spellings compare cleanly."""
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def _fallback_species_label(value: str) -> str | None:
    """Return a stable display label for species not in the alias table."""
    text = re.sub(r"[/_]+", " ", value).strip()
    text = re.sub(r"(?<=[a-z])(?=[A-Z])", " ", text)
    text = re.sub(r"\s*\([^)]*\)\s*", " ", text)
    text = re.sub(r"\s*\[[^\]]*\]\s*", " ", text)
    text = re.sub(r"\s+", " ", text).strip(" ;,")
    if not text:
        return None

    tokens = text.split()
    if len(tokens) >= 2 and tokens[0].isalpha() and tokens[1].isalpha():
        return " ".join([tokens[0].capitalize(), tokens[1].lower(), *tokens[2:]])
    return text


def canonicalize_species(value: object) -> str | None:
    """Canonicalize a species/source-organism label.

    Public TCR databases use a mixture of compact taxonomy names
    (``HomoSapiens``), informal host labels (``human`` / ``mouse``),
    pathogen abbreviations (``CMV`` / ``EBV``), and long NCBI organism
    names. This helper maps common aliases to one stable display symbol
    and normalizes punctuation/case for less common binomials.
    """
    if pd.isna(value):
        return None

    text = str(value).strip()
    if not text:
        return None

    text = re.sub(r"\s+", " ", text)
    key = _species_alias_key(text)
    if key in UNKNOWN_SPECIES_TOKENS:
        return None
    if key in CANONICAL_SPECIES_ALIASES:
        return CANONICAL_SPECIES_ALIASES[key]

    for needle, canonical in CANONICAL_SPECIES_CONTAINS:
        if needle == "influenza" and ("haemophilus" in key or "parainfluenza" in key):
            continue
        if needle in key:
            return canonical

    fallback = _fallback_species_label(text)
    if fallback is None:
        return None

    fallback_key = _species_alias_key(fallback)
    if fallback_key in UNKNOWN_SPECIES_TOKENS:
        return None
    return CANONICAL_SPECIES_ALIASES.get(fallback_key, fallback)


def canonicalize_species_labels(species: pd.Series) -> pd.Series:
    """Vectorized wrapper for :func:`canonicalize_species`."""
    return species.map(canonicalize_species)


def _canonicalize_database_species(database: pd.DataFrame) -> pd.DataFrame:
    """Normalize species columns on a match-time copy of the DB frame."""
    species_columns = [
        col for col in ("species", "host_species") if col in database.columns
    ]
    if not species_columns:
        return database
    return database.assign(
        **{col: canonicalize_species_labels(database[col]) for col in species_columns}
    )


def _match_viral_species_lower(species_lower: pd.Series) -> pd.Series:
    """Match viral organism names while avoiding bacterial/non-flu false hits.

    Uses RE2-compatible word boundaries (no Perl lookarounds) so the matcher
    works identically on object-dtype Series and Pandas 3 / PyArrow StringDtype.
    """
    is_viral = pd.Series(False, index=species_lower.index)
    for pattern in VIRAL_SPECIES_PATTERNS:
        if pattern == "flu":
            is_viral |= species_lower.str.contains(r"\bflu\b", na=False, regex=True)
        elif pattern == "influenza":
            is_viral |= species_lower.str.contains(r"\binfluenza\b", na=False, regex=True)
        else:
            is_viral |= species_lower.str.contains(pattern, na=False, regex=False)
    return is_viral


def _flag_viral(df: pd.DataFrame) -> pd.Series:
    """Flag entries as viral based on species column."""
    if "species" not in df.columns:
        return pd.Series(False, index=df.index)

    species_lower = canonicalize_species_labels(df["species"]).fillna("").str.lower()
    return _match_viral_species_lower(species_lower)
