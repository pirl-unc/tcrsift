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
"""Antigen protein canonicalization, HGNC/MGI gene resolution, and
epitope category classification for :mod:`tcrsift.annotate`."""

from __future__ import annotations

import re

import pandas as pd

from ._annotate_taxonomy import (
    BACTERIAL_SPECIES_PATTERNS,
    CATEGORY_BACTERIAL,
    CATEGORY_CONTRADICTORY,
    CATEGORY_OTHER,
    CATEGORY_SELF,
    CATEGORY_TUMOR_SELF,
    CATEGORY_UNKNOWN,
    CATEGORY_VIRAL,
    DB_CATEGORY_DETAIL_CONTRADICTORY_DOMINANT,
    TUMOR_SELF_ANTIGEN_PATTERNS,
    _match_viral_species_lower,
    canonicalize_species,
    canonicalize_species_labels,
)


def _format_category_counts(counts: pd.Series) -> str:
    """Return deterministic ``category:count`` audit text."""
    return ";".join(f"{category}:{int(count)}" for category, count in counts.items())


def _summarize_match_categories(
    categories: pd.Series,
) -> tuple[str | None, str | None, str | None, str | None]:
    """Summarize category calls across all matched DB rows.

    Returns ``(db_category, db_category_dominant, db_category_detail,
    db_category_counts)``. ``unknown`` rows are ignored whenever at
    least one informative category is present; they only surface when
    every matched row is unknown.
    """
    cats = categories.dropna().astype(str)
    if len(cats) == 0:
        return None, None, None, None

    counts = cats.value_counts(sort=False)
    counts = counts.sort_index().sort_values(ascending=False, kind="stable")
    informative_counts = counts.drop(labels=[CATEGORY_UNKNOWN], errors="ignore")
    if len(informative_counts) == 0:
        counts_text = _format_category_counts(counts)
        return CATEGORY_UNKNOWN, None, CATEGORY_UNKNOWN, counts_text

    counts = informative_counts
    counts_text = _format_category_counts(counts)

    top_count = informative_counts.iloc[0]
    top_categories = list(informative_counts[informative_counts == top_count].index)
    dominant = top_categories[0] if len(top_categories) == 1 else None

    if len(informative_counts) == 1:
        category = informative_counts.index[0]
        return category, category, category, counts_text

    if dominant is not None:
        detail = f"{DB_CATEGORY_DETAIL_CONTRADICTORY_DOMINANT}_{dominant}"
        return CATEGORY_CONTRADICTORY, dominant, detail, counts_text

    return CATEGORY_CONTRADICTORY, None, CATEGORY_CONTRADICTORY, counts_text


# Word-bounded regex rules for canonicalizing protein / proteoform / antigen
# labels (db_protein_canonical). Distinct from encoding gene symbols
# (db_antigen_gene, resolved by resolve_antigen_gene): e.g. CTAG1A and CTAG1B
# are two paralogous X-linked genes that encode the identical NY-ESO-1 protein,
# whereas CTAG2 encodes LAGE-1.
_HOST_SPECIES_SET = frozenset(
    {"Homo sapiens", "Mus musculus", "Macaca mulatta", "Macaca fascicularis", "Rattus norvegicus"}
)

_SELF_TUMOR_PROTEIN_RULES: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(r"melanoma antigen recognized by t-cells|\bmelan-?a\b|\bmlana\b|\bmart-?1\b", re.I), "MART-1"),
    (re.compile(r"cancer/testis antigen 2\b|\bctag2\b|\blage[- _]?1[ab]?\b", re.I), "LAGE-1"),
    (re.compile(r"cancer/testis antigen 1\b|\bctag1[ab]?\b|\bny[- _]eso[- _]?1\b|\blage[- _]?2[ab]?\b", re.I), "NY-ESO-1"),
    (re.compile(r"melanocyte protein pmel|melanocyte-specific secreted glycoprotein|\bgp100\b|\bpmel\b|\bsilv\b", re.I), "gp100"),
    (re.compile(r"dopachrome tautomerase|tyrosinase[- _]?related protein[- _]?2\b|\bdct\b|\btrp[- _]?2\b|\btyrp2\b", re.I), "TRP-2"),
    (re.compile(r"5,6-dihydroxyindole-2-carboxylic acid oxidase|tyrosinase[- _]?related protein[- _]?1\b|\bgp75\b|\btyrp1\b|\btrp[- _]?1\b", re.I), "TRP-1"),
    (re.compile(r"\btyrosinase\b|\btyr\b", re.I), "Tyrosinase"),
    (re.compile(r"\bwilms[' ]*tumor\b|\bwt1\b", re.I), "WT1"),
    (re.compile(r"\btelomerase\b|\bh?tert\b", re.I), "TERT"),
    (re.compile(r"receptor tyrosine-protein kinase erbb-2|\berbb2\b|\bher2(?:/neu)?\b", re.I), "HER2"),
    (re.compile(r"\bsurvivin\b|\bbirc5\b", re.I), "Survivin"),
    (re.compile(r"prostate[- ]specific antigen|\bklk3\b|\bpsa\b", re.I), "PSA"),
    (re.compile(r"\bny-?br-?1\b|\bankrd30a\b", re.I), "NY-BR-1"),
    (re.compile(r"bone marrow stromal antigen 2|\btetherin\b|\bbst2\b", re.I), "BST2"),
    (re.compile(r"preferentially expressed antigen in melanoma|\bprame\b", re.I), "PRAME"),
    (re.compile(r"\bssx2\b", re.I), "SSX2"),
    (re.compile(r"\bmesothelin\b|\bmsln\b", re.I), "Mesothelin"),
    (re.compile(r"alpha[- ]fetoprotein|\bafp\b", re.I), "AFP"),
    (re.compile(r"\bovalbumin\b|\bserpinb14\b|\bova\b", re.I), "OVA"),
    (re.compile(r"hen egg[- ]white lysozyme|\bhel\b", re.I), "HEL"),
    (re.compile(r"keyhole limpet hemocyanin|\bklh\b", re.I), "KLH"),
    (re.compile(r"\binsulin\b", re.I), "Insulin"),
    (re.compile(r"beta-2-microglobulin|\bb2m\b", re.I), "B2M"),
    (re.compile(r"hla class i histocompatibility antigen|mhc class i(?: protein)?\b", re.I), "MHC class I"),
    (re.compile(r"hla class ii|mhc class ii\b", re.I), "MHC class II"),
)

_MAGE_NUMBERED_RE = re.compile(r"\bmage[- _]?([abc])(\d+)\b", re.I)
_MAGE_A_BARE_RE = re.compile(r"\bmage[- _]?a\b", re.I)
_CEA_MATCH_RE = re.compile(r"\bceacam5\b|\bcarcinoembryonic\b", re.I)
_CEA_OTHER_PARALOG_RE = re.compile(
    r"\bceacam(?!5\b)\d+\b|adhesion molecule (?!5\b)\d+\b", re.I
)
_INLINE_BRACKET_ORG_RE = re.compile(r"\[([^\]]+)\]\s*$")

# Back-compat tuple of (substring, canonical) retained for external callers that
# inspect CANONICAL_ANTIGEN_ALIASES directly.
CANONICAL_ANTIGEN_ALIASES: tuple[tuple[str, str], ...] = (
    ("melan-a", "MART-1"),
    ("mlana", "MART-1"),
    ("mart-1", "MART-1"),
    ("ctag1a", "NY-ESO-1"),
    ("ctag1b", "NY-ESO-1"),
    ("ny-eso-1", "NY-ESO-1"),
    ("ctag2", "LAGE-1"),
    ("lage-1", "LAGE-1"),
    ("gp100", "gp100"),
    ("pmel", "gp100"),
    ("dct", "TRP-2"),
    ("trp-2", "TRP-2"),
    ("ceacam5", "CEA"),
    ("wt1", "WT1"),
    ("tert", "TERT"),
    ("erbb2", "HER2"),
    ("her2", "HER2"),
    ("birc5", "Survivin"),
    ("klk3", "PSA"),
    ("bst2", "BST2"),
    ("ovalbumin", "OVA"),
    ("pp65", "CMV pp65"),
    ("cmv ie1", "CMV IE1"),
    ("ebna-3", "EBV EBNA-3"),
    ("ebna-1", "EBV EBNA-1"),
    ("bzlf1", "EBV BZLF1"),
    ("bmlf1", "EBV BMLF1"),
    ("matrix protein 1", "Flu M1"),
    ("nucleoprotein", "Flu NP"),
    ("spike glycoprotein", "SARS-CoV-2 Spike"),
    ("orf1ab", "SARS-CoV-2 ORF1ab"),
    ("nucleocapsid", "SARS-CoV-2 N"),
    ("protein tax-1", "HTLV-1 Tax"),
    ("ns3", "HCV NS3"),
    ("b2m", "B2M"),
)


def _extract_org_hint(raw: str, species: object = None) -> str | None:
    """Resolve canonical organism context from explicit ``species`` or inline ``[...]``."""
    org = canonicalize_species(species) if species is not None and not pd.isna(species) else None
    if org:
        return org
    m = _INLINE_BRACKET_ORG_RE.search(raw)
    if m:
        return canonicalize_species(m.group(1))
    return None


def canonicalize_antigen(
    antigen: str | None, species: str | None = None
) -> str | None:
    """Map a raw antigen/protein string to its canonical protein/antigen label.

    Strictly word-bounded and organism-aware:

    - Distinguishes proteins/proteoforms from encoding genes: both ``CTAG1A`` and
      ``CTAG1B`` canonicalize to ``"NY-ESO-1"``, whereas ``CTAG2`` canonicalizes to
      ``"LAGE-1"``; ``CEACAM5`` and ``Carcinoembryonic antigen`` canonicalize to
      ``"CEA"`` while ``CEACAM1``/``CEACAM6`` stay untouched; ``ERBB2`` → ``"HER2"``
      while ``ERBB2IP`` stays untouched; ``MAGE-A10`` / ``MAGEA12`` keep their
      exact paralog numbers rather than collapsing into ``MAGE-A1``.
    - Disambiguates shared viral protein names (``Nucleoprotein``,
      ``Nucleocapsid``, ``NS3``, ``Spike``, ``IE1``) using ``species`` (or an
      inline ``[organism]`` suffix), and never maps host self proteins such as
      human ``Small nuclear ribonucleoprotein G`` (``SNRPG``) onto viral labels.
    """
    if pd.isna(antigen):
        return None
    raw = str(antigen).strip()
    if not raw:
        return ""
    org = _extract_org_hint(raw, species)
    is_host_org = org in _HOST_SPECIES_SET

    # Strip trailing [organism] before matching so organism names inside brackets
    # don't accidentally match protein patterns.
    clean = _INLINE_BRACKET_ORG_RE.sub("", raw).strip() or raw

    # 1. Dynamic numbered MAGE family (MAGE-A1..A12, MAGE-B*, MAGE-C*).
    m_mage = _MAGE_NUMBERED_RE.search(clean)
    if m_mage:
        return f"MAGE-{m_mage.group(1).upper()}{int(m_mage.group(2))}"
    if _MAGE_A_BARE_RE.search(clean):
        return "MAGE-A"

    # 2. CEA / CEACAM5 (excluding other CEACAM paralogs like CEACAM1/CEACAM6).
    if _CEA_MATCH_RE.search(clean) and not _CEA_OTHER_PARALOG_RE.search(clean):
        return "CEA"

    # 3. Curated tumor/self/model proteins.
    for rx, canonical in _SELF_TUMOR_PROTEIN_RULES:
        if rx.search(clean):
            return canonical

    # Host proteins that didn't hit a curated self/tumor alias stay verbatim
    # (never fall through to viral protein heuristics).
    if is_host_org:
        return raw

    lowered = clean.lower()

    # 4. Murine viral antigens (LCMV, MCMV, MuLV, Sendai, VSV).
    if org == "Mouse CMV" or re.search(r"\bmcmv\b", lowered):
        if re.search(r"\bm45\b", lowered):
            return "MCMV M45"
        if re.search(r"\bm38\b", lowered):
            return "MCMV M38"
        if re.search(r"\bm139\b", lowered):
            return "MCMV m139"
        if re.search(r"\bm57\b", lowered):
            return "MCMV M57"
        if re.search(r"\bie1\b|immediate[- ]early", lowered):
            return "MCMV IE1"

    if org == "LCMV" or re.search(r"\blcmv\b", lowered):
        if re.search(r"glycoprotein|\bgpc?\b|\bgp(?:33|61|276)\b", lowered):
            return "LCMV GP"
        if re.search(r"\bnucleoprotein\b|\bnucleocapsid\b|\bnp\b", lowered):
            return "LCMV NP"

    if org == "MuLV" or re.search(r"\bmulv\b|murine leukemia", lowered):
        if re.search(r"\bp15e\b", lowered):
            return "MuLV p15E"
        if re.search(r"\bgp70\b|\bah1\b", lowered):
            return "MuLV gp70"
        if re.search(r"\benv(?:elope)?\b", lowered):
            return "MuLV Env"
    elif re.search(r"\bp15e\b", lowered):
        return "MuLV p15E"

    # 5. Human & shared viral / bacterial antigens (word-bounded + species-aware).
    if re.search(r"65 kda phosphoprotein|phosphoprotein 65|\bcmv pp65\b|\bpp65\b|\bul83\b", lowered):
        return "CMV pp65"
    if re.search(
        r"55 kda immediate-early|regulatory protein ie1|immediate[- ]early (?:protein )?1\b|\bcmv ie1\b|\bul123\b",
        lowered,
    ):
        if org == "Mouse CMV":
            return "MCMV IE1"
        if org in (None, "", "CMV") or "cmv" in lowered or "ul123" in lowered:
            return "CMV IE1"
        return f"{org} IE1"

    if re.search(r"nuclear antigen ebna-?3|\bebna-?3[abc]?\b", lowered):
        return "EBV EBNA-3"
    if re.search(r"nuclear antigen ebna-?1|\bebna-?1\b", lowered):
        return "EBV EBNA-1"
    if re.search(r"\bbzlf1\b", lowered):
        return "EBV BZLF1"
    if re.search(r"\bbmlf1\b", lowered):
        return "EBV BMLF1"
    if re.search(r"\bbrlf1\b", lowered):
        return "EBV BRLF1"
    if re.search(r"\blmp1\b", lowered):
        return "EBV LMP1"
    if re.search(r"\blmp2a?\b", lowered):
        return "EBV LMP2"

    if re.search(r"matrix protein 1\b|matrix protein m1\b|\bm1 protein\b|influenza a virus matrix", lowered):
        return "Flu M1"
    if re.search(r"\bhemagglutinin\b", lowered):
        if (
            org in (None, "", "Influenza", "Influenza A", "Influenza B")
            or "influenza" in lowered
            or re.search(r"\bflu\b", lowered)
        ):
            return "Flu HA"
        return f"{org} HA"

    if re.search(r"\bnucleoprotein\b|\bnp protein\b", lowered):
        if org in (None, "", "Influenza", "Influenza A", "Influenza B"):
            return "Flu NP"
        if org == "Sendai virus":
            return "Sendai NP"
        if org == "VSV":
            return "VSV N"
        if org == "SARS-CoV-2":
            return "SARS-CoV-2 N"
        if org == "SARS-CoV-1":
            return "SARS-CoV-1 N"
        return f"{org} NP"

    if re.search(r"replicase polyprotein 1ab?\b|orf1ab(?: polyprotein)?\b", lowered):
        if org == "SARS-CoV-1":
            return "SARS-CoV-1 ORF1ab"
        if org in (None, "", "SARS-CoV-2") or "sars" in lowered:
            return "SARS-CoV-2 ORF1ab"
        return f"{org} ORF1ab"

    if re.search(r"spike glycoprotein|surface glycoprotein|\bspike protein\b|sars-cov-2 spike", lowered):
        if org == "SARS-CoV-1":
            return "SARS-CoV-1 Spike"
        if org == "VSV":
            return "VSV G"
        if org in (None, "", "SARS-CoV-2") or (
            species is None and org in ("Pangolin coronavirus", "Bat coronavirus")
        ):
            return "SARS-CoV-2 Spike"
        return f"{org} Spike"

    if re.search(r"\bnucleocapsid\b", lowered):
        if org == "SARS-CoV-1":
            return "SARS-CoV-1 N"
        if org == "HBV":
            return "HBV Core"
        if org == "VSV":
            return "VSV N"
        if org in (None, "", "SARS-CoV-2"):
            return "SARS-CoV-2 N"
        return f"{org} N"

    if re.search(r"\bgag polyprotein\b|\bhiv[- ]?1? gag\b", lowered):
        return "HIV Gag"
    if re.search(r"\bnef protein\b|\bhiv[- ]?1? nef\b", lowered):
        return "HIV Nef"
    if re.search(r"protein tax-1\b|transcriptional activator tax\b|\btax-1\b", lowered):
        return "HTLV-1 Tax"

    if re.search(r"\bns3\b|non[- ]?structural protein (?:ns)?3\b", lowered):
        if org == "Dengue virus":
            return "Dengue NS3"
        if org == "Zika virus":
            return "Zika NS3"
        if org == "Yellow fever virus":
            return "YFV NS3"
        if org in (None, "", "HCV"):
            return "HCV NS3"
        return f"{org} NS3"
    if re.search(r"\bns5b\b", lowered):
        return "HCV NS5B"

    if re.search(r"\besat-?6\b|\besxa\b", lowered):
        return "ESAT-6"
    if re.search(r"\blisteriolysin\b|\bhly\b", lowered):
        return "LLO"

    return raw


def canonicalize_antigens(
    antigens: pd.Series, species: pd.Series | str | None = None
) -> pd.Series:
    """Vectorized :func:`canonicalize_antigen` over a Series (with optional species)."""
    if species is None or isinstance(species, str):
        return antigens.map(lambda a: canonicalize_antigen(a, species=species))
    return pd.Series(
        [canonicalize_antigen(a, s) for a, s in zip(antigens, species)],
        index=antigens.index,
        dtype=object,
    )


# Official HGNC and MGI gene symbols for curated endogenous self/tumor proteins.
# Note NY-ESO-1 is encoded identically by two X-linked paralogs (CTAG1A, CTAG1B);
# when the raw DB string names a specific paralog we preserve it, otherwise we
# emit "CTAG1A;CTAG1B" so gene-level ambiguity is explicit rather than erased.
_CANONICAL_PROTEIN_TO_GENE_HGNC: dict[str, str] = {
    "MART-1": "MLANA",
    "LAGE-1": "CTAG2",
    "NY-ESO-1": "CTAG1A;CTAG1B",
    "gp100": "PMEL",
    "TRP-2": "DCT",
    "TRP-1": "TYRP1",
    "Tyrosinase": "TYR",
    "CEA": "CEACAM5",
    "WT1": "WT1",
    "TERT": "TERT",
    "HER2": "ERBB2",
    "Survivin": "BIRC5",
    "PSA": "KLK3",
    "NY-BR-1": "ANKRD30A",
    "BST2": "BST2",
    "PRAME": "PRAME",
    "SSX2": "SSX2",
    "Mesothelin": "MSLN",
    "AFP": "AFP",
    "Insulin": "INS",
    "B2M": "B2M",
}

_CANONICAL_PROTEIN_TO_GENE_MGI: dict[str, str | None] = {
    "MART-1": "Mlana",
    "LAGE-1": "Ctag2",
    "NY-ESO-1": None,  # Human-specific X-linked duplication (no Mus musculus ortholog)
    "gp100": "Pmel",
    "TRP-2": "Dct",
    "TRP-1": "Tyrp1",
    "Tyrosinase": "Tyr",
    "CEA": None,       # CEACAM5 is human/primate-specific
    "WT1": "Wt1",
    "TERT": "Tert",
    "HER2": "Erbb2",
    "Survivin": "Birc5",
    "PSA": None,       # KLK3 is human/primate-specific
    "NY-BR-1": None,   # ANKRD30A has no 1:1 mouse ortholog
    "BST2": "Bst2",
    "PRAME": None,     # Expanded Pramel family in mouse; no single 1:1 ortholog
    "SSX2": None,      # Human SSX2 has no 1:1 mouse ortholog
    "Mesothelin": "Msln",
    "AFP": "Afp",
    "Insulin": "Ins2",
    "B2M": "B2m",
}

_BARE_HGNC_SYMBOL_RE = re.compile(r"^[A-Z][A-Z0-9]{1,14}$")
_BARE_MGI_SYMBOL_RE = re.compile(r"^[A-Z][a-z0-9]{1,14}$")
_NON_GENE_BARE_TOKENS = frozenset(
    {"MHC", "HLA", "OVA", "HEL", "KLH", "UNKNOWN", "NONE", "NA", "NAN"}
)
_NON_GENE_CANONICAL_ANTIGENS = frozenset(
    {"OVA", "HEL", "KLH", "MAGE-A", "MHC class I", "MHC class II"}
)


def resolve_antigen_gene(
    antigen: str | None,
    canonical_protein: str | None = None,
    species: str | None = None,
) -> str | None:
    """Resolve the official encoding gene symbol (HGNC/MGI) for an endogenous antigen.

    Returns ``None`` for viral, bacterial, and foreign exogenous antigens (such as
    chicken ``OVA`` or ``CMV pp65``) so ``db_antigen_gene`` strictly holds host
    or tumor gene symbols while ``db_protein_canonical`` holds the protein or
    antigen name.
    """
    if pd.isna(antigen) and pd.isna(canonical_protein):
        return None
    raw = "" if pd.isna(antigen) else str(antigen).strip()
    clean = _INLINE_BRACKET_ORG_RE.sub("", raw).strip() if raw else ""
    org = _extract_org_hint(raw, species) if raw else canonicalize_species(species)

    # Foreign / pathogen species do not map to endogenous host gene symbols.
    if org is not None and org not in {"Homo sapiens", "Mus musculus"}:
        return None

    is_mouse = org == "Mus musculus"
    canon = (
        canonical_protein
        if (isinstance(canonical_protein, str) and canonical_protein)
        else canonicalize_antigen(raw, species=species)
    )
    if canon in _NON_GENE_CANONICAL_ANTIGENS:
        return None

    # Paralog-exact CTAG1A vs CTAG1B preservation before generic NY-ESO-1 lookup.
    if re.search(r"\bctag1a\b", clean, re.I):
        return None if is_mouse else "CTAG1A"
    if re.search(r"\bctag1b\b", clean, re.I):
        return None if is_mouse else "CTAG1B"

    # Dynamic MAGE paralogs (MAGE-A1 -> MAGEA1, MAGE-A10 -> MAGEA10, etc.).
    if isinstance(canon, str):
        m_mage = re.match(r"^MAGE-([ABC])(\d+)$", canon)
        if m_mage:
            sub, num = m_mage.group(1), m_mage.group(2)
            return f"Mage{sub.lower()}{num}" if is_mouse else f"MAGE{sub}{num}"

    if isinstance(canon, str):
        table = _CANONICAL_PROTEIN_TO_GENE_MGI if is_mouse else _CANONICAL_PROTEIN_TO_GENE_HGNC
        if canon in table:
            return table[canon]

    # When the source organism is explicitly human or mouse and the raw field is
    # already a clean bare HGNC/MGI gene symbol (e.g. SNRPG, ERBB2IP, TP53, Adpgk,
    # Trp53), preserve it verbatim.
    if org == "Homo sapiens" and clean and clean.upper() not in _NON_GENE_BARE_TOKENS:
        if _BARE_HGNC_SYMBOL_RE.match(clean):
            return clean
    if org == "Mus musculus" and clean and clean.upper() not in _NON_GENE_BARE_TOKENS:
        if _BARE_MGI_SYMBOL_RE.match(clean):
            return clean
        if _BARE_HGNC_SYMBOL_RE.match(clean):
            return clean[0].upper() + clean[1:].lower()
    return None


def resolve_antigen_genes(
    antigens: pd.Series,
    canonical_proteins: pd.Series | None = None,
    species: pd.Series | str | None = None,
) -> pd.Series:
    """Vectorized :func:`resolve_antigen_gene` over Series inputs."""
    c_iter = (
        canonical_proteins
        if canonical_proteins is not None
        else [None] * len(antigens)
    )
    if species is None or isinstance(species, str):
        return pd.Series(
            [resolve_antigen_gene(a, c, species=species) for a, c in zip(antigens, c_iter)],
            index=antigens.index,
            dtype=object,
        )
    return pd.Series(
        [resolve_antigen_gene(a, c, s) for a, c, s in zip(antigens, c_iter, species)],
        index=antigens.index,
        dtype=object,
    )


_TUMOR_SELF_CANONICAL_LABELS = frozenset(
    {
        "MART-1",
        "LAGE-1",
        "NY-ESO-1",
        "gp100",
        "TRP-2",
        "TRP-1",
        "Tyrosinase",
        "CEA",
        "WT1",
        "TERT",
        "HER2",
        "Survivin",
        "PSA",
        "NY-BR-1",
        "PRAME",
        "SSX2",
        "Mesothelin",
        "AFP",
        "MAGE-A",
    }
)


def classify_category(
    species: pd.Series,
    antigen_gene: pd.Series,
    *,
    query_species: str = "human",
    canonical_proteins: pd.Series | None = None,
) -> pd.Series:
    """Classify each entry into a coarse specificity category.

    Categories (precedence, low → high): ``unknown`` < ``other`` <
    ``viral`` / ``bacterial`` < ``self`` < ``tumor_self``. ``self`` matches
    the query organism's binomial (``Homo sapiens`` for ``query_species='human'``,
    ``Mus musculus`` for ``query_species='mouse'``).
    """
    from .species import species_to_binomial

    self_binomial = species_to_binomial(query_species)
    species_canonical = canonicalize_species_labels(species)
    species_lower = species_canonical.fillna("").astype(str).str.lower()
    antigen_lower = antigen_gene.fillna("").astype(str).str.lower()

    category = pd.Series(
        [CATEGORY_UNKNOWN] * len(species),
        index=species.index,
        dtype=object,
    )

    is_known_species = species_canonical.notna() & (species_lower.str.len() > 0)
    category[is_known_species] = CATEGORY_OTHER

    is_viral = _match_viral_species_lower(species_lower)
    category[is_viral] = CATEGORY_VIRAL

    is_bacterial = pd.Series(False, index=species.index)
    for pattern in BACTERIAL_SPECIES_PATTERNS:
        is_bacterial |= species_lower.str.contains(pattern, na=False, regex=False)
    category[is_bacterial & ~is_viral] = CATEGORY_BACTERIAL

    is_self = species_canonical == self_binomial
    category[is_self & ~is_viral & ~is_bacterial] = CATEGORY_SELF

    # Tumor-self override: match both word-bounded raw regexes AND canonicalized
    # UniProt/CEDAR/IEDB protein labels (e.g. MART-1, HER2, PRAME, gp100, TRP-1,
    # Tyrosinase, NY-BR-1), gated on non-pathogen rows so viral/bacterial entries
    # containing short tokens (PSA/AFP/DCT) are never overwritten.
    is_tumor_self = pd.Series(False, index=species.index)
    for pattern in TUMOR_SELF_ANTIGEN_PATTERNS:
        is_tumor_self |= antigen_lower.str.contains(pattern, na=False, regex=True)
    canon_s = (
        canonical_proteins
        if canonical_proteins is not None
        else canonicalize_antigens(antigen_gene, species=species_canonical)
    )
    if canon_s is not None and len(canon_s) == len(species):
        canon_str = canon_s.reindex(species.index).fillna("").astype(str)
        is_tumor_self |= canon_str.isin(_TUMOR_SELF_CANONICAL_LABELS) | canon_str.str.startswith(
            "MAGE-"
        )
    category[is_tumor_self & ~is_viral & ~is_bacterial] = CATEGORY_TUMOR_SELF

    return category
