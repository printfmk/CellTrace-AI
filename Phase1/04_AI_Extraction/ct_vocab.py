"""Small local candidate dictionary. CVCL records and scope in Extraction_QC.md."""
import re

MOUSE, HUMAN = "Mus musculus", "Homo sapiens"
# code, taxon, parent-family comparison key, surface forms
DICTIONARY = {
    "MC38": ("B288", MOUSE, "MC38", r"MCA?[ _-]?38(?: B/6)?|(?:Mouse )?Colon[ -]?38|Murine Carcinoma[ -]?38|C38"),
    "CT26.WT": ("7256", MOUSE, "CT26", r"CT[ -]?26[. -]?WT"),
    "CT26": ("7254", MOUSE, "CT26", r"CT[ _-]?26|Colon Tumor 26"),
    "HeLa": ("0030", HUMAN, "HeLa", r"HeLa"),
    "B16-F10": ("0159", MOUSE, "B16-F10", r"B16(?:[ /-]?| melanoma )F10"),
    "HCT116": ("0291", HUMAN, "HCT116", r"HCT[. _-]?116"),
    "HEK293T": ("0063", HUMAN, "HEK293T", r"HEK[ -]?293T"),
    "HT29": ("0320", HUMAN, "HT29", r"HT[ -]?29"),
}
RRIDS = {"RRID:CVCL_" + v[0]: k for k,v in DICTIONARY.items()}
PATTERNS = [re.compile(f"(?:{v[3]})", re.I) for v in DICTIONARY.values()]
NAMES = re.compile(r"(?<![A-Za-z0-9])(?P<base>" + "|".join(p.pattern for p in PATTERNS)
                   + r")(?P<tail>(?:[._-][A-Za-z0-9]+){0,5})(?![A-Za-z0-9])", re.I)
DASH = str.maketrans("‐‑‒–—−", "------")

def canonical(base):
    return next((k for k,p in zip(DICTIONARY, PATTERNS) if p.fullmatch(base)), "")

def family(text):
    """Require an unambiguous *single family* rather than a substring."""
    found = {DICTIONARY[canonical(m["base"])][2] for m in NAMES.finditer((text or "").translate(DASH))}
    return found.pop() if len(found) == 1 else ""
