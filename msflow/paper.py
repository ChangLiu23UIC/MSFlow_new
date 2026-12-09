"""Step 2: which dataset does the paper point at?"""

from __future__ import annotations

import re
from collections import Counter

# "PXD043814", and "PXD 043814" as a line break or OCR sometimes leaves it.
_PXD = re.compile(r"PXD\s?(\d{6})(?!\d)")


def find_accessions(text: str) -> list[str]:
    """Every PXD accession in the text, most-mentioned first, ties by first appearance.

    A paper that deposits one dataset and cites another usually names its own more than
    once (abstract or methods, plus the data availability statement).
    """
    found = [f"PXD{m.group(1)}" for m in _PXD.finditer(text or "")]
    counts = Counter(found)
    first = {acc: i for i, acc in reversed(list(enumerate(found)))}
    return sorted(counts, key=lambda a: (-counts[a], first[a]))


def is_accession(value: str) -> bool:
    return bool(re.fullmatch(r"PXD\d{6}", value or ""))
