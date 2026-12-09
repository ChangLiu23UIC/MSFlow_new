"""The analysis vocabulary, exported for consumers that must check coverage.

MSFlow's conformance checker needs to know which analyses a spec may request and
which of them a skill can actually realize. Reading `_ANALYSIS_VOCAB` directly from
another repo would couple it to a private name; this is the seam.
"""

from __future__ import annotations

import spec_gen

SKILL_BACKED_ANALYSES = [name for name, (_plots, backed)
                         in spec_gen._ANALYSIS_VOCAB.items() if backed]
ALL_ANALYSES = list(spec_gen._ANALYSIS_VOCAB)
