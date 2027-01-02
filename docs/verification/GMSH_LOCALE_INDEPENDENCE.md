# Gmsh ASCII locale independence

MSH 2.2 and 4.1 are ASCII interchange formats with locale-independent numeric punctuation. MSH 4.1 normalization previously used process-global stream formatting, which could insert grouping separators into normalized node IDs and counts. The internal parsing/formatting streams now explicitly use the classic locale, and line reads use the literal ASCII newline without changing the caller's stream locale.

The native regression tests include sparse IDs above 1,000, three decimal-comma locales with distinct thousands separators, malformed localized numeric tokens, and a caller-specific newline facet. Actual current-parent baseline: 21/22 passed; corrected candidate: 22/22 passed against a scoped native link with the previously qualified core library. Existing interface/import/thermal tests included. The full clean integrated build, Windows and external Gmsh regeneration are not qualified by this replay.
