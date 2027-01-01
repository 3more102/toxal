# Desktop accepted-result identity and report provenance

The stationary thermal desktop now labels the actual accepted field visibly,
independently of the transient activity status. The panel distinguishes:

- no accepted thermal result (editing or initial solve needed);
- initial solve awaiting acceptance;
- previous accepted result while a replacement solve is running (exports off);
- previous accepted result after a replacement did not complete;
- accepted result, with numerical warning when present.

The project/study and short input/VTK/Runner SHA-256 identifiers are those of
the accepted solve. They are not recalculated from the live editor or a newly
selected solver. The panel's accessible description and tooltip contain full
identifiers. Copy study summary includes the same full identifiers and result
status. A temperature-slice PNG includes six provenance text fields (project,
study, result status and three full SHA-256 identifiers) and a visible caption
with result status, input identifier prefix and project/study. A long caption
may elide display text; metadata retains full contents. A filename picker that
outlives a change to result status is rejected, even when the earlier accepted
field remains unchanged. The numerical PNG plot, physical aspect ratio and
color-scale metadata remain unchanged.

Editing a model or opening another project invalidates the prior identity
together with the field. A new successful solve adopts the new identity only
after its output and field pass existing checks. A cancelled or failed
replacement retains the previous accepted field and byte identities, not a
claim that the replacement ran.

Fingerprints identify bytes accepted by this application; they are not digital
signatures, authenticity, physical validation or certification. The displayed
accepted status still permits an explicit numerical warning. To reproduce a
study, keep its ZIP bundle and corresponding trusted SDK.

The native Qt regression checks actual thermal solves and independent file
hashes, result-state transitions, stale/failed replacement and modal-export
race behavior, native clipboard and PNG metadata/pixel caption, unchanged
solver identity after a new selection, and invalidation/adoption after edits.
