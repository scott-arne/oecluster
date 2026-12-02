# 2026-12-02: align cdist refusal wording across both sets

When `cdist` refuses an empty molecule for an OpenEye fingerprint type, the error names it as "molecule <j> of the second set" (`molecules_named_by_set` in `python/oecluster/_comparisons.py`), while other refusals raised in the same `cdist` call name items as "items_b item <j>". Both identify the right molecule; pick one wording for both sets and use it in every cdist refusal.

Source: [docs/hyperpowers/specs/2026-12-01-oegraphsim-fingerprints-design.md](docs/hyperpowers/specs/2026-12-01-oegraphsim-fingerprints-design.md), final review fix wave of docs/hyperpowers/plans/2026-12-02-oegraphsim-fingerprints.md (removed in f473474)
