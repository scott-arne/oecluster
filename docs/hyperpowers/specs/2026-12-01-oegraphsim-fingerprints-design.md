# OpenEye (OEGraphSim) fingerprint types in FingerprintComparison

## Goal

Restore the OpenEye-native fingerprint types `circular`, `tree`, `path` and
`maccs` to `FingerprintComparison`, the `pdist`/`cdist`/`FingerprintComparison`
Python surface and `oepdist fp`. They were removed in 3.3.0 when the
fingerprint backend moved from OEGraphSim to OEFP. `lingo` stays unsupported.

## Background

- Since 3.3.0, `FingerprintComparison` builds fingerprints only with OEFP's
  Morgan, AtomPair and TopologicalTorsion generators, and
  `normalize_family` (`src/comparisons/FingerprintComparison.cpp:125`) refuses
  the five OpenEye names as "no longer supported".
- oefp 0.3.0, the exact version oecluster pins, provides
  `OEFP::FromOEFingerPrint` (`oefp/openeye.h`), which copies an
  `OEGraphSim::OEFingerPrint` into a binary `OEFP::OEFP` and records the
  OpenEye type string and parameters in the fingerprint's `FingerprintSpec`.
  oefp's `test_openeye_interop.cpp` pins OEFP Tanimoto on converted
  fingerprints to `OEGraphSim::OETanimoto` within 1e-7.
- oefp links `OpenEye::OEGraphSim` PUBLIC, so oecluster already links it
  transitively.
- OpenEye's own defaults, read from `OEFPTypeParams` with toolkit 2026.1:

  | Type     | Bits | Range        | Atom mask | Bond mask |
  |----------|------|--------------|-----------|-----------|
  | circular | 4096 | radius 0-5   | 4239      | 1         |
  | tree     | 4096 | bonds 0-4    | 63        | 1         |
  | path     | 4096 | bonds 0-5    | 191       | 3         |
  | maccs    | 166  | fixed        | n/a       | n/a       |

- Lingo is not a fixed-width bit vector: its size varies per molecule (112
  and 128 bits for two small molecules), and Tanimoto on its bits disagrees
  with `OETanimoto` (0.38 against 0.0 for the same pair).

## Design

### Generation and scoring

- `normalize_family` accepts `circular`, `tree`, `path` and `maccs`,
  case-insensitively, as four new canonical families. `lingo` raises
  `ComparisonError` saying it is not a fixed-width bit vector and naming the
  eight supported types.
- For the four OpenEye families the constructor builds one
  `OEGraphSim::OEFingerPrint` per molecule:
  - `circular`, `tree`, `path`: `OEMakeCircularFP`, `OEMakeTreeFP`,
    `OEMakePathFP` with the resolved width, minimum and maximum distance, and
    atom and bond masks (see Options);
  - `maccs`: `OEMakeMACCS166FP`.
- Generation of one fingerprint lives in a new internal header and source,
  `src/comparisons/OpenEyeFingerprint.h` and `.cpp`:
  `OEFP::OEFP make_openeye_fingerprint(const OEChem::OEMolBase& mol, const std::string& family, const FingerprintOptions& resolved)`.
  It takes a canonical OpenEye family and options already passed through
  `resolve_openeye_fingerprint_options`, calls the OEGraphSim generator, and
  returns `OEFP::FromOEFingerPrint` of the result. The constructor calls it
  per molecule. C++ tests include it by relative path, as they already do
  for headers under `src/clustering/`, which is how the bit-equality tests
  observe the bits that enter the batch.
- Each fingerprint goes into the existing
  `TypedBatchHolder<OEFP::OEFP, OEFP::OEFPBatch>`. `Compare`, `TryPDist`,
  `TryCDist`, `Facts`, `Clone` and `RunsOpenEyeCode` (still `false`: scoring
  compares precomputed bits) are unchanged, so every metric OEFP offers for
  binary storage works with the OpenEye families.
- `CMakeLists.txt` adds `OpenEye::OEGraphSim` to `oecluster`'s PUBLIC link
  libraries, because `FingerprintComparison.cpp` now includes
  `oegraphsim.h` itself. A missing target is a configure-time
  `FATAL_ERROR`, following the existing `OEMedChem` check.
- Assumption: every fingerprint generated with one set of options carries an
  identical `FingerprintSpec`, so `OEFPBatch::FromFingerprints` accepts the
  vector. Validate via the pdist/cdist tests for each family, including the
  166-bit MACCS width.

### Options

`FingerprintOptions` (`include/oecluster/comparisons/FingerprintComparison.h`)
gains fields read only for `circular`, `tree` and `path`:

```cpp
int oe_numbits = -1;       ///< -1: OpenEye's default width for the type.
int oe_min_distance = -1;  ///< -1: OpenEye's default minimum for the type.
int oe_max_distance = -1;  ///< -1: OpenEye's default maximum for the type.
std::string atom_type;     ///< OEFPAtomType expression; empty: type default.
std::string bond_type;     ///< OEFPBondType expression; empty: type default.
```

- Defaults are read at runtime from
  `OEFPTypeParams(OEGetFPType(OEFPType::...))`, not hard-coded, so they track
  the installed toolkit.
- `atom_type` and `bond_type` are parsed by `OEGetFPAtomType` and
  `OEGetFPBondType`. These accept OpenEye's short names (`AtmNum|Arom|Chiral`,
  `Order|Chiral`) and presets (`DefaultCircularAtom`), the same names OpenEye
  prints in a fingerprint's type string. The long names the pre-3.3.0 CLI
  accepted (`AtomicNumber`) are not recognised and are not added.
- `maccs` reads none of the OpenEye fields. Like every other family that
  does not read a field, it ignores whatever value the field holds, so the
  header's existing rule (an unused field is ignored, not rejected) holds for
  `maccs` and for the OEFP families.
- A public free function in the same header,
  `FingerprintOptions resolve_openeye_fingerprint_options(const FingerprintOptions&)`,
  acts only when `fp_type` names `circular`, `tree` or `path`. It then
  returns a copy with `oe_numbits`, `oe_min_distance`, `oe_max_distance`
  filled from OpenEye's defaults where they are -1, and `atom_type` and
  `bond_type` replaced by OpenEye's canonical expression for the resolved
  mask (`OEGetFPAtomType(mask)`), and it performs the validations listed
  under Errors for these fields. For any other `fp_type`, `maccs` included,
  it returns its argument unchanged and validates nothing. The constructor
  and `oepdist` both call it, so generation and the sidecar cannot disagree.

Python (`pdist`, `cdist`, `FingerprintComparison` in
`python/oecluster/__init__.py`, built by `_build_fingerprint` in
`python/oecluster/_comparisons.py`):

- Users write `numbits`, `min_distance` and `max_distance` for every family,
  and the new `atom_type` and `bond_type`.
- `_build_fingerprint` already knows which options the caller named. When the
  family (through `_FAMILY_ALIASES`) is `circular`, `tree` or `path`, a named
  `numbits`, `min_distance` or `max_distance` is written to the matching
  `oe_*` field, and the shared field keeps its default. `atom_type` and
  `bond_type` are added to `_FINGERPRINT_KEYS` and set directly.
- An unrecognised `fp_type` spelling is not routed; the C++ constructor then
  refuses it as it does today.
- Python matrix metadata records only `comparison_type` and `similarity` for
  fingerprints today, and this work does not add fingerprint options to it.

`oepdist fp` (`tools/oepdist.cpp`):

- `--numbits`, `--min-distance` and `--max-distance` are routed to the `oe_*`
  fields for the three parameterised OpenEye families when
  `option_was_given` reports them. New `--atom-type` and `--bond-type`.
- `--fp-type` help lists all eight names. The help for `--numbits`,
  `--min-distance`, `--max-distance`, `--atom-type` and `--bond-type` says that
  OpenEye types take OpenEye's default when the option is not given.
- The sidecar `params` JSON gains `atom_type` and `bond_type`. For `circular`,
  `tree` and `path`, `numbits`, `min_distance`, `max_distance`, `atom_type`
  and `bond_type` hold the values from `resolve_openeye_fingerprint_options`,
  that is, the values the fingerprints were built with. For `maccs`,
  `numbits` is written as 166, the width MACCS fingerprints have, and
  `atom_type` and `bond_type` as empty strings. For every other family the
  existing fields are written exactly as today, and `atom_type` and
  `bond_type` are written as empty strings. Fields a family does not read
  (`radius` for a path run, `min_distance` for a Morgan run, `min_distance`
  and `max_distance` for a MACCS run) keep today's behaviour of recording the
  shared default. Existing Morgan, atom pair and torsion sidecars keep every
  current field and value.

### Errors

Raised by the C++ constructor (or `resolve_openeye_fingerprint_options`) as
`ComparisonError`, before any Python or CLI rule runs:

- `lingo`, as described above.
- An OpenEye family with `storage` other than `binary`: OpenEye fingerprints
  are binary bit vectors; use `storage='binary'`.
- An `atom_type` or `bond_type` that OpenEye parses to 0. The message names
  the string and gives a valid example. OpenEye also prints its own warning to
  stderr; it is left in place, because suppressing it means changing
  OpenEye's process-wide error handler while other threads may run.
- With `circular`, `tree` or `path` only: `oe_numbits` of 0, or a negative
  value other than -1 in any `oe_*` field.
- With `circular`, `tree` or `path` only: a resolved `oe_min_distance`
  greater than the resolved `oe_max_distance`.
- An OEGraphSim generator returning false, naming the molecule index. All
  four generators return false for an empty molecule, so an input with an
  empty molecule is refused for the OpenEye families.
- A width, range or mask that OEGraphSim replaced with a value of its own.
  OEGraphSim does this silently apart from a stderr warning: a width below 16
  or above 65535 becomes 4096, a circular radius above 10 becomes the default,
  and so on, with limits that differ by type. After generating,
  `make_openeye_fingerprint` reads the parameters the fingerprint was built
  with (`OEFPTypeParams` of its type) and raises if any differs from the
  resolved request, naming the option (`numbits`, `min_distance`,
  `max_distance`, `atom_type`, `bond_type`), the requested value and the value
  OpenEye used.

Advisory rules, applied after construction by
`reject_inapplicable_fingerprint_kwargs` (Python, `TypeError`) and
`reject_inapplicable_fp_options` (CLI, error exit), extended from today's
tables:

- `radius` and `torsion_atom_count` are refused with the four OpenEye
  families.
- `atom_type` and `bond_type` belong to `circular`, `tree` and `path`.
- `min_distance` and `max_distance` belong to `atom_pair`, `circular`, `tree`
  and `path`. The message code already handles an option owned by more than
  one family.
- `maccs` refuses `numbits`, `min_distance`, `max_distance`, `atom_type` and
  `bond_type`: it is a fixed 166-key fingerprint.
- `use_chirality` is refused with the four OpenEye families. Their chirality
  comes from `Chiral` in `atom_type`/`bond_type`, which OpenEye's default atom
  types already include. This replaces the rule that `use_chirality` is never
  refused.
- `_FAMILY_ALIASES` and `_FAMILY_REPLACEMENT` (Python) and
  `canonical_fingerprint_family` and the replacement text (CLI) gain the four
  families. The replacement for the parameterised OpenEye families is
  `min_distance/max_distance` (Python) or `--min-distance/--max-distance`
  (CLI); `maccs` has no replacement and its message says it takes no
  parameters.

### Testing

Tests are written before the code they cover.

C++ (`tests/cpp/test_fingerprint_comparison.cpp`), for each OpenEye family:

- With nothing set, `make_openeye_fingerprint` returns words equal to
  `OEFP::FromOEFingerPrint` of `OEMakeFP(fp, mol, OEFPType::...)` for
  OpenEye's default type, and the same size in bits.
- Explicit width, range and masks give words equal to those of
  `OEMake{Circular,Tree,Path}FP` called with the same arguments.
- `Compare` equals `1 - OETanimoto` within 1e-7 (similarity mode: equals
  `OETanimoto`).
- pdist and cdist equal `Compare` for every pair.
- Each constructor refusal under Errors is raised.
- `resolve_openeye_fingerprint_options` fills OpenEye's defaults and returns
  the canonical mask expressions, and returns its argument unchanged for
  `maccs` and the OEFP families.
- A `maccs` comparison built with `oe_numbits = 0` and an unparseable
  `atom_type` succeeds, because MACCS reads neither field.
- A `path` request with `oe_numbits = 8` and a `circular` request with
  `oe_max_distance = 11` are refused, naming the option and both values.
- An input containing an empty molecule is refused for each OpenEye family,
  naming that molecule's index.
- `LegacyOpenEyeTypesStillNameTheReplacements` is narrowed to `lingo`.

Python (`tests/python/test_pdist.py`, `tests/python/test_comparison_registry.py`):

- For each family, `pdist(mols, "fingerprint", fp_type=...)` equals
  `1 - oegraphsim.OETanimoto` for every pair, and the same call with
  `similarity=True` equals `oegraphsim.OETanimoto`, within 1e-7.
- A named `numbits` with `circular` changes the width the fingerprints are
  built with.
- Every new advisory rule, including the `use_chirality` refusal.

CLI (the CMake scripts under `tests/cli/`, run by `ctest -R oepdist_fp`;
`tests/python/test_cli.py` covers the `oecluster` command, not `oepdist`):

- `oepdist fp --fp-type circular` runs end to end; `--atom-type` changes the
  result.
- The refusals, the `--fp-type` help text, and the sidecar values for a
  `circular` run (resolved OpenEye values), a `maccs` run (`numbits` 166) and
  an unchanged Morgan run.

### Documentation

- README feature list and fingerprint examples.
- `docs/cli.md`: the `oepdist fp` option table (`--fp-type` values, the new
  `--atom-type`/`--bond-type`, OpenEye defaults) and the explicitness rules
  paragraph, which currently says `--use-chirality` is never refused.
- `docs/python-api.md`: the fingerprint option table (`fp_type` values, the
  new `atom_type`/`bond_type`, OpenEye defaults), the storage note, and the
  explicitness rules paragraph, which currently says `use_chirality` is never
  rejected.
- A new `## [Unreleased]` section at the top of `CHANGELOG.md` (below the
  file's opening note) with an `### Added` entry for the four types and a
  `### Changed` entry for the `use_chirality` refusal.
- Docstrings of `FingerprintComparison.__new__`, `pdist` and `cdist`, and the
  Doxygen comments on `FingerprintOptions` (SWIG builds its doc strings from
  them with `-doxygen`).
- No version bump.

## Decisions

- **Generate with OEGraphSim, score with OEFP.** Chosen because oefp 0.3.0
  already converts OEGraphSim fingerprints and the binary scoring path, its
  metrics and its multithreaded kernels then apply unchanged. Rejected: a
  separate OEGraphSim-scored comparison class (five metrics, one pair at a
  time, a second registry/CLI/Python wiring), and adding OpenEye generators
  to oefp (needs an oefp release and a bump of the exact pin).
- **Lingo stays unsupported.** It is not a fixed-width bit vector and only
  `OETanimoto` scores it correctly, so it would need its own scoring path.
  The user chose the four bit-vector types only.
- **OpenEye's defaults when unset.** Chosen by the user so results match
  OEGraphSim and other OpenEye tools. Rejected: oecluster's shared 2048-bit,
  1-30 defaults, which match no OpenEye type.
- **Separate `oe_*` fields in C++, shared option names for users.** The
  existing `numbits`/`min_distance`/`max_distance` defaults belong to Morgan
  and atom pair, and C++ cannot tell a set value from a default; changing
  them would change existing results and sidecars. Python and the CLI know
  which options were named and route them, so users keep one set of names.
- **OpenEye's own atom/bond type parser.** Chosen so the accepted names match
  what OpenEye prints. Rejected: restoring the pre-3.3.0 hand-written table of
  long names.
- **`use_chirality` refused with OpenEye families.** It would be silently
  ignored there, which the explicitness rules exist to prevent.
- **Refuse values OEGraphSim would replace, checked after generation.**
  Found while planning (2026-12-02): OEGraphSim substitutes its own width or
  range for an out-of-range request and only warns, so the fingerprint and
  the sidecar would disagree. Comparing the generated fingerprint's own
  parameters with the request catches every case without copying OpenEye's
  per-type limits into oecluster. Rejected: hard-coding the limits (they
  differ by type and toolkit version).
- **Sidecar records resolved OpenEye values; Python metadata unchanged.** The
  sidecar already records fingerprint options and would otherwise show
  2048/1/30 for a 4096-bit circular run. Python metadata has never recorded
  fingerprint options, and nothing in this request needs it to.
