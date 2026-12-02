# Asserts that "oepdist fp" refuses an option the rest of the configuration
# would ignore, matching the rules the Python surface applies in
# reject_inapplicable_fingerprint_kwargs (python/oecluster/_comparisons.py).
# Before those rules reached the CLI, "--max-distance 4 --fp-type morgan"
# produced a matrix byte-identical to a run without the flag -- and on 4.2.3
# that same flag was the Morgan radius, so a 4.x script got a different
# fingerprint than it asked for, silently.
# Run by ctest with -DOEPDIST=<binary> -DWORK_DIR=<dir>.

file(REMOVE_RECURSE "${WORK_DIR}")
file(MAKE_DIRECTORY "${WORK_DIR}")
file(WRITE "${WORK_DIR}/mols.smi"
     "c1ccccc1 benzene\nc1ccc(O)cc1 phenol\nCCCCCCCC octane\n")

# Fails unless the invocation exits nonzero with ${expected} on stderr. Both
# halves matter: an exit status alone would be satisfied by any unrelated
# failure, and a message alone would be satisfied by a warning.
function(expect_refused label expected)
    execute_process(
        COMMAND "${OEPDIST}" fp "${WORK_DIR}/mols.smi"
                -o "${WORK_DIR}/${label}.npy" ${ARGN}
        RESULT_VARIABLE status
        OUTPUT_VARIABLE stdout_text
        ERROR_VARIABLE stderr_text)
    if(status EQUAL 0)
        message(FATAL_ERROR "${label}: oepdist fp ${ARGN} succeeded; expected a refusal")
    endif()
    string(FIND "${stderr_text}" "${expected}" found)
    if(found EQUAL -1)
        message(FATAL_ERROR
                "${label}: stderr does not contain \"${expected}\".\n${stderr_text}")
    endif()
endfunction()

# Fails unless the invocation succeeds. Guards the other direction: a rule that
# refused its owning family too would still pass every assertion above.
function(expect_accepted label)
    execute_process(
        COMMAND "${OEPDIST}" fp "${WORK_DIR}/mols.smi"
                -o "${WORK_DIR}/${label}.npy" ${ARGN}
        RESULT_VARIABLE status
        ERROR_VARIABLE stderr_text)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "${label}: oepdist fp ${ARGN} exited ${status}: ${stderr_text}")
    endif()
endfunction()

# --- The four per-family options, each refused by a family that ignores it ---

expect_refused(radius_on_atom_pair
               "--radius does not apply to --fp-type atom_pair"
               --fp-type atom_pair --radius 3)
expect_accepted(radius_on_morgan --fp-type morgan --radius 3)

expect_refused(min_distance_on_morgan
               "--min-distance does not apply to --fp-type morgan"
               --fp-type morgan --min-distance 2)
expect_accepted(min_distance_on_atom_pair --fp-type atom_pair --min-distance 2)

expect_refused(max_distance_on_morgan
               "--max-distance does not apply to --fp-type morgan"
               --fp-type morgan --max-distance 4)
expect_accepted(max_distance_on_atom_pair --fp-type atom_pair --max-distance 4)

expect_refused(torsion_atom_count_on_morgan
               "--torsion-atom-count does not apply to --fp-type morgan"
               --fp-type morgan --torsion-atom-count 5)
expect_accepted(torsion_atom_count_on_torsions
                --fp-type topological_torsions --torsion-atom-count 5)

# The remedy has to name families that actually read the option. The message
# for --max-distance under morgan offers --radius, which morgan does read, and
# the four families that read --max-distance.
expect_refused(remedy_names_the_owning_families
               "it belongs to atom_pair, circular, tree and path. Use --radius instead, or select one of those families with --fp-type."
               --fp-type morgan --max-distance 4)
expect_refused(remedy_names_a_single_family
               "Use --min-distance/--max-distance instead, or select --fp-type morgan."
               --fp-type atom_pair --radius 3)

# --- The default value is not an absent option ---

# 30 is the --max-distance default, so a rule that compared values instead of
# counting occurrences would let this through. The caller asked for an
# atom-pair window on a family that has none either way.
expect_refused(explicit_default_still_refused
               "--max-distance does not apply to --fp-type morgan"
               --fp-type morgan --max-distance 30)

# --- Aliases fold onto the canonical family before the rule fires ---

# atompair and topological_atom_pair are the same generator as atom_pair; a
# rule keyed on the raw spelling would refuse --max-distance here.
expect_accepted(max_distance_on_atompair_alias --fp-type atompair --max-distance 4)
expect_accepted(max_distance_on_topological_alias
                --fp-type topological_atom_pair --max-distance 4)
expect_refused(radius_on_atompair_alias
               "--radius does not apply to --fp-type atompair"
               --fp-type atompair --radius 3)

# --- numbits against a storage with no width to fold to ---

expect_refused(numbits_on_sparse
               "--numbits does not apply to --storage sparse"
               --storage sparse --numbits 1024)
expect_refused(numbits_on_sparse_count
               "--numbits does not apply to --storage sparse_count"
               --storage sparse_count --numbits 1024 --metric manhattan)
expect_accepted(numbits_on_binary --storage binary --numbits 1024)
expect_accepted(numbits_on_count --storage count --numbits 1024 --metric manhattan)
# Sparse storage is fine on its own; it is only the width that has no meaning.
expect_accepted(sparse_without_numbits --storage sparse)

# --- An unrecognized value gets the library's message, not an advisory one ---

# These rules run only after the constructor has accepted the configuration,
# which is what makes a misspelled selector get its own error. Standing aside
# on a family or storage the CLI cannot name is not enough by itself: each rule
# consults one selector and fires straight past the others.
expect_refused(unknown_family_outranks_the_radius_rule
               "Unknown OEFP fingerprint type"
               --fp-type morgna --radius 3)
expect_refused(unknown_storage_outranks_the_numbits_rule
               "Unknown fingerprint storage"
               --storage sparse_binary --numbits 1024)

# Each of these was answered by an advisory message before the call moved after
# the constructor: the numbits rule never reads --fp-type, the family rules
# never read --storage, and neither reads --metric at all.
expect_refused(unknown_family_outranks_the_numbits_rule
               "Unknown OEFP fingerprint type"
               --fp-type bogus --storage sparse --numbits 2048)
expect_refused(unknown_metric_outranks_the_numbits_rule
               "Unknown metric"
               --metric bogus --storage sparse --numbits 2048)
expect_refused(unknown_metric_outranks_the_family_rule
               "Unknown metric"
               --metric bogus --fp-type morgan --max-distance 4)

# --- A width the family will not read is never judged by the family ---

# Morgan's sparse generator validates a num_bits it never uses, so reaching the
# constructor with --numbits 0 draws "Morgan num_bits must be greater than
# zero" -- whose only remedy, a positive width, this very rule refuses. The
# callback resets the field first so the caller hears the reason that has a way
# out.
expect_refused(zero_numbits_on_sparse_names_numbits
               "--numbits does not apply to --storage sparse"
               --storage sparse --numbits 0)

# --- A refused run leaves no output behind ---

# The refusal now lands after the molecules are read and the comparison is
# built, so this pins the output rather than the work: an advisory raise must
# still write no matrix.
if(EXISTS "${WORK_DIR}/max_distance_on_morgan.npy")
    message(FATAL_ERROR
            "max_distance_on_morgan: a matrix was written for a refused invocation")
endif()

# --- The OpenEye types ---

expect_accepted(circular_reads_its_options
                --fp-type circular --numbits 1024 --min-distance 1 --max-distance 3
                --atom-type "AtmNum|Arom" --bond-type Order)
expect_accepted(tree_reads_max_distance --fp-type tree --max-distance 2)
expect_accepted(path_reads_atom_type --fp-type path --atom-type DefaultPathAtom)

expect_refused(radius_on_circular
               "--radius does not apply to --fp-type circular; it belongs to morgan. Use --min-distance/--max-distance instead, or select --fp-type morgan."
               --fp-type circular --radius 3)
expect_refused(torsion_atom_count_on_path
               "--torsion-atom-count does not apply to --fp-type path"
               --fp-type path --torsion-atom-count 5)
expect_refused(atom_type_on_morgan
               "--atom-type does not apply to --fp-type morgan; it belongs to circular, tree and path."
               --fp-type morgan --atom-type AtmNum)
expect_refused(bond_type_on_atom_pair
               "--bond-type does not apply to --fp-type atom_pair"
               --fp-type atom_pair --bond-type Order)

foreach(option IN ITEMS --numbits --min-distance --max-distance)
    expect_refused(maccs_refuses${option}
                   "${option} does not apply to --fp-type maccs: maccs is a fixed 166-key fingerprint"
                   --fp-type maccs ${option} 3)
endforeach()
expect_refused(maccs_refuses_atom_type
               "--atom-type does not apply to --fp-type maccs: maccs is a fixed 166-key fingerprint"
               --fp-type maccs --atom-type AtmNum)
expect_refused(maccs_refuses_bond_type
               "--bond-type does not apply to --fp-type maccs: maccs is a fixed 166-key fingerprint"
               --fp-type maccs --bond-type Order)

foreach(family IN ITEMS circular tree path maccs)
    expect_refused(use_chirality_on_${family}
                   "--use-chirality does not apply to --fp-type ${family}: OpenEye fingerprints take chirality from Chiral"
                   --fp-type ${family} --use-chirality)
endforeach()
expect_accepted(use_chirality_on_atom_pair --fp-type atom_pair --use-chirality)

# Library refusals reach the command line.
expect_refused(lingo_is_refused "is not a fixed-width bit vector" --fp-type lingo)
expect_refused(openeye_storage_is_binary_only
               "supports only storage='binary'"
               --fp-type circular --storage count --metric manhattan)
expect_refused(unparseable_atom_type "atom_type 'AtomicNumber'"
               --fp-type circular --atom-type AtomicNumber)
expect_refused(replaced_width "numbits=4096 instead of the requested 8"
               --fp-type path --numbits 8)

# --- Help text ---

execute_process(COMMAND "${OEPDIST}" fp --help
                RESULT_VARIABLE help_status
                OUTPUT_VARIABLE help_text
                ERROR_VARIABLE help_stderr)
foreach(needle IN ITEMS circular tree path maccs --atom-type --bond-type
                        "OpenEye's default")
    string(FIND "${help_text}" "${needle}" found)
    if(found EQUAL -1)
        message(FATAL_ERROR "oepdist fp --help does not mention \"${needle}\".\n${help_text}")
    endif()
endforeach()
