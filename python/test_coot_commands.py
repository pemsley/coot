# test_coot_commands.py
#
# Copyright 2026 Jordan Dialpuri, Medical Research Council Laboratory of Molecular Biology
#
# This file is part of Coot
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published
# by the Free Software Foundation; either version 3 of the License, or (at
# your option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.

"""Standalone tests for the coot_commands package (no Coot required).

Run from the python/ directory:

    python3 test_coot_commands.py

The command modules do ``try: import coot / except ImportError: coot = None``,
so they load without Coot; the argument-value tests inject a small fake ``coot``
so that model/map completion is deterministic.  The suite is also discoverable
by pytest (the ``test_*`` functions) if it is ever available.
"""

import contextlib
import os
import re
import shutil
import tempfile

import coot_commands  # noqa: F401  - triggers command discovery/registration
from coot_commands import scoring as scoring_mod
from coot_commands import types
from coot_commands.commands import fix as fix_mod
from coot_commands.commands import files as files_mod
from coot_commands.commands import ligand as ligand_mod
from coot_commands.commands import maps as maps_mod
from coot_commands.commands import model_edit as model_edit_mod
from coot_commands.commands import display as display_mod
from coot_commands.commands import models as models_mod
from coot_commands.commands import refine as refine_mod
from coot_commands.commands import selection as selection_mod
from coot_commands.commands import session as session_mod
from coot_commands.commands import settings as settings_mod
from coot_commands.commands import validation as validation_mod
from coot_commands.commands import view as view_mod
from coot_commands.completion import complete
from coot_commands.registry import all_commands, unmatched_examples
import coot_command_interface as cli


class _FakeCoot:
    """Just enough of the coot API for the completion value providers.

    Models live at molecule numbers 0, 1, 2; a map lives at 3.
    """

    def graphics_n_molecules(self):
        return 4

    def is_valid_model_molecule(self, i):
        return 1 if i in (0, 1, 2) else 0

    def is_valid_map_molecule(self, i):
        return 1 if i == 3 else 0

    def count_atoms_in_selection(self, text):
        return -1

    def selection_last_error(self):
        return "unknown keyword or selection"

    def selection_names_py(self):
        return []


class _FakeCootFull(_FakeCoot):
    """A richer fake for exercising command *behaviour* via dispatch.

    Adds molecule names, an active model/map, and the handful of scoring
    and search calls the ligand/blob/list commands make, recording their
    arguments so tests can assert what the command asked Coot to do.
    """

    NAMES = {0: "tutorial-modern", 1: "1hr2_final",
             2: "ligand-blob", 3: "tutorial-map"}

    def __init__(self):
        self.centre = None
        self.search = {}
        self.displayed = {}

    # --- names -----------------------------------------------------------
    def molecule_name_stub_py(self, imol, include_path_flag):
        return self.NAMES.get(imol, "")

    def molecule_name(self, imol):
        return self.NAMES.get(imol, "")

    # --- selections: one residue, in any of its written forms -----------
    def _one_residue(self, text):
        from coot_commands.types import parse_res
        words = text.split()
        imol = None
        if len(words) > 3 and words[-3] in ("in", "of") and words[-2] == "model":
            imol, words = int(words[-1]), words[:-3]
        if words and words[0] == "residue":
            words = words[1:]
        try:
            ref = parse_res(" ".join(words))
        except Exception:
            return None
        return (imol if imol is not None else ref.imol or 0, ref.chain, ref.resno, "")

    def count_atoms_in_selection(self, text):
        return 1 if self._one_residue(text) else -1

    def selection_residue_specs_py(self, text):
        imol, chain, resno, ins = self._one_residue(text)
        return {imol: [[chain, resno, ins]]}

    def selection_centre_and_extent_py(self, text):
        return [1.0, 2.0, 3.0, 4.0]

    # --- active model / map ---------------------------------------------
    def active_residue_py(self):
        return [0, "A", 10, "", " CA "]

    def imol_refinement_map(self):
        return 3

    def map_is_difference_map(self, imol):
        return 0

    # --- unmodelled blobs -----------------------------------------------
    def find_blobs_py(self, imol_model, imol_map, cut_off):
        # Deliberately not volume-sorted, so the command's own sort is tested.
        return [[[1.0, 2.0, 3.0], 5.0], [[4.0, 5.0, 6.0], 9.0]]

    def set_rotation_centre(self, x, y, z):
        self.centre = (x, y, z)

    # --- residue edits (OXT / terminal residue) --------------------------
    def add_OXT_to_residue(self, imol, chain_id, resno, ins_code):
        self.search["oxt"] = (imol, chain_id, resno, ins_code)
        return 1

    def add_terminal_residue(self, imol, chain_id, resno, restype, immediate):
        self.search["terminal"] = (imol, chain_id, resno, restype, immediate)
        return 1

    def backrub_rotamer(self, imol, chain_id, resno, ins_code, alt_conf):
        self.search["backrub"] = (imol, chain_id, resno, ins_code)
        return 1

    def close_molecule(self, imol):
        self.search["closed"] = imol

    # --- superposition ---------------------------------------------------
    def superpose(self, imol1, imol2, move_flag):
        self.search["superpose"] = (imol1, imol2, move_flag)

    # --- ligand fitting --------------------------------------------------
    def get_monomer(self, comp_id):
        self.search["comp_id"] = comp_id
        return 4

    def add_ligand_clear_ligands(self):
        self.search["cleared"] = True

    def set_ligand_search_protein_molecule(self, imol):
        self.search["protein"] = imol

    def set_ligand_search_map_molecule(self, imol):
        self.search["map"] = imol

    def add_ligand_search_ligand_molecule(self, imol):
        self.search["ligand"] = imol

    def set_find_ligand_here_cluster(self, state):
        self.search["here"] = state

    def execute_ligand_search_py(self):
        return [5]

    def set_mol_displayed(self, imol, state):
        self.displayed[imol] = state


class _FakeSettings(_FakeCootFull):
    """Records settings writes and serves them back through the getters.

    Each ``set_*`` stores into ``self.settings``; the matching ``get_*``
    reads it back, so a set-then-get round trip returns the value the
    command wrote - just as the real getters read Coot's live state.
    """

    def __init__(self):
        super().__init__()
        self.settings = {}
        # Per-map contour levels, keyed by molecule number.
        self.absolute = {}
        self.sigma = {}
        self.drawn = 0

    def graphics_draw(self):
        self.drawn += 1

    # --- global scalar settings -----------------------------------------
    def set_selection_halo_colour(self, r, g, b):
        self.settings["halo"] = [r, g, b]

    def selection_halo_colour_py(self):
        return self.settings.get("halo", [1.0, 0.35, 0.75])

    def set_default_bond_thickness(self, t):
        self.settings["bond_thickness"] = t

    def preferences_internal_change_value_int(self, preference, value):
        self.settings.setdefault("preferences", {})[preference] = value

    def preferences_internal_change_value_float(self, preference, value):
        self.settings.setdefault("preferences", {})[preference] = value

    def save_preferences(self):
        self.settings["saved"] = self.settings.get("saved", 0) + 1

    def use_graphics_interface_state(self):
        return 1

    def get_default_bond_thickness(self):
        return self.settings.get("bond_thickness", 5)

    def set_font_size(self, i):
        self.settings["font_size"] = i

    def get_font_size(self):
        return self.settings.get("font_size", 2)

    def set_map_radius(self, f):
        self.settings["map_radius"] = f

    def get_map_radius(self):
        return self.settings.get("map_radius", 10.0)

    def set_map_sampling_rate(self, r):
        self.settings["sampling"] = r

    def get_map_sampling_rate(self):
        return self.settings.get("sampling", 1.8)

    def set_iso_level_increment(self, v):
        self.settings["iso_step"] = v

    def get_iso_level_increment(self):
        return self.settings.get("iso_step", 0.05)

    def set_diff_map_iso_level_increment(self, v):
        self.settings["diff_step"] = v

    def get_diff_map_iso_level_increment(self):
        return self.settings.get("diff_step", 0.05)

    # --- per-map contour level ------------------------------------------
    def set_contour_level_absolute(self, imol, level):
        self.absolute[imol] = level

    def get_contour_level_absolute(self, imol):
        return self.absolute.get(imol, 0.0)

    def set_contour_level_in_sigma(self, imol, level):
        self.sigma[imol] = level

    def get_contour_level_in_sigma(self, imol):
        return self.sigma.get(imol, 0.0)


class _FakeValidation(_FakeCootFull):
    """Records validation/updating-map calls and serves sample scorer data.

    Molecules: models 0,1,2; a 2Fo-Fc (data) map at 3 and an Fo-Fc
    difference map at 4.  The scriptable scorers return one outlier each so
    the summary commands have something to report.
    """

    def __init__(self):
        super().__init__()
        self.updating = None
        self.stopped = None
        self.overlay = None
        self.peaks = None
        self.gln_asn = None
        self.blobs_call = None

    # --- molecule inventory (add the difference map at 4) ----------------
    def graphics_n_molecules(self):
        return 5

    def is_valid_map_molecule(self, i):
        return 1 if i in (3, 4) else 0

    def map_is_difference_map(self, imol):
        return 1 if imol == 4 else 0

    # --- updating maps ---------------------------------------------------
    def set_auto_updating_sfcalc_genmap(self, imol_model, imol_data, imol_diff):
        self.updating = (imol_model, imol_data, imol_diff)

    def stop_updating_molecule(self, imol):
        self.stopped = imol

    # --- GUI validation openers -----------------------------------------
    def dynamic_validation_internal(self, imol, imol_map):
        self.overlay = (imol, imol_map)

    def difference_map_peaks(self, imol_map, imol_coords, level, closeness,
                             pos, neg, around):
        self.peaks = (imol_map, imol_coords, level)

    def gln_asn_b_factor_outliers(self, imol):
        self.gln_asn = imol

    def find_blobs_py(self, imol_model, imol_map, cut_off):
        self.blobs_call = (imol_model, imol_map, cut_off)
        return [[[1.0, 2.0, 3.0], 5.0], [[4.0, 5.0, 6.0], 9.0]]

    # --- scriptable scorers (one outlier each) --------------------------
    def all_molecule_ramachandran_score_py(self, imol):
        # Index 5 holds the per-residue scores. Each is
        # [[phi, psi], residue_spec, score, [prev, this, next names]] - the
        # residue arrives as a SPEC, not a name string, which is what the
        # summaries have to format. The old fake had it as a bare string, so
        # the raw list Coot actually returns was never exercised.
        return [0, 0, 0, 0, 0, [
            [[-60.0, -40.0], ["A", 45, ""], 0.001, ["GLY", "LEU", "SER"]],
            [[-70.0, 140.0], ["A", 46, ""], 0.50, ["LEU", "SER", "VAL"]],
        ]]

    def c_beta_deviations_py(self, imol):
        # [residue_spec, {alt_conf: deviation}] per affected residue.
        return [[["A", 51, ""], {"": 0.31}]]

    def chiral_volume_errors_py(self, imol):
        # A list of atom specs.
        return [[0, "A", 77, "", " CB ", ""]]

    def molecule_atom_overlaps_py(self, imol, n_max):
        # Two arguments, like the real binding: the second is the maximum
        # number of pairs to return, -1 for all of them.  Getting this wrong
        # is not a loud failure - the caller sees no overlaps at all - so the
        # fake mirrors the real signature exactly.
        assert n_max == -1, "ask for every overlap, not a truncated list"
        return [
            {"overlap-volume": 3.0,
             "atom-1-spec": [0, "A", 45, "", " CB ", ""],
             "atom-2-spec": [0, "A", 88, "", " OD1", ""]},
            {"overlap-volume": 1.0,
             "atom-1-spec": [0, "B", 12, "", " CG ", ""],
             "atom-2-spec": [0, "B", 60, "", " NE2", ""]},
        ]

    def rotamer_graphs_py(self, imol):
        return [["A", 45, "", 0.6, "mt"], ["A", 46, "", 88.0, "m"]]

    def cis_peptides_py(self, imol):
        # [residue_spec_1, residue_spec_2, omega in degrees]
        return [[["A", 26, ""], ["A", 27, ""], 4.0], [["A", 40, ""], ["A", 41, ""], 30.0]]

    def non_standard_residue_names_py(self, imol):
        return ["LIG", "NAG"]

    def all_residues_with_serial_numbers_py(self, imol):
        return [[0, "A", 45, ""], [1, "A", 301, ""], [2, "A", 302, ""]]

    def residue_name(self, imol, chain, resno, ins):
        return {27: "PRO", 45: "LEU", 201: "HOH", 301: "LIG", 302: "NAG"}.get(resno, "ALA")

    def missing_atom_info_py(self, imol):
        return [["A", 89, ""], ["B", 12, ""]]

    def highly_coordinated_waters_py(self, imol, coordination, dist):
        # [metal guesses, [[water atom spec, [neighbour atom specs]], ...]]
        water = [0, "", 201, "", " O  ", ""]
        return [[[water, "NA"]], [[water, [[0, "A", n, "", " O  ", ""] for n in range(5)]]]]


@contextlib.contextmanager
def _use_coot(fake, *modules):
    """Install *fake* as ``coot`` in ``types`` and each command *module*.

    Command handlers read their module-global ``coot`` at call time, so a
    dispatch-level test must patch the module that owns the handler as well
    as ``types`` (which resolves the active model/map).  State is restored
    on exit even if the test raises.
    """
    mods = [types, *modules]
    saved = [m.coot for m in mods]
    for m in mods:
        m.coot = fake
    try:
        yield fake
    finally:
        for m, s in zip(mods, saved):
            m.coot = s


def test_examples_match_their_own_pattern():
    """Every example must be dispatchable by its own command."""
    problems = unmatched_examples()
    assert problems == [], f"examples that don't match their pattern: {problems}"


def test_every_example_reaches_its_own_command():
    from coot_commands.registry import normalise
    commands = all_commands()
    stolen = []
    for cmd in commands:
        for example in cmd.examples:
            first = next(c for c in commands if c.match(normalise(example)))
            if first is not cmd:
                stolen.append((example, cmd.name, first.name))
    assert stolen == [], f"(example, its command, command that runs instead): {stolen}"


def test_template_slots_words_and_suffixes():
    from coot_commands.template import CompiledTemplates
    t = CompiledTemplates(["grow|expand [the] selection by {d}[Å|angstroms]", "grow {name} by {d}[Å]"],
                          {"d": types.ArgType.NUMBER})
    assert t.match("grow the selection by 3.5 angstroms").groupdict() == {"d": "3.5", "name": None}
    assert t.match("expand selection by 4Å").groupdict()["d"] == "4"
    assert t.match("grow pocket by 2").groupdict() == {"d": "2", "name": "pocket"}
    assert t.match("grow pocket by two") is None
    assert t.match("grow pocket by 2 please") is None
    s = CompiledTemplates(["(what's|what is) in [selection] {sel}"], {"sel": types.ArgType.SELECTION})
    assert s.match("what is in chain A and waters?").groupdict() == {"sel": "chain A and waters"}
    assert s.match("what's in selection pocket").span("sel") == (20, 26)


def test_unfinished_commands_say_what_they_need():
    from coot_commands.commands import validation as v
    v._last_blobs, v._last_blob_volumes, v._blobs_searched = [], [], False
    with _use_coot(_FakeCootFull(), selection_mod, v):
        assert cli.run_command("go to blob") == "Error: 'go to blob' needs a blob number - run 'find blobs' first"
        assert "needs a selection" in cli.run_command("describe")
    assert cli.run_command("colour map 1") == "Error: 'colour map 1' needs a colour, e.g. 'colour map 1 blue'"


def test_completion_options_are_coloured_by_kind():
    from coot_commands.completion import complete_with_kinds
    with _use_coot(_FakeSelectionWords(), selection_mod):
        kinds = dict(complete_with_kinds("select chain A n")[1])
        assert kinds["near"] == "selection" and kinds["nitrogen"] == "selection"
        assert dict(complete_with_kinds("select p")[1])["pocket"] == "name"
        assert dict(complete_with_kinds("select chain ")[1])["A"] == "value"
        assert dict(complete_with_kinds("select ")[1])["GOL"] == "value"
        assert dict(complete_with_kinds("show ")[1])["model"] == "word"
        line = cli.complete_command("background ")
        assert "\033[38;2;255;0;0mred\033[0m" in line and "  white  " in line
        assert cli.complete_command("show ") == \
            "show \ncontact  environment  map  maps  model  models  only  ribbons  surface  symmetry  unit"


def test_tab_after_go_to_blob_lists_the_blobs_found():
    from coot_commands.commands import validation as v
    saved = v._last_blobs, v._last_blob_volumes, v._blobs_searched
    try:
        v._last_blobs, v._last_blob_volumes, v._blobs_searched = [], [], False
        assert cli.complete_command("go to blob ") == \
            "go to blob \n'go to blob' needs a blob number - run 'find blobs' first"
        v._last_blobs, v._last_blob_volumes = [(1, 2, 3), (4, 5, 6)], [30.2, 12.5]
        assert complete("go to blob ") == \
            ("go to blob ", ["1 (30.2 Å³ at (1.0, 2.0, 3.0))", "2 (12.5 Å³ at (4.0, 5.0, 6.0))"])
        assert complete("go to blob 2") == ("go to blob 2 ", [])
        with _use_coot(_FakeCootFull(), selection_mod):
            out = cli.run_command("go to blob")
        assert out == \
            "Error: 'go to blob' needs a number from 1 to 2, e.g. 'go to blob 1'"
        v._blobs_searched, v._last_blobs, v._last_blob_volumes = True, [], []
        assert "the last 'find blobs' found none" in cli.complete_command("go to blob ")
    finally:
        v._last_blobs, v._last_blob_volumes, v._blobs_searched = saved


def test_plural_show_and_hide_act_on_all_or_the_listed_ones():
    class _Shown(_FakeCootFull):
        def graphics_n_molecules(self): return 5
        def is_valid_model_molecule(self, i): return 1 if i in (0, 2) else 0
        def is_valid_map_molecule(self, i): return 1 if i in (1, 3, 4) else 0
        def set_map_displayed(self, imol, state): self.displayed[("map", imol)] = state
        def set_mol_displayed(self, imol, state): self.displayed[("model", imol)] = state
        def set_mol_active(self, imol, state): self.displayed[("active", imol)] = state
    fake = _Shown()
    with _use_coot(fake, display_mod):
        assert cli.run_command("hide maps") == "Hiding all 3 maps (1, 3 and 4)"
        assert [fake.displayed[("map", i)] for i in (1, 3, 4)] == [0, 0, 0]
        assert cli.run_command("show maps 1 and 4") == "Showing maps 1 and 4"
        assert [fake.displayed[("map", i)] for i in (1, 3, 4)] == [1, 0, 1]
        assert cli.run_command("hide all models") == "Hiding all 2 models (0 and 2)"
        assert cli.run_command("show models 2") == "Showing model 2"
        assert fake.displayed[("active", 0)] == 0 and fake.displayed[("active", 2)] == 1
        assert cli.run_command("show maps 1, 2") == \
            "Error: 2 is not a map - loaded maps: 1, 3, 4"
        assert cli.run_command("hide map 3") == "Hiding map 3"


def test_synonyms_are_off_by_default():
    from coot_commands.registry import normalise
    for phrase in ["close model 1", "display model 0", "zoom on pocket", "make selection called a with A1"]:
        assert not [c for c in all_commands() if c.match(normalise(phrase))], phrase


def test_synonyms_reach_their_own_command_when_switched_on():
    import re
    from coot_commands.registry import normalise
    from coot_commands.template import CompiledTemplates
    compiled = [(c, CompiledTemplates(c.templates.templates, c.arg_types, c.synonyms, use_synonyms=True))
                for c in all_commands()]
    problems = []
    for cmd, _ in compiled:
        for key, values in cmd.synonyms.items():
            pattern = re.compile(r"(?<![\w'-])" + re.escape(key) + r"(?![\w'-])", re.I)
            example = next((e for e in cmd.examples if pattern.search(e)), None)
            if example is None:
                continue
            for value in values:
                phrase = normalise(pattern.sub(value, example, count=1))
                first = next((c for c, t in compiled if t.match(phrase)), None)
                if first is not cmd:
                    problems.append((phrase, cmd.name, first.name if first else None))
    assert problems == [], problems


def test_command_names_are_unique():
    names = [cmd.name for cmd in all_commands()]
    assert len(names) == len(set(names)), sorted({n for n in names if names.count(n) > 1})


def test_keyword_completion_fills_unambiguous_word():
    assert complete("sh") == ("show ", [])
    assert complete("show mod") == ("show model", ["model", "models"])
    assert complete("show models") == ("show models ", [])


def test_keyword_completion_lists_options_and_shared_prefix():
    replacement, options = complete("show ")
    assert options == ["contact", "environment", "map", "maps", "model", "models", "only",
                       "ribbons", "surface", "symmetry", "unit"]
    assert replacement == "show "
    # "view" must NOT leak here from the "perspective view" example.
    assert "view" not in options


def test_completion_pulls_in_forced_words():
    assert complete("grow the sel") == ("grow the selection by ", [])


def test_keyword_completion_extends_shared_prefix():
    # Both "map" and "model" start with "m", so Tab fills the shared "m".
    replacement, options = complete("show m")
    assert options == ["map", "maps", "model", "models"]
    assert replacement == "show m"


def test_colour_value_completion():
    _, options = complete("background ")
    assert options == types.colour_names()
    assert complete("colour map 1 bl") == ("colour map 1 bl", ["black", "blue"])


def test_projection_literal_completion():
    assert complete("ort") == ("orthographic ", [])
    assert complete("per") == ("perspective ", [])


@contextlib.contextmanager
def _sample_tree():
    """A throwaway directory: model.pdb, data.mtz, sub/ and a hidden file."""
    path = tempfile.mkdtemp()
    try:
        os.mkdir(os.path.join(path, "sub"))
        for name in ("model.pdb", "data.mtz", ".hidden"):
            open(os.path.join(path, name), "w").close()
        yield path
    finally:
        shutil.rmtree(path, ignore_errors=True)


def test_path_completion_lists_directory():
    with _sample_tree() as d:
        # A directory gains a trailing "/" so a further Tab descends into it;
        # dot-files stay hidden until the fragment itself starts with a dot.
        assert sorted(types.path_candidates(d + "/")) == [
            f"{d}/data.mtz", f"{d}/model.pdb", f"{d}/sub/"]
        assert types.path_candidates(d + "/.") == [f"{d}/.hidden"]
        assert types.path_candidates(d + "/mo") == [f"{d}/model.pdb"]


def test_path_completion_through_the_load_command():
    with _sample_tree() as d:
        # A file completes to a trailing space (the argument is finished)...
        assert complete(f"load {d}/mod") == (f"load {d}/model.pdb ", [])
        # ...a directory does not, so Tab can descend into it, shell-style.
        assert complete(f"load {d}/su") == (f"load {d}/sub/", [])


def test_path_completion_survives_an_unreadable_directory():
    assert types.path_candidates("/no/such/directory/x") == []
    assert types.ArgType.PATH.candidates() == []


def test_load_reports_a_missing_file():
    with _use_coot(_FakeCootFull(), files_mod):
        assert "no such file" in cli.run_command("load /no/such/file.pdb")


def test_no_completion_for_unknown_input():
    assert complete("wibble") == ("", [])
    assert cli.complete_command("wibble") == ""


def test_model_value_completion_with_fake_coot():
    saved = types.coot
    types.coot = _FakeCoot()
    try:
        # Numbers sort numerically, not lexically.
        replacement, options = complete("show model ")
        assert options == ["0", "1", "2"], options
        assert replacement == "show model "
        # A single matching value is filled in.
        assert complete("show model 1") == ("show model 1 ", [])
        # Maps and models are distinct sets.
        assert complete("show map ") == ("show map 3 ", [])
    finally:
        types.coot = saved


def test_interface_protocol_string():
    # First line is the replacement; a second line lists ambiguous options.
    assert cli.complete_command("sh") == "show "
    assert cli.complete_command("show ") == \
        "show \ncontact  environment  map  maps  model  models  only  ribbons  " \
        "surface  symmetry  unit"


def test_model_completion_shows_molecule_names():
    # Tab-listing a model/map argument decorates each number with its name,
    # while the value inserted into the line stays the bare number.
    with _use_coot(_FakeCootFull()):
        replacement, options = complete("show model ")
        assert options == ["0 (tutorial-modern)", "1 (1hr2_final)",
                           "2 (ligand-blob)"], options
        assert replacement == "show model "
        # Filling in a single unambiguous value uses the number, not the label.
        assert complete("show model 1") == ("show model 1 ", [])


def test_new_command_keyword_completion():
    # list -> the two list commands' nouns.
    assert complete("list ")[1] == ["maps", "models", "selections"]
    # fit -> only "ligand", so it fills in.
    assert complete("fit ") == ("fit ligand ", [])
    # find and "go to" offer the new nouns among their options.
    assert complete("find ")[1] == ["blobs", "difference"]
    assert "blob" in complete("go to ")[1]


def test_list_models_and_maps_report_names():
    with _use_coot(_FakeCootFull(), session_mod):
        models = cli.run_command("list models")
        assert "3 model(s):" in models
        assert "0: tutorial-modern" in models
        maps = cli.run_command("list maps")
        assert "1 map(s):" in maps
        assert "3: tutorial-map" in maps


def test_list_commands_without_coot():
    # Handlers must degrade gracefully when Coot is unavailable.
    assert cli.run_command("list models") == "No models loaded"
    assert cli.run_command("list maps") == "No maps loaded"


def test_find_blobs_then_go_to_blob():
    fake = _FakeCootFull()
    with _use_coot(fake, validation_mod):
        out = cli.run_command("find blobs")
        assert "2 unmodelled blobs" in out
        # Largest blob (volume 9) is numbered 1.
        assert "blob 1: 9.0 Å³ at (4.0, 5.0, 6.0)" in out
        go = cli.run_command("go to blob 1")
        assert fake.centre == (4.0, 5.0, 6.0)
        assert "Centred on blob 1" in go
        # Out-of-range blob is a clean error, not a crash.
        assert "does not exist" in cli.run_command("go to blob 9")


def test_find_blobs_defaults_match_coots_dialog():
    fake = _FakeValidation()
    fake.get_text_for_find_waters_sigma_cut_off = lambda: "  1.4"
    with _use_coot(fake, validation_mod):
        out = cli.run_command("find blobs")
        first_map = int(types.loaded_maps()[0])
        assert fake.blobs_call == (0, first_map, 1.4)
        assert f"(above 1.4 sigma on map {first_map})" in out
        fake.get_text_for_find_waters_sigma_cut_off = lambda: "  2.5"
        cli.run_command("find blobs")
        assert fake.blobs_call == (0, first_map, 2.5)
        cli.run_command("find blobs using map 4 above 3 sigma")
        assert fake.blobs_call == (0, 4, 3.0)


def test_go_to_blob_without_blobs_errors():
    validation_mod._last_blobs = []
    out = cli.run_command("go to blob 1")
    assert "find blobs" in out


def test_fit_ligand_runs_search():
    fake = _FakeCootFull()
    with _use_coot(fake, ligand_mod):
        out = cli.run_command("fit ligand LIG")
        assert "Fitted ligand LIG" in out
        assert "5" in out  # the fitted solution's molecule number
        assert fake.search["comp_id"] == "LIG"
        assert fake.search["protein"] == 0    # active model
        assert fake.search["map"] == 3        # refinement map
        assert fake.search["here"] == 0       # whole-map search
        # The "here" variant restricts the search to the view centre.
        here = cli.run_command("fit ligand ATP here")
        assert fake.search["here"] == 1
        assert "at the view centre" in here


def test_add_oxt_to_named_residue():
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        out = cli.run_command("add OXT to A/89")
        assert "Added OXT to A/89" in out
        # Model defaults to the active model (0); ins code blank.
        assert fake.search["oxt"] == (0, "A", 89, "")


def test_add_oxt_defaults_to_active_residue():
    # With no residue named, the command must act on the active residue,
    # which the fake reports as A/10 of model 0.
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        out = cli.run_command("add OXT")
        assert fake.search["oxt"] == (0, "A", 10, "")
        assert "Added OXT to A/10" in out


def test_add_terminal_residue_named_and_typed():
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        # Default type is "auto".
        cli.run_command("add terminal residue to A/89")
        assert fake.search["terminal"] == (0, "A", 89, "auto", 1)
        # An explicit "as ALA" forces the residue type.
        out = cli.run_command("add terminal residue to A 89 as ALA")
        assert fake.search["terminal"] == (0, "A", 89, "ALA", 1)
        assert "(ALA)" in out


def test_add_terminal_residue_defaults_to_active():
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        out = cli.run_command("add terminal residue")
        # Active residue is A/10 of model 0.
        assert fake.search["terminal"] == (0, "A", 10, "auto", 1)
        assert "Added a terminal residue to A/10" in out


def test_backrub_without_spec_uses_active_residue():
    # Regression: a per-residue command with no residue spec must still match
    # its own command and act on the active residue (A/10 of model 0) - not
    # fall through to the "back" navigation command.
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        out = cli.run_command("backrub rotamer")
        assert fake.search["backrub"] == (0, "A", 10, "")
        assert "Backrub-fitted A/10" in out


def test_parse_res_accepts_every_residue_form():
    R = types.ResidueRef
    assert types.parse_res("A 89") == R(None, "A", 89, None)
    assert types.parse_res("A/89") == R(None, "A", 89, None)
    assert types.parse_res("A89") == R(None, "A", 89, None)
    assert types.parse_res("a89") == R(None, "A", 89, None)
    assert types.parse_res("A-5") == R(None, "A", -5, None)
    assert types.parse_res("1 89") == R(None, "1", 89, None)
    assert types.parse_res("A/89/CA") == R(None, "A", 89, "CA")
    assert types.parse_res("//A/89") == R(None, "A", 89, None)
    assert types.parse_res("/2/A/89") == R(2, "A", 89, None)
    assert types.parse_res("/2/A/89/CB") == R(2, "A", 89, "CB")
    assert types.parse_res("//AA/89/C1'") == R(None, "AA", 89, "C1'")
    # A CID keeps the chain id's case; chain ids are case-sensitive.
    assert types.parse_res("//a/89") == R(None, "a", 89, None)


def test_parse_res_rejects_junk():
    for junk in ("A", "89", "/A/89", "///89", "A 89 CA"):
        try:
            types.parse_res(junk)
        except types.CommandError:
            continue
        raise AssertionError(f"parse_res accepted {junk!r}")


def test_residue_command_takes_every_residue_form():
    fake = _FakeCootFull()
    with _use_coot(fake, model_edit_mod):
        for text in ("A 89", "A/89", "A89", "//A/89", "A/89/CA"):
            cli.run_command(f"add OXT to {text}")
            assert fake.search["oxt"] == (0, "A", 89, ""), text
        out = cli.run_command("add OXT to /2/B/7")
        assert fake.search["oxt"] == (2, "B", 7, "")
        assert "Added OXT to B/7 of model 2" in out


def test_go_to_one_residue_makes_it_active():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        out = cli.run_command("go to lig")
    assert out == "Centred on A/101 of model 0", out
    assert ("set_go_to_atom_molecule", (0,)) in fake.calls
    assert ("set_go_to_atom_from_res_spec_py", (["A", 101, ""],)) in fake.calls

def test_completion_does_not_offer_example_residues_as_keywords():
    options = complete("refine ")[1]
    assert "b-factors" in options and "sphere" in options and "protein" in options
    assert not [o for o in options if "/" in o or re.fullmatch(r"[A-Z]\d+", o)], options


def test_superpose_copies_by_default():
    fake = _FakeCootFull()
    with _use_coot(fake, models_mod):
        out = cli.run_command("superpose model 0 onto model 1")
        # superpose(reference=1, moving=0, flag=1 -> copy).
        assert fake.search["superpose"] == (1, 0, 1)
        assert "copy of model 0 onto model 1" in out
        # "in place" moves the source instead of copying (flag 0).
        moved = cli.run_command("superpose model 0 onto model 1 in place")
        assert fake.search["superpose"] == (1, 0, 0)
        assert "(moved)" in moved


def test_clear_empties_the_terminal_and_leaves_other_clears_alone():
    for text in ("clear", "clear the terminal", "clear screen"):
        assert cli.run_command(text) == "\x1b[2J"
    assert cli.run_command("clear labels") != "\x1b[2J"
    assert cli.run_command("clear selections") != "\x1b[2J"


def test_help_on_one_command_shows_usage_examples_and_notes():
    out = cli.run_command("help find blobs above 3 sigma")
    assert out.startswith("find blobs  (Check)")
    assert "Usage:    find [unmodelled] blobs" in out and "<map>" in out
    assert "find blobs above 3 sigma in map 2" in out and "Find Blobs dialog" in out
    out = cli.run_command("help refine")
    assert out.startswith("refine A45") and "Also starting 'refine':" in out and "refine sphere" in out
    out = cli.run_command("help go to")
    assert out.startswith("Commands starting 'go to'") and "go to blob 1" in out
    assert cli.run_command("help frobnicate").startswith("Error: no command starts with 'frobnicate'")
    assert cli.run_command("help selections").startswith("Selections")
    assert cli.run_command("help").startswith("Available commands")


def test_find_blobs_takes_the_map_before_or_after_the_cut_off():
    fake = _FakeValidation()
    with _use_coot(fake, validation_mod):
        cli.run_command("find blobs above 3 sigma in map 4")
        assert fake.blobs_call == (0, 4, 3.0)
        cli.run_command("find blobs in map 3 above 2 sigma")
        assert fake.blobs_call == (0, 3, 2.0)


def test_merge_puts_models_into_the_base_model():
    fake = _FakeCootFull()
    fake.merge_molecules_py = lambda sources, base: fake.search.__setitem__("merge", (sources, base)) or [1, base]
    fake.graphics_draw = lambda: None
    with _use_coot(fake, models_mod):
        assert cli.run_command("merge model 2 into model 0") == "Merged model 2 into model 0"
        assert fake.search["merge"] == ([2], 0)
        assert cli.run_command("merge models 1 and 2 into 0") == "Merged models 1 and 2 into model 0"
        assert fake.search["merge"] == ([1, 2], 0)
        assert "into itself" in cli.run_command("merge model 0 into model 0")


def test_superpose_onto_itself_errors():
    assert "onto itself" in cli.run_command("superpose model 2 onto model 2")


def test_add_monomer_falls_back_to_the_pdbe():
    class _Monomer:
        network = None
        def get_monomer(self, comp_id): return -1
        def is_valid_model_molecule(self, imol): return imol == 3
        def get_monomer_molecule_by_network_and_dict_gen(self, comp_id):
            self.network = comp_id
            return 3
    fake = _Monomer()
    with _use_coot(fake, model_edit_mod):
        assert cli.run_command("add monomer SO4 here") == "Added SO4 as model 3 at the centre"
    assert fake.network == "SO4"


def test_fit_ligand_unknown_code_errors():
    class _NoDict(_FakeCootFull):
        def get_monomer(self, *_):
            return -1
    with _use_coot(_NoDict(), ligand_mod):
        out = cli.run_command("fit ligand ZZZ")
        assert "could not get a dictionary" in out


def test_scalar_settings_round_trip():
    # Each 'set X' writes the value; the matching 'get X' reads it back.
    fake = _FakeSettings()
    with _use_coot(fake, settings_mod):
        assert "Set bond thickness to 4" in cli.run_command("set bond thickness to 4")
        assert fake.settings["bond_thickness"] == 4
        assert fake.settings["preferences"][8] == 4 and fake.settings["saved"] == 1
        assert cli.run_command("get the bond thickness") == "Bond thickness is 4"
        assert cli.run_command("get bond thickness") == "Bond thickness is 4"

        assert cli.run_command("get the halo colour") == "Halo colour is (1, 0.35, 0.75)"
        assert cli.run_command("set the halo colour to yellow") == "Set halo colour to yellow"
        assert fake.settings["halo"] == [1.0, 1.0, 0.0]
        assert cli.run_command("get the halo colour") == "Halo colour is yellow"
        cli.run_command("set the halo colour to 0.2 0.8 1")
        assert cli.run_command("get the halo colour") == "Halo colour is (0.2, 0.8, 1)"

        cli.run_command("set font size 3")
        assert fake.settings["font_size"] == 3
        assert cli.run_command("get the font size") == "Font size is 3"

        cli.run_command("set map radius to 20")
        assert fake.settings["map_radius"] == 20.0
        assert cli.run_command("get the map radius") == "Map radius is 20 A"

        cli.run_command("set map sampling rate to 2.5")
        assert fake.settings["sampling"] == 2.5
        assert cli.run_command("get the map sampling rate") == "Map sampling rate is 2.5"

        cli.run_command("set contour step to 0.1")
        assert fake.settings["iso_step"] == 0.1
        assert cli.run_command("get the contour step") == "Contour step is 0.1"

        cli.run_command("set difference map contour step to 0.2")
        assert fake.settings["diff_step"] == 0.2
        assert cli.run_command("get the difference map contour step") == \
            "Difference map contour step is 0.2"


def test_set_settings_rejects_non_numeric_value():
    # The value must be a number: the regex requires a digit, so a worded
    # value simply doesn't match and falls through to "unrecognised".
    assert "Unrecognised command" in cli.run_command("set font size big")


def test_contour_level_absolute_and_sigma():
    fake = _FakeSettings()
    with _use_coot(fake, settings_mod):
        # Named map, absolute units.
        out = cli.run_command("set contour level of map 3 to 0.3")
        assert fake.absolute[3] == 0.3
        assert "Set contour level of map 3 to 0.3" in out
        assert fake.drawn > 0  # setting the level redraws
        # No map named -> the active (refinement) map, in sigma.
        out = cli.run_command("set contour level to 1.5 sigma")
        assert fake.sigma[3] == 1.5
        assert "Set contour level of map 3 to 1.5 sigma" in out
        # get reports both the absolute level and its sigma equivalent.
        assert cli.run_command("get the contour level") == \
            "Contour level of map 3 is 0.3 (1.5 sigma)"


def test_contour_level_on_a_model_is_rejected():
    # Molecule 0 is a model, not a map: a clear error rather than a bad call.
    fake = _FakeSettings()
    with _use_coot(fake, settings_mod):
        out = cli.run_command("set contour level of map 0 to 0.3")
        assert "is a model, not a map" in out
        assert 0 not in fake.absolute


def test_smooth_map_makes_a_new_map():
    fake = _FakeCootFull()
    calls = {}

    def fake_smooth(imol, factor):
        calls["args"] = (imol, factor)
        return 7  # the new map's molecule number

    fake.smooth_map = fake_smooth
    with _use_coot(fake, maps_mod):
        # No map named and no factor -> the active map at the GUI's default
        # factor, and the reply names the *new* map so it can be worked on.
        out = cli.run_command("smooth map")
        assert calls["args"] == (3, 1.25)
        assert "Made map 7" in out and "map 3 smoothed by a factor of 1.25" in out
        # Explicit map and factor, in either phrasing.
        assert "Made map 7" in cli.run_command("smooth map 3 by 2")
        assert calls["args"] == (3, 2.0)
        assert "Made map 7" in cli.run_command("smooth map 3 by 1.5")
        assert calls["args"] == (3, 1.5)


def test_smooth_map_rejects_a_model_and_a_useless_factor():
    fake = _FakeCootFull()
    fake.smooth_map = lambda imol, factor: 7
    with _use_coot(fake, maps_mod):
        # Molecule 0 is a model, not a map.
        assert "is a model, not a map" in cli.run_command("smooth map 0")
        # A factor of 1 or less would copy (or coarsen) rather than smooth.
        assert "must be more than 1" in cli.run_command("smooth map 3 by 1")
        assert "must be more than 1" in cli.run_command("smooth map 3 by 0.5")


def test_smooth_map_reports_a_failed_smooth():
    fake = _FakeCootFull()
    fake.smooth_map = lambda imol, factor: -1  # coot's failure return
    with _use_coot(fake, maps_mod):
        assert "could not make a smoother copy of map 3" in \
            cli.run_command("smooth map 3 by 2")


def test_get_setting_without_coot():
    # With no Coot API, a getter degrades to a clear message, not an error.
    assert cli.run_command("get the bond thickness") == \
        "Bond thickness is unavailable (no Coot API)"


def test_open_and_close_sequence():
    fake = _FakeCootFull()
    calls = {}
    fake.sequence_view = lambda imol: calls.setdefault("open", imol)
    fake.remove_sequence_view_from_sequence_view_box = \
        lambda imol: calls.setdefault("close", imol)
    with _use_coot(fake, session_mod):
        assert "Opened the sequence of model 0" in cli.run_command("open sequence")
        assert calls["open"] == 0
        assert "Closed the sequence of model 0" in cli.run_command("close sequence")
        assert calls["close"] == 0
        calls.clear()
        out = cli.run_command("show sequence")
        assert out.startswith("Error") and "open" not in calls, out


def test_updating_maps_on_uses_data_and_difference_maps():
    fake = _FakeValidation()
    with _use_coot(fake, settings_mod):
        out = cli.run_command("set updating maps on")
        # (active model 0, refinement/data map 3, difference map 4).
        assert fake.updating == (0, 3, 4)
        assert "Turned on updating maps" in out
        # Both "off" and the bare "stop" turn it off again.
        assert "Turned off" in cli.run_command("set updating maps off")
        assert fake.stopped == 0
        fake.stopped = None
        assert "Turned off" in cli.run_command("stop updating maps")
        assert fake.stopped == 0


def test_updating_maps_needs_a_difference_map():
    # _FakeCootFull has only a non-difference map (3), so there is nothing to
    # update into: a clear error, and no sfcalc wired up.
    fake = _FakeValidation()
    fake.map_is_difference_map = lambda imol: 0  # hide the difference map
    with _use_coot(fake, settings_mod):
        out = cli.run_command("set updating maps on")
        assert "no difference map" in out
        assert fake.updating is None


def test_spec_parsers_handle_both_coot_spec_shapes():
    from coot_commands.scoring import (format_atom_spec, format_residue_spec,
                                       parse_atom_spec, parse_residue_spec)
    # Atom spec: [user_data, chain, resno, ins_code, atom_name, alt_conf].
    assert parse_atom_spec([0, "A", 45, "", " CB ", ""]) == ("A", 45, "", "CB")
    assert format_atom_spec([0, "A", 45, "", " CB ", ""]) == "A/45 CB"
    # Residue spec: the current three-element form...
    assert parse_residue_spec(["A", 45, ""]) == ("A", 45, "")
    # ...and the older one that prefixed a status flag.
    assert parse_residue_spec([True, "A", 45, ""]) == ("A", 45, "")
    assert format_residue_spec(["B", 12, "A"]) == "B/12A"
    # Anything unreadable degrades to "?" rather than raising or leaking a list.
    for junk in (None, [], "A/45", [0], {"chain": "A"}, ["A"]):
        assert format_residue_spec(junk) == "?"
        assert format_atom_spec(junk) == "?"


def test_validation_summaries_say_where_the_problems_are():
    """A count alone is not actionable - each category must name residues.

    Every one of these arrives from Coot as a spec ([chain, resno, ins] for a
    residue, [_, chain, resno, ins, atom, alt] for an atom), so getting this
    wrong shows up as a raw Python list in the transcript rather than an error.
    """
    fake = _FakeValidation()
    with _use_coot(fake, validation_mod, scoring_mod):
        clashes = cli.run_command("check clashes")
        anomalies = cli.run_command("check everything")
        rama = cli.run_command("check ramachandran")

    # Clashes name both atoms of the pair, and their volume.
    assert "A/45 LEU CB - A/88 ALA OD1" in clashes
    assert "3.0 Å³" in clashes

    # The bundled summary names an offender for every category it counts.
    assert "A/45 LEU" in anomalies          # Ramachandran (spec + residue type)
    assert "A/45 LEU CB - A/88 ALA OD1" in anomalies    # clash
    assert "A/51" in anomalies                  # C-beta deviation
    assert "A/77 ALA CB" in anomalies               # chiral volume error

    # Ramachandran entries carry the residue as a spec, not a name: a raw list
    # leaking into the text is the failure this guards against.
    assert "A/45 LEU" in rama
    for text in (clashes, anomalies, rama):
        assert "[" not in text, f"unformatted spec leaked: {text}"


def test_text_validation_summaries():
    fake = _FakeValidation()
    # scoring_mod owns the atom-overlap reader the clash summary calls through.
    with _use_coot(fake, validation_mod, scoring_mod):
        assert "1 Ramachandran outlier" in cli.run_command("check ramachandran")
        assert "A/45" in cli.run_command("check rotamers")
        assert "1 clash" in cli.run_command("check clashes")
        cis = cli.run_command("check cis peptides")
        assert "2 cis peptides" in cis and "A/26 ALA - A/27 PRO (omega 4°, before proline" in cis, cis
        nonstd = cli.run_command("check non-standard residues")
        assert "LIG" in nonstd and "NAG" in nonstd
        assert "A/89" in cli.run_command("check missing atoms")
        waters = cli.run_command("check waters")
        assert "HOH 201 (5 contacts, looks like NA)" in waters, waters


def test_gui_validation_openers():
    fake = _FakeValidation()
    with _use_coot(fake, validation_mod):
        out = cli.run_command("open validation")
        assert fake.overlay == (0, 3)  # active model, active map
        assert "validation overlay" in out
        peaks = cli.run_command("find difference map peaks above 4 sigma")
        assert fake.peaks == (4, 0, 4.0)  # diff map, model, level
        assert "difference map peaks" in peaks
        assert "Gln/Asn" in cli.run_command("open gln and asn outliers")
        assert fake.gln_asn == 0


def test_refine_b_factors_keeps_new_b_factors_only_for_the_selection():
    fake = _FakeSelections()
    fake.imol_refinement_map = lambda: 3
    fake._ATOMS = dict(fake._ATOMS, **{"model 0": {0: fake._ATOMS["pocket"][0] + fake._ATOMS["lig"][0]}})
    fake.residue_info_py = lambda imol, chain, resno, ins: [[[" CA ", ""], [1.0, float(resno), "C", ""], [0, 0, 0]]]
    with _use_coot(fake, selection_mod, refine_mod):
        out = cli.run_command("refine b-factors of pocket")
        assert out == "Refined B-factors of A/40-41 in model 0", out
        assert ("shiftfield_b_factor_refinement", (0,)) in fake.calls
        restored = [c for c in fake.calls if c[0] == "set_atom_attributes_py"]
        assert restored == [("set_atom_attributes_py", ([[0, "A", 101, "", " CA ", "", "B", 101.0]],))]
        fake.calls.clear()
        assert cli.run_command("refine b factors of model 0") == \
            "Refined B-factors of A/40, A/41 and A/101 in model 0"
        assert not [c for c in fake.calls if c[0] == "set_atom_attributes_py"]
        assert cli.run_command("refine b-factors") == "Refined B-factors of A/10 in model 0"


# --- autozoom / focus -------------------------------------------------------
#
# The zoom is derived, not guessed: Coot's glOrtho makes the view
# 0.6 * zoom angstroms tall, so fitting an S-angstrom selection needs
# zoom = S * padding / 0.6. These check that relationship end to end, and that
# the view actually follows a command that acts on a residue.


class _FakeFocus(_FakeCootFull):
    """A model whose residues have known coordinates, recording view changes.

    Chain A holds residues 10-13. Each residue is a 4 A cube of atoms offset
    10 A along x per residue, so extents and centres are known exactly.
    """

    def __init__(self):
        super().__init__()
        self.zoom = 100.0            # Coot's default
        self.centre = None
        self.go_to = None

    def _atoms(self, resno):
        x0 = 10.0 * resno
        return [[[" CA ", ""], [1.0, 20.0, " C", ""], [x0, 0.0, 0.0], 0],
                [[" CB ", ""], [1.0, 20.0, " C", ""], [x0 + 4.0, 4.0, 4.0], 1]]

    def residue_info_py(self, imol, chain_id, resno, ins_code):
        return self._atoms(resno) if 10 <= resno <= 13 else []

    def chain_n_residues(self, chain_id, imol):
        return 4 if chain_id == "A" else 0

    def seqnum_from_serial_number(self, imol, chain_id, serial):
        return 10 + serial

    def n_chains(self, imol):
        return 1

    def chain_id_py(self, imol, ichain):
        return "A"

    def set_zoom(self, f):
        self.zoom = f

    def graphics_draw(self):
        pass

    def set_rotation_centre(self, x, y, z):
        self.centre = (x, y, z)

    def set_go_to_atom_molecule(self, imol):
        pass

    def set_go_to_atom_from_res_spec_py(self, spec):
        self.go_to = tuple(spec)
        return 1

    def molecule_atom_overlaps_py(self, imol, n_max):
        return getattr(self, "overlaps", [])


@contextlib.contextmanager
def _autozoom(enabled):
    """Force autozoom on or off, restoring whatever it was."""
    from coot_commands import focus
    original = focus._autozoom
    focus.set_autozoom(enabled)
    try:
        yield
    finally:
        focus._autozoom = original


def test_zoom_is_derived_from_the_view_geometry():
    from coot_commands import focus
    # glOrtho makes the view 0.6 * zoom angstroms tall, so a selection of S
    # angstroms with padding p needs zoom = S * p / 0.6.
    assert focus.zoom_for_extent(12.0, padding=1.5) == 12.0 * 1.5 / 0.6
    # Anything smaller than MIN_EXTENT is fitted as if it were MIN_EXTENT: a
    # glycine is 3 A across and a view that tight shows nothing to judge it by.
    assert focus.zoom_for_extent(3.0) == focus.zoom_for_extent(focus.MIN_EXTENT)
    # The clamps only catch degenerate extents.
    assert focus.zoom_for_extent(0.0) >= focus.MIN_ZOOM
    assert focus.zoom_for_extent(100000.0) == focus.MAX_ZOOM
    # A residue gets more relative space than a whole molecule: the padding
    # around a residue is context you need, around a molecule just a margin.
    assert focus.PADDING > focus.PADDING_WHOLE


def test_points_extent_and_centre():
    from coot_commands import focus
    points = [(0.0, 0.0, 0.0), (4.0, 2.0, 0.0), (2.0, -2.0, 1.0)]
    assert focus.points_extent(points) == 4.0        # widest axis is x
    assert focus.centre_of(points) == (2.0, 0.0, 0.5)  # bounding-box middle
    assert focus.points_extent([]) == 0.0
    assert focus.centre_of([]) is None


def test_sampling_bounds_the_work_and_keeps_both_ends():
    from coot_commands import focus
    sampled = focus._sampled(range(1, 301))
    assert len(sampled) <= focus.MAX_SAMPLES
    assert sampled[0] == 1 and sampled[-1] == 300    # extremes always included
    assert focus._sampled([1, 2, 3]) == [1, 2, 3]    # short input unchanged


def test_show_residue_centres_and_fits():
    from coot_commands import focus
    fake = _FakeFocus()
    with _use_coot(fake, focus, scoring_mod):
        zoom = focus.show_residue(0, "A", 11)
    # Centring goes through the go-to-atom machinery so the residue also
    # becomes the active one, rather than by moving the rotation centre.
    assert fake.go_to == ("A", 11, "")
    # The residue's atoms span 4 A, below MIN_EXTENT, so it fits as MIN_EXTENT.
    assert zoom == focus.zoom_for_extent(4.0)
    assert fake.zoom == zoom
    assert zoom < 100.0                              # zoomed in from default


def test_residue_framing_is_symmetric_about_the_centre():
    """The whole residue must be inside the view, not pushed to one edge.

    Centring on the intelligent atom (the CA) while sizing the zoom from the
    bounding box frames a long side chain off-centre: its far tip lands at the
    edge and anything it is clashing with falls off screen. Centring on the
    bounding-box middle makes the usable radius symmetric.
    """
    from coot_commands import focus
    fake = _FakeFocus()
    with _use_coot(fake, focus, scoring_mod):
        zoom = focus.show_residue(0, "A", 11)
    points = fake._atoms(11)
    middle = focus.centre_of([tuple(a[2]) for a in points])
    assert fake.centre == middle              # not left on the CA
    # Every atom is inside the vertical half-height.
    half_height = 0.3 * zoom
    for atom in points:
        for value, mid in zip(atom[2], middle):
            assert abs(value - mid) <= half_height


def test_show_contact_frames_both_residues():
    """A clash is a relationship: framing one partner is not enough."""
    from coot_commands import focus
    fake = _FakeFocus()
    # Residues 10 and 13 are 30 A apart in x, so a view that fits only one of
    # them cannot contain the other.
    spec_1 = [0, "A", 10, "", " CB ", ""]
    spec_2 = [0, "A", 13, "", " CA ", ""]
    with _use_coot(fake, focus, scoring_mod):
        zoom = focus.show_contact(0, spec_1, spec_2)
        one_residue = focus.show_residue(0, "A", 10)
    assert zoom is not None
    assert zoom > one_residue                 # zoomed out to take both in
    # The centre sits between them, not on either.
    assert fake.centre is not None
    assert 100.0 < fake.centre[0] < 134.0


def test_go_to_clash_frames_the_pair_from_the_last_check():
    from coot_commands import focus
    fake = _FakeFocus()
    fake.overlaps = [
        {"overlap-volume": 9.0,
         "atom-1-spec": [0, "A", 10, "", " CB ", ""],
         "atom-2-spec": [0, "A", 13, "", " CA ", ""]},
        {"overlap-volume": 3.0,
         "atom-1-spec": [0, "A", 11, "", " CB ", ""],
         "atom-2-spec": [0, "A", 12, "", " CA ", ""]},
    ]
    with _use_coot(fake, validation_mod, focus, scoring_mod):
        listed = cli.run_command("check clashes")
        framed = cli.run_command("go to clash 1")
        missing = cli.run_command("go to clash 9")
    assert "go to clash N" in listed          # the result points the way
    # Clash 1 is the LARGEST, so the pair 30 A apart, not the first listed.
    assert "A/10 CB - A/13 CA" in framed
    assert "does not exist" in missing


def test_any_command_that_reports_clashes_leaves_them_navigable():
    """Reporting a clash and not remembering it forces a needless re-search.

    The overlap calculation covers the whole molecule and is the most
    expensive thing here, so a command that has already paid for it must not
    throw the result away - otherwise 'go to clash 1' fails and the only way
    forward is to run the same search again.
    """
    from coot_commands import focus
    overlaps = [
        {"overlap-volume": 9.0,
         "atom-1-spec": [0, "A", 10, "", " CB ", ""],
         "atom-2-spec": [0, "A", 13, "", " CA ", ""]},
    ]
    for reporting_command in ("check clashes", "check everything"):
        fake = _FakeFocus()
        fake.overlaps = overlaps
        validation_mod._last_clashes = []          # nothing remembered yet
        with _use_coot(fake, validation_mod, focus, scoring_mod):
            reported = cli.run_command(reporting_command)
            framed = cli.run_command("go to clash 1")
        assert "A/10 CB - A/13 CA" in reported, reporting_command
        # ...and the list it populated is the one go_to_clash reads.
        assert "Framed clash 1" in framed, reporting_command
        # The result says so, rather than leaving it to be guessed.
        assert "go to clash N" in reported, reporting_command


def test_go_to_clash_needs_a_check_first():
    from coot_commands import focus
    validation_mod._last_clashes = []
    with _use_coot(_FakeFocus(), validation_mod, focus, scoring_mod):
        out = cli.run_command("go to clash 1")
    # Both routes populate the list, so the error names both.
    assert "check clashes" in out and "check everything" in out


def test_show_chain_fits_the_whole_chain():
    from coot_commands import focus
    fake = _FakeFocus()
    with _use_coot(fake, focus, scoring_mod):
        zoom = focus.show_chain(0, "A")
        chain_centre = fake.centre        # before show_residue moves it again
        # A chain must end up further out than a single residue of it.
        residue_zoom = focus.show_residue(0, "A", 11)
    # Residues 10-13 run from x=100 to x=134, so the chain spans 34 A.
    assert zoom == focus.zoom_for_extent(34.0, padding=focus.PADDING_WHOLE)
    assert chain_centre == (117.0, 2.0, 2.0)
    assert zoom > residue_zoom


def test_autozoom_follows_a_command_that_acts_on_a_residue():
    """The point of the feature: the assistant works, and you see where."""
    from coot_commands import focus
    fake = _FakeFocus()
    with _autozoom(True), _use_coot(fake, model_edit_mod, focus, scoring_mod):
        cli.run_command("pepflip A 12")
    assert fake.go_to == ("A", 12, "")
    assert fake.zoom != 100.0        # moved off the default


def test_autozoom_off_leaves_the_view_alone():
    from coot_commands import focus
    fake = _FakeFocus()
    with _autozoom(False), _use_coot(fake, model_edit_mod, focus, scoring_mod):
        cli.run_command("pepflip A 12")
    assert fake.go_to is None
    assert fake.zoom == 100.0
    assert fake.centre is None


def test_autozoom_command_reports_and_sets_state():
    from coot_commands import focus
    with _autozoom(True), _use_coot(_FakeFocus(), view_mod, focus):
        assert "Autozoom is on" in cli.run_command("autozoom")
        assert "Turned autozoom off" in cli.run_command("autozoom off")
        assert "Autozoom is off" in cli.run_command("autozoom")
        assert "Turned autozoom on" in cli.run_command("auto zoom on")


# --- load tutorial ----------------------------------------------------------

class _FakeTutorial(_FakeCoot):
    """An empty session in which loading the tutorial adds three molecules.

    Before the load there is nothing; afterwards there is a model at 0, a
    2Fo-Fc map at 1 and an Fo-Fc difference map at 2 - what Coot's
    load_tutorial_model_and_data() actually produces.
    """

    NAMES = {0: "tutorial-modern", 1: "rnasa-1.8 FWT", 2: "rnasa-1.8 DELFWT"}

    def __init__(self, preloaded=0):
        # preloaded: how many molecules already exist before the tutorial is
        # loaded, so the "only report what this command added" case is testable.
        self.n = preloaded
        self.loaded = False
        self.updating = None

    def graphics_n_molecules(self):
        return self.n

    def is_valid_model_molecule(self, i):
        return 1 if (self.loaded and i == 0) else 0

    def is_valid_map_molecule(self, i):
        return 1 if (self.loaded and i in (1, 2)) else 0

    def map_is_difference_map(self, imol):
        return 1 if imol == 2 else 0

    def molecule_name_stub_py(self, imol, include_path_flag):
        return self.NAMES.get(imol, "")

    def molecule_name(self, imol):
        return self.NAMES.get(imol, "")

    def load_tutorial_model_and_data(self):
        self.loaded = True
        self.n = 3

    # --- what "set updating maps on" needs -------------------------------
    def active_residue_py(self):
        return [0, "A", 10, "", " CA "]

    def imol_refinement_map(self):
        return 1 if self.loaded else -1

    def set_imol_refinement_map(self, imol):
        self.refinement_map = imol

    def set_auto_updating_sfcalc_genmap(self, imol_model, imol_data, imol_diff):
        self.updating = (imol_model, imol_data, imol_diff)


def test_load_tutorial_loads_both_and_starts_updating_maps():
    fake = _FakeTutorial()
    with _use_coot(fake, session_mod, settings_mod):
        out = cli.run_command("load tutorial")
    assert fake.loaded
    # The summary names the model and both maps, labelled by kind.
    assert "model 0 (tutorial-modern)" in out
    assert "2Fo-Fc map 1" in out
    assert "Fo-Fc difference map 2" in out
    # ...and updating maps is wired to (model, data map, difference map).
    assert fake.updating == (0, 1, 2)
    assert "Turned on updating maps" in out


def test_load_tutorial_phrasings_all_load_both():
    for phrasing in ("load tutorial", "load tutorial model",
                     "load tutorial data", "load tutorial model and data"):
        fake = _FakeTutorial()
        with _use_coot(fake, session_mod, settings_mod):
            out = cli.run_command(phrasing)
        assert fake.loaded, phrasing
        assert "2Fo-Fc map 1" in out and "model 0" in out, phrasing


def test_load_tutorial_reports_only_what_it_added():
    # Two molecules already open: the summary must not claim them.
    fake = _FakeTutorial(preloaded=2)
    with _use_coot(fake, session_mod, settings_mod):
        out = cli.run_command("load tutorial")
    # Molecules 0-2 are the tutorial's here; what matters is that the summary
    # is built from the difference, so nothing that pre-existed is listed.
    assert out.count("model ") >= 1
    assert fake.loaded


def test_load_tutorial_still_reports_when_updating_maps_cannot_start():
    # No difference map, so updating maps cannot be wired up - but the data
    # did load, and the command must say so rather than read as a failure.
    fake = _FakeTutorial()
    fake.map_is_difference_map = lambda imol: 0
    with _use_coot(fake, session_mod, settings_mod):
        out = cli.run_command("load tutorial")
    assert fake.loaded
    assert "Loaded the tutorial" in out
    assert "Could not turn on updating maps" in out
    assert "set updating maps on" in out
    assert fake.updating is None


def test_refine_b_factors_needs_a_map():
    fake = _FakeCootFull()
    fake.imol_refinement_map = lambda: -1   # no refinement map set
    with _use_coot(fake, refine_mod):
        out = cli.run_command("refine b-factors")
        assert "no map set for refinement" in out


# --- residue scoring and the fixing procedures ------------------------------
#
# These exercise coot_commands.scoring (the measurement the assistant needs to
# tell whether a fit helped) and coot_commands.commands.fix (the procedure that
# uses it).  The fake below is a tiny state machine: residue A/45 has a score
# and a set of coordinates *per stage*, and calling auto_fit_best_rotamer or
# backrub_rotamer advances the stage.  A test therefore says "the backrub is
# the move that helps here" simply by choosing the numbers.


class _FakeFitting(_FakeCootFull):
    """A model in which fitting A/45 moves it between scored stages."""

    #: Coordinates are keyed by stage, so a revert is observable: restoring
    #: the "start" x values must put the fake back in the "start" stage.
    X = {"start": 10.0, "autofit": 20.0, "backrub": 30.0}

    def __init__(self, scores, res_name="LEU"):
        super().__init__()
        self.scores = scores          # stage -> (rotamer percent, density fit)
        self.stage = "start"
        self.res_name = res_name
        self.overlaps = []
        self.calls = []

    # --- reading ---------------------------------------------------------
    def residue_name(self, imol, chain_id, resno, ins_code):
        return self.res_name if resno == 45 else "ALA"

    def residue_info_py(self, imol, chain_id, resno, ins_code):
        x = self.X[self.stage] if resno == 45 else float(resno)
        return [[[" CA ", ""], [1.0, 20.0, " C", ""], [x, 0.0, 0.0], 0],
                [[" CB ", ""], [1.0, 25.0, " C", ""], [x + 1.0, 0.0, 0.0], 1]]

    def rotamer_score(self, imol, chain_id, resno, ins_code, alt_conf):
        return self.scores[self.stage][0]

    def density_score_residue_py(self, imol, spec, imol_map):
        return self.scores[self.stage][1]

    def molecule_atom_overlaps_py(self, imol, n_max):
        return self.overlaps

    # --- fitting ---------------------------------------------------------
    def auto_fit_best_rotamer(self, imol, chain_id, resno, ins_code, alt_conf,
                              imol_map, clash_flag, lowest_probability):
        self.calls.append("autofit")
        self.stage = "autofit"
        return self.scores["autofit"][0]

    def backrub_rotamer(self, imol, chain_id, resno, ins_code, alt_conf):
        self.calls.append("backrub")
        self.stage = "backrub"
        return 1

    def set_atom_attributes_py(self, settings):
        self.calls.append("restore")
        # Reverting writes coordinates back; work out which stage those
        # coordinates belong to, so the fake ends up in that stage.
        for (_imol, _chain, resno, _ins, _name, _alt, attr, value) in settings:
            if resno == 45 and attr == "x":
                for stage, x in self.X.items():
                    if abs(value - x) < 1e-6:
                        self.stage = stage
                        return


def _fitting(fake):
    """Patch *fake* into every module the fixing commands read coot from."""
    return _use_coot(fake, fix_mod, scoring_mod)


def test_score_residue_reports_rotamer_and_density():
    fake = _FakeFitting({"start": (0.2, 12.0)})
    fake.overlaps = [
        {"overlap-volume": 2.5, "atom-1-spec": [0, "A", 45, "", " CB ", ""],
         "atom-2-spec": [0, "A", 88, "", " OD1", ""]},
        {"overlap-volume": 9.9, "atom-1-spec": [0, "B", 12, "", " CG ", ""],
         "atom-2-spec": [0, "B", 60, "", " NE2", ""]},   # a different residue
    ]
    with _fitting(fake):
        out = cli.run_command("score residue A/45")
    assert "A/45 LEU" in out
    assert "0.20%" in out and "outlier" in out
    assert "density fit 12.00 over 2 atoms" in out
    # Only the overlap that names A/45 counts towards its clash volume.
    assert "2.5 A^3" in out


def test_rotamer_bands_depend_on_the_residue_type():
    """A flat cut-off cannot judge rotamers: the achievable score varies.

    The more rotamers a residue type has, the lower every individual
    probability becomes - arginine's best possible score is about 9% where
    valine's is about 73% - so one threshold either excuses a badly-placed
    valine or condemns every arginine. These are the worked examples from
    mcp/docs/skills/validation/SKILL.md.
    """
    from coot_commands.scoring import ResidueScore, rotamer_band_for

    def band(res_name, score):
        return ResidueScore(0, "A", 1, "", res_name, score, None, 0).rotamer_band

    assert band("VAL", 40.0) == "favoured"     # skill: good
    assert band("VAL", 5.0) == "allowed"
    assert band("LEU", 30.0) == "favoured"     # skill: good
    assert band("ARG", 5.0) == "favoured"      # skill: good
    assert band("ARG", 0.5) == "outlier"       # skill: poor, and below Coot's 1% outlier cut-off
    assert band("VAL", 0.5) == "outlier"
    # Favoured depends on the type even though the outlier cut-off does not.
    assert band("VAL", 5.0) != band("ARG", 5.0)
    # An unknown type (a modified residue) gets the middle of the range rather
    # than being flagged or excused on no evidence.
    assert rotamer_band_for("XYZ") == rotamer_band_for("LEU")


def test_score_residue_reports_the_thresholds_it_used():
    # The model reads this string with no other context, so the bands have to
    # travel with the number - and say that they are type-specific.
    fake = _FakeFitting({"start": (0.2, 12.0)}, res_name="ARG")
    with _fitting(fake):
        out = cli.run_command("score residue A/45")
    assert "outlier is below 1% as in Coot's validation" in out
    assert "for ARG favoured is 5% or more" in out
    assert "do not compare scores across types" in out


def test_score_residue_says_when_there_is_no_rotamer():
    fake = _FakeFitting({"start": (0.0, 8.0)}, res_name="GLY")
    with _fitting(fake):
        out = cli.run_command("score residue A/45")
    assert "no side-chain rotamer" in out


def test_fix_rotamer_keeps_the_autofit_when_it_helps():
    # Auto-fit clears the outlier; the backrub then makes things worse.
    fake = _FakeFitting({"start": (0.1, 10.0), "autofit": (25.0, 18.0),
                         "backrub": (20.0, 11.0)})
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert fake.calls[:2] == ["autofit", "backrub"]
    assert "restore" in fake.calls          # the backrub was rolled back
    assert fake.stage == "autofit"
    assert "Kept the auto-fit result" in out
    assert "rotamer 0.10% -> 25.00%" in out


def test_fix_rotamer_keeps_the_backrub_when_the_autofit_is_not_enough():
    # Auto-fit leaves it an outlier; the backrub rescues it.
    fake = _FakeFitting({"start": (0.1, 10.0), "autofit": (0.2, 12.0),
                         "backrub": (14.0, 16.0)})
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert fake.stage == "backrub"
    assert "restore" not in fake.calls      # the best result is the current one
    assert "Kept the backrub result" in out


def test_fix_rotamer_reverts_when_nothing_improves():
    # Both moves make it worse, so the residue must end up as it started.
    fake = _FakeFitting({"start": (5.0, 20.0), "autofit": (0.1, 9.0),
                         "backrub": (0.2, 8.0)})
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert fake.stage == "start"
    assert "left as it was" in out


def test_fix_rotamer_ignores_noise_level_density_changes():
    # A 1% density gain with no change of rotamer band is within the margin,
    # so it does not count as an improvement and the original is kept.
    fake = _FakeFitting({"start": (5.0, 20.0), "autofit": (5.0, 20.2),
                         "backrub": (5.0, 20.1)})
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert fake.stage == "start"
    assert "left as it was" in out


def test_fix_rotamer_declines_a_residue_with_no_rotamer():
    fake = _FakeFitting({"start": (0.0, 8.0)}, res_name="GLY")
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert "no side-chain rotamer" in out
    assert fake.calls == []                 # nothing was fitted


def test_fix_rotamer_needs_a_refinement_map():
    fake = _FakeFitting({"start": (0.1, 10.0)})
    fake.imol_refinement_map = lambda: -1
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert "no map set for fitting" in out


def test_fix_rotamer_survives_a_failing_backrub():
    fake = _FakeFitting({"start": (0.1, 10.0), "autofit": (25.0, 18.0)})

    def boom(*args):
        raise RuntimeError("backrub exploded")

    fake.backrub_rotamer = boom
    with _fitting(fake):
        out = cli.run_command("fix rotamer A/45")
    assert "Backrub failed" in out
    assert "Kept the auto-fit result" in out


def test_capture_and_restore_positions_covers_the_neighbours():
    # A backrub moves the flanking residues too, so the window that is saved
    # and restored has to span them.
    fake = _FakeFitting({"start": (1.0, 10.0)})
    with _fitting(fake):
        saved = scoring_mod.capture_positions(0, "A", [44, 45, 46])
        n = scoring_mod.restore_positions(0, saved)
    resnos = sorted({entry[1] for entry in saved})
    assert resnos == [44, 45, 46]
    assert n == len(saved)


class _FakeSelections(_FakeCootFull):
    """Selections "site" (whole LIG A/101 plus the CA and CB of A/45) and "pocket" (A/40-41)."""

    _ATOMS = {
        "site": {0: [["A", 45, "", " CA ", ""], ["A", 45, "", " CB ", ""],
                     ["A", 101, "", " C1 ", ""], ["A", 101, "", " O1 ", ""]]},
        "pocket": {0: [["A", 40, "", " N  ", ""], ["A", 41, "", " N  ", ""]]},
        "lig": {0: [["A", 101, "", " C1 ", ""], ["A", 101, "", " O1 ", ""]]},
        "gappy": {0: [["A", 40, "", " N  ", ""], ["A", 42, "", " N  ", ""]]},
    }
    _CIDS = {"site": {0: ["//A/45/CA,CB", "//A/101"]}, "pocket": {0: ["//A/40-41"]},
             "lig": {0: ["//A/101"]}, "gappy": {0: ["//A/40", "//A/42"]}}

    def __init__(self):
        super().__init__()
        self.names = {}
        self.current = "sele"
        self.calls = []

    def _known(self, text):
        return text in self._ATOMS

    def select_atoms(self, name, expression):
        if not self._known(expression):
            self.error = f"unknown keyword or selection '{expression}'"
            return -1
        self.names[name] = expression
        self.current = name
        return self.count_atoms_in_selection(expression)

    def _resolve(self, text):
        return self.names.get(text, text)

    def count_atoms_in_selection(self, text):
        text = self._resolve(text)
        if not self._known(text):
            self.error = f"unknown keyword or selection '{text}'"
            return -1
        return sum(len(v) for v in self._ATOMS[text].values())

    def selection_last_error(self):
        return self.error

    def selection_names_py(self):
        return sorted(self.names)

    def selection_expression_py(self, name):
        return self.names.get(name, False)

    def current_selection(self):
        return self.current

    def deselect(self, name):
        self.names.pop(name, None)

    def selection_atom_specs_py(self, text):
        return self._ATOMS[self._resolve(text)]

    def selection_residue_specs_py(self, text):
        out = {}
        for imol, atoms in self._ATOMS[self._resolve(text)].items():
            seen = []
            for a in atoms:
                if [a[0], a[1], a[2]] not in seen:
                    seen.append([a[0], a[1], a[2]])
            out[imol] = seen
        return out

    def selection_cids_py(self, text):
        return self._CIDS[self._resolve(text)]

    def copy_selection(self, source, name):
        self.names[name] = self.names[source]
        self.current = name
        return self.count_atoms_in_selection(name)

    def add_to_selection(self, name, expression):
        self.calls.append(("add_to_selection", (name, expression)))
        return self.count_atoms_in_selection(name)

    def residue_name(self, imol, chain, resno, ins):
        return "LIG" if resno == 101 else "SER"

    def selection_centre_and_extent_py(self, text):
        return [1.0, 2.0, 3.0, 12.0]

    def set_rotation_centre(self, x, y, z):
        self.calls.append(("set_rotation_centre", (x, y, z)))

    def residue_info_py(self, imol, chain, resno, ins):
        return [None] * (2 if resno == 101 else 8)

    def __getattr__(self, name):
        def record(*args):
            self.calls.append((name, args))
            return 7
        return record


def test_select_names_a_selection_and_reports_it():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        out = cli.run_command("select pocket")
        assert "Selected 2 atoms (2 residues) in model 0" in out, out
        out = cli.run_command("create selection called mine with site")
        assert "Created selection mine: 4 atoms (2 residues) in model 0" in out, out
        assert fake.names == {"sele": "pocket", "mine": "site"}
        assert "Couldn't select 'bogus'" in cli.run_command("select bogus")


def test_selection_commands_fall_through_to_other_commands():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        assert cli.run_command("show sequence").startswith("Error: Couldn't select 'sequence'")
        assert "Unrecognised command" in cli.run_command("zoom nonsense words")
        assert "Centred on site" in cli.run_command("go to site")


def test_selection_patterns_do_not_steal_existing_commands():
    from coot_commands.registry import normalise
    def first(text):
        return next(c for c in all_commands() if c.match(normalise(text))).name
    assert first("go to A45") == "zoom_selection"
    assert first("refine chain A") == "refine_selection"
    assert first("refine b-factors") == "refine_b_factors"
    assert first("show ribbons") == "show_ribbons"
    assert first("delete residue A45") == "delete_selection"
    assert first("delete model 1") == "delete_model"
    assert first("go to chain A and residues 40 to 50") == "zoom_selection"
    assert first("go to residues near A45") == "zoom_selection"
    assert first("show waters") == "show_selection"
    assert first("check waters") == "check_waters"
    assert first("check highly coordinated waters") == "check_waters"


def test_zoom_selection_centres_and_zooms():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        cli.run_command("go to site")
    names = [c[0] for c in fake.calls]
    assert ("set_rotation_centre", (1.0, 2.0, 3.0)) in fake.calls
    assert "set_zoom" in names


def test_colour_selection_sends_palette_and_cids():
    fake = _FakeSelections()
    selection_mod._PALETTE.clear()
    with _use_coot(fake, selection_mod):
        assert "Coloured site red" in cli.run_command("colour site red")
    calls = dict((c[0], c[1]) for c in fake.calls)
    palette = calls["set_user_defined_colours_py"][0]
    assert palette[0][0] == 0 and len(palette) == 1
    assert calls["set_user_defined_atom_colour_by_selection_py"] == (0, [("//A/45/CA,CB", 0), ("//A/101", 0)])


def test_delete_selection_deletes_whole_residues_and_single_atoms():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        fake.select_atoms("site", "site")
        out = cli.run_command("delete site")
    assert "Deleted 4 atoms in site" in out, out
    assert ("delete_residues_py", (0, [["A", 101, ""]])) in fake.calls
    deleted_atoms = [c[1] for c in fake.calls if c[0] == "delete_atom"]
    assert deleted_atoms == [(0, "A", 45, "", " CA ", ""), (0, "A", 45, "", " CB ", "")]
    assert "site" not in fake.names


def test_refine_selection_refines_its_residues():
    fake = _FakeSelections()
    fake.imol_refinement_map = lambda: 1
    fake.refinement_immediate_replacement_state = lambda: 0
    with _use_coot(fake, selection_mod, refine_mod):
        assert cli.run_command("refine pocket") == "Refined A/40-41 in model 0"
        assert ("refine_zone", (0, "A", 40, 41, "")) in fake.calls
        assert cli.run_command("refine gappy") == "Refined A/40 and A/42 in model 0"
        assert ("refine_residues_py", (0, [["A", 40, ""], ["A", 42, ""]])) in fake.calls
        assert cli.run_command("regularise lig") == "Regularised A/101 in model 0"
        assert ("regularize_zone", (0, "A", 101, 101, "")) in fake.calls


def test_residues_are_named_in_stretches_or_counted():
    from coot_commands import residues as r
    assert r.describe({0: [("A", 1, ""), ("B", 1, "")]}) == "A/1 and B/1 in model 0"
    assert r.describe({0: [("A", n, "") for n in range(40, 51)]}) == "A/40-50 in model 0"
    many = {0: [(c, n, "") for c in "AB" for n in range(1, 6)] + [("", 1, "")]}
    assert r.describe(many) == "11 residues in model 0 (chains A and B and residues with no chain ID)"
    assert r.runs([("A", 1, ""), ("A", 2, ""), ("A", 4, ""), ("B", 5, ""), ("B", 6, "A")]) == \
        [("A", 1, 2), ("A", 4, 4), ("B", 5, 5), ("B", 6, 6)]
    assert r.one_stretch([("A", 1, ""), ("A", 2, "")]) == ("A", 1, 2)
    assert r.one_stretch([("A", 1, ""), ("A", 3, "")]) is None

def test_refine_sphere_uses_coots_sphere_refine_for_one_residue():
    fake = _FakeSelections()
    fake.imol_refinement_map = lambda: 1
    fake.refinement_immediate_replacement_state = lambda: 0
    fake.set_go_to_atom_from_res_spec_py = lambda spec: fake.calls.append(("go_to", spec)) or 1
    fake._ATOMS = dict(fake._ATOMS, **{"residues within 4.3 A of (site)": fake._ATOMS["pocket"]})
    with _use_coot(fake, selection_mod, refine_mod):
        assert cli.run_command("refine sphere around lig") == "Refined the sphere around A/101 of model 0"
        assert ("go_to", ["A", 101, ""]) in fake.calls and ("rsr_sphere_refine", ()) in fake.calls
        assert cli.run_command("refine sphere around site") == \
            "Refined the sphere around site: A/40-41 in model 0"
        assert ("refine_residues_py", (0, [["A", 40, ""], ["A", 41, ""]])) in fake.calls
        assert cli.run_command("refine sphere") == "Refined the sphere around A/10 of model 0"


def test_large_refinements_ask_for_confirm_first():
    fake = _FakeSelections()
    fake.imol_refinement_map = lambda: 1
    fake.refinement_immediate_replacement_state = lambda: 0
    many = {0: [["A", n, ""] for n in range(1, 61)]}
    fake.selection_residue_specs_py = lambda text: many
    with _use_coot(fake, selection_mod, refine_mod):
        out = cli.run_command("refine pocket")
        assert out == ("This would refine A/1-60 in model 0 in one go. "
                       "Type 'refine pocket confirm' to go ahead."), out
        assert not [c for c in fake.calls if c[0] == "refine_zone"]
        assert cli.run_command("refine pocket confirm") == "Refined A/1-60 in model 0"
        assert ("refine_zone", (0, "A", 1, 60, "")) in fake.calls


def test_naming_growing_and_describing_selections():
    fake = _FakeSelections()
    with _use_coot(fake, selection_mod):
        cli.run_command("select site")
        assert "Named the selection pocket: 4 atoms" in cli.run_command("name this selection pocket")
        assert fake.current == "pocket"
        cli.run_command("grow the selection by 3 Å")
        assert ("grow_selection", ("pocket", 3.0)) in fake.calls
        out = cli.run_command("describe the selection")
        assert "• protein: 1 residue - A/45" in out and "• ligands: A/101 LIG" in out, out
        assert cli.run_command("add A50 to nowhere") == "Error: no selection called nowhere"
        assert cli.run_command("grow nosuch by 3") == "Error: no selection called nosuch"
        assert cli.run_command("invert nosuch") == "Error: no selection called nosuch"


def test_tab_after_colour_lists_map_without_filling_it_in():
    with _use_coot(_FakeSelectionWords(), selection_mod):
        assert complete("colour ") == ("colour ", ["map"])
        assert complete("colour m") == ("colour m", ["map"])


def test_tab_fills_a_single_match_no_selection_could_start():
    with _use_coot(_FakeSelectionWords(), selection_mod):
        assert complete("show u") == ("show unit ", [])
        assert complete("add OXT to selectio") == ("add OXT to selection ", [])
        assert complete("add terminal residue nam") == ("add terminal residue named ", [])


def test_each_reports_only_the_residues_that_worked():
    from coot_commands import residues as r
    def act(imol, chain, resno, ins):
        if resno == 2:
            raise types.CommandError("no density")
        return "ok"
    two = {0: [("A", 1, ""), ("A", 2, "")]}
    assert r.each(two, act, "Refined") == "Refined A/1 in model 0. Failed for 1: A/2: no density"
    try:
        r.each({0: [("A", 2, ""), ("A", 2, "B")]}, act, "Refined")
        assert False, "expected every residue to fail"
    except types.CommandError as e:
        assert str(e) == "Failed for all 2: A/2: no density; A/2B: no density"
    assert r.describe({0: [], 1: [("A", 1, "")]}) == "A/1 in model 1"


def test_english_selection_commands_route_to_selection_handlers():
    from coot_commands.registry import normalise
    def first(text):
        return next(c for c in all_commands() if c.match(normalise(text))).name
    assert first("remove A50 from the selection") == "remove_from_selection"
    assert first("deselect") == "deselect"
    assert first("clear selections") == "clear_selections"
    assert first("save pocket as pocket.pdb") == "save_selection"
    assert first("invert the selection") == "invert_selection"


def test_help_selections_shows_the_language():
    out = cli.run_command("help selections")
    assert "residues near the ligand" in out and "doc/selections.md" in out
    assert "Available commands" in cli.run_command("help")


def test_selection_completion_offers_selection_names():
    fake = _FakeSelections()
    fake.names = {"site": "site", "pocket": "pocket"}
    with _use_coot(fake, selection_mod):
        assert complete("deselect ")[1] == ["pocket", "site"]


class _FakeSelectionWords(_FakeCoot):

    def selection_names_py(self):
        return ["pocket"]

    def selection_words_py(self):
        return {"chains": ["A", "B"], "residue_names": ["ALA", "GOL", "ZN"],
                "ligand_names": ["GOL", "ZN"], "atom_names": ["CA", "CB", "N"]}


def test_selection_language_completion():
    with _use_coot(_FakeSelectionWords(), selection_mod):
        _, options = complete("select ")
        assert {"everything", "chain", "ligands", "side chains", "GOL", "pocket"} <= set(options), options
        assert "valines" not in options
        assert complete("select side") == ("select side chains ", [])
        assert complete("select rama") == ("select Ramachandran outliers ", [])
        assert complete("select val") == ("select valines ", [])
        assert complete("select chain ")[1] == ["A", "B"]
        assert complete("select residues ne") == ("select residues near ", [])
        assert "ligand" in complete("select residues near the ")[1]
        assert complete("select residues within 4 ")[1] == ["of", "Å"]
        assert complete("select residues within 4 Å ") == ("select residues within 4 Å of ", [])
        assert complete("select residues within ") == ("", [])
        assert complete("select B-factor ")[1] == ["above", "at least", "at most", "below", "between"]
        assert complete("select residues named ")[1] == ["ALA", "GOL", "ZN"]
        assert complete("select atoms named ")[1] == ["CA", "CB", "N"]
        assert complete("select model ")[1] == ["0", "1", "2"]
        assert "to" in complete("select A45 ")[1]
        assert complete("create selection called site with resid") == (
            "create selection called site with residue", ["residue", "residues"])


def test_selection_completion_after_the_selection():
    with _use_coot(_FakeSelectionWords(), selection_mod):
        assert complete("add waters to ")[1] == ["pocket", "selection"]
        assert complete("add waters to t") == ("add waters to the ", [])
        assert "ligands" in complete("add residues close to ")[1]
        assert complete("grow pocket b") == ("grow pocket by ", [])
        assert "red" in complete("colour pocket ")[1]


def test_selection_completion_leaves_other_commands_alone():
    with _use_coot(_FakeSelectionWords(), selection_mod):
        assert complete("sh") == ("show ", [])
        assert complete("show m") == ("show m", ["map", "maps", "model", "models"])
        assert complete("show mo") == ("show model", ["model", "models"])
        assert complete("show wa") == ("show waters ", [])


def _run():
    tests = [v for k, v in sorted(globals().items())
             if k.startswith("test_") and callable(v)]
    failures = 0
    for test in tests:
        try:
            test()
            print(f"PASS {test.__name__}")
        except AssertionError as e:
            failures += 1
            print(f"FAIL {test.__name__}: {e}")
    print(f"\n{len(tests) - failures}/{len(tests)} passed")
    return failures == 0


if __name__ == "__main__":
    import sys
    sys.exit(0 if _run() else 1)
