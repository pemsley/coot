/*
 * src/cc-interface-selections.hh
 *
 * Copyright 2026 by Medical Research Council
 * Author: Jordan Dialpuri
 *
 * This file is part of Coot
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copies of the GNU General Public License and
 * the GNU Lesser General Public License along with this program; if not,
 * write to the Free Software Foundation, Inc., 51 Franklin Street,
 * Fifth Floor, Boston, MA, 02110-1301, USA.
 * See http://www.gnu.org/licenses/
 *
 */

#ifndef CC_INTERFACE_SELECTIONS_HH
#define CC_INTERFACE_SELECTIONS_HH

#ifdef USE_PYTHON
#include "Python.h"
#endif

#include <string>

/*  ----------------------------------------------------------------------- */
/*                  named atom selections                                   */
/*  ----------------------------------------------------------------------- */

//! \brief select atoms with a PyMOL-style expression or CID and store them as name
//!
//! @return the number of selected atoms, or -1 on error (see selection_last_error())
int select_atoms(const std::string &name, const std::string &expression);

//! \brief the error message from the last selection that failed
std::string selection_last_error();

//! \brief the character position in the expression of the last selection error
int selection_last_error_position();

//! \brief is name usable as a selection name (not a keyword or residue-like)?
bool is_valid_selection_name(const std::string &name);

//! \brief the number of atoms in a selection name or expression, or -1 on error
int count_atoms_in_selection(const std::string &selection);

//! \brief store a copy of a selection under a new name, making it current
//!
//! @return the number of atoms, or -1 on error
int copy_selection(const std::string &from, const std::string &to);

//! \brief add the atoms of an expression to a selection (creating it if needed)
//!
//! @return the number of atoms now selected, or -1 on error
int add_to_selection(const std::string &name, const std::string &expression);

//! \brief remove the atoms of an expression from a selection
//!
//! @return the number of atoms now selected, or -1 on error
int remove_from_selection(const std::string &name, const std::string &expression);

//! \brief add every residue with an atom within distance of the selection
//!
//! @return the number of atoms now selected, or -1 on error
int grow_selection(const std::string &name, float distance);

//! \brief select every model atom not in the selection, and nothing that was
//!
//! @return the number of atoms now selected, or -1 on error
int invert_selection(const std::string &name);

//! \brief write the atoms of a selection name or expression to a PDB or mmCIF file
//!
//! @return the number of atoms written, or -1 on error
int write_selection_to_file(const std::string &selection, const std::string &file_name);

//! \brief forget a named selection
void deselect(const std::string &name);

//! \brief forget all named selections
void clear_all_selections();

//! \brief set the colour (0-1 RGB) of the halos drawn around the atoms of the current selection
void set_selection_halo_colour(float r, float g, float b);

#ifdef USE_PYTHON
//! \brief the colour of the selection halos as [r, g, b]
PyObject *selection_halo_colour_py();
#endif

//! \brief draw the current selection as "halos" (translucent balls) or "outline" (green outline)
void set_selection_style(const std::string &style);

//! \brief "halos" or "outline"
std::string selection_style();

//! \brief the selection that the mouse edits and whose atoms are highlighted
std::string current_selection();

//! \brief set the selection that the mouse edits and whose atoms are highlighted
void set_current_selection(const std::string &name);

//! \brief what a Ctrl-click selects: 0 atoms, 1 residues, 2 chains
void set_selection_pick_mode(int mode);

//! \brief what a Ctrl-click selects: 0 atoms, 1 residues, 2 chains
int get_selection_pick_mode();

#ifdef USE_PYTHON
//! \brief the names of the named selections
PyObject *selection_names_py();
//! \brief words for completing selections: {"chains": [...], "residue_names": [...], "ligand_names": [...], "atom_names": [...]}
PyObject *selection_words_py();

//! \brief the expression a named selection was made from ("" when made with the mouse)
PyObject *selection_expression_py(const std::string &name);

//! \brief atoms of a selection name or expression as {imol: [[chain, resno, ins, atom_name, alt_conf], ...]}
PyObject *selection_atom_specs_py(const std::string &selection);

//! \brief residues of a selection name or expression as {imol: [[chain, resno, ins], ...]}
PyObject *selection_residue_specs_py(const std::string &selection);

//! \brief compressed CIDs of a selection name or expression as {imol: ["//A/40-50", ...]}
PyObject *selection_cids_py(const std::string &selection);

//! \brief [x, y, z, extent] of a selection name or expression, or False if it is empty or invalid
PyObject *selection_centre_and_extent_py(const std::string &selection);
#endif // USE_PYTHON

#endif // CC_INTERFACE_SELECTIONS_HH
