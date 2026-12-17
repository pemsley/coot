/*
 * src/cc-interface-selections.cc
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

#ifdef USE_PYTHON
#include "Python.h"
#endif

#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>

#define ENABLE_NLS
#include "graphics-info.h"
#include "cc-interface-selections.hh"

namespace {

   std::string last_error;
   int last_error_position = -1;

   bool selection_mask(const std::string &selection, coot::selection::atom_mask_t &mask) {
      auto it = graphics_info_t::named_selections.find(selection);
      if (it != graphics_info_t::named_selections.end()) {
         mask = graphics_info_t::named_selection_mask(it->second);
         return true;
      }
      coot::selection::result_t result = graphics_info_t::evaluate_selection_expression(selection);
      if (! result.success) {
         last_error = result.error_message;
         last_error_position = result.error_position;
         return false;
      }
      mask = result.mask;
      return true;
   }

   std::vector<mmdb::Atom *> masked_atoms(int imol, const std::vector<bool> &mask) {
      std::vector<mmdb::Atom *> atoms;
      const atom_selection_container_t &asc = graphics_info_t::molecules[imol].atom_sel;
      for (int i=0; i<asc.n_selected_atoms && i<static_cast<int>(mask.size()); i++)
         if (mask[i])
            atoms.push_back(asc.atom_selection[i]);
      return atoms;
   }

}

int select_atoms(const std::string &name, const std::string &expression) {

   if (! coot::selection::is_valid_name(name)) {
      last_error = "'" + name + "' can't be a selection name: it is a keyword or looks like a residue";
      last_error_position = -1;
      return -1;
   }
   coot::selection::result_t result = graphics_info_t::evaluate_selection_expression(expression);
   if (! result.success) {
      last_error = result.error_message;
      last_error_position = result.error_position;
      return -1;
   }
   graphics_info_t::set_named_selection(name, expression, result.mask);
   return result.n_selected_atoms();
}

std::string selection_last_error() {
   return last_error;
}

int selection_last_error_position() {
   return last_error_position;
}

bool is_valid_selection_name(const std::string &name) {
   return coot::selection::is_valid_name(name);
}

int count_atoms_in_selection(const std::string &selection) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) return -1;
   int n = 0;
   for (const auto &item : mask)
      for (bool b : item.second)
         if (b) n++;
   return n;
}

namespace {

   std::string grouped(const std::string &expression) {
      if (expression.find(' ') == std::string::npos) return expression;
      if (expression.front() == '(' && expression.back() == ')') return expression;
      return "(" + expression + ")";
   }

   int store_combination(const std::string &name, const std::string &expression,
                         const coot::selection::atom_mask_t &mask) {
      graphics_info_t::set_named_selection(name, expression, mask);
      return graphics_info_t::named_selections[name].size();
   }

   bool existing_selection(const std::string &name, coot::selection::atom_mask_t &mask, std::string &expression) {
      auto it = graphics_info_t::named_selections.find(name);
      if (it == graphics_info_t::named_selections.end()) {
         last_error = "there is no selection called " + name;
         last_error_position = -1;
         return false;
      }
      mask = graphics_info_t::named_selection_mask(it->second);
      expression = it->second.expression.empty() ? "picked atoms" : it->second.expression;
      return true;
   }

}

int copy_selection(const std::string &from, const std::string &to) {

   if (! coot::selection::is_valid_name(to)) {
      last_error = "'" + to + "' can't be a selection name: it is a keyword or looks like a residue";
      last_error_position = -1;
      return -1;
   }
   auto it = graphics_info_t::named_selections.find(from);
   if (it == graphics_info_t::named_selections.end()) {
      last_error = "there is no selection called " + from;
      last_error_position = -1;
      return -1;
   }
   graphics_info_t::named_selections[to] = it->second;
   set_current_selection(to);
   return graphics_info_t::named_selections[to].size();
}

int add_to_selection(const std::string &name, const std::string &expression) {

   if (! graphics_info_t::named_selections.count(name))
      return select_atoms(name, expression);
   coot::selection::atom_mask_t added;
   if (! selection_mask(expression, added)) return -1;
   coot::selection::atom_mask_t mask;
   std::string old_expression;
   existing_selection(name, mask, old_expression);
   for (auto &item : mask)
      for (std::size_t i=0; i<item.second.size(); i++)
         item.second[i] = item.second[i] || added[item.first][i];
   return store_combination(name, grouped(old_expression) + " plus " + grouped(expression), mask);
}

int remove_from_selection(const std::string &name, const std::string &expression) {

   coot::selection::atom_mask_t mask;
   std::string old_expression;
   if (! existing_selection(name, mask, old_expression)) return -1;
   coot::selection::atom_mask_t removed;
   if (! selection_mask(expression, removed)) return -1;
   for (auto &item : mask)
      for (std::size_t i=0; i<item.second.size(); i++)
         item.second[i] = item.second[i] && ! removed[item.first][i];
   return store_combination(name, grouped(old_expression) + " except " + grouped(expression), mask);
}

int grow_selection(const std::string &name, float distance) {

   coot::selection::atom_mask_t mask;
   std::string old_expression;
   if (! existing_selection(name, mask, old_expression)) return -1;
   std::ostringstream within;
   within << "residues within " << distance << " of " << name;
   coot::selection::atom_mask_t grown;
   if (! selection_mask(within.str(), grown)) return -1;
   std::ostringstream description;
   description << grouped(old_expression) << " grown by " << distance << " \xC3\x85";
   return store_combination(name, description.str(), grown);
}

int invert_selection(const std::string &name) {

   coot::selection::atom_mask_t mask;
   std::string old_expression;
   if (! existing_selection(name, mask, old_expression)) return -1;
   for (auto &item : mask)
      item.second.flip();
   return store_combination(name, "everything except " + grouped(old_expression), mask);
}

int write_selection_to_file(const std::string &selection, const std::string &file_name) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) return -1;
   std::vector<int> models;
   for (const auto &item : mask)
      if (std::find(item.second.begin(), item.second.end(), true) != item.second.end())
         models.push_back(item.first);
   if (models.size() != 1) {
      last_error = models.empty() ? "the selection is empty"
                                  : "the selection spans several models - add 'in model N'";
      last_error_position = -1;
      return -1;
   }
   int imol = models.front();
   std::vector<mmdb::Atom *> atoms = masked_atoms(imol, mask[imol]);
   mmdb::Manager *mol = graphics_info_t::molecules[imol].atom_sel.mol;
   int selhnd = mol->NewSelection();
   for (mmdb::Atom *at : atoms)
      mol->SelectAtom(selhnd, at, mmdb::SKEY_OR);
   mmdb::Manager *mol_out = coot::util::create_mmdbmanager_from_atom_selection(mol, selhnd);
   mol->DeleteSelection(selhnd);
   if (! mol_out) {
      last_error = "couldn't copy the selected atoms";
      last_error_position = -1;
      return -1;
   }
   std::string extension = coot::util::file_name_extension(file_name);
   int status = (extension == ".cif" || extension == ".mmcif") ? mol_out->WriteCIFASCII(file_name.c_str())
                                                               : mol_out->WritePDBASCII(file_name.c_str());
   delete mol_out;
   if (status != 0) {
      last_error = "couldn't write " + file_name;
      last_error_position = -1;
      return -1;
   }
   return atoms.size();
}

void deselect(const std::string &name) {
   graphics_info_t::delete_named_selection(name);
}

void clear_all_selections() {
   graphics_info_t::named_selections.clear();
   graphics_info_t::selection_halos_need_update = true;
   graphics_info_t::graphics_draw();
}

void set_selection_halo_colour(float r, float g, float b) {
   graphics_info_t::selection_halo_colour = glm::vec3(r, g, b);
   graphics_info_t::selection_halos_need_update = true;
   graphics_info_t::graphics_draw();
}

#ifdef USE_PYTHON
PyObject *selection_halo_colour_py() {
   const glm::vec3 &c = graphics_info_t::selection_halo_colour;
   return Py_BuildValue("[fff]", c.r, c.g, c.b);
}
#endif

void set_selection_style(const std::string &style) {
   if (style != "halos" && style != "outline") return;
   graphics_info_t::selection_style = style;
   graphics_info_t::selection_halos_need_update = true;
   graphics_info_t::graphics_draw();
}

std::string selection_style() {
   return graphics_info_t::selection_style;
}

std::string current_selection() {
   return graphics_info_t::current_selection_name;
}

void set_current_selection(const std::string &name) {
   graphics_info_t::current_selection_name = name;
   graphics_info_t::selection_halos_need_update = true;
   graphics_info_t::graphics_draw();
}

void set_selection_pick_mode(int mode) {
   if (mode >= 0 && mode <= 2)
      graphics_info_t::selection_pick_mode = mode;
}

int get_selection_pick_mode() {
   return graphics_info_t::selection_pick_mode;
}

#ifdef USE_PYTHON

PyObject *selection_names_py() {

   PyObject *r = PyList_New(0);
   for (const auto &item : graphics_info_t::named_selections) {
      PyObject *name = PyUnicode_FromString(item.first.c_str());
      PyList_Append(r, name);
      Py_DECREF(name);
   }
   return r;
}

PyObject *selection_words_py() {

   std::set<std::string> chains, residue_names, ligand_names, atom_names;
   for (int imol=0; imol<graphics_info_t::n_molecules(); imol++) {
      if (! graphics_info_t::molecules[imol].has_model()) continue;
      const atom_selection_container_t &asc = graphics_info_t::molecules[imol].atom_sel;
      for (int i=0; i<asc.n_selected_atoms; i++) {
         mmdb::Atom *at = asc.atom_selection[i];
         mmdb::Residue *r = at->GetResidue();
         if (! r) continue;
         std::string chain_id = at->GetChainID();
         if (! chain_id.empty()) chains.insert(chain_id);
         std::string res_name = r->GetResName();
         residue_names.insert(res_name);
         if (! r->isAminoacid() && ! r->isNucleotide() && ! r->isSolvent())
            ligand_names.insert(res_name);
         std::string name = at->name;
         name.erase(0, name.find_first_not_of(' '));
         name.erase(name.find_last_not_of(' ') + 1);
         atom_names.insert(name);
      }
   }
   auto to_list = [] (const std::set<std::string> &words) {
      PyObject *l = PyList_New(0);
      for (const auto &w : words) {
         PyObject *s = PyUnicode_FromString(w.c_str());
         PyList_Append(l, s);
         Py_DECREF(s);
      }
      return l;
   };
   PyObject *r = PyDict_New();
   for (const auto &item : { std::make_pair("chains", &chains), std::make_pair("residue_names", &residue_names),
                             std::make_pair("ligand_names", &ligand_names), std::make_pair("atom_names", &atom_names) }) {
      PyObject *l = to_list(*item.second);
      PyDict_SetItemString(r, item.first, l);
      Py_DECREF(l);
   }
   return r;
}

PyObject *selection_expression_py(const std::string &name) {

   auto it = graphics_info_t::named_selections.find(name);
   if (it == graphics_info_t::named_selections.end()) {
      Py_RETURN_FALSE;
   }
   return PyUnicode_FromString(it->second.expression.c_str());
}

PyObject *selection_atom_specs_py(const std::string &selection) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) {
      Py_RETURN_FALSE;
   }
   PyObject *r = PyDict_New();
   for (const auto &item : mask) {
      std::vector<mmdb::Atom *> atoms = masked_atoms(item.first, item.second);
      if (atoms.empty()) continue;
      PyObject *specs = PyList_New(atoms.size());
      for (std::size_t i=0; i<atoms.size(); i++) {
         mmdb::Atom *at = atoms[i];
         PyObject *spec = PyList_New(5);
         PyList_SetItem(spec, 0, PyUnicode_FromString(at->GetChainID()));
         PyList_SetItem(spec, 1, PyLong_FromLong(at->GetSeqNum()));
         PyList_SetItem(spec, 2, PyUnicode_FromString(at->GetInsCode()));
         PyList_SetItem(spec, 3, PyUnicode_FromString(at->name));
         PyList_SetItem(spec, 4, PyUnicode_FromString(at->altLoc));
         PyList_SetItem(specs, i, spec);
      }
      PyObject *key = PyLong_FromLong(item.first);
      PyDict_SetItem(r, key, specs);
      Py_DECREF(key);
      Py_DECREF(specs);
   }
   return r;
}

PyObject *selection_residue_specs_py(const std::string &selection) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) {
      Py_RETURN_FALSE;
   }
   PyObject *r = PyDict_New();
   for (const auto &item : mask) {
      std::vector<mmdb::Atom *> atoms = masked_atoms(item.first, item.second);
      if (atoms.empty()) continue;
      PyObject *specs = PyList_New(0);
      mmdb::Residue *previous = nullptr;
      for (mmdb::Atom *at : atoms) {
         mmdb::Residue *residue = at->GetResidue();
         if (residue == previous) continue;
         previous = residue;
         PyObject *spec = PyList_New(3);
         PyList_SetItem(spec, 0, PyUnicode_FromString(at->GetChainID()));
         PyList_SetItem(spec, 1, PyLong_FromLong(at->GetSeqNum()));
         PyList_SetItem(spec, 2, PyUnicode_FromString(at->GetInsCode()));
         PyList_Append(specs, spec);
         Py_DECREF(spec);
      }
      PyObject *key = PyLong_FromLong(item.first);
      PyDict_SetItem(r, key, specs);
      Py_DECREF(key);
      Py_DECREF(specs);
   }
   return r;
}

PyObject *selection_cids_py(const std::string &selection) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) {
      Py_RETURN_FALSE;
   }
   PyObject *r = PyDict_New();
   for (const auto &item : mask) {
      const atom_selection_container_t &asc = graphics_info_t::molecules[item.first].atom_sel;
      std::vector<std::string> cids = coot::selection::mask_to_cids(asc.atom_selection, asc.n_selected_atoms,
                                                                     item.second);
      if (cids.empty()) continue;
      PyObject *cid_list = PyList_New(cids.size());
      for (std::size_t i=0; i<cids.size(); i++)
         PyList_SetItem(cid_list, i, PyUnicode_FromString(cids[i].c_str()));
      PyObject *key = PyLong_FromLong(item.first);
      PyDict_SetItem(r, key, cid_list);
      Py_DECREF(key);
      Py_DECREF(cid_list);
   }
   return r;
}

PyObject *selection_centre_and_extent_py(const std::string &selection) {

   coot::selection::atom_mask_t mask;
   if (! selection_mask(selection, mask)) {
      Py_RETURN_FALSE;
   }
   double lo[3] = { 1e30, 1e30, 1e30 };
   double hi[3] = { -1e30, -1e30, -1e30 };
   int n = 0;
   for (const auto &item : mask)
      for (mmdb::Atom *at : masked_atoms(item.first, item.second)) {
         double xyz[3] = { at->x, at->y, at->z };
         for (int k=0; k<3; k++) {
            lo[k] = std::min(lo[k], xyz[k]);
            hi[k] = std::max(hi[k], xyz[k]);
         }
         n++;
      }
   if (n == 0) {
      Py_RETURN_FALSE;
   }
   double extent = std::sqrt((hi[0]-lo[0])*(hi[0]-lo[0]) + (hi[1]-lo[1])*(hi[1]-lo[1]) + (hi[2]-lo[2])*(hi[2]-lo[2]));
   PyObject *r = PyList_New(4);
   for (int k=0; k<3; k++)
      PyList_SetItem(r, k, PyFloat_FromDouble(0.5 * (lo[k] + hi[k])));
   PyList_SetItem(r, 3, PyFloat_FromDouble(extent));
   return r;
}

#endif // USE_PYTHON
