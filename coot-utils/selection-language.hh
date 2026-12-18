/*
 * coot-utils/selection-language.hh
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

#ifndef COOT_SELECTION_LANGUAGE_HH
#define COOT_SELECTION_LANGUAGE_HH

#include <string>
#include <vector>
#include <map>
#include <set>
#include <functional>

#include <mmdb2/mmdb_manager.h>

namespace coot {

   namespace selection {

      // PyMOL-style selection algebra mixed with CIDs (A45, A/45, //A/40-50/CA, /0/A/45),
      // where the model field of a CID is the Coot molecule number.

      class molecule_atoms_t {
      public:
         int imol;
         mmdb::Manager *mol;
         mmdb::PPAtom atoms;
         int n_atoms;
         molecule_atoms_t(int imol_in, mmdb::Manager *mol_in, mmdb::PPAtom atoms_in, int n_atoms_in) :
            imol(imol_in), mol(mol_in), atoms(atoms_in), n_atoms(n_atoms_in) {}
      };

      typedef std::map<int, std::vector<bool> > atom_mask_t;

      class context_t {
      public:
         std::vector<molecule_atoms_t> molecules;
         std::function<bool(const std::string &name, atom_mask_t &mask)> named_selection;
         std::function<bool(const std::string &property, int imol, std::set<mmdb::Residue *> &residues,
                            std::string &error)> residue_property;
         std::string current_selection;
         int active_imol;
         mmdb::Residue *active_residue;
         bool use_synonyms;
         context_t() : active_imol(-1), active_residue(nullptr), use_synonyms(false) {}
      };

      class result_t {
      public:
         bool success;
         atom_mask_t mask;
         std::string error_message;
         int error_position;
         result_t() : success(false), error_position(-1) {}
         unsigned int n_selected_atoms() const;
      };

      result_t select(const std::string &expression, const context_t &context);

      bool is_valid_name(const std::string &name);

      // Words and phrases accepted only when context_t::use_synonyms is set.
      const std::set<std::string> &synonyms();

      std::vector<std::string> mask_to_cids(mmdb::PPAtom atoms, int n_atoms, const std::vector<bool> &mask);

   }
}

#endif // COOT_SELECTION_LANGUAGE_HH
