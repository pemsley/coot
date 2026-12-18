/*
 * src/named-selection.hh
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

#ifndef NAMED_SELECTION_HH
#define NAMED_SELECTION_HH

#include <map>
#include <set>
#include <string>
#include <tuple>

#include <mmdb2/mmdb_manager.h>

namespace coot {

   class named_selection_t {
   public:
      typedef std::tuple<int, std::string, int, std::string, std::string, std::string> atom_key_t;
      std::string expression;
      std::map<int, std::set<atom_key_t> > atoms;
      static atom_key_t key(mmdb::Atom *at) {
         return atom_key_t(at->GetModelNum(), at->GetChainID(), at->GetSeqNum(), at->GetInsCode(), at->name, at->altLoc);
      }
      void mark_edited() {
         const std::string edited = " (edited)";
         if (! expression.empty() && (expression.size() < edited.size() ||
                                      expression.compare(expression.size() - edited.size(), edited.size(), edited) != 0))
            expression += edited;
      }
      unsigned int size() const {
         unsigned int n = 0;
         for (const auto &item : atoms)
            n += item.second.size();
         return n;
      }
   };

}

#endif // NAMED_SELECTION_HH
