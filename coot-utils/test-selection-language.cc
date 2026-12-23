/*
 * coot-utils/test-selection-language.cc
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

#include <cctype>
#include <iostream>
#include <set>
#include <string.h>

#include "selection-language.hh"

namespace {

   int n_failures = 0;

   void check(bool ok, const std::string &what) {
      if (!ok) {
         std::cout << "FAIL: " << what << std::endl;
         n_failures++;
      }
   }

   struct atom_def_t {
      const char *name;
      const char *element;
      float x, y, z;
   };

   mmdb::Residue *add_residue(mmdb::Chain *chain, const char *res_name, int resno,
                              const std::vector<atom_def_t> &atoms, bool het,
                              float b_factor = 20.0f, float occupancy = 1.0f) {
      mmdb::Residue *residue = new mmdb::Residue;
      residue->SetResID(res_name, resno, "");
      chain->AddResidue(residue);
      for (const auto &def : atoms) {
         mmdb::Atom *at = new mmdb::Atom;
         at->SetAtomName(def.name);
         at->SetElementName(def.element);
         at->SetCoordinates(def.x, def.y, def.z, occupancy, b_factor);
         at->Het = het;
         residue->AddAtom(at);
      }
      return residue;
   }

   std::vector<atom_def_t> amino_acid(const std::string &type, float x) {
      std::vector<atom_def_t> atoms = {
         {" N  ", "N", x - 1.0f, 0.0f, 0.0f}, {" CA ", "C", x, 0.0f, 0.0f},
         {" C  ", "C", x + 1.0f, 0.0f, 0.0f}, {" O  ", "O", x + 1.0f, 1.0f, 0.0f} };
      if (type != "GLY") atoms.push_back({" CB ", "C", x, -1.5f, 0.0f});
      if (type == "SER") atoms.push_back({" OG ", "O", x, -3.0f, 0.0f});
      return atoms;
   }

   struct molecule_t {
      mmdb::Manager *mol;
      mmdb::PPAtom atoms;
      int n_atoms;
      mmdb::Residue *gly;
   };

   molecule_t make_molecule_0() {
      molecule_t m;
      m.mol = new mmdb::Manager;
      mmdb::Model *model = new mmdb::Model;
      m.mol->AddModel(model);
      mmdb::Chain *chain_a = new mmdb::Chain;
      chain_a->SetChainID("A");
      model->AddChain(chain_a);
      add_residue(chain_a, "ALA", 1, amino_acid("ALA", 3.8f), false);
      m.gly = add_residue(chain_a, "GLY", 2, amino_acid("GLY", 7.6f), false, 60.0f);
      add_residue(chain_a, "SER", 3, amino_acid("SER", 11.4f), false);
      add_residue(chain_a, "LIG", 101, {{" C1 ", "C", 11.4f, 4.0f, 0.0f}, {" C2 ", "C", 12.4f, 4.0f, 0.0f},
                                         {" O1 ", "O", 13.4f, 4.0f, 0.0f}}, true, 20.0f, 0.5f);
      add_residue(chain_a, "ZN", 201, {{"ZN  ", "ZN", 30.0f, 30.0f, 30.0f}}, true);
      mmdb::Chain *chain_w = new mmdb::Chain;
      chain_w->SetChainID("W");
      model->AddChain(chain_w);
      add_residue(chain_w, "HOH", 301, {{" O  ", "O", 11.4f, 7.0f, 0.0f}}, true);
      add_residue(chain_w, "HOH", 302, {{" O  ", "O", 50.0f, 50.0f, 50.0f}}, true);
      m.mol->FinishStructEdit();
      int selhnd = m.mol->NewSelection();
      m.mol->SelectAtoms(selhnd, 0, "*", mmdb::ANY_RES, "*", mmdb::ANY_RES, "*", "*", "*", "*", "*");
      m.mol->GetSelIndex(selhnd, m.atoms, m.n_atoms);
      return m;
   }

   molecule_t make_molecule_1() {
      molecule_t m;
      m.mol = new mmdb::Manager;
      mmdb::Model *model = new mmdb::Model;
      m.mol->AddModel(model);
      mmdb::Chain *chain_b = new mmdb::Chain;
      chain_b->SetChainID("B");
      model->AddChain(chain_b);
      add_residue(chain_b, "ALA", 1, amino_acid("ALA", 100.0f), false);
      m.mol->FinishStructEdit();
      int selhnd = m.mol->NewSelection();
      m.mol->SelectAtoms(selhnd, 0, "*", mmdb::ANY_RES, "*", mmdb::ANY_RES, "*", "*", "*", "*", "*");
      m.mol->GetSelIndex(selhnd, m.atoms, m.n_atoms);
      m.gly = nullptr;
      return m;
   }

   molecule_t make_hetero_molecule() {
      molecule_t m;
      m.mol = new mmdb::Manager;
      mmdb::Model *model = new mmdb::Model;
      m.mol->AddModel(model);
      mmdb::Chain *chain_g = new mmdb::Chain;
      chain_g->SetChainID("G");
      model->AddChain(chain_g);
      add_residue(chain_g, "ASN", 1, amino_acid("ASN", 0.0f), false);
      add_residue(chain_g, "NAG", 2, {{" C1 ", "C", 3.0f, 0.0f, 0.0f}, {" C2 ", "C", 4.0f, 0.0f, 0.0f},
                                       {" O5 ", "O", 5.0f, 0.0f, 0.0f}}, true);
      add_residue(chain_g, "BMA", 3, {{" C1 ", "C", 7.0f, 0.0f, 0.0f}, {" O5 ", "O", 8.0f, 0.0f, 0.0f}}, true);
      add_residue(chain_g, "FES", 4, {{"FE1 ", "FE", 20.0f, 0.0f, 0.0f}, {"FE2 ", "FE", 22.0f, 0.0f, 0.0f},
                                       {" S1 ", "S", 21.0f, 1.0f, 0.0f}, {" S2 ", "S", 21.0f, -1.0f, 0.0f}}, true);
      add_residue(chain_g, "ZN", 5, {{"ZN  ", "ZN", 40.0f, 0.0f, 0.0f}}, true);
      add_residue(chain_g, "CL", 6, {{"CL  ", "CL", 50.0f, 0.0f, 0.0f}}, true);
      add_residue(chain_g, "GOL", 7, {{" C1 ", "C", 60.0f, 0.0f, 0.0f}, {" C2 ", "C", 61.0f, 0.0f, 0.0f},
                                       {" O1 ", "O", 62.0f, 0.0f, 0.0f}}, true);
      add_residue(chain_g, "HOH", 8, {{" O  ", "O", 70.0f, 0.0f, 0.0f}}, true);
      m.mol->FinishStructEdit();
      int selhnd = m.mol->NewSelection();
      m.mol->SelectAtoms(selhnd, 0, "*", mmdb::ANY_RES, "*", mmdb::ANY_RES, "*", "*", "*", "*", "*");
      m.mol->GetSelIndex(selhnd, m.atoms, m.n_atoms);
      m.gly = nullptr;
      return m;
   }

   molecule_t make_alt_conf_molecule() {
      molecule_t m;
      m.mol = new mmdb::Manager;
      mmdb::Model *model = new mmdb::Model;
      m.mol->AddModel(model);
      mmdb::Chain *chain_c = new mmdb::Chain;
      chain_c->SetChainID("C");
      model->AddChain(chain_c);
      mmdb::Residue *residue = add_residue(chain_c, "SER", 1, {{" N  ", "N", 0.0f, 0.0f, 0.0f},
                                                               {" CA ", "C", 1.0f, 0.0f, 0.0f}}, false);
      for (const char *alt : {"A", "B"})
         for (const atom_def_t &def : std::vector<atom_def_t>{{" CB ", "C", 1.0f, -1.5f, 0.0f}, {" OG ", "O", 1.0f, -3.0f, 0.0f}}) {
            mmdb::Atom *at = new mmdb::Atom;
            at->SetAtomName(def.name);
            at->SetElementName(def.element);
            at->SetCoordinates(def.x, def.y, def.z, 0.5f, 20.0f);
            strcpy(at->altLoc, alt);
            residue->AddAtom(at);
         }
      m.mol->FinishStructEdit();
      int selhnd = m.mol->NewSelection();
      m.mol->SelectAtoms(selhnd, 0, "*", mmdb::ANY_RES, "*", mmdb::ANY_RES, "*", "*", "*", "*", "*");
      m.mol->GetSelIndex(selhnd, m.atoms, m.n_atoms);
      m.gly = nullptr;
      return m;
   }

}

int main(int argc, char **argv) {

   mmdb::InitMatType();

   molecule_t m0 = make_molecule_0();
   molecule_t m1 = make_molecule_1();

   coot::selection::context_t context;
   context.molecules.push_back(coot::selection::molecule_atoms_t(0, m0.mol, m0.atoms, m0.n_atoms));
   context.molecules.push_back(coot::selection::molecule_atoms_t(1, m1.mol, m1.atoms, m1.n_atoms));
   context.active_imol = 0;
   context.active_residue = m0.gly;
   context.current_selection = "site";
   context.named_selection = [&context] (const std::string &name, coot::selection::atom_mask_t &mask) {
      if (name != "site") return false;
      mask = coot::selection::select("ligand", context).mask;
      return true;
   };

   auto stopped_at_synonym = [] (const std::string &expression, int position) {
      if (position < 0 || position >= static_cast<int>(expression.size())) return false;
      std::vector<std::string> words;
      std::string word;
      for (char c : expression.substr(position) + " ") {
         if (std::isalnum(static_cast<unsigned char>(c)) || c == '.' || c == '-') {
            word += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
         } else {
            if (!word.empty()) words.push_back(word);
            word.clear();
            if (c != ' ') break;
         }
      }
      std::string phrase;
      for (std::size_t n = 0; n < 3 && n < words.size(); n++) {
         phrase += (n ? " " : "") + words[n];
         if (coot::selection::synonyms().count(phrase)) return true;
      }
      return false;
   };

   auto select_checked = [&stopped_at_synonym] (const std::string &expression, const coot::selection::context_t &ctx) {
      coot::selection::result_t r = coot::selection::select(expression, ctx);
      if (r.success || !stopped_at_synonym(expression, r.error_position)) return r;
      coot::selection::context_t with_synonyms = ctx;
      with_synonyms.use_synonyms = true;
      return coot::selection::select(expression, with_synonyms);
   };

   auto count = [&context, &select_checked] (const std::string &expression) {
      coot::selection::result_t r = select_checked(expression, context);
      if (!r.success) {
         std::cout << "  '" << expression << "' failed: " << r.error_message << std::endl;
         return -1;
      }
      return static_cast<int>(r.n_selected_atoms());
   };

   context.residue_property = [&m0] (const std::string &property, int imol, std::set<mmdb::Residue *> &residues,
                                     std::string &error) {
      if (property == "poorly fitting residues") {
         error = "poorly fitting residues need a refinement map";
         return false;
      }
      if (property == "Ramachandran outliers" && imol == 0)
         residues.insert(m0.gly);
      return true;
   };

   std::vector<std::pair<std::string, int> > expected_counts = {
      {"everything", 26}, {"nothing", 0}, {"all", 26}, {"none", 0},
      {"chain A", 19}, {"chain a", 19}, {"chain W", 2}, {"chains A and W", 21}, {"chain A, W", 21},
      {"chain A and chain W", 21}, {"everything", 26},
      {"residues 1 to 2", 14}, {"residues 1, 3", 16}, {"residues 1 and 3", 16}, {"residue 2", 4},
      {"A1 and A2", 9}, {"A1, A2 and A3", 15}, {"A1 to A3", 15}, {"A1 to 2", 9}, {"residue A2", 4},
      {"histidines", 0}, {"serines", 6}, {"glycine", 4}, {"GLY residues", 4}, {"residues named GLY", 4},
      {"HOH", 2}, {"ZN", 1},
      {"sulfur atoms", 0}, {"oxygen atoms", 8}, {"oxygen", 8}, {"element O", 8}, {"zinc", 1},
      {"CA atoms", 4}, {"atoms named CA and CB", 7},
      {"B-factor above 50", 4}, {"b-factor > 50", 4}, {"B factor over 50", 4}, {"occupancy below 1", 3},
      {"B-factor between 10 and 30", 22}, {"occupancy at least 1", 23},
      {"protein", 20}, {"polymer", 20}, {"nucleic acid", 0}, {"ligands", 3}, {"the ligand", 3},
      {"waters", 2}, {"ions", 1}, {"hetatm", 6}, {"hydrogens", 0},
      {"side chains", 4}, {"main chain", 16}, {"backbone", 16},
      {"waters near the ligand", 1}, {"residues near the ligand", 11}, {"residues close to the ligand", 11},
      {"residues within 3.5 of the ligand", 10}, {"residues within 3.5 \xC3\x85 of ligand", 10},
      {"residues within 3.5A of ligand", 10}, {"residues within 3.5 A of ligand", 10},
      {"residues that are near the ligand", 11},
      {"chains containing ZN", 19}, {"chains containing zinc", 19}, {"residues containing oxygen", 25},
      {"protein without hydrogens", 20}, {"everything except waters and ions", 23},
      {"protein but not chain B", 15}, {"protein and chain A and chain B", 20},
      {"chain A side chains", 3}, {"serines in chain A", 6}, {"side chains of residues 1 to 3", 4},
      {"N-terminus of chain A", 5}, {"C-terminus", 11}, {"N-termini", 10}, {"alternate conformations", 0},
      {"Ramachandran outliers", 4}, {"Ramachandran outliers near the ligand", 4},
      {"Ramachandran outliers in chain B", 0}, {"this residue", 4}, {"here", 4},
      {"site", 3}, {"site or ions", 4}, {"selection", 3}, {"the selection", 3}, {"current selection or ions", 4}, {"active or A1", 9},
      {"protein water", 0}, {"residues near the ligand in chain W", 1}, {"residues near (the ligand in chain W)", 0},
      {"residues near side chains of A3", 10}, {"residues with B-factor above 50 in chain A", 4},
      {"c. A+W", 21}, {"resi 1-2", 14}, {"resi 1+3", 16}, {"resi 1:2", 14}, {"resn GLY+SER", 10},
      {"name CA", 4}, {"name C*", 13}, {"elem O", 8}, {"alt A", 0}, {"b > 50", 4}, {"b>=60", 4},
      {"q < 1", 3}, {"q = 1", 23}, {"model 1", 5}, {"model 0+1", 26}, {"models 0 and 1", 26},
      {"A1", 5}, {"a2", 4}, {"A/3/CB", 1}, {"A/1-2", 9}, {"//A/1-2", 9}, {"/0/A/1", 5}, {"/1/B/1", 5},
      {"/1/A/1", 0}, {"/0", 21}, {"A 3", 6}, {"A 1-2", 9}, {"A 1 to 2", 9},
      {"chain A and not protein", 4}, {"protein or water", 22}, {"not protein and chain A", 4},
      {"protein and (chain A or solvent)", 15}, {"!protein & chain A", 4}, {"protein | water", 22},
      {"byres name OG", 6}, {"br. name OG", 6}, {"bychain name OG", 19},
      {"solvent within 3.5 of ligand", 1}, {"waters within 3.5 of ligand", 1}, {"ligand around 3.5", 2}, {"byres ligand around 3.5", 7},
      {"ligand expand 3.5", 5}, {"protein within 3.5 of not protein", 1},
      {"residue 1 and residue 3 in model 0", 11}, {"residues 1 and 3 from model 0", 11},
      {"glycines and serines in chain A", 10}, {"everything except A1 and A2 in model 0", 17},
      {"chain A and side chains in model 0", 3}, {"1 3", 16}
   };
   for (const auto &item : expected_counts) {
      int n = count(item.first);
      check(n == item.second, "'" + item.first + "' selected " + std::to_string(n) +
            ", expected " + std::to_string(item.second));
   }
   check(count("helices") >= 0 && count("strands") >= 0 && count("loops") >= 0, "secondary structure selects");

   std::vector<std::pair<std::string, std::string> > expected_errors = {
      {"", "empty selection"},
      {"protein and", "expected a selection after 'and'"},
      {"foo", "unknown keyword or selection 'foo'"},
      {"(protein", "expected ')'"},
      {"protein)", "unmatched ')'"},
      {"b is 50", "expected a comparison like 'above 60' after 'b'"},
      {"B-factor 50 and protein", "expected a comparison like 'above 60' after 'B-factor'"},
      {"within 5 of ligand", "unexpected 'within'"},
      {"resi x", "expected residue numbers like 45, 40 to 50 or 40-50"},
      {"ligand around", "expected a selection after 'around'"},
      {"protein within 5 ligand", "expected 'of' after 'within 5'"},
      {"A1 to B3", "a range needs two residues in the same chain, like A40 to A50"},
      {"poorly fitting residues", "poorly fitting residues need a refinement map"},
      {"residues", "'residues' on its own would be everything - say which, e.g. 'residues 40 to 50' or 'residues near the ligand', or write 'everything'"},
      {"chain", "'chain' on its own would be everything - say which, e.g. 'chain A' or 'chains containing HEM', or write 'everything'"},
      {"residues 99999999999", "'99999999999' is too large a number"},
      {"/99999999999/A/1", "'99999999999' is too large a number"},
      {"model 99999999999", "'99999999999' is too large a number"},
      {"waters within 10000000000000000000000000000000000000000 of A45", "'10000000000000000000000000000000000000000' is too large a number"},
      {"b above 10000000000000000000000000000000000000000", "'10000000000000000000000000000000000000000' is too large a number"},
      {"all atoms", "'atoms' on its own would be everything - say which, e.g. 'CA atoms' or 'atoms near the ligand', or write 'everything'"}
   };
   for (const auto &item : expected_errors) {
      coot::selection::result_t r = select_checked(item.first, context);
      check(!r.success && r.error_message == item.second,
            "'" + item.first + "' gave error '" + r.error_message + "', expected '" + item.second + "'");
   }

   coot::selection::result_t foo_error = select_checked("protein foo", context);
   check(foo_error.error_position == 8, "error position for 'protein foo' is " +
         std::to_string(foo_error.error_position));

   check(coot::selection::is_valid_name("site"), "'site' is a valid name");
   check(coot::selection::is_valid_name("my_site"), "'my_site' is a valid name");
   check(!coot::selection::is_valid_name("A45"), "'A45' looks like a residue");
   check(!coot::selection::is_valid_name("s1"), "'s1' looks like a residue");
   check(!coot::selection::is_valid_name("chain"), "'chain' is a keyword");
   check(!coot::selection::is_valid_name("1abc"), "'1abc' starts with a digit");
   check(!coot::selection::is_valid_name("zinc"), "'zinc' is an element");
   check(!coot::selection::is_valid_name("histidines"), "'histidines' is a residue type");
   check(!coot::selection::is_valid_name("waters"), "'waters' is a keyword");

   auto cids_for = [&] (const std::string &expression) {
      coot::selection::result_t r = select_checked(expression, context);
      return coot::selection::mask_to_cids(m0.atoms, m0.n_atoms, r.mask[0]);
   };
   auto joined = [] (const std::vector<std::string> &cids) {
      std::string s;
      for (const auto &cid : cids) s += (s.empty() ? "" : " ") + cid;
      return s;
   };
   std::vector<std::pair<std::string, std::string> > expected_cids = {
      {"chain A and resi 1-2", "//A/1-2"},
      {"resi 1 and name CA+CB", "//A/1/CA,CB"},
      {"chain A and resi 1+3", "//A/1 //A/3"},
      {"name CA", "//A/1-3/CA"},
      {"name CA or resi 3", "//A/1-2/CA //A/3"},
      {"name CA+CB", "//A/1/CA,CB //A/2/CA //A/3/CA,CB"},
      {"ligand or solvent", "//A/101 //W/301-302"},
      {"none", ""}
   };
   for (const auto &item : expected_cids) {
      std::string got = joined(cids_for(item.first));
      check(got == item.second, "CIDs for '" + item.first + "' are '" + got + "', expected '" + item.second + "'");
   }

   for (const std::string expression : {"byres ligand around 3.5", "name CA or ligand", "sidechain", "name CA", "bb. or ligand"}) {
      coot::selection::result_t r = select_checked(expression, context);
      std::string union_expression;
      for (const auto &cid : coot::selection::mask_to_cids(m0.atoms, m0.n_atoms, r.mask[0]))
         union_expression += (union_expression.empty() ? "" : " or ") + std::string("/0") + cid.substr(1);
      coot::selection::result_t back = select_checked(union_expression, context);
      check(back.mask[0] == r.mask[0], "CIDs for '" + expression + "' select the same atoms");
   }

   molecule_t alt = make_alt_conf_molecule();
   coot::selection::context_t alt_context;
   alt_context.molecules.push_back(coot::selection::molecule_atoms_t(0, alt.mol, alt.atoms, alt.n_atoms));
   std::vector<std::pair<std::string, std::string> > expected_alt_cids = {
      {"name CB", "//C/1/CB:A,B"}, {"side chains", "//C/1/CB,OG:A,B"},
      {"name CA or alt A", "//C/1/CA //C/1/CB,OG:A"}, {"alt B and name OG", "//C/1/OG:B"},
      {"everything", "//C/1"}
   };
   for (const auto &item : expected_alt_cids) {
      coot::selection::result_t r = select_checked(item.first, alt_context);
      std::vector<std::string> cids = coot::selection::mask_to_cids(alt.atoms, alt.n_atoms, r.mask[0]);
      std::string got = joined(cids);
      check(got == item.second, "alt conf CIDs for '" + item.first + "' are '" + got + "', expected '" + item.second + "'");
      std::string union_expression;
      for (const auto &cid : cids)
         union_expression += (union_expression.empty() ? "" : " or ") + std::string("/0") + cid.substr(1);
      coot::selection::result_t back = select_checked(union_expression, alt_context);
      check(back.success && back.mask[0] == r.mask[0], "alt conf CIDs for '" + item.first + "' select the same atoms");
   }

   molecule_t hetero = make_hetero_molecule();
   coot::selection::context_t hetero_context;
   hetero_context.molecules.push_back(coot::selection::molecule_atoms_t(0, hetero.mol, hetero.atoms, hetero.n_atoms));
   std::vector<std::pair<std::string, int> > expected_hetero_counts = {
      {"everything", 20}, {"carbohydrates", 5}, {"carbohydrate", 5}, {"sugars", 5}, {"glycans", 5},
      {"metals", 3}, {"metal", 3}, {"ions", 2}, {"ligands", 7}, {"the ligand", 7}, {"waters", 1},
      {"protein", 5}, {"residues containing metals", 5}, {"ligands except metals", 5},
      {"everything except (protein or carbohydrates or ligands or ions or waters)", 0}
   };
   for (const auto &item : expected_hetero_counts) {
      coot::selection::result_t r = select_checked(item.first, hetero_context);
      int n = r.success ? static_cast<int>(r.n_selected_atoms()) : -1;
      if (!r.success)
         std::cout << "  '" << item.first << "' failed: " << r.error_message << std::endl;
      check(n == item.second, "'" + item.first + "' selects " + std::to_string(n) + " atoms, expected "
            + std::to_string(item.second));
   }

   if (n_failures == 0)
      std::cout << "PASS: test-selection-language" << std::endl;
   return n_failures == 0 ? 0 : 1;
}
