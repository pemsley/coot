/*
 * coot-utils/selection-language.cc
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

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <regex>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "selection-language.hh"

namespace {

   struct token_t {
      std::string text;
      int position;
   };

   struct selection_error {
      std::string message;
      int position;
   };

   int to_int(const std::string &text) {
      try {
         return std::stoi(text);
      }
      catch (const std::out_of_range &) {
         throw selection_error{"'" + text + "' is too large a number", -1};
      }
   }

   float to_float(const std::string &text) {
      try {
         return std::stof(text);
      }
      catch (const std::out_of_range &) {
         throw selection_error{"'" + text + "' is too large a number", -1};
      }
   }

   bool is_operator_char(char c) {
      return c == '(' || c == ')' || c == '&' || c == '|' || c == '!' || c == '<' || c == '>' || c == '=' || c == ',';
   }

   bool is_separating_comma(const std::string &s, std::size_t i) {
      return s[i] == ',' && (i + 1 == s.size() || std::isspace(static_cast<unsigned char>(s[i+1])) ||
                             i == 0 || std::isspace(static_cast<unsigned char>(s[i-1])));
   }

   bool is_filler(const std::string &word) {
      static const std::set<std::string> fillers = { "the", "an", "that", "which", "are", "is" };
      std::string w = word;
      for (auto &c : w) c = std::tolower(static_cast<unsigned char>(c));
      return fillers.count(w) > 0;
   }

   std::vector<token_t> tokenize(const std::string &s) {
      std::vector<token_t> tokens;
      std::size_t i = 0;
      while (i < s.size()) {
         char c = s[i];
         if (std::isspace(static_cast<unsigned char>(c))) {
            i++;
            continue;
         }
         if ((c == '<' || c == '>' || c == '!' || c == '=') && i + 1 < s.size() && s[i+1] == '=') {
            tokens.push_back({s.substr(i, 2), static_cast<int>(i)});
            i += 2;
            continue;
         }
         if (is_operator_char(c) && (c != ',' || is_separating_comma(s, i))) {
            tokens.push_back({std::string(1, c), static_cast<int>(i)});
            i++;
            continue;
         }
         std::size_t start = i;
         while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i])) &&
                (!is_operator_char(s[i]) || (s[i] == ',' && !is_separating_comma(s, i))))
            i++;
         std::string word = s.substr(start, i - start);
         if (!is_filler(word))
            tokens.push_back({word, static_cast<int>(start)});
      }
      return tokens;
   }

   std::string lower(const std::string &s) {
      std::string r = s;
      for (auto &c : r) c = std::tolower(static_cast<unsigned char>(c));
      return r;
   }

   std::string upper(const std::string &s) {
      std::string r = s;
      for (auto &c : r) c = std::toupper(static_cast<unsigned char>(c));
      return r;
   }

   std::string trimmed(const char *s) {
      std::string r = s ? s : "";
      std::size_t b = r.find_first_not_of(' ');
      if (b == std::string::npos) return "";
      std::size_t e = r.find_last_not_of(' ');
      return r.substr(b, e - b + 1);
   }

   bool glob_match(const std::string &pattern, const std::string &text) {
      std::size_t p = 0, t = 0, star = std::string::npos, mark = 0;
      while (t < text.size()) {
         if (p < pattern.size() && (pattern[p] == '?' ||
                                    std::tolower(static_cast<unsigned char>(pattern[p])) ==
                                    std::tolower(static_cast<unsigned char>(text[t])))) {
            p++;
            t++;
         } else if (p < pattern.size() && pattern[p] == '*') {
            star = p++;
            mark = t;
         } else if (star != std::string::npos) {
            p = star + 1;
            t = ++mark;
         } else {
            return false;
         }
      }
      while (p < pattern.size() && pattern[p] == '*') p++;
      return p == pattern.size();
   }

   bool matches_any(const std::vector<std::string> &patterns, const std::string &text) {
      for (const auto &pattern : patterns)
         if (glob_match(pattern, text))
            return true;
      return false;
   }

   std::vector<std::string> split_plus(const std::string &s) {
      std::vector<std::string> parts;
      std::size_t start = 0;
      while (true) {
         std::size_t plus = s.find_first_of("+,", start);
         std::string part = s.substr(start, plus == std::string::npos ? std::string::npos : plus - start);
         if (!part.empty()) parts.push_back(part);
         if (plus == std::string::npos) break;
         start = plus + 1;
      }
      return parts;
   }

   const std::set<std::string> &keywords() {
      static const std::set<std::string> words = {
         "all", "everything", "anything", "none", "nothing", "atom", "atoms", "residue", "residues",
         "chain", "chains", "model", "models", "named", "called", "type", "types", "element", "elements",
         "water", "waters", "solvent", "ligand", "ligands", "organic", "ion", "ions", "metal", "metals",
         "carbohydrate", "carbohydrates", "sugar", "sugars", "glycan", "glycans",
         "protein", "proteins", "polymer", "nucleic", "acid", "acids", "dna", "rna", "hetatm", "het",
         "hydrogen", "hydrogens", "backbone", "mainchain", "main", "side", "sidechain", "sidechains",
         "active", "this", "here", "helix", "helices", "helical", "strand", "strands", "sheet", "sheets",
         "beta", "loop", "loops", "coil", "n-terminus", "n-termini", "c-terminus", "c-termini",
         "n-terminal", "c-terminal", "terminus", "termini", "alternate", "alternative", "alt", "altconf",
         "altconfs", "confs", "conf", "conformations", "conformers", "ramachandran", "rama", "rotamer",
         "rotamers", "outlier", "outliers", "bad", "clash", "clashes", "clashing", "poor", "poorly",
         "fitting", "fitted", "fit", "density", "missing", "incomplete", "on", "screen", "visible",
         "b-factor", "b-factors", "bfactor", "bfactors", "factor", "factors", "temperature", "occupancy",
         "occupancies", "above", "over", "below", "under", "greater", "more", "less", "lower", "higher",
         "than", "least", "most", "between", "and", "or", "not", "plus", "except", "without", "but",
         "excluding", "near", "close", "next", "to", "around", "within", "of", "in", "from", "with",
         "containing", "contain", "contains", "expand", "the", "an", "that", "which", "are", "is",
         "resi", "resid", "resn", "name", "elem", "b", "q", "byres", "bychain", "sc.", "bb.", "h.",
         "sol.", "org.", "c.", "i.", "r.", "n.", "e.", "m.", "a.", "x.", "br.", "bc.", "selection", "current" };
      return words;
   }

   const std::map<std::string, std::string> &element_words() {
      static const std::map<std::string, std::string> words = {
         {"carbon", "C"}, {"nitrogen", "N"}, {"oxygen", "O"}, {"sulfur", "S"}, {"sulphur", "S"},
         {"phosphorus", "P"}, {"selenium", "SE"}, {"zinc", "ZN"}, {"iron", "FE"}, {"magnesium", "MG"},
         {"calcium", "CA"}, {"sodium", "NA"}, {"potassium", "K"}, {"chlorine", "CL"}, {"chloride", "CL"},
         {"manganese", "MN"}, {"copper", "CU"}, {"nickel", "NI"}, {"cobalt", "CO"}, {"iodine", "I"},
         {"bromine", "BR"}, {"fluorine", "F"}, {"cadmium", "CD"}, {"mercury", "HG"} };
      return words;
   }

   const std::map<std::string, std::string> &amino_acid_words() {
      static const std::map<std::string, std::string> words = {
         {"alanine", "ALA"}, {"arginine", "ARG"}, {"asparagine", "ASN"}, {"aspartate", "ASP"},
         {"cysteine", "CYS"}, {"glutamine", "GLN"}, {"glutamate", "GLU"}, {"glycine", "GLY"},
         {"histidine", "HIS"}, {"isoleucine", "ILE"}, {"leucine", "LEU"}, {"lysine", "LYS"},
         {"methionine", "MET"}, {"phenylalanine", "PHE"}, {"proline", "PRO"}, {"serine", "SER"},
         {"threonine", "THR"}, {"tryptophan", "TRP"}, {"tyrosine", "TYR"}, {"valine", "VAL"} };
      return words;
   }

   bool amino_acid_word(const std::string &word, std::string &res_name) {
      std::string w = lower(word);
      auto it = amino_acid_words().find(w);
      if (it == amino_acid_words().end() && !w.empty() && w.back() == 's')
         it = amino_acid_words().find(w.substr(0, w.size() - 1));
      if (it == amino_acid_words().end()) return false;
      res_name = it->second;
      return true;
   }

   bool element_word(const std::string &word, std::string &element) {
      auto it = element_words().find(lower(word));
      if (it == element_words().end()) return false;
      element = it->second;
      return true;
   }

   bool is_standard_residue_name(const std::string &name) {
      static const std::set<std::string> names = {
         "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "MSE",
         "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HOH", "DA", "DC", "DG", "DT" };
      return names.count(name) > 0;
   }

   bool is_protein(mmdb::Residue *r) { return r && r->isAminoacid(); }
   bool is_nucleic(mmdb::Residue *r) { return r && r->isNucleotide(); }
   bool is_polymer(mmdb::Residue *r) { return is_protein(r) || is_nucleic(r); }
   bool is_solvent(mmdb::Residue *r) { return r && r->isSolvent(); }

   bool is_ion(mmdb::Residue *r) {
      if (!r || is_polymer(r) || is_solvent(r)) return false;
      if (r->GetNumberOfAtoms() != 1) return false;
      mmdb::Atom *at = r->GetAtom(0);
      std::string element = upper(trimmed(at->element));
      return element != "C" && element != "H";
   }

   bool is_carbohydrate(mmdb::Residue *r) {
      static const std::set<std::string> names = {
         "NAG", "NDG", "NGA", "A2G", "MAN", "BMA", "GLC", "BGC", "GAL", "GLA", "FUC", "FUL", "XYP",
         "XYS", "SIA", "SLB", "NGC", "NGE", "GCU", "BDP", "IDR", "GCS", "FRU", "SUC", "MAL", "LAT",
         "TRE", "KDO", "RAM", "RHA", "ARA", "AHR", "RIB", "TYV", "MMA" };
      if (!r || is_polymer(r) || is_solvent(r)) return false;
      return names.count(upper(trimmed(r->GetResName()))) > 0;
   }

   bool is_metal(mmdb::Atom *at) {
      static const std::set<std::string> metals = {
         "LI", "BE", "NA", "MG", "AL", "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU",
         "ZN", "GA", "RB", "SR", "Y", "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN",
         "CS", "BA", "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB",
         "LU", "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "HG", "TL", "PB", "BI", "U" };
      mmdb::Residue *r = at->GetResidue();
      if (!r || is_polymer(r) || is_solvent(r)) return false;
      return metals.count(upper(trimmed(at->element))) > 0;
   }

   bool is_ligand(mmdb::Residue *r) {
      return r && !is_polymer(r) && !is_solvent(r) && !is_ion(r) && !is_carbohydrate(r);
   }

   bool is_hydrogen(mmdb::Atom *at) {
      std::string element = upper(trimmed(at->element));
      return element == "H" || element == "D";
   }

   bool is_backbone(mmdb::Atom *at) {
      static const std::set<std::string> protein_names = {
         "N", "CA", "C", "O", "OXT", "H", "HA", "HA2", "HA3", "H1", "H2", "H3" };
      static const std::set<std::string> nucleic_names = {
         "P", "OP1", "OP2", "OP3", "O1P", "O2P", "O3P", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'",
         "C2'", "O2'", "C1'" };
      mmdb::Residue *r = at->GetResidue();
      std::string name = trimmed(at->name);
      if (is_protein(r)) return protein_names.count(name) > 0;
      if (is_nucleic(r)) return nucleic_names.count(name) > 0;
      return false;
   }

   bool looks_like_number(const std::string &s) {
      static const std::regex number("^-?(\\d+\\.?\\d*|\\.\\d+)$");
      return std::regex_match(s, number);
   }

   bool cid_from_word(const std::string &word, std::string &cid, int &imol) {
      static const std::regex short_slash("^([A-Za-z0-9])/(-?\\d.*)$");
      static const std::regex short_joined("^([A-Za-z])(-?\\d+(?:--?\\d+)?)$");
      static const std::regex imol_field("^\\d+$");
      std::smatch m;
      imol = -1;
      if (!word.empty() && word[0] == '/') {
         std::size_t slash = word.find('/', 1);
         std::string model = word.substr(1, slash == std::string::npos ? std::string::npos : slash - 1);
         std::string rest = slash == std::string::npos ? "" : word.substr(slash + 1);
         if (!model.empty() && model != "*") {
            if (!std::regex_match(model, imol_field))
               return false;
            imol = to_int(model);
         }
         cid = rest.empty() ? "/*/*/*/*" : "//" + rest;
         return true;
      }
      if (std::regex_match(word, m, short_slash)) {
         cid = "//" + upper(m.str(1)) + "/" + m.str(2);
         return true;
      }
      if (std::regex_match(word, m, short_joined)) {
         cid = "//" + upper(m.str(1)) + "/" + m.str(2);
         return true;
      }
      return false;
   }

   struct residue_range_t {
      int first;
      int last;
      std::string ins_code;
      bool is_range;
   };

   bool parse_residue_ranges(const std::string &text, std::vector<residue_range_t> &ranges) {
      static const std::regex piece("^(-?\\d+)([A-Za-z]?)(?:[-:](-?\\d+))?$");
      for (const auto &part : split_plus(text)) {
         std::smatch m;
         if (!std::regex_match(part, m, piece)) return false;
         residue_range_t range;
         range.first = to_int(m.str(1));
         range.ins_code = m.str(2);
         range.is_range = m[3].matched;
         range.last = range.is_range ? to_int(m.str(3)) : range.first;
         if (range.last < range.first) std::swap(range.first, range.last);
         ranges.push_back(range);
      }
      return !ranges.empty();
   }

   enum class kind_t { NONE, CHAIN, RESIDUE, RESNAME, ELEMENT, ATOMNAME, MODEL };

   enum class grain_t { ATOM, RESIDUE, CHAIN };

   typedef coot::selection::atom_mask_t mask_t;

   struct operand_t {
      mask_t mask;
      kind_t kind;
      bool qualified;
      mask_t qualifier;
      explicit operand_t(const mask_t &m, kind_t k = kind_t::NONE) : mask(m), kind(k), qualified(false) {}
   };

   class evaluator_t {

      const coot::selection::context_t &context;
      std::vector<token_t> tokens;
      std::size_t pos;
      int end_position;
      std::map<std::string, mask_t> property_cache;
      bool secondary_structure_checked;

      bool at_end() const { return pos >= tokens.size(); }

      std::string peek(std::size_t offset = 0) const {
         return pos + offset < tokens.size() ? lower(tokens[pos + offset].text) : "";
      }

      int position() const { return at_end() ? end_position : tokens[pos].position; }

      [[noreturn]] void fail(const std::string &message) const { throw selection_error{message, position()}; }

      bool allowed(const std::string &word) const {
         return context.use_synonyms || !coot::selection::synonyms().count(word);
      }

      bool accept(std::initializer_list<const char *> words) {
         std::string next = peek();
         for (const char *w : words)
            if (!at_end() && next == w && allowed(next)) {
               pos++;
               return true;
            }
         return false;
      }

      bool accept_phrase(std::initializer_list<const char *> words) {
         std::size_t i = 0;
         std::string phrase;
         for (const char *w : words) {
            if (pos + i >= tokens.size() || peek(i) != w) return false;
            phrase += (i ? " " : "") + std::string(w);
            i++;
         }
         if (!allowed(phrase)) return false;
         pos += i;
         return true;
      }

      std::string take_word(const std::string &after) {
         if (at_end()) fail("expected a value after '" + after + "'");
         const std::string &text = tokens[pos].text;
         if (text.size() == 1 && is_operator_char(text[0])) fail("expected a value after '" + after + "'");
         pos++;
         return text;
      }

      bool is_list_item(std::size_t offset) const {
         if (pos + offset >= tokens.size()) return false;
         const std::string &t = tokens[pos + offset].text;
         if (t.size() == 1 && is_operator_char(t[0])) return false;
         if (keywords().count(lower(t))) return false;
         return t.find('/') == std::string::npos;
      }

      bool is_chain_id(std::size_t offset) const {
         static const std::set<std::string> connectors = {
            "containing", "contain", "contains", "with", "in", "of", "from", "near", "within", "around",
            "and", "or", "plus", "except", "without", "excluding", "but", "on", "visible", "close", "next" };
         if (pos + offset >= tokens.size()) return false;
         const std::string &t = tokens[pos + offset].text;
         if (t.size() == 1 && is_operator_char(t[0])) return false;
         return t.size() <= 4 && t.find('/') == std::string::npos && !connectors.count(lower(t));
      }

      bool is_chain_item(std::size_t offset) const {
         if (!is_chain_id(offset)) return false;
         const std::string &t = tokens[pos + offset].text;
         if (keywords().count(lower(t)) && t.size() > 1) return false;
         std::string translated;
         mask_t m;
         return t.size() <= 4 && !is_standard_residue_name(upper(t)) && !residue_name_present(upper(t)) &&
            !element_word(t, translated) && !amino_acid_word(t, translated) && !named(t, m);
      }

      std::vector<std::string> take_list(const std::string &after, bool chains = false) {
         std::vector<std::string> items = split_plus(take_word(after));
         while ((peek() == "," || peek() == "and" || peek() == "or") && (chains ? is_chain_item(1) : is_list_item(1))) {
            pos++;
            for (const auto &item : split_plus(tokens[pos++].text))
               items.push_back(item);
         }
         return items;
      }

      bool is_number_token(std::size_t offset) const {
         if (pos + offset >= tokens.size()) return false;
         std::vector<residue_range_t> ranges;
         return parse_residue_ranges(tokens[pos + offset].text, ranges);
      }

      float take_distance(const std::string &after) {
         if (at_end()) fail("expected a distance after '" + after + "'");
         std::string text = tokens[pos].text;
         const std::string angstrom = "\xC3\x85";
         if (text.size() > angstrom.size() && text.compare(text.size() - angstrom.size(), angstrom.size(), angstrom) == 0)
            text = text.substr(0, text.size() - angstrom.size());
         else if (text.size() > 1 && (text.back() == 'A' || text.back() == 'a') && looks_like_number(text.substr(0, text.size() - 1)))
            text = text.substr(0, text.size() - 1);
         if (!looks_like_number(text)) fail("expected a distance after '" + after + "'");
         pos++;
         if (!accept({"\xC3\x85", "\xC3\xA5", "angstrom", "angstroms", "ang"}))
            if (peek() == "a" && peek(1) == "of")
               pos++;
         return to_float(text);
      }

      template<class F> mask_t where(F f) const {
         mask_t m;
         for (const auto &ma : context.molecules) {
            std::vector<bool> v(ma.n_atoms, false);
            for (int i=0; i<ma.n_atoms; i++)
               if (ma.atoms[i] && f(ma.imol, ma.atoms[i]))
                  v[i] = true;
            m[ma.imol] = v;
         }
         return m;
      }

      mask_t filled(bool state) const {
         return where([state] (int, mmdb::Atom *) { return state; });
      }

      static void and_with(mask_t &a, const mask_t &b) {
         for (auto &item : a) {
            const std::vector<bool> &other = b.at(item.first);
            for (std::size_t i=0; i<item.second.size(); i++)
               item.second[i] = item.second[i] && other[i];
         }
      }

      static void or_with(mask_t &a, const mask_t &b) {
         for (auto &item : a) {
            const std::vector<bool> &other = b.at(item.first);
            for (std::size_t i=0; i<item.second.size(); i++)
               item.second[i] = item.second[i] || other[i];
         }
      }

      static void subtract(mask_t &a, const mask_t &b) {
         for (auto &item : a) {
            const std::vector<bool> &other = b.at(item.first);
            for (std::size_t i=0; i<item.second.size(); i++)
               item.second[i] = item.second[i] && !other[i];
         }
      }

      static void invert(mask_t &a) {
         for (auto &item : a)
            item.second.flip();
      }

      mask_t near(const mask_t &targets, float distance) const {
         struct point_t { float x, y, z; };
         float cell = std::max(distance, 1.0f);
         auto key = [cell] (float x, float y, float z, int dx, int dy, int dz) {
            long long ix = static_cast<long long>(std::floor(x / cell)) + dx;
            long long iy = static_cast<long long>(std::floor(y / cell)) + dy;
            long long iz = static_cast<long long>(std::floor(z / cell)) + dz;
            return (ix * 73856093LL) ^ (iy * 19349663LL) ^ (iz * 83492791LL);
         };
         std::unordered_map<long long, std::vector<point_t> > grid;
         for (const auto &ma : context.molecules) {
            const std::vector<bool> &v = targets.at(ma.imol);
            for (int i=0; i<ma.n_atoms; i++)
               if (v[i]) {
                  mmdb::Atom *at = ma.atoms[i];
                  grid[key(at->x, at->y, at->z, 0, 0, 0)].push_back({float(at->x), float(at->y), float(at->z)});
               }
         }
         float d2 = distance * distance;
         return where([&] (int, mmdb::Atom *at) {
            for (int dx=-1; dx<=1; dx++)
               for (int dy=-1; dy<=1; dy++)
                  for (int dz=-1; dz<=1; dz++) {
                     auto it = grid.find(key(at->x, at->y, at->z, dx, dy, dz));
                     if (it == grid.end()) continue;
                     for (const auto &p : it->second) {
                        float ddx = at->x - p.x, ddy = at->y - p.y, ddz = at->z - p.z;
                        if (ddx*ddx + ddy*ddy + ddz*ddz <= d2) return true;
                     }
                  }
            return false;
         });
      }

      mask_t by_container(const mask_t &m, bool by_chain) const {
         auto container = [by_chain] (mmdb::Atom *at) {
            mmdb::Residue *r = at->GetResidue();
            return by_chain ? static_cast<void *>(r ? r->GetChain() : nullptr) : static_cast<void *>(r);
         };
         std::set<void *> containers;
         for (const auto &ma : context.molecules) {
            const std::vector<bool> &v = m.at(ma.imol);
            for (int i=0; i<ma.n_atoms; i++)
               if (v[i])
                  containers.insert(container(ma.atoms[i]));
         }
         containers.erase(nullptr);
         return where([&] (int, mmdb::Atom *at) { return containers.count(container(at)) > 0; });
      }

      mask_t by_cid(const std::string &cid, int imol_filter) const {
         mask_t m = filled(false);
         for (const auto &ma : context.molecules) {
            if (imol_filter >= 0 && ma.imol != imol_filter) continue;
            int selhnd = ma.mol->NewSelection();
            int status = ma.mol->Select(selhnd, mmdb::STYPE_ATOM, cid.c_str(), mmdb::SKEY_NEW);
            if (status != 0) {
               ma.mol->DeleteSelection(selhnd);
               fail("'" + cid + "' is not a valid atom selection");
            }
            mmdb::PPAtom selected = nullptr;
            int n_selected = 0;
            ma.mol->GetSelIndex(selhnd, selected, n_selected);
            std::unordered_set<mmdb::Atom *> chosen(selected, selected + n_selected);
            ma.mol->DeleteSelection(selhnd);
            std::vector<bool> &v = m[ma.imol];
            for (int i=0; i<ma.n_atoms; i++)
               if (chosen.count(ma.atoms[i]))
                  v[i] = true;
         }
         return m;
      }

      bool named(const std::string &word, mask_t &m) const {
         mask_t found;
         if (!context.named_selection || !context.named_selection(word, found))
            return false;
         m = filled(false);
         for (auto &item : m) {
            auto it = found.find(item.first);
            if (it != found.end() && it->second.size() == item.second.size())
               item.second = it->second;
         }
         return true;
      }

      mask_t residue_property(const std::string &property) {
         auto it = property_cache.find(property);
         if (it != property_cache.end()) return it->second;
         if (!context.residue_property) fail("selecting " + property + " needs Coot's validation tools");
         std::map<int, std::set<mmdb::Residue *> > residues;
         for (const auto &ma : context.molecules) {
            std::string error;
            if (!context.residue_property(property, ma.imol, residues[ma.imol], error))
               fail(error);
         }
         mask_t m = where([&residues] (int imol, mmdb::Atom *at) { return residues[imol].count(at->GetResidue()) > 0; });
         property_cache[property] = m;
         return m;
      }

      void check_secondary_structure() {
         if (secondary_structure_checked) return;
         secondary_structure_checked = true;
         for (const auto &ma : context.molecules)
            for (int imodel=1; imodel<=ma.mol->GetNumberOfModels(); imodel++) {
               mmdb::Model *model = ma.mol->GetModel(imodel);
               if (!model) continue;
               bool assigned = false;
               for (int ichain=0; ichain<model->GetNumberOfChains() && !assigned; ichain++) {
                  mmdb::Chain *chain = model->GetChain(ichain);
                  for (int ires=0; ires<chain->GetNumberOfResidues(); ires++)
                     if (chain->GetResidue(ires)->SSE != mmdb::SSE_None) {
                        assigned = true;
                        break;
                     }
               }
               if (!assigned)
                  model->CalcSecStructure(true);
            }
      }

      mask_t secondary_structure(bool helix, bool strand) {
         check_secondary_structure();
         return where([helix, strand] (int, mmdb::Atom *at) {
            mmdb::Residue *r = at->GetResidue();
            if (!is_protein(r)) return false;
            bool is_helix = r->SSE == mmdb::SSE_Helix;
            bool is_strand = r->SSE == mmdb::SSE_Strand || r->SSE == mmdb::SSE_Bulge;
            if (helix) return is_helix;
            if (strand) return is_strand;
            return !is_helix && !is_strand;
         });
      }

      mask_t termini(bool n_terminus) const {
         std::set<mmdb::Residue *> ends;
         for (const auto &ma : context.molecules)
            for (int imodel=1; imodel<=ma.mol->GetNumberOfModels(); imodel++) {
               mmdb::Model *model = ma.mol->GetModel(imodel);
               if (!model) continue;
               for (int ichain=0; ichain<model->GetNumberOfChains(); ichain++) {
                  mmdb::Chain *chain = model->GetChain(ichain);
                  std::vector<mmdb::Residue *> polymer;
                  for (int ires=0; ires<chain->GetNumberOfResidues(); ires++)
                     if (is_polymer(chain->GetResidue(ires)))
                        polymer.push_back(chain->GetResidue(ires));
                  if (!polymer.empty())
                     ends.insert(n_terminus ? polymer.front() : polymer.back());
               }
            }
         return where([&ends] (int, mmdb::Atom *at) { return ends.count(at->GetResidue()) > 0; });
      }

      operand_t compare(const std::string &what, bool b_factor) {
         enum { LT, GT, LE, GE, EQ, NE, BETWEEN } op;
         float low = 0.0f;
         if (accept({"<"}) || accept({"below", "under"}) || accept_phrase({"less", "than"}) || accept_phrase({"lower", "than"}))
            op = LT;
         else if (accept({">"}) || accept({"above", "over"}) || accept_phrase({"greater", "than"}) ||
                  accept_phrase({"more", "than"}) || accept_phrase({"higher", "than"}))
            op = GT;
         else if (accept({"<="}) || accept_phrase({"at", "most"}))
            op = LE;
         else if (accept({">="}) || accept_phrase({"at", "least"}))
            op = GE;
         else if (accept({"=", "=="}))
            op = EQ;
         else if (accept({"!="}))
            op = NE;
         else if (accept({"between"})) {
            op = BETWEEN;
            if (at_end() || !looks_like_number(tokens[pos].text)) fail("expected a number after 'between'");
            low = to_float(tokens[pos++].text);
            if (!accept({"and"})) fail("expected 'and' in 'between ... and ...'");
         } else {
            fail("expected a comparison like 'above 60' after '" + what + "'");
         }
         if (at_end() || !looks_like_number(tokens[pos].text)) fail("expected a number after '" + tokens[pos-1].text + "'");
         float value = to_float(tokens[pos++].text);
         return operand_t(where([=] (int, mmdb::Atom *at) {
            float x = b_factor ? at->tempFactor : at->occupancy;
            switch (op) {
               case LT: return x < value;
               case GT: return x > value;
               case LE: return x <= value;
               case GE: return x >= value;
               case NE: return std::fabs(x - value) > 1e-4f;
               case BETWEEN: return x >= std::min(low, value) && x <= std::max(low, value);
               default: return std::fabs(x - value) <= 1e-4f;
            }
         }));
      }

      operand_t residue_numbers() {
         std::vector<residue_range_t> ranges;
         while (true) {
            if (!parse_residue_ranges(tokens[pos].text, ranges))
               fail("expected residue numbers like 45, 40 to 50 or 40-50");
            pos++;
            if (accept({"to"})) {
               if (!is_number_token(0)) fail("expected a residue number after 'to'");
               residue_range_t &range = ranges.back();
               range.last = to_int(tokens[pos++].text);
               range.is_range = true;
               if (range.last < range.first) std::swap(range.first, range.last);
            }
            if ((peek() == "," || peek() == "and" || peek() == "or") && is_number_token(1))
               pos++;
            else
               break;
         }
         return operand_t(where([ranges] (int, mmdb::Atom *at) {
            int resno = at->GetSeqNum();
            for (const auto &range : ranges) {
               if (range.is_range) {
                  if (resno >= range.first && resno <= range.last) return true;
               } else if (resno == range.first && (range.ins_code.empty() || range.ins_code == at->GetInsCode())) {
                  return true;
               }
            }
            return false;
         }), kind_t::RESIDUE);
      }

      operand_t name_match(const std::vector<std::string> &patterns, kind_t kind) const {
         return operand_t(where([&patterns, kind] (int, mmdb::Atom *at) {
            switch (kind) {
               case kind_t::CHAIN:    return matches_any(patterns, at->GetChainID());
               case kind_t::RESNAME:  return matches_any(patterns, trimmed(at->GetResName()));
               case kind_t::ELEMENT:  return matches_any(patterns, trimmed(at->element));
               case kind_t::ATOMNAME: return matches_any(patterns, trimmed(at->name));
               default:               return matches_any(patterns, at->altLoc);
            }
         }), kind);
      }

      bool residue_name_present(const std::string &name) const {
         for (const auto &ma : context.molecules)
            for (int i=0; i<ma.n_atoms; i++)
               if (ma.atoms[i] && trimmed(ma.atoms[i]->GetResName()) == name)
                  return true;
         return false;
      }

      operand_t cid_primary(const std::string &word) {
         static const std::regex single_residue("^//([^/]+)/(-?\\d+)$");
         std::string cid;
         int imol_filter = -1;
         cid_from_word(word, cid, imol_filter);
         if (accept({"to"})) {
            std::smatch first;
            if (!std::regex_match(cid, first, single_residue))
               fail("a range needs residues like A40 to A50");
            std::string last_resno;
            if (is_number_token(0)) {
               last_resno = tokens[pos++].text;
            } else {
               std::string last_cid;
               int last_imol = -1;
               std::smatch last;
               if (at_end() || !cid_from_word(tokens[pos].text, last_cid, last_imol) ||
                   !std::regex_match(last_cid, last, single_residue) || last.str(1) != first.str(1))
                  fail("a range needs two residues in the same chain, like A40 to A50");
               pos++;
               last_resno = last.str(2);
            }
            cid = "//" + first.str(1) + "/" + first.str(2) + "-" + last_resno;
         }
         return operand_t(by_cid(cid, imol_filter), kind_t::RESIDUE);
      }

      operand_t word_primary(grain_t &grain) {
         std::string word = tokens[pos++].text;
         mask_t m;
         if (named(word, m))
            return operand_t(m);
         std::string cid;
         int imol_filter = -1;
         if (cid_from_word(word, cid, imol_filter))
            return cid_primary(word);
         std::string translated;
         if (element_word(word, translated)) {
            accept({"atoms", "atom"});
            return name_match({translated}, kind_t::ELEMENT);
         }
         if (amino_acid_word(word, translated)) {
            accept({"residues", "residue"});
            grain = grain_t::RESIDUE;
            return name_match({translated}, kind_t::RESNAME);
         }
         if (accept({"atoms", "atom"}))
            return name_match({word}, kind_t::ATOMNAME);
         if (accept({"residues", "residue"})) {
            grain = grain_t::RESIDUE;
            return name_match({upper(word)}, kind_t::RESNAME);
         }
         std::string res_name = upper(word);
         if (word.size() <= 3 && (is_standard_residue_name(res_name) || residue_name_present(res_name))) {
            grain = grain_t::RESIDUE;
            return name_match({res_name}, kind_t::RESNAME);
         }
         fail("unknown keyword or selection '" + word + "'");
      }

      operand_t parse_primary(grain_t &grain) {
         if (at_end()) fail(pos == 0 ? "empty selection" : "expected a selection after '" + tokens[pos-1].text + "'");
         if (accept({"("})) {
            operand_t o = parse_or();
            if (!accept({")"})) fail("expected ')'");
            return o;
         }
         const std::string word = tokens[pos].text;
         int word_position = tokens[pos].position;
         if (word.size() == 1 && is_operator_char(word[0]))
            fail("unexpected '" + word + "'");

         if (accept_phrase({"current", "selection"}) || accept({"selection"})) {
            mask_t m;
            if (context.current_selection.empty() || !named(context.current_selection, m))
               fail("nothing is selected");
            return operand_t(m);
         }
         if (accept({"everything", "all", "anything"})) return operand_t(filled(true));
         if (accept({"nothing", "none"})) return operand_t(filled(false));
         if (accept_phrase({"this", "residue"}) || accept({"here", "active"})) {
            if (!context.active_residue) fail("there is no active residue");
            return operand_t(where([this] (int imol, mmdb::Atom *at) {
               return imol == context.active_imol && at->GetResidue() == context.active_residue;
            }), kind_t::RESIDUE);
         }
         if (accept_phrase({"ramachandran", "outliers"}) || accept_phrase({"ramachandran", "outlier"}) ||
             accept_phrase({"rama", "outliers"})) {
            grain = grain_t::RESIDUE;
            return operand_t(residue_property("Ramachandran outliers"));
         }
         if (accept_phrase({"rotamer", "outliers"}) || accept_phrase({"rotamer", "outlier"}) || accept_phrase({"bad", "rotamers"})) {
            grain = grain_t::RESIDUE;
            return operand_t(residue_property("rotamer outliers"));
         }
         if (accept_phrase({"clashing", "residues"}) || accept({"clashes", "clash", "clashing"})) {
            grain = grain_t::RESIDUE;
            return operand_t(residue_property("clashes"));
         }
         if (accept_phrase({"poorly", "fitting", "residues"}) || accept_phrase({"poorly", "fitting"}) ||
             accept_phrase({"poorly", "fitted"}) || accept_phrase({"poor", "density", "fit"}) || accept_phrase({"poor", "fit"})) {
            grain = grain_t::RESIDUE;
            return operand_t(residue_property("poorly fitting residues"));
         }
         if (accept_phrase({"missing", "atoms"}) || accept_phrase({"incomplete", "side", "chains"}) ||
             accept_phrase({"incomplete", "residues"})) {
            grain = grain_t::RESIDUE;
            return operand_t(residue_property("missing atoms"));
         }
         if (accept_phrase({"on", "screen"}) || accept({"visible"}))
            return operand_t(residue_property("on screen"));
         if (accept_phrase({"alternate", "conformations"}) || accept_phrase({"alternative", "conformations"}) ||
             accept_phrase({"alternate", "conformers"}) || accept_phrase({"alt", "confs"}) || accept_phrase({"alt", "conf"}) ||
             accept({"altconfs", "altconf"})) {
            grain = grain_t::RESIDUE;
            return operand_t(where([] (int, mmdb::Atom *at) { return at->altLoc[0] != '\0'; }));
         }
         if (accept_phrase({"side", "chains"}) || accept_phrase({"side", "chain"}) || accept({"sidechain", "sidechains", "sc."}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_polymer(at->GetResidue()) && !is_backbone(at); }));
         if (accept_phrase({"main", "chain"}) || accept({"mainchain", "backbone", "bb."}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_backbone(at); }));
         if (accept_phrase({"nucleic", "acids"}) || accept_phrase({"nucleic", "acid"}) || accept({"nucleic", "dna", "rna"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_nucleic(at->GetResidue()); }));
         if (accept({"protein", "proteins"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_protein(at->GetResidue()); }));
         if (accept({"polymer"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_polymer(at->GetResidue()); }));
         if (accept({"water", "waters", "solvent", "sol."}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_solvent(at->GetResidue()); }));
         if (accept({"ligand", "ligands", "organic", "org."}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_ligand(at->GetResidue()); }));
         if (accept({"ion", "ions"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_ion(at->GetResidue()); }));
         if (accept({"metal", "metals"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_metal(at); }));
         if (accept({"carbohydrate", "carbohydrates", "sugar", "sugars", "glycan", "glycans"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_carbohydrate(at->GetResidue()); }));
         if (accept({"hetatm", "het"}))
            return operand_t(where([] (int, mmdb::Atom *at) { return at->Het; }));
         if (accept({"hydrogen", "hydrogens", "h."}))
            return operand_t(where([] (int, mmdb::Atom *at) { return is_hydrogen(at); }));
         if (accept({"helix", "helices"}) || accept_phrase({"helical", "residues"}))
            return operand_t(secondary_structure(true, false));
         if (accept_phrase({"beta", "strands"}) || accept({"strand", "strands", "sheet", "sheets"}))
            return operand_t(secondary_structure(false, true));
         if (accept({"loop", "loops", "coil"}))
            return operand_t(secondary_structure(false, false));
         if (accept({"n-terminus", "n-termini"}) || accept_phrase({"n-terminal", "residues"}) || accept_phrase({"n-terminal", "residue"}))
            return operand_t(termini(true));
         if (accept({"c-terminus", "c-termini"}) || accept_phrase({"c-terminal", "residues"}) || accept_phrase({"c-terminal", "residue"}))
            return operand_t(termini(false));
         if (accept_phrase({"b", "factors"}) || accept_phrase({"b", "factor"}) || accept_phrase({"temperature", "factor"}) ||
             accept({"b-factor", "b-factors", "bfactor", "bfactors", "b"}))
            return compare(word, true);
         if (accept({"occupancy", "occupancies", "q"}))
            return compare(word, false);
         if (accept({"atoms", "atom"})) {
            if (accept({"named", "called"})) return name_match(take_list("named"), kind_t::ATOMNAME);
            return operand_t(filled(true));
         }
         if (accept({"residues", "residue"})) {
            if (accept({"named", "called"}) || accept_phrase({"of", "type"}) || accept({"type", "types"}))
               return name_match(take_list(word), kind_t::RESNAME);
            if (is_number_token(0)) return residue_numbers();
            grain = grain_t::RESIDUE;
            if (is_list_item(0)) {
               std::string cid;
               int imol_filter = -1;
               if (cid_from_word(tokens[pos].text, cid, imol_filter))
                  return cid_primary(tokens[pos++].text);
            }
            return operand_t(filled(true));
         }
         if (accept({"chains", "chain", "c."})) {
            if (is_chain_id(0)) return name_match(take_list(word, true), kind_t::CHAIN);
            grain = grain_t::CHAIN;
            return operand_t(filled(true));
         }
         if (accept({"models", "model", "m."})) {
            std::set<int> molecules;
            for (const auto &item : take_list(word)) {
               if (item.find_first_not_of("0123456789") != std::string::npos)
                  fail("expected a model number after '" + word + "'");
               molecules.insert(to_int(item));
            }
            return operand_t(where([molecules] (int imol, mmdb::Atom *) { return molecules.count(imol) > 0; }), kind_t::MODEL);
         }
         if (accept({"element", "elements", "elem", "e."})) {
            std::vector<std::string> elements;
            for (const auto &item : take_list(word)) {
               std::string symbol;
               elements.push_back(element_word(item, symbol) ? symbol : item);
            }
            return name_match(elements, kind_t::ELEMENT);
         }
         if (accept({"resi", "resid", "i."})) {
            if (!is_number_token(0)) fail("expected residue numbers like 45, 40 to 50 or 40-50");
            return residue_numbers();
         }
         if (accept({"resn", "r."})) return name_match(take_list(word), kind_t::RESNAME);
         if (accept({"name", "n."})) return name_match(take_list(word), kind_t::ATOMNAME);
         if (accept({"alt"})) return name_match(take_list(word), kind_t::NONE);
         if (is_number_token(0)) return residue_numbers();
         if (keywords().count(lower(word)))
            throw selection_error{"unexpected '" + word + "'", word_position};
         try {
            return word_primary(grain);
         }
         catch (const selection_error &e) {
            throw selection_error{e.message, word_position};
         }
      }

      operand_t parse_postfix(bool qualifiers) {
         grain_t grain = grain_t::ATOM;
         operand_t x = parse_primary(grain);
         bool related = false;
         bool only_qualifiers = true;
         mask_t qualifier = filled(true);
         while (true) {
            if (accept_phrase({"close", "to"}) || accept_phrase({"next", "to"}) || accept({"near"}) ||
                (peek() == "around" && !looks_like_number(peek(1)) && accept({"around"}))) {
               mask_t target = parse_unary(false).mask;
               mask_t nearby = near(target, 5.0f);
               subtract(nearby, target);
               and_with(x.mask, nearby);
            } else if (accept({"within"})) {
               float d = take_distance("within");
               if (!accept({"of"})) fail("expected 'of' after 'within " + tokens[pos-1].text + "'");
               and_with(x.mask, near(parse_unary(false).mask, d));
            } else if (accept({"containing", "contain", "contains", "with"})) {
               and_with(x.mask, parse_unary(false).mask);
            } else if (qualifiers && accept({"in", "from"})) {
               mask_t q = parse_unary().mask;
               and_with(x.mask, q);
               and_with(qualifier, q);
               related = true;
               continue;
            } else if (accept({"of"})) {
               and_with(x.mask, parse_unary().mask);
            } else if (accept_phrase({"on", "screen"}) || accept({"visible"})) {
               and_with(x.mask, residue_property("on screen"));
            } else if (accept({"around", "a."})) {
               float d = take_distance("around");
               mask_t around = near(x.mask, d);
               subtract(around, x.mask);
               x.mask = around;
            } else if (accept({"expand", "x."})) {
               x.mask = near(x.mask, take_distance("expand"));
            } else {
               break;
            }
            related = true;
            only_qualifiers = false;
         }
         if (grain == grain_t::RESIDUE) x.mask = by_container(x.mask, false);
         if (grain == grain_t::CHAIN) x.mask = by_container(x.mask, true);
         if (related && only_qualifiers) {
            x.qualified = true;
            x.qualifier = qualifier;
         } else if (related) {
            x.kind = kind_t::NONE;
         }
         return x;
      }

      operand_t parse_unary(bool qualifiers = true) {
         if (accept({"not", "!"})) {
            operand_t o = parse_unary(qualifiers);
            invert(o.mask);
            return operand_t(o.mask);
         }
         if (accept({"byres", "br."})) return operand_t(by_container(parse_unary(qualifiers).mask, false));
         if (accept({"bychain", "bc."})) return operand_t(by_container(parse_unary(qualifiers).mask, true));
         return parse_postfix(qualifiers);
      }

      bool at_and_list_end() const {
         std::string next = peek();
         return at_end() || next == ")" || next == "or" || next == "|" || next == "," || next == "plus";
      }

      operand_t parse_and() {
         std::vector<operand_t> kept;
         std::vector<operand_t> excluded;
         kept.push_back(parse_unary());
         bool excluding = false;
         while (!at_and_list_end()) {
            if (accept({"except", "without", "excluding"}) || accept_phrase({"but", "not"}))
               excluding = true;
            else
               accept({"and", "&"});
            (excluding ? excluded : kept).push_back(parse_unary());
         }
         if (kept.size() == 1 && excluded.empty()) return kept.front();
         const operand_t &last = excluding ? excluded.back() : kept.back();

         std::map<kind_t, mask_t> same_kind;
         mask_t m = filled(true);
         for (const auto &o : kept) {
            if (o.kind == kind_t::NONE) {
               and_with(m, o.mask);
            } else {
               auto it = same_kind.find(o.kind);
               if (it == same_kind.end())
                  same_kind.insert(std::make_pair(o.kind, o.mask));
               else
                  or_with(it->second, o.mask);
            }
         }
         for (const auto &item : same_kind)
            and_with(m, item.second);
         if (last.qualified && !excluding) and_with(m, last.qualifier);
         if (!excluded.empty()) {
            mask_t ex = filled(false);
            for (const auto &o : excluded)
               or_with(ex, o.mask);
            if (last.qualified && excluded.size() > 1) and_with(ex, last.qualifier);
            subtract(m, ex);
         }
         bool single_kind = excluded.empty() && same_kind.size() == 1 &&
            std::all_of(kept.begin(), kept.end(), [] (const operand_t &o) { return o.kind != kind_t::NONE; });
         return operand_t(m, single_kind ? same_kind.begin()->first : kind_t::NONE);
      }

      operand_t parse_or() {
         operand_t x = parse_and();
         while (accept({"or", "|", ",", "plus"})) {
            or_with(x.mask, parse_and().mask);
            x.kind = kind_t::NONE;
         }
         return x;
      }

   public:
      evaluator_t(const coot::selection::context_t &context_in, const std::string &expression) :
         context(context_in), tokens(tokenize(expression)), pos(0),
         end_position(static_cast<int>(expression.size())), secondary_structure_checked(false) {}

      mask_t evaluate() {
         operand_t o = parse_or();
         if (!at_end()) {
            if (tokens[pos].text == ")") fail("unmatched ')'");
            fail("unexpected '" + tokens[pos].text + "'");
         }
         return o.mask;
      }
   };

}

unsigned int
coot::selection::result_t::n_selected_atoms() const {
   unsigned int n = 0;
   for (const auto &item : mask)
      for (bool b : item.second)
         if (b) n++;
   return n;
}

coot::selection::result_t
coot::selection::select(const std::string &expression, const context_t &context) {

   static const std::regex spaced_residue("^\\s*([A-Za-z]) (-?\\d+)(?:(--?\\d+)| to (-?\\d+))?\\s*$");
   std::smatch m;
   std::string text = expression;
   if (std::regex_match(expression, m, spaced_residue))
      text = m.str(1) + "/" + m.str(2) + m.str(3) + (m[4].matched ? "-" + m.str(4) : "");

   static const std::regex bare_grain("^\\s*(?:all\\s+|the\\s+)?(residues?|atoms?|chains?)\\s*$", std::regex::icase);
   result_t result;
   if (std::regex_match(expression, m, bare_grain)) {
      std::string word = m.str(1);
      for (auto &c : word) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
      std::string example = word.rfind("chain", 0) == 0 ? "'chain A' or 'chains containing HEM'"
                          : word.rfind("atom", 0) == 0 ? "'CA atoms' or 'atoms near the ligand'"
                          : "'residues 40 to 50' or 'residues near the ligand'";
      result.error_message = "'" + word + "' on its own would be everything - say which, e.g. " + example +
                             ", or write 'everything'";
      result.error_position = 0;
      return result;
   }
   try {
      evaluator_t evaluator(context, text);
      result.mask = evaluator.evaluate();
      result.success = true;
   }
   catch (const selection_error &e) {
      result.error_message = e.message;
      result.error_position = e.position;
   }
   return result;
}

const std::set<std::string> &
coot::selection::synonyms() {
   static const std::set<std::string> words = {
      "all", "anything", "none", "here", "active",
      "rama outliers", "bad rotamers", "clashing", "clashing residues",
      "poorly fitted", "poor fit", "poor density fit", "incomplete side chains", "incomplete residues",
      "visible", "alternative conformations", "alternate conformers", "alt confs", "alt conf", "altconfs", "altconf",
      "backbone", "nucleic", "dna", "rna", "solvent", "organic", "het",
      "sugar", "sugars", "glycan", "glycans",
      "helical residues", "beta strands", "sheet", "sheets", "coil",
      "n-terminal residues", "n-terminal residue", "c-terminal residues", "c-terminal residue",
      "temperature factor", "b", "q", "called", "of type", "type", "types",
      "close to", "next to", "around", "expand",
      "over", "under", "greater than", "more than", "higher than", "less than", "lower than",
      "without", "excluding", "but not", "plus",
      "resi", "resid", "resn", "name", "elem", "alt", "byres", "bychain",
      "sc.", "bb.", "sol.", "org.", "h.", "c.", "m.", "e.", "i.", "r.", "n.", "a.", "x.", "br.", "bc." };
   return words;
}

bool
coot::selection::is_valid_name(const std::string &name) {

   static const std::regex identifier("^[A-Za-z_][A-Za-z0-9_.-]*$");
   if (!std::regex_match(name, identifier)) return false;
   if (keywords().count(lower(name))) return false;
   std::string translated;
   if (element_word(name, translated) || amino_acid_word(name, translated)) return false;
   std::string cid;
   int imol = -1;
   return !cid_from_word(name, cid, imol);
}

std::vector<std::string>
coot::selection::mask_to_cids(mmdb::PPAtom atoms, int n_atoms, const std::vector<bool> &mask) {

   struct residue_entry_t {
      mmdb::Residue *residue;
      std::string chain_id;
      int resno;
      std::string ins_code;
      std::map<std::string, std::vector<std::string> > names_by_alt;
      bool all_selected;
   };

   std::vector<residue_entry_t> entries;
   mmdb::Residue *current = nullptr;
   for (int i=0; i<n_atoms; i++) {
      mmdb::Atom *at = atoms[i];
      if (!at) continue;
      mmdb::Residue *r = at->GetResidue();
      if (r != current || entries.empty()) {
         current = r;
         entries.push_back({r, at->GetChainID(), at->GetSeqNum(), at->GetInsCode(), {}, true});
      }
      residue_entry_t &entry = entries.back();
      if (i < static_cast<int>(mask.size()) && mask[i]) {
         entry.names_by_alt[at->altLoc].push_back(trimmed(at->name));
      } else {
         entry.all_selected = false;
      }
   }

   auto residue_id = [] (const residue_entry_t &e) {
      return "//" + e.chain_id + "/" + std::to_string(e.resno) + (e.ins_code.empty() ? "" : "." + e.ins_code);
   };

   auto atom_lists = [] (const residue_entry_t &e) {
      std::vector<std::pair<std::string, std::string> > groups;
      for (const auto &item : e.names_by_alt) {
         std::string names;
         for (const auto &name : item.second)
            names += (names.empty() ? "" : ",") + name;
         auto it = std::find_if(groups.begin(), groups.end(), [&] (const std::pair<std::string, std::string> &g) {
            return g.first == names && ! g.second.empty() && ! item.first.empty(); });
         if (it == groups.end())
            groups.push_back(std::make_pair(names, item.first));
         else
            it->second += "," + item.first;
      }
      std::vector<std::string> lists;
      for (const auto &g : groups)
         lists.push_back(g.second.empty() ? g.first : g.first + ":" + g.second);
      return lists;
   };
   auto rangeable = [] (const residue_entry_t &r) {
      return !r.names_by_alt.empty() && r.ins_code.empty() && r.resno >= 0;
   };
   auto continues_run = [&] (const residue_entry_t &previous, const residue_entry_t &next) {
      return rangeable(next) && next.chain_id == previous.chain_id && next.resno > previous.resno &&
         next.all_selected == previous.all_selected && (next.all_selected || next.names_by_alt == previous.names_by_alt);
   };

   std::vector<std::string> cids;
   std::size_t i = 0;
   while (i < entries.size()) {
      const residue_entry_t &e = entries[i];
      if (e.names_by_alt.empty()) {
         i++;
         continue;
      }
      std::size_t j = i;
      if (rangeable(e))
         while (j + 1 < entries.size() && continues_run(entries[j], entries[j+1]))
            j++;
      std::string id = j > i ? "//" + e.chain_id + "/" + std::to_string(e.resno) + "-" + std::to_string(entries[j].resno)
                             : residue_id(e);
      if (e.all_selected)
         cids.push_back(id);
      else
         for (const auto &list : atom_lists(e))
            cids.push_back(id + "/" + list);
      i = j + 1;
   }
   return cids;
}
