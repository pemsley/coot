/*
 * src/graphics-info-selections.cc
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

#define ENABLE_NLS
#include "graphics-info.h"
#include "molecular-mesh-generator.hh"

namespace {

   bool models_drawn_changed() {
      static std::vector<bool> last;
      std::vector<bool> now(graphics_info_t::molecules.size());
      for (unsigned int i=0; i<now.size(); i++)
         now[i] = graphics_info_t::molecules[i].draw_it;
      if (now == last) return false;
      last = now;
      return true;
   }

   bool selection_residue_property(const std::string &property, int imol, std::set<mmdb::Residue *> &residues,
                                   std::string &error) {

      graphics_info_t g;
      molecule_class_info_t &m = graphics_info_t::molecules[imol];
      if (property == "Ramachandran outliers") {
         coot::rama_score_t rs = m.get_all_molecule_rama_score();
         for (const auto &scored : rs.scores)
            if (scored.residue_this && scored.score < 0.003) {
               mmdb::Residue *r = m.get_residue(scored.res_spec);
               if (r) residues.insert(r);
            }
         return true;
      }
      if (property == "rotamer outliers") {
         coot::rotamer_graphs_info_t rotamers = g.rotamer_graphs(imol);
         for (const auto &info : rotamers.info) {
            mmdb::Residue *r = m.get_residue(coot::residue_spec_t(info.chain_id, info.resno, info.inscode));
            if (r && info.rotamer_name != "Missing Atoms" && info.probability >= 0.0 && info.probability < 1.0)
               residues.insert(r);
         }
         return true;
      }
      if (property == "clashes") {
         coot::atom_overlaps_container_t overlaps(m.atom_sel.mol, imol, graphics_info_t::Geom_p(), false, 0.5, 0.25);
         overlaps.make_all_atom_overlaps();
         for (const auto &o : overlaps.overlaps)
            if (!o.is_h_bond && o.overlap_volume >= 1.2) {
               residues.insert(o.atom_1->GetResidue());
               residues.insert(o.atom_2->GetResidue());
            }
         return true;
      }
      if (property == "poorly fitting residues") {
         int imol_map = g.Imol_Refinement_Map();
         if (! graphics_info_t::is_valid_map_molecule(imol_map)) {
            error = "poorly fitting residues need a refinement map";
            return false;
         }
         const molecule_class_info_t &map = graphics_info_t::molecules[imol_map];
         float rmsd = map.map_sigma();
         std::map<mmdb::Residue *, std::pair<float, int> > sums;
         const atom_selection_container_t &asc = m.atom_sel;
         for (int i=0; i<asc.n_selected_atoms; i++) {
            mmdb::Atom *at = asc.atom_selection[i];
            std::pair<float, int> &sum = sums[at->GetResidue()];
            sum.first += map.density_at_point(clipper::Coord_orth(at->x, at->y, at->z));
            sum.second++;
         }
         for (const auto &item : sums)
            if (item.second.second > 0 && item.second.first / item.second.second < 1.5 * rmsd)
               residues.insert(item.first);
         return true;
      }
      if (property == "missing atoms") {
         coot::util::missing_atom_info info = m.missing_atoms(0, graphics_info_t::Geom_p());
         residues.insert(info.residues_with_missing_atoms.begin(), info.residues_with_missing_atoms.end());
         return true;
      }
      if (property == "on screen") {
         if (! graphics_info_t::use_graphics_interface_flag) {
            error = "residues on screen need the graphics window";
            return false;
         }
         glm::mat4 mvp = graphics_info_t::get_molecule_mvp(stereo_eye_t::MONO);
         const atom_selection_container_t &asc = m.atom_sel;
         for (int i=0; i<asc.n_selected_atoms; i++) {
            mmdb::Atom *at = asc.atom_selection[i];
            glm::vec4 p = mvp * glm::vec4(at->x, at->y, at->z, 1.0f);
            if (p.w == 0.0f) continue;
            glm::vec3 ndc = glm::vec3(p) / p.w;
            if (std::fabs(ndc.x) <= 1.0f && std::fabs(ndc.y) <= 1.0f && std::fabs(ndc.z) <= 1.0f)
               residues.insert(at->GetResidue());
         }
         return true;
      }
      error = "unknown residue property " + property;
      return false;
   }

}

coot::selection::context_t
graphics_info_t::make_selection_context() {

   coot::selection::context_t context;
   for (int imol=0; imol<n_molecules(); imol++) {
      if (! is_valid_model_molecule(imol)) continue;
      const atom_selection_container_t &asc = molecules[imol].atom_sel;
      context.molecules.push_back(coot::selection::molecule_atoms_t(imol, asc.mol, asc.atom_selection,
                                                                     asc.n_selected_atoms));
   }
   std::pair<bool, std::pair<int, coot::atom_spec_t> > active = active_atom_spec();
   if (active.first) {
      int imol = active.second.first;
      mmdb::Atom *at = molecules[imol].get_atom(active.second.second);
      if (at) {
         context.active_imol = imol;
         context.active_residue = at->GetResidue();
      }
   }
   context.residue_property = selection_residue_property;
   context.current_selection = current_selection_name;
   context.named_selection = [] (const std::string &name, coot::selection::atom_mask_t &mask) {
      auto it = named_selections.find(name);
      if (it == named_selections.end()) return false;
      mask = named_selection_mask(it->second);
      return true;
   };
   return context;
}

coot::selection::atom_mask_t
graphics_info_t::named_selection_mask(const coot::named_selection_t &selection) {

   coot::selection::atom_mask_t mask;
   for (int imol=0; imol<n_molecules(); imol++) {
      if (! is_valid_model_molecule(imol)) continue;
      const atom_selection_container_t &asc = molecules[imol].atom_sel;
      std::vector<bool> v(asc.n_selected_atoms, false);
      auto it = selection.atoms.find(imol);
      if (it != selection.atoms.end())
         for (int i=0; i<asc.n_selected_atoms; i++)
            if (it->second.count(coot::named_selection_t::key(asc.atom_selection[i])))
               v[i] = true;
      mask[imol] = v;
   }
   return mask;
}

coot::selection::result_t
graphics_info_t::evaluate_selection_expression(const std::string &expression) {

   return coot::selection::select(expression, make_selection_context());
}

void
graphics_info_t::set_named_selection(const std::string &name, const std::string &expression,
                                     const coot::selection::atom_mask_t &mask) {

   coot::named_selection_t selection;
   selection.expression = expression;
   for (const auto &item : mask) {
      int imol = item.first;
      if (! is_valid_model_molecule(imol)) continue;
      const atom_selection_container_t &asc = molecules[imol].atom_sel;
      for (int i=0; i<asc.n_selected_atoms && i<static_cast<int>(item.second.size()); i++)
         if (item.second[i])
            selection.atoms[imol].insert(coot::named_selection_t::key(asc.atom_selection[i]));
   }
   named_selections[name] = selection;
   current_selection_name = name;
   selection_halos_need_update = true;
   graphics_draw();
}

void
graphics_info_t::add_atoms_to_named_selection(const std::string &name, int imol,
                                              const std::vector<mmdb::Atom *> &atoms) {

   coot::named_selection_t &selection = named_selections[name];
   selection.mark_edited();
   std::set<coot::named_selection_t::atom_key_t> &keys = selection.atoms[imol];
   for (mmdb::Atom *at : atoms)
      keys.insert(coot::named_selection_t::key(at));
   selection_halos_need_update = true;
   graphics_draw();
}

void
graphics_info_t::toggle_atoms_in_named_selection(const std::string &name, int imol,
                                                 const std::vector<mmdb::Atom *> &atoms) {

   coot::named_selection_t &selection = named_selections[name];
   selection.mark_edited();
   std::set<coot::named_selection_t::atom_key_t> &keys = selection.atoms[imol];
   bool all_selected = true;
   for (mmdb::Atom *at : atoms)
      if (! keys.count(coot::named_selection_t::key(at)))
         all_selected = false;
   for (mmdb::Atom *at : atoms) {
      if (all_selected)
         keys.erase(coot::named_selection_t::key(at));
      else
         keys.insert(coot::named_selection_t::key(at));
   }
   if (keys.empty())
      selection.atoms.erase(imol);
   selection_halos_need_update = true;
   graphics_draw();
}

void
graphics_info_t::delete_named_selection(const std::string &name) {

   named_selections.erase(name);
   selection_halos_need_update = true;
   graphics_draw();
}

std::vector<mmdb::Atom *>
graphics_info_t::named_selection_atoms(const std::string &name, int imol) {

   std::vector<mmdb::Atom *> atoms;
   auto it = named_selections.find(name);
   if (it == named_selections.end()) return atoms;
   auto it_mol = it->second.atoms.find(imol);
   if (it_mol == it->second.atoms.end()) return atoms;
   if (! is_valid_model_molecule(imol)) return atoms;
   const atom_selection_container_t &asc = molecules[imol].atom_sel;
   for (int i=0; i<asc.n_selected_atoms; i++)
      if (it_mol->second.count(coot::named_selection_t::key(asc.atom_selection[i])))
         atoms.push_back(asc.atom_selection[i]);
   return atoms;
}

std::vector<mmdb::Atom *>
graphics_info_t::atoms_for_selection_pick(int imol, mmdb::Atom *picked_atom) {

   std::vector<mmdb::Atom *> atoms;
   if (selection_pick_mode == 0) {
      atoms.push_back(picked_atom);
      return atoms;
   }
   mmdb::Residue *residue = picked_atom->GetResidue();
   mmdb::Chain *chain = residue ? residue->GetChain() : nullptr;
   const atom_selection_container_t &asc = molecules[imol].atom_sel;
   for (int i=0; i<asc.n_selected_atoms; i++) {
      mmdb::Atom *at = asc.atom_selection[i];
      mmdb::Residue *r = at->GetResidue();
      bool same = (selection_pick_mode == 2) ? (r && r->GetChain() == chain) : (r == residue);
      if (same)
         atoms.push_back(at);
   }
   return atoms;
}

void
graphics_info_t::molecule_changed_for_selections(int imol) {

   std::set<coot::named_selection_t::atom_key_t> present;
   bool present_is_filled = false;
   auto it = named_selections.begin();
   while (it != named_selections.end()) {
      auto it_mol = it->second.atoms.find(imol);
      if (it_mol == it->second.atoms.end()) {
         ++it;
         continue;
      }
      selection_halos_need_update = true;
      if (is_valid_model_molecule(imol)) {
         if (! present_is_filled) {
            const atom_selection_container_t &asc = molecules[imol].atom_sel;
            for (int i=0; i<asc.n_selected_atoms; i++)
               present.insert(coot::named_selection_t::key(asc.atom_selection[i]));
            present_is_filled = true;
         }
         std::set<coot::named_selection_t::atom_key_t> &keys = it_mol->second;
         for (auto it_key = keys.begin(); it_key != keys.end(); )
            it_key = present.count(*it_key) ? std::next(it_key) : keys.erase(it_key);
         if (keys.empty())
            it->second.atoms.erase(it_mol);
      } else {
         it->second.atoms.erase(it_mol);
      }
      it = it->second.atoms.empty() ? named_selections.erase(it) : std::next(it);
   }
}

void
graphics_info_t::draw_selection_halos(stereo_eye_t eye) {

   if (selection_style != "halos") return;
   if (models_drawn_changed())
      selection_halos_need_update = true;

   if (selection_halos_need_update) {
      std::vector<Instanced_Markup_Mesh_attrib_t> halos;
      glm::vec4 colour(selection_halo_colour, 0.45f);
      float radius = 0.55f;
      auto it = named_selections.find(current_selection_name);
      if (it != named_selections.end()) {
         for (const auto &item : it->second.atoms) {
            int imol = item.first;
            if (! is_valid_model_molecule(imol)) continue;
            if (! molecules[imol].draw_it) continue;
            for (mmdb::Atom *at : named_selection_atoms(current_selection_name, imol)) {
               glm::vec3 position(at->x, at->y, at->z);
               halos.push_back(Instanced_Markup_Mesh_attrib_t(colour, position, radius));
            }
         }
      }
      if (halos.size() > selection_halos_capacity) {
         if (selection_halos_capacity == 0)
            mesh_for_selection_halos.setup_octasphere(5);
         selection_halos_capacity = std::max(4096u, static_cast<unsigned int>(2 * halos.size()));
         mesh_for_selection_halos.setup_instancing_buffers(selection_halos_capacity);
      }
      if (selection_halos_capacity > 0)
         mesh_for_selection_halos.update_instancing_buffers(halos);
      selection_halos_need_update = false;
   }

   if (selection_halos_capacity == 0) return;

   glm::mat4 mvp = get_molecule_mvp(eye);
   glm::mat4 model_rotation = get_model_rotation();
   glm::vec3 eye_position = get_world_space_eye_position();
   glm::vec4 bg_col(background_colour, 1.0);
   glEnable(GL_BLEND);
   glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
   glDepthMask(GL_FALSE);
   mesh_for_selection_halos.draw(&shader_for_selection_halos, mvp, model_rotation, lights, eye_position,
                                 bg_col, shader_do_depth_fog_flag);
   glDepthMask(GL_TRUE);
}

void
graphics_info_t::draw_selection_outline(stereo_eye_t eye) {

   if (selection_style != "outline") return;
   if (models_drawn_changed())
      selection_halos_need_update = true;

   if (selection_halos_need_update) {
      std::vector<s_generic_vertex> vertices;
      std::vector<g_triangle> triangles;
      auto it = named_selections.find(current_selection_name);
      if (it != named_selections.end()) {
         for (const auto &item : it->second.atoms) {
            int imol = item.first;
            if (! is_valid_model_molecule(imol)) continue;
            if (! molecules[imol].draw_it) continue;
            std::vector<mmdb::Atom *> atoms = named_selection_atoms(current_selection_name, imol);
            if (atoms.empty()) continue;
            mmdb::Manager *mol = molecules[imol].atom_sel.mol;
            int selhnd = mol->NewSelection();
            for (mmdb::Atom *at : atoms)
               mol->SelectAtom(selhnd, at, mmdb::SKEY_OR);
            int model_number = atoms[0]->GetModelNum();
            molecular_mesh_generator_t mmg;
            std::pair<std::vector<s_generic_vertex>, std::vector<g_triangle> > p =
               mmg.get_molecular_triangles_mesh_for_atom_selection(imol, mol, model_number, selhnd, Geom_p(), 9,
                                                                   molecules[imol].atom_radius_scale_factor);
            mol->DeleteSelection(selhnd);
            unsigned int idx_base = vertices.size();
            unsigned int idx_tri_base = triangles.size();
            vertices.insert(vertices.end(), p.first.begin(), p.first.end());
            triangles.insert(triangles.end(), p.second.begin(), p.second.end());
            for (unsigned int i=idx_tri_base; i<triangles.size(); i++)
               triangles[i].rebase(idx_base);
         }
      }
      mesh_for_selection_outline.clear();
      if (! vertices.empty()) {
         mesh_for_selection_outline.import(vertices, triangles);
         Material mat;
         mesh_for_selection_outline.setup(mat);
      }
      selection_halos_need_update = false;
   }

   if (mesh_for_selection_outline.empty()) return;

   glm::mat4 mvp = get_molecule_mvp(eye);
   std::map<unsigned int, lights_info_t> dummy_lights;
   glm::vec3 eye_position = graphics_info_t::eye_position;
   glm::mat4 model_rotation = get_model_rotation();
   glm::vec4 bg_col(background_colour, 1.0);
   auto ccrc = RotationCentre();
   glm::vec3 rc(ccrc.x(), ccrc.y(), ccrc.z());
   mesh_for_selection_outline.draw(&shader_for_outline_of_active_residue, eye, mvp, model_rotation, dummy_lights,
                                   eye_position, rc, 1.0f, bg_col, false, false, false);
}

bool
graphics_info_t::selection_click_allowed() {

   return ! (pick_pending_flag || in_distance_define || in_angle_define || in_torsion_define ||
             in_range_define || in_residue_info_define || in_user_defined_define || delete_item_atom ||
             delete_item_water || in_edit_chi_mode_flag || tomo_picker_flag);
}

void
graphics_info_t::toggle_picked_atom_in_current_selection() {

   graphics_info_t g;
   bool intermediate_atoms_only_flag = false;
   pick_info naii = g.atom_pick_gtk3(intermediate_atoms_only_flag);
   if (! naii.success) return;
   mmdb::Atom *at = molecules[naii.imol].atom_sel.atom_selection[naii.atom_index];
   toggle_atoms_in_named_selection(current_selection_name, naii.imol, atoms_for_selection_pick(naii.imol, at));
   add_status_bar_text(current_selection_name + ": " + std::to_string(named_selections[current_selection_name].size()) +
                       " atoms selected");
}

void
graphics_info_t::add_atoms_in_selection_box() {

   GtkAllocation allocation = get_glarea_allocation();
   float w = allocation.width;
   float h = allocation.height;
   double x_min = std::min(selection_box_start.first,  selection_box_end.first);
   double x_max = std::max(selection_box_start.first,  selection_box_end.first);
   double y_min = std::min(selection_box_start.second, selection_box_end.second);
   double y_max = std::max(selection_box_start.second, selection_box_end.second);
   if (x_max - x_min < 3.0 && y_max - y_min < 3.0) {
      graphics_draw();
      return;
   }

   glm::mat4 mvp = get_molecule_mvp(stereo_eye_t::MONO);
   for (int imol=0; imol<n_molecules(); imol++) {
      if (! is_valid_model_molecule(imol)) continue;
      if (! molecules[imol].draw_it) continue;
      const atom_selection_container_t &asc = molecules[imol].atom_sel;
      std::set<void *> containers;
      std::vector<mmdb::Atom *> inside;
      for (int i=0; i<asc.n_selected_atoms; i++) {
         mmdb::Atom *at = asc.atom_selection[i];
         glm::vec4 p = mvp * glm::vec4(at->x, at->y, at->z, 1.0f);
         if (p.w == 0.0f) continue;
         glm::vec3 ndc = glm::vec3(p) / p.w;
         if (ndc.z < -1.0f || ndc.z > 1.0f) continue;
         double sx = (ndc.x + 1.0) * 0.5 * w;
         double sy = (1.0 - ndc.y) * 0.5 * h;
         if (sx < x_min || sx > x_max || sy < y_min || sy > y_max) continue;
         inside.push_back(at);
         mmdb::Residue *r = at->GetResidue();
         containers.insert(selection_pick_mode == 2 ? static_cast<void *>(r->GetChain()) : static_cast<void *>(r));
      }
      if (inside.empty()) continue;
      if (selection_pick_mode != 0) {
         inside.clear();
         for (int i=0; i<asc.n_selected_atoms; i++) {
            mmdb::Atom *at = asc.atom_selection[i];
            mmdb::Residue *r = at->GetResidue();
            void *c = selection_pick_mode == 2 ? static_cast<void *>(r->GetChain()) : static_cast<void *>(r);
            if (containers.count(c))
               inside.push_back(at);
         }
      }
      add_atoms_to_named_selection(current_selection_name, imol, inside);
   }
   auto it = named_selections.find(current_selection_name);
   if (it != named_selections.end())
      add_status_bar_text(current_selection_name + ": " + std::to_string(it->second.size()) + " atoms selected");
   graphics_draw();
}

void
graphics_info_t::draw_selection_box() {

   if (! selection_box_active) return;
   if (! lines_mesh_for_selection_box_is_set_up) {
      std::vector<s_generic_vertex> empty_vertices(4);
      std::vector<unsigned int> empty_indices(8, 0);
      lines_mesh_for_selection_box.set_name("selection box");
      lines_mesh_for_selection_box.setup_vertices_and_indices(empty_vertices, empty_indices);
      lines_mesh_for_selection_box_is_set_up = true;
   }
   GtkAllocation allocation = get_glarea_allocation();
   float w = allocation.width;
   float h = allocation.height;
   auto to_ndc = [w, h] (double x, double y) {
      return glm::vec3(2.0 * x / w - 1.0, 1.0 - 2.0 * y / h, -1.0);
   };
   glm::vec3 normal(0.0f, 0.0f, 1.0f);
   glm::vec4 colour(1.0f, 0.35f, 0.75f, 1.0f);
   const auto &a = selection_box_start;
   const auto &b = selection_box_end;
   std::vector<s_generic_vertex> vertices = {
      s_generic_vertex(to_ndc(a.first, a.second), normal, colour),
      s_generic_vertex(to_ndc(b.first, a.second), normal, colour),
      s_generic_vertex(to_ndc(b.first, b.second), normal, colour),
      s_generic_vertex(to_ndc(a.first, b.second), normal, colour) };
   std::vector<unsigned int> indices = { 0, 1, 1, 2, 2, 3, 3, 0 };
   lines_mesh_for_selection_box.update_vertices_and_indices(vertices, indices);
   glm::mat4 identity(1.0f);
   lines_mesh_for_selection_box.draw(&shader_for_hud_lines, identity, identity);
}
