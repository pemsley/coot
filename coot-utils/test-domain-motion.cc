/* coot-utils/test-domain-motion.cc
 *
 * Copyright 2026 by Medical Research Council
 * Author: Paul Emsley
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
 * 02110-1301, USA.
 */

// Tests for domain-motion.hh: adaptive domain selection, the screw axis, the
// twist/closure decomposition and the hinge test - and for the interpolation that
// is fitted on a domain rather than on everything.
//
// Two test cases: a rigid-body motion of known axis and angle applied to one half of
// a real molecule, and the lactoferrin pair, where the answer is published.

#include <iostream>
#include <iomanip>
#include <cmath>

#include "utils/coot-utils.hh"
#include "conformation-interpolation.hh"
#include "domain-motion.hh"

int n_fail = 0;

void
check(bool ok, const std::string &what) {
   std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
   if (! ok) n_fail++;
}

// wrap with the directory for the test data
std::string
reference_data(const std::string &file) {
   char *env = getenv("MOORHEN_TEST_DATA_DIR");
   if (env)
      return coot::util::append_dir_file(env, file);
   return file;
}

mmdb::Manager *
read_pdb(const std::string &file_name) {
   mmdb::Manager *mol = new mmdb::Manager;
   mmdb::ERROR_CODE err = mol->ReadCoorFile(file_name.c_str());
   if (err != mmdb::Error_NoError) {
      std::cout << "ERROR reading " << file_name << std::endl;
      delete mol;
      return nullptr;
   }
   return mol;
}

// a screw: rotation of angle_deg about the axis through point along axis_in, plus a rise
// along it. The test applies this to half a molecule and asks get_screw_axis() for it back.
clipper::RTop_orth
make_screw(const clipper::Coord_orth &axis_in, const clipper::Coord_orth &point,
           double angle_deg, double rise) {

   double len = std::sqrt(axis_in.lengthsq());
   clipper::Coord_orth u(axis_in.x()/len, axis_in.y()/len, axis_in.z()/len);
   double a = clipper::Util::d2rad(angle_deg);
   double c = std::cos(a), s = std::sin(a), t = 1.0 - c;
   clipper::Mat33<double> R(t*u.x()*u.x() + c,       t*u.x()*u.y() - s*u.z(), t*u.x()*u.z() + s*u.y(),
                            t*u.x()*u.y() + s*u.z(), t*u.y()*u.y() + c,       t*u.y()*u.z() - s*u.x(),
                            t*u.x()*u.z() - s*u.y(), t*u.y()*u.z() + s*u.x(), t*u.z()*u.z() + c);
   clipper::Coord_orth Rp(R * point);
   clipper::Vec3<double> trn(point.x() - Rp.x() + rise*u.x(),
                             point.y() - Rp.y() + rise*u.y(),
                             point.z() - Rp.z() + rise*u.z());
   return clipper::RTop_orth(R, trn);
}

unsigned int
n_atoms_of_model(mmdb::Manager *mol, int imod) {

   unsigned int n = 0;
   mmdb::Model *model_p = mol->GetModel(imod);
   if (! model_p) return 0;
   for (int ic=0; ic<model_p->GetNumberOfChains(); ic++) {
      mmdb::Chain *chain_p = model_p->GetChain(ic);
      for (int ir=0; ir<chain_p->GetNumberOfResidues(); ir++) {
         mmdb::Residue *residue_p = chain_p->GetResidue(ir);
         if (residue_p) {
            for (int ia=0; ia<residue_p->GetNumberOfAtoms(); ia++) {
               mmdb::Atom *at = residue_p->GetAtom(ia);
               if (at && ! at->isTer()) n++;
            }
         }
      }
   }
   return n;
}

// ==================== tests ====================

// A known rigid-body motion applied to residues 1-330 of a real molecule, the rest left
// alone. The partition, the axis, the angle and the rise are all known in advance.
void
test_known_two_domain_motion(const std::string &file_name) {

   std::cout << "\nStarting test_known_two_domain_motion()" << std::endl;

   mmdb::Manager *mol = read_pdb(file_name);
   if (! mol) { n_fail++; return; }

   std::vector<std::pair<coot::residue_spec_t, coot::residue_spec_t> > corr =
      coot::matching_residue_specs(mol, mol);
   coot::ca_correspondence_t cac = coot::make_ca_correspondence(mol, mol, corr);
   std::cout << "   CA correspondence: " << cac.size() << std::endl;
   check(cac.size() == 691, "691 CAs corresponded");

   const int split = 330;
   clipper::Coord_orth known_axis(0.0, 0.0, 1.0);
   clipper::Coord_orth known_point(30.0, 40.0, 25.0);
   const double known_angle = 55.0;
   const double known_rise = 3.5;
   clipper::RTop_orth screw = make_screw(known_axis, known_point, known_angle, known_rise);

   unsigned int n_moved = 0;
   for (unsigned int i=0; i<cac.size(); i++) {
      if (cac.residues[i].res_no <= split) {
         cac.positions_2[i] = cac.positions_2[i].transform(screw);
         n_moved++;
      }
   }
   std::cout << "   moved " << n_moved << " CAs of " << cac.size() << std::endl;

   std::vector<coot::rigid_domain_t> domains = coot::find_rigid_domains(cac, 1.0, 15);
   std::cout << "   domains found: " << domains.size() << std::endl;
   for (unsigned int i=0; i<domains.size(); i++)
      std::cout << "      domain " << i << ": " << domains[i].size() << " residues, rmsd "
                << domains[i].rmsd << std::endl;
   check(domains.size() == 2, "two domains found");

   if (domains.size() == 2) {

      // which of the two is the one that was moved?
      unsigned int n_low = 0, n_high = 0;
      for (unsigned int i=0; i<domains[0].indices.size(); i++) {
         if (cac.residues[domains[0].indices[i]].res_no <= split) n_low++; else n_high++;
      }
      unsigned int i_moved = (n_low > n_high) ? 0 : 1;
      unsigned int i_fixed = 1 - i_moved;

      check(domains[0].size() + domains[1].size() == cac.size(), "every CA assigned to a domain");
      check(domains[i_moved].size() == n_moved, "the moved domain is exactly the moved residues");
      check(domains[i_moved].rmsd < 1e-6, "moved domain fits to machine precision");
      check(domains[i_fixed].rmsd < 1e-6, "fixed domain fits to machine precision");

      bool clean = true;
      for (unsigned int i=0; i<domains[i_moved].indices.size(); i++)
         if (cac.residues[domains[i_moved].indices[i]].res_no > split) clean = false;
      check(clean, "no leakage across the domain boundary");

      coot::domain_motion_t dm = coot::analyse_domain_motion(cac, domains[i_fixed], domains[i_moved]);
      std::cout << "   " << dm.message << std::endl;
      check(dm.axis.is_set, "axis located");
      check(std::fabs(dm.axis.angle - known_angle) < 1e-6, "rotation angle recovered");
      check(std::fabs(std::fabs(dm.axis.direction.z()) - 1.0) < 1e-9, "axis direction recovered");
      check(std::fabs(std::fabs(dm.axis.translation) - known_rise) < 1e-6, "rise recovered");
      check(dm.axis.distance_to(known_point) < 1e-6, "axis passes through the known point");

      // Chasles: the axis is unique, so its location does not depend on which domain is
      // held fixed
      coot::domain_motion_t dm_r = coot::analyse_domain_motion(cac, domains[i_moved], domains[i_fixed]);
      check(dm_r.axis.distance_to(known_point) < 1e-6, "same axis with the other domain fixed");
      check(std::fabs(dm_r.axis.angle - known_angle) < 1e-6, "same angle with the other domain fixed");

      check(dm.n_connections == 2, "the two residues either side of the split are the connection");
   }
   delete mol;
}

// Diferric lactoferrin against apolactoferrin. The published answer (Gerstein et al., and
// DynDom's own worked example) is a 55 degree rotation of one N-lobe subdomain against the
// other, about an axis that passes within 2 A of the CAs of Thr90 and His91.
void
test_lactoferrin(const std::string &file_name_1, const std::string &file_name_2) {

   std::cout << "\nStarting test_lactoferrin()" << std::endl;

   mmdb::Manager *mol_1 = read_pdb(file_name_1);
   mmdb::Manager *mol_2 = read_pdb(file_name_2);
   if (! mol_1 || ! mol_2) { n_fail++; return; }

   std::vector<std::pair<coot::residue_spec_t, coot::residue_spec_t> > corr =
      coot::matching_residue_specs(mol_1, mol_2);
   coot::ca_correspondence_t cac = coot::make_ca_correspondence(mol_1, mol_2, corr);
   std::cout << "   1LFG -> 1LFH: " << cac.size() << " CAs" << std::endl;

   // the answer should not depend on the one parameter there is
   for (int it=0; it<3; it++) {
      double tol = 1.0 + 0.5*it;
      std::vector<coot::rigid_domain_t> ds = coot::find_rigid_domains(cac, tol, 15);
      std::cout << "   tolerance " << tol << " A: " << ds.size() << " domains";
      for (unsigned int i=0; i<ds.size(); i++)
         std::cout << "  [" << ds[i].size() << " res, rmsd "
                   << std::fixed << std::setprecision(2) << ds[i].rmsd << "]";
      std::cout << std::endl;
      if (ds.size() >= 2) {
         std::vector<coot::domain_motion_t> all = coot::analyse_all_domain_motions(cac, ds);
         std::cout << "      largest motion: " << all[0].message << std::endl;
      }
   }

   std::vector<coot::rigid_domain_t> domains = coot::find_rigid_domains(cac, 1.5, 15);
   std::vector<coot::domain_motion_t> all = coot::analyse_all_domain_motions(cac, domains);
   check(! all.empty(), "a domain motion was found");

   if (! all.empty()) {
      const coot::domain_motion_t &dm = all[0];
      check(std::fabs(dm.axis.angle - 55.0) < 3.0, "largest rotation is 55 degrees (the published value)");

      double d_90 = -1.0, d_91 = -1.0;
      for (unsigned int i=0; i<cac.size(); i++) {
         if (cac.residues[i].res_no == 90) d_90 = dm.axis.distance_to(cac.positions_1[i]);
         if (cac.residues[i].res_no == 91) d_91 = dm.axis.distance_to(cac.positions_1[i]);
      }
      std::cout << "   axis to CA 90: " << d_90 << " A, to CA 91: " << d_91 << " A" << std::endl;
      check(d_90 > 0.0 && d_90 < 2.0, "axis within 2 A of the CA of Thr90");
      check(d_91 > 0.0 && d_91 < 2.0, "axis within 2 A of the CA of His91");
      check(dm.closure_fraction > 0.5, "the motion is mostly closure, not twist");
      check(dm.distance_to_connections >= 0.0 && dm.distance_to_connections < 3.0,
            "the axis passes through the connecting region - it is a hinge");
   }

   // The point of the domain fit. A global fit leaves nothing still and nothing clearly
   // moving; fitting on one domain should make the displacement bimodal - that domain at
   // the coordinate error and the domain across the hinge far away - even though the
   // overall rmsd gets WORSE, which is why the rmsd is the wrong thing to judge this by.
   if (domains.size() >= 2 && ! all.empty()) {

      std::vector<double> d_global(cac.size()), d_domain(cac.size());
      std::vector<clipper::Coord_orth> src(cac.positions_2), tgt(cac.positions_1);
      clipper::RTop_orth rtop_global(src, tgt);
      for (unsigned int i=0; i<cac.size(); i++) {
         d_global[i] = std::sqrt((cac.positions_2[i].transform(rtop_global) - cac.positions_1[i]).lengthsq());
         d_domain[i] = std::sqrt((cac.positions_2[i].transform(domains[0].rtop) - cac.positions_1[i]).lengthsq());
      }

      unsigned int still_global = 0, still_domain = 0;
      for (unsigned int i=0; i<cac.size(); i++) {
         if (d_global[i] < 1.0) still_global++;
         if (d_domain[i] < 1.0) still_domain++;
      }
      std::cout << "   CAs under 1 A: global fit " << still_global
                << ", domain fit " << still_domain << std::endl;
      check(still_domain > 10 * still_global, "the domain fit leaves a whole domain still");

      double sum = 0.0;
      for (unsigned int i=0; i<domains[0].indices.size(); i++) sum += d_domain[domains[0].indices[i]];
      double mean_fitted = sum/static_cast<double>(domains[0].indices.size());
      check(mean_fitted < 1.0, "the fitted domain is at the coordinate error");

      unsigned int other = (all[0].domain_1_index == 0) ? all[0].domain_2_index : all[0].domain_1_index;
      sum = 0.0;
      for (unsigned int i=0; i<domains[other].indices.size(); i++) sum += d_domain[domains[other].indices[i]];
      double mean_other = sum/static_cast<double>(domains[other].indices.size());
      std::cout << "   mean displacement of domain " << other << " under the domain-0 fit: "
                << mean_other << " A" << std::endl;
      check(mean_other > 5.0, "the domain across the hinge is far from where it was");
   }

   delete mol_1;
   delete mol_2;
}

void
test_interpolate_on_domain(const std::string &file_name_1, const std::string &file_name_2) {

   std::cout << "\nStarting test_interpolate_on_domain()" << std::endl;

   mmdb::Manager *mol_1 = read_pdb(file_name_1);
   mmdb::Manager *mol_2 = read_pdb(file_name_2);
   if (! mol_1 || ! mol_2) { n_fail++; return; }

   std::vector<std::pair<coot::residue_spec_t, coot::residue_spec_t> > corr =
      coot::matching_residue_specs(mol_1, mol_2);

   coot::interpolation_stats_t stats;
   mmdb::Manager *mol_out = coot::interpolate_conformations_on_domain(mol_1, mol_2, corr, 7, 1.5, 0, &stats);
   check(mol_out != nullptr, "domain-fitted trajectory made");

   if (mol_out) {
      std::cout << "   " << stats.message << std::endl;
      std::cout << "   rmsd " << stats.rmsd << ", max displacement " << stats.max_displacement
                << " at " << stats.most_displaced_atom.format() << std::endl;
      check(stats.success, "stats report success");
      check(mol_out->GetNumberOfModels() == 7, "7 models");
      check(n_atoms_of_model(mol_out, 1) == stats.n_atom_pairs, "model 1 holds the corresponded atoms");
      check(n_atoms_of_model(mol_out, 7) == stats.n_atom_pairs, "model 7 holds the same atoms");
      check(stats.message.find("fitted on domain 0") != std::string::npos, "message names the domain");

      // the domain fit must give a LARGER rmsd than the global fit - that is the point
      coot::interpolation_stats_t stats_global;
      mmdb::Manager *mol_global = coot::interpolate_conformations(mol_1, mol_2, corr, 7, true, &stats_global);
      std::cout << "   global-fit rmsd for comparison: " << stats_global.rmsd << std::endl;
      check(stats.rmsd > stats_global.rmsd, "domain fit has the larger rmsd, as predicted");
      delete mol_global;
      delete mol_out;
   }

   // a domain index that does not exist must be refused, not crash
   coot::interpolation_stats_t stats_bad;
   check(coot::interpolate_conformations_on_domain(mol_1, mol_2, corr, 7, 1.5, 99, &stats_bad) == nullptr,
         "absent domain index refused");
   check(! stats_bad.success, "and the stats say so");

   // the inputs are not modified
   mmdb::Manager *fresh = read_pdb(file_name_2);
   if (fresh) {
      mmdb::Atom *at_1 = fresh->GetModel(1)->GetChain(0)->GetResidue(0)->GetAtom(0);
      mmdb::Atom *at_2 = mol_2->GetModel(1)->GetChain(0)->GetResidue(0)->GetAtom(0);
      check(std::fabs(at_1->x - at_2->x) < 1e-12 && std::fabs(at_1->y - at_2->y) < 1e-12,
            "mol_2 was not moved");
      delete fresh;
   }

   delete mol_1;
   delete mol_2;
}

int main(int argc, char **argv) {

   mmdb::InitMatType();

   std::string file_name_1 = reference_data("pdb1lfg.ent");
   std::string file_name_2 = reference_data("pdb1lfh.ent");
   if (argc > 2) {
      file_name_1 = argv[1];
      file_name_2 = argv[2];
   }

   if (! coot::file_exists(file_name_1) || ! coot::file_exists(file_name_2)) {
      std::cout << "FAIL: need the lactoferrin pair: " << file_name_1 << " and " << file_name_2 << std::endl;
      std::cout << "Set MOORHEN_TEST_DATA_DIR, or: test-domain-motion <pdb1lfg.ent> <pdb1lfh.ent>" << std::endl;
      return 1;
   }

   test_known_two_domain_motion(file_name_1);
   test_lactoferrin(file_name_1, file_name_2);
   test_interpolate_on_domain(file_name_1, file_name_2);

   if (n_fail == 0)
      std::cout << "\nTest summary: all tests passed" << std::endl;
   else
      std::cout << "\nTest summary: " << n_fail << " failed checks" << std::endl;

   return n_fail;
}
