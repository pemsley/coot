/*
 * coot-utils/reduce.cc
 *
 * Copyright 2016 by Medical Research Council
 * Author: Paul Emsley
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
//
#include <algorithm>
#include <iomanip>
#include <string.h>
#include "geometry/mol-utils.hh"
#include "utils/coot-utils.hh"
#include "coot-coord-utils.hh"
#include "reduce.hh"
#include "atom-overlaps.hh"

   // Spin-search: OH, SH, NH3, MET methyls

   // OH: SER, TYR, THR

   // look at the Cartesian function position_by_torsion().

   // main-chain
   //
   // placeable_main[" H  "] // bisect C(n-1)-N(n) and CA(n)-N(n)

   // CA is placed by tetrahedron - c.f. push_chiral_hydrogen, but use unit vectors to
   //                                    the neighbours

   // Hs on CB: HB2 and HB3:
   // for CYS, ASP, GLU, PHE, HIS, LYS, LEU, MET, ASN, PRO, GLU, ARG,
   //     SER, TYR, VAL, TRP, TYR
   //    bisect CA-CB and CG-CB, call that b
   //           CA-CG, unit, call that c,
   //           a fragment of bxc and of b gives the delta from CB for HB2 and HB3

   // ALA: CB Hs: HB1, HB2, HB3, BL-A-T: average positions from N-CA-CB-HBx C-CA-CB-HBx

   // CYS: SG H : HB BL-A-T: CA-CB-SG-HG (180)

   // GLU: CG Hs: Bisect as CB Hs, but use CB-CG-CD

   // GLN: CG Hs: Bisect as CB Hs, but use CB-CG-CD

   // PHE Ring Hs: average BL-A-T of ring torsions (180)

   // HIS: average of  BL-A-T of ring torsions (180)

   // ILE: CB HB: on CB from tetrahedron of CA, CG1, CG2.
   //           HG1 and H2: bisect CB, CG, CD1
   //           HD1, HD2, HD3 BL-A-T from CB, CG1, CD1
   //           HG21 HG22, HG33: BL-A-T from CA-CB-CG2-HG2x

   // LYS: CG Hs: Bisect as CB Hs, but use CB-CG-CD
   //      CD Hs: Bisect as CB Hs, but use CG-CD-CE
   //      CE Hs: Bisect as CB Hs, but use CD-CE-NZ
   //      NZ Hs: HZ1,2,3: BL-A-T from  CD-CE-NZ-HZx

   // LEU:

   // MET: CG Hs: Bisect as CB Hs, but use CB-CG-SD
   //         HE1,2,3 BL-A-T from CG, SD, CG

   // PRO: +++

   // GLU: CG Hs: Bisect as CB Hs, but use CB-CG-CD

   // ARG: CG Hs: Bisect as CB Hs, but use CB-CG-CD
   //      CD Hs: Bisect as CB Hs, but use CG-CD-CE
   //      CE Hs: Bisect as CB Hs, but use CD-CE-NZ
   //      +++

   // SER: BL-A-T: CA, CG, OG.

   // THR: CG2 Hs: HG2[1,2,3] BL-A-T: CA, CG, CG.
   //         HG1: BL-A-T on CA, CB, OG (180)  # spin-search

   // VAL: HGxy:  BL-A-T on CA, CB, CG[1,2], HGxy

   // TRP: HD1: average BL-A-T: CD2, CG, CD1 and CE2, NE1, CD1
   //      HE1: average BL-A-T: CG, CD1, NE1 and CD2, CE2, NE1
   //      HZ2: average BL-A-T: CD2, CE2, CZ2 and CZ3, CH2, CZ2
   //      HH2: average BL-A-T: CE2, CZ2, CH2 and CE3, CZ3, CH2
   //      HZ3: average BL-A-T: CZ2, CH2, CZ3 and CD2, CE3, CZ3
   //      HE3: average BL-A-T: CE2, CD2, CE3 and CH2, CZ3, CE3

   // TYR Ring Hs: average BL-A-T of ring torsions (180)
   //          HH: BL-A-T: CE1, CZ, OH # spin-search


clipper::Coord_orth
coot::reduce::position_by_bond_length_angle_torsion(mmdb::Atom *at_1,  // CA
                                                    mmdb::Atom *at_2,  // CB
                                                    mmdb::Atom *at_3,  // CG
                                                    double bl,
                                                    double angle_rad,
                                                    double torsion_rad) const {

   clipper::Coord_orth at_1_pos = co(at_1);
   clipper::Coord_orth at_2_pos = co(at_2);
   clipper::Coord_orth at_3_pos = co(at_3);

   clipper::Coord_orth new_pos(at_1_pos, at_2_pos, at_3_pos, bl, angle_rad, torsion_rad);

   return new_pos;
}

clipper::Coord_orth
coot::reduce::position_by_bisection(mmdb::Atom *at_1,
                                    mmdb::Atom *at_2,
                                    mmdb::Atom *at_3,
                                    double bl) const {

   // bisect the normals
   clipper::Coord_orth at_1_pos = co(at_1);
   clipper::Coord_orth at_2_pos = co(at_2);
   clipper::Coord_orth at_3_pos = co(at_3);

   clipper::Coord_orth vec_1_to_2(at_2_pos-at_1_pos);
   clipper::Coord_orth vec_3_to_2(at_2_pos-at_3_pos);
   clipper::Coord_orth vec_1_to_2_uv(vec_1_to_2.unit());
   clipper::Coord_orth vec_3_to_2_uv(vec_3_to_2.unit());

   // vector from point to mid-atom
   clipper::Coord_orth bisect_delta = 0.5 * (vec_1_to_2_uv + vec_3_to_2_uv);
   clipper::Coord_orth bisect_delta_uv(bisect_delta.unit());

   clipper::Coord_orth Hp1 = at_2_pos + bl * bisect_delta_uv;

   return Hp1;
}

std::pair<clipper::Coord_orth, clipper::Coord_orth>
coot::reduce::position_pair_by_bisection(mmdb::Atom *at_1,  // CA
                                         mmdb::Atom *at_2,  // CB
                                         mmdb::Atom *at_3,  // CG
                                         double bl,
                                         double alpha // angle btwn the two H atoms
                                         ) const {

   // bisect the normals
   clipper::Coord_orth at_1_pos = co(at_1);
   clipper::Coord_orth at_2_pos = co(at_2);
   clipper::Coord_orth at_3_pos = co(at_3);

   clipper::Coord_orth vec_1_to_2(at_2_pos-at_1_pos);
   clipper::Coord_orth vec_3_to_2(at_2_pos-at_3_pos);
   clipper::Coord_orth vec_1_to_2_uv(vec_1_to_2.unit());
   clipper::Coord_orth vec_3_to_2_uv(vec_3_to_2.unit());

   // vector from point to mid-atom
   clipper::Coord_orth bisect_delta = 0.5 * (vec_1_to_2_uv + vec_3_to_2_uv);
   clipper::Coord_orth bisect_delta_uv(bisect_delta.unit());

   // vector from CA->CG
   clipper::Coord_orth vec_1_to_3 = at_3_pos - at_1_pos;
   clipper::Coord_orth vec_1_to_3_uv(vec_1_to_3.unit());

   // cpu, the vector between the H atoms is along this vector
   clipper::Coord_orth cpu(clipper::Coord_orth::cross(vec_1_to_3_uv, bisect_delta_uv));

   double scale_fac_bisector = bl * sin(0.5*(M_PI-alpha));
   double scale_fac_cpu      = bl * cos(0.5*(M_PI-alpha));

   clipper::Coord_orth Hp1 = at_2_pos + scale_fac_bisector * bisect_delta_uv - scale_fac_cpu * cpu;
   clipper::Coord_orth Hp2 = at_2_pos + scale_fac_bisector * bisect_delta_uv + scale_fac_cpu * cpu;

   return std::pair<clipper::Coord_orth, clipper::Coord_orth> (Hp1, Hp2);
}

clipper::Coord_orth
coot::reduce::position_by_tetrahedron(mmdb::Atom *at_central,
                                      mmdb::Atom *at_n_1,
                                      mmdb::Atom *at_n_2,
                                      mmdb::Atom *at_n_3,
                                      double bl) const {

   clipper::Coord_orth at_c_pos = co(at_central);
   clipper::Coord_orth at_n1_pos = co(at_n_1);
   clipper::Coord_orth at_n2_pos = co(at_n_2);
   clipper::Coord_orth at_n3_pos = co(at_n_3);
   clipper::Coord_orth vec_1_to_c(at_c_pos-at_n1_pos);
   clipper::Coord_orth vec_2_to_c(at_c_pos-at_n2_pos);
   clipper::Coord_orth vec_3_to_c(at_c_pos-at_n3_pos);
   clipper::Coord_orth vec_1_to_c_uv(vec_1_to_c.unit());
   clipper::Coord_orth vec_2_to_c_uv(vec_2_to_c.unit());
   clipper::Coord_orth vec_3_to_c_uv(vec_3_to_c.unit());

   clipper::Coord_orth under_pos = 0.3333333333 *
      (vec_1_to_c_uv + vec_2_to_c_uv + vec_3_to_c_uv);
   clipper::Coord_orth under_pos_uv(under_pos.unit());

   clipper::Coord_orth H_pos = at_c_pos + bl * under_pos_uv;
   return H_pos;
}

void
coot::reduce::setup_default_bond_lengths(double *bl_aliph_p,
                                         double *bl_arom_p,
                                         double *bl_amino_p,
                                         double *bl_oh_p,
                                         double *bl_sh_p,
                                         bool go_nuclear) {
   // electron cloud
   *bl_aliph_p = 0.97;
   *bl_arom_p  = 0.93;
   *bl_amino_p = 0.86;
   *bl_oh_p    = 0.84;
   *bl_sh_p    = 1.2;

   if (go_nuclear) {
      *bl_aliph_p = 1.089;
      *bl_arom_p  = 1.082;
      *bl_amino_p = 1.016;
      *bl_oh_p    = 0.970;
      *bl_sh_p    = 1.338;
   }

}

coot::reduce::add_hydrogen_atoms_result_t
coot::reduce::add_hydrogen_atoms(bool go_nuclear) {

   add_hydrogen_atoms_result_t result = FAIL;

   double bl_aliph = 0.97;
   double bl_arom  = 0.93;
   double bl_amino = 0.86;
   double bl_oh    = 0.84;
   double bl_sh    = 1.2;

   setup_default_bond_lengths(&bl_aliph, &bl_arom, &bl_amino, &bl_oh, &bl_sh, go_nuclear);

   if (mol) {
      result = add_riding_hydrogens(bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);
      mol->FinishStructEdit();
   }
   return result;
}

void
coot::reduce::add_hydrogens_to_residue(mmdb::Residue *residue_p,
                                       mmdb::Residue *residue_prev_p, // possibly undefined
                                       bool go_nuclear_flag) {

   // electron cloud
   double bl_aliph = 0.97;
   double bl_arom  = 0.93;
   double bl_amino = 0.86;
   double bl_oh    = 0.84;
   double bl_sh    = 1.2;
   setup_default_bond_lengths(&bl_aliph, &bl_arom, &bl_amino, &bl_oh, &bl_sh, go_nuclear_flag);

   add_riding_hydrogens_to_residue(residue_p, residue_prev_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);

}


void
coot::reduce::add_riding_hydrogens_to_residue(mmdb::Residue *residue_p,
                                              mmdb::Residue *residue_prev_p,
                                              double bl_aliph,
                                              double bl_arom,
                                              double bl_amino,
                                              double bl_oh,
                                              double bl_sh) {

   bool done = add_riding_hydrogens(residue_p, residue_prev_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);

   if (! done) {
      hydrogen_placement_by_dictionary(residue_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);
   } else {
      // if this was a conventional residue, then if this was the N-terminus, we
      // want to ad NH3+ hydrogens too.
      if (! residue_prev_p) {
         double bl_amino = 0.86; // add 0.03 (0.89) to match richardson reduce length. Curious
         torsion_info_t ti(" C  ", " CA ", " N  ", bl_amino, 109, 180);
         add_methyl_Hs(" H1 ", " H2 ", " H3 ", ti, residue_p); // not methyl
      }
   }
}

coot::reduce::add_hydrogen_atoms_result_t
coot::reduce::add_riding_hydrogens(double bl_aliph,
                                   double bl_arom,
                                   double bl_amino,
                                   double bl_oh,
                                   double bl_sh) {

   add_hydrogen_atoms_result_t result = FAIL; // no model, no hydrogens

   int imod = 1;
   mmdb::Model *model_p = mol->GetModel(imod);
   if (model_p) {
      result = SUCCESS; // downgraded below by any residue that misses out
      mmdb::Chain *chain_p;
      int n_chains = model_p->GetNumberOfChains();
      for (int ichain=0; ichain<n_chains; ichain++) {
         chain_p = model_p->GetChain(ichain);
         int nres = chain_p->GetNumberOfResidues();
         mmdb::Residue *residue_p;
         mmdb::Residue *residue_prev_p;
         for (int ires=0; ires<nres; ires++) {
            residue_p = chain_p->GetResidue(ires);
            if (ires > 0)
               residue_prev_p = chain_p->GetResidue(ires-1);
            else
               residue_prev_p = 0;
            // what about strange missing residues - where we can place the CA HA
            // (but not the N's H).
            bool done = add_riding_hydrogens(residue_p, residue_prev_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);
            // std::cout << "for residue_p " << coot::residue_spec_t(residue_p) << " done status " << done << std::endl;
            if (! done) {
               if (! hydrogen_placement_by_dictionary(residue_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh))
                  result = SOME_ATOMS_MISSING;
            } else {
               // if this was a conventional residue, then if this was the N-terminus, we
               // want to ad NH3+ hydrogens too.
               if (ires==0) {
                  double bl_amino = 0.86; // add 0.03 (0.89) to match richardson reduce length. Curious
                  torsion_info_t ti(" C  ", " CA ", " N  ", bl_amino, 109, 180);
                  add_methyl_Hs(" H1 ", " H2 ", " H3 ", ti, residue_p); // not methyl
               }
            }
         }
      }
   }

   mol->FinishStructEdit();

   // spin methyls and hydroxyls - work on cliques

   spinables.cliquize();
   // std::vector<std::vector<atom_with_attached_Hs> > cliques = spinables.get_cliques();

   // debug
   if (false) {
      std::cout << "--------------------------- " << spinables.cliques.size() << " cliques ----------------"
                << std::endl;
      for (std::size_t icl=0; icl<spinables.cliques.size(); icl++) {
         if (spinables.cliques[icl].size() > 1) {
            std::cout << "    " << icl << " --- " << std::endl;
            for (std::size_t j=0; j<spinables.cliques[icl].size(); j++) {
               const atom_with_attached_Hs &typed_atom = spinables.cliques[icl][j];
               std::cout << "      " << atom_spec_t(typed_atom.at) << std::endl;
            }
         }
      }
   }

   // The amide flips first: they move heavy atoms, so they are the biggest change
   // to the network that the His and the hydroxyls are then chosen against.
   find_best_amide_flips(imol);

   // Now, which N has the H on the HISs?
   model_p = mol->GetModel(imod);
   if (model_p) {
      mmdb::Chain *chain_p;
      int n_chains = model_p->GetNumberOfChains();
      for (int ichain=0; ichain<n_chains; ichain++) {
         chain_p = model_p->GetChain(ichain);
         if (chain_p) {
            int nres = chain_p->GetNumberOfResidues();
            for (int ires=0; ires<nres; ires++) {
               mmdb::Residue *residue_p = chain_p->GetResidue(ires);
               if (residue_p) {
                  std::string res_name = residue_p->GetResName();
                  if (res_name == "HIS") {
                     find_best_his_protonation_orientation(residue_p, imol, bl_amino);
                  }
               }
            }
         }
      }
   }

   // Now orient the OH (and SH) hydrogens (after the HIS H, so that they can
   // see the HIS donors).
   spin_search_hydroxyls(imol);

   return result;
}

// only call this with a valid residue_p
//
// return a status indication that this residue type was handled
//
bool
coot::reduce::add_riding_hydrogens(mmdb::Residue *residue_p, mmdb::Residue *residue_prev_p,
                                   double bl_aliph,
                                   double bl_arom,
                                   double bl_amino,
                                   double bl_oh,
                                   double bl_sh) {

   bool done = false;
   std::string res_name = residue_p->GetResName();
   double bl_HN    = bl_amino;
   if (res_name == "ALA") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      torsion_info_t torsion_1(" N  ", " CA ", " CB ", bl_aliph, 109, 180);
      add_methyl_Hs(" HB1", " HB2", " HB3", torsion_1, residue_p);
      done = true;
   }
   if (res_name == "CYS") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " SG ", bl_aliph, 107, residue_p);
      add_SH_H(" HG ", " SG ", " CB ", " CA ", bl_sh, 109.5, 180, residue_p);
      done = true;
   }
   if (res_name == "ASP") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      done = true;
   }
   if (res_name == "GLU") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " CD ", bl_aliph, 107, residue_p);
      done = true;
   }
   if (res_name == "PHE") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_aromatic_hydrogen(" HD1", " CG ", " CD1", " CE1", bl_arom, residue_p);
      add_aromatic_hydrogen(" HE1", " CD1", " CE1", " CZ ", bl_arom, residue_p);
      add_aromatic_hydrogen(" HD2", " CG ", " CD2", " CE2", bl_arom, residue_p);
      add_aromatic_hydrogen(" HE2", " CD2", " CE2", " CZ ", bl_arom, residue_p);
      add_aromatic_hydrogen(" HZ ", " CE1", " CZ ", " CE2", bl_arom, residue_p);
      done = true;
   }
   if (res_name == "GLY") {
      add_main_chain_hydrogens(residue_p, residue_prev_p, true);
      done = true;
   }
   if (res_name == "HIS") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_his_ring_C_Hs(residue_p, bl_arom);
      done = true;
   }
   if (res_name == "ILE") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens("HG12", "HG13", " CB ", " CG1", " CD1", bl_aliph, 107, residue_p);
      torsion_info_t ti(" CB ", " CG1", " CD1", bl_aliph, 109, 180);
      add_methyl_Hs("HD11", "HD12", "HD13", ti, residue_p);
      torsion_info_t t2(" CA ", " CB ", " CG2", bl_aliph, 109, 180);
      add_methyl_Hs("HG21", "HG22", "HG23", t2, residue_p);
      add_tetrahedral_hydrogen(" HB ", " CB ", " CA ", " CG1", " CG2", bl_aliph, residue_p);
      done = true;
   }
   if (res_name == "LYS") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " CD ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HD2", " HD3", " CG ", " CD ", " CE ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HE2", " HE3", " CD ", " CE ", " NZ ", bl_aliph, 107, residue_p);
      torsion_info_t ti(" CD ", " CE ", " NZ ", bl_aliph, 109, 180);
      add_methyl_Hs(" HZ1", " HZ2", " HZ3", ti, residue_p);
      done = true;
   }
   if (res_name == "LEU") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      torsion_info_t t1(" CB ", " CG ", " CD1", bl_aliph, 109, 180);
      torsion_info_t t2(" CB ", " CG ", " CD2", bl_aliph, 109, 180);
      add_methyl_Hs("HD11", "HD12", "HD13", t1, residue_p);
      add_methyl_Hs("HD21", "HD22", "HD23", t2, residue_p);
      add_tetrahedral_hydrogen(" HG ", " CG ", " CB ", " CD1", " CD2", bl_aliph, residue_p);
      done = true;
   }
   if (res_name == "MET") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " SD ", bl_aliph, 107, residue_p);
      torsion_info_t t1(" CG ", " SD ", " CE", bl_aliph, 109, 180);
      add_methyl_Hs(" HE1", " HE2", " HE3", t1, residue_p);
      done = true;
   }
   if (res_name == "MSE") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " SE ", bl_aliph, 107, residue_p);
      torsion_info_t t1(" CG ", " SE ", " CE", bl_aliph, 109, 180);
      add_methyl_Hs(" HE1", " HE2", " HE3", t1, residue_p);
      done = true;
   }
   if (res_name == "ASN") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_amino_hydrogens("HD21", "HD22", " ND2", " CG ", " OD1", bl_amino, residue_p);
      done = true;
   }
   if (res_name == "PRO") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " CD ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HD2", " HD3", " CG ", " CD ", " N  ", bl_aliph, 107, residue_p);
      done = true;
   }
   if (res_name == "GLN") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " CD ", bl_aliph, 107, residue_p);
      add_amino_hydrogens("HE21", "HE22", " NE2", " CD ", " OE1", bl_amino, residue_p);
      done = true;
   }
   if (res_name == "ARG") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HG2", " HG3", " CB ", " CG ", " CD ", bl_aliph, 107, residue_p);
      add_2_sp3_hydrogens(" HD2", " HD3", " CG ", " CD ", " NE ", bl_aliph, 107, residue_p);
      add_guanidinium_hydrogens(residue_p);
      done = true;
   }
   if (res_name == "SER") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " OG ", bl_aliph, 107, residue_p);
      add_OH_H(" HG ", " OG ", " CB ", " CA ", bl_oh, 109.5, 180, residue_p);
      done = true;
   }
   if (res_name == "THR") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_tetrahedral_hydrogen(" HB ", " CB ", " CA ", " OG1", " CG2", bl_aliph, residue_p);
      torsion_info_t ti(" CA ", " CB ", " CG2", bl_aliph, 109, 180);
      add_methyl_Hs("HG21", "HG22", "HG23", ti, residue_p);
      add_OH_H(" HG1", " OG1", " CB ", " CA ", bl_oh, 109.5, 180, residue_p);
      done = true;
   }
   if (res_name == "VAL") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      torsion_info_t t1(" CA ", " CB ", " CG1 ", bl_aliph, 109, 180);
      torsion_info_t t2(" CA ", " CB ", " CG2 ", bl_aliph, 109, 180);
      add_methyl_Hs("HG11", "HG12", "HG13", t1, residue_p);
      add_methyl_Hs("HG21", "HG22", "HG23", t2, residue_p);
      add_tetrahedral_hydrogen(" HB ", " CB ", " CA ", " CG1", " CG2", bl_aliph, residue_p);
      done = true;
   }
   if (res_name == "TRP") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_trp_indole_hydrogens(residue_p, bl_HN, bl_arom);
      done = true;
   }
   if (res_name == "TYR") {
      add_main_chain_hydrogens(residue_p, residue_prev_p);
      add_2_sp3_hydrogens(" HB2", " HB3", " CA ", " CB ", " CG ", bl_aliph, 107, residue_p);
      add_aromatic_hydrogen(" HD1", " CG ", " CD1", " CE1", bl_arom, residue_p);
      add_aromatic_hydrogen(" HE1", " CD1", " CE1", " CZ ", bl_arom, residue_p);
      add_aromatic_hydrogen(" HD2", " CG ", " CD2", " CE2", bl_arom, residue_p);
      add_aromatic_hydrogen(" HE2", " CD2", " CE2", " CZ ", bl_arom, residue_p);
      add_OH_H(" HH ", " OH ", " CZ ", " CE1", bl_oh, 109.5, 180, residue_p);
      done = true;
   }
   return done;
}

// is_gly is false by default
void
coot::reduce::add_main_chain_hydrogens(mmdb::Residue *residue_p, mmdb::Residue *residue_prev_p,
                                       bool is_gly) {

   if (is_gly) {
      double bl = 0.97;
      add_2_sp3_hydrogens(" HA2", " HA3", " N  ", " CA ", " C  ", bl, 107, residue_p);
      add_main_chain_H(residue_p, residue_prev_p);
   } else {
      add_main_chain_HA(residue_p);
      std::string residue_name(residue_p->GetResName());
      if (util::is_standard_amino_acid_name(residue_name))
         if (residue_name != "PRO")
            add_main_chain_H(residue_p, residue_prev_p);
   }
}


// The H on the N
// This function can be (is) called for the first residue in a chain, that is the N-terminus
// and doesn't have a previous residue. That is checked for.
void
coot::reduce::add_main_chain_H(mmdb::Residue *residue_p, mmdb::Residue *residue_prev_p) {

   if (residue_prev_p) {
      // Try position by torsion based on O-C-N-H
      double bl = 0.86;
      if (residue_p->isNTerminus()) {
         // NH3+ - needs spin search - these are not riding
      } else {

         std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
         for (unsigned int i=0; i<alt_confs.size(); i++) {
            bool is_own = false;
            mmdb::Atom *at_ca     = get_atom_for_alt_conf(residue_p, " CA ", alt_confs[i], &is_own);
            mmdb::Atom *at_n      = get_atom_for_alt_conf(residue_p, " N  ", alt_confs[i], &is_own);
            mmdb::Atom *at_c_prev = get_atom_for_alt_conf(residue_prev_p, " C  ", alt_confs[i], &is_own);
            mmdb::Atom *at_o_prev = get_atom_for_alt_conf(residue_prev_p, " O  ", alt_confs[i], &is_own);
            if (at_ca && at_n && at_c_prev && at_o_prev && is_own) {

               clipper::Coord_orth at_c_pos  = co(at_c_prev);
               clipper::Coord_orth at_o_pos  = co(at_o_prev);
               clipper::Coord_orth at_n_pos  = co(at_n);
               clipper::Coord_orth at_ca_pos = co(at_ca);
               double angle = clipper::Util::d2rad(125.0);
               clipper::Coord_orth H_pos(at_ca_pos, at_c_pos, at_n_pos, bl, angle, M_PI);
               mmdb::realtype bf = at_n->tempFactor;
               add_hydrogen_atom(" H  ", H_pos, bf, alt_confs[i], residue_p);
            }
         }
      }
   }
}

// like above but for ligands (both second neighbours come from ligand residue)
void
coot::reduce::add_amino_single_H(const std::string &H_at_name,
                                 const std::string &first_neighb,
                                 const std::vector<std::string> &second_neighb_vec,
                                 double bl,
                                 mmdb::Residue *residue_p) {

   if (second_neighb_vec.size() == 2) {
      add_amino_single_H(H_at_name, second_neighb_vec[0], first_neighb, second_neighb_vec[1], bl, residue_p);
   }
}

// add H to second atom by bisection
void
coot::reduce::add_amino_single_H(const std::string &H_at_name,
                                 const std::string &at_name_1,
                                 const std::string &at_name_2,
                                 const std::string &at_name_3,
                                 double bl,
                                 mmdb::Residue *residue_p) {

   add_trp_indole_hydrogen(H_at_name, at_name_1, at_name_2, at_name_3, bl, residue_p);
}


// The H on the CA
void
coot::reduce::add_main_chain_HA(mmdb::Residue *residue_p) {

   double bl = 0.97;


   // PDBv3 FIXME
   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_ca = get_atom_for_alt_conf(residue_p, " CA ", alt_confs[i], &is_own);
      mmdb::Atom *at_n1 = get_atom_for_alt_conf(residue_p, " C  ", alt_confs[i], &is_own);
      mmdb::Atom *at_n2 = get_atom_for_alt_conf(residue_p, " N  ", alt_confs[i], &is_own);
      mmdb::Atom *at_n3 = get_atom_for_alt_conf(residue_p, " CB ", alt_confs[i], &is_own);
      if (at_ca && at_n1 && at_n2 && at_n3 && is_own) {
         clipper::Coord_orth pos = position_by_tetrahedron(at_ca, at_n1, at_n2, at_n3, bl);
         mmdb::realtype bf = at_ca->tempFactor;
         add_hydrogen_atom(" HA ", pos, bf, alt_confs[i], residue_p);
      }
   }
}

// An atom of this alt conf - or, because an atom with a blank alt conf is shared
// by every conformer, that atom when this alt conf has none of its own.
//
// *is_own_p is set true if the atom found really does carry alt_conf, and is
// otherwise left alone - so the same flag can be passed to each atom of a group
// and then tested: if no atom of the group carries alt_conf then the group is
// common to all the conformers and is placed on the blank alt conf's pass.
//
mmdb::Atom *
coot::reduce::get_atom_for_alt_conf(mmdb::Residue *residue_p,
                                    const std::string &at_name,
                                    const std::string &alt_conf,
                                    bool *is_own_p) const {

   if (! residue_p) return 0;
   mmdb::Atom *at = residue_p->GetAtom(at_name.c_str(), 0, alt_conf.c_str());
   if (at) {
      if (is_own_p) *is_own_p = true;
      return at;
   }
   if (alt_conf.empty()) return 0; // nothing to fall back to
   return residue_p->GetAtom(at_name.c_str(), 0, "");
}

mmdb::Atom *
coot::reduce::add_hydrogen_atom(std::string atom_name, clipper::Coord_orth &pos,
                                mmdb::realtype bf,
                                const std::string &altconf,
                                mmdb::Residue *residue_p) {

   mmdb::Atom *new_H = new mmdb::Atom;
   new_H->SetAtomName(atom_name.c_str());
   new_H->SetElementName(" H"); // PDBv3 FIXME
   new_H->SetCoordinates(pos.x(), pos.y(), pos.z(), 1.0, bf);
   if (! altconf.empty())
      strncpy(new_H->altLoc, altconf.c_str(), 18); // 19 is mmdb limit, I think

   // now test if the atom is there already.
   //
   // It it was, then modify the coords and if not, then add it as before

   int n_atoms = residue_p->GetNumberOfAtoms();
   mmdb::Atom **residue_atoms = 0;
   mmdb::Atom *at = 0;
   bool already_exits = 0;
   residue_p->GetAtomTable(residue_atoms, n_atoms);
   for (int i=0; i<n_atoms; i++) {
      std::string residue_atom_name = residue_atoms[i]->name;
      std::string residue_atom_alt_conf  = residue_atoms[i]->altLoc;
      if (residue_atom_name == atom_name) {
         if (residue_atom_alt_conf == altconf) {
            already_exits = true;
            at = residue_atoms[i];
            break;
         }
      }
   }

   if (! already_exits) {
      residue_p->AddAtom(new_H);
      return new_H;
   } else {
      delete new_H;
      at->SetCoordinates(pos.x(), pos.y(), pos.z(), 1.0, bf);
      return at;
   }
}

// this is also called for the hydrogens on a LYS NZ.
//
void
coot::reduce::add_methyl_Hs(const std::string &at_name_1,  // HB1 (for example)
                            const std::string &at_name_2,  // HB2 + 120 degress
                            const std::string &at_name_3,  // HB3 - 120 degree
                            torsion_info_t torsion_1, torsion_info_t torsion_2,
                            mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      clipper::Coord_orth p11;
      clipper::Coord_orth p12;
      clipper::Coord_orth p13;
      clipper::Coord_orth p21;
      clipper::Coord_orth p22;
      clipper::Coord_orth p23;
      bool have_1 = false;
      bool have_2 = false;
      bool is_own = false;
      mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         have_1 = true;
         p11 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg));
         p12 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg + 120));
         p13 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg - 120));
      }
      is_own = false;
      at_1 = get_atom_for_alt_conf(residue_p, torsion_2.at_name_1, alt_confs[i], &is_own);
      at_2 = get_atom_for_alt_conf(residue_p, torsion_2.at_name_2, alt_confs[i], &is_own);
      at_3 = get_atom_for_alt_conf(residue_p, torsion_2.at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         have_2 = true;
         p21 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_2.bond_length,
                                                    clipper::Util::d2rad(torsion_2.angle_deg),
                                                    clipper::Util::d2rad(torsion_2.torsion_deg));
         p22 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_2.bond_length,
                                                     clipper::Util::d2rad(torsion_2.angle_deg),
                                                     clipper::Util::d2rad(torsion_2.torsion_deg + 120));
         p23 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_2.bond_length,
                                                     clipper::Util::d2rad(torsion_2.angle_deg),
                                                     clipper::Util::d2rad(torsion_2.torsion_deg - 120));
      }

      // can construct result differently if we only have either p1 or p2.  THis will do for now.
      //
      if (have_1) {
         // this may make them too short. Hmm.
//          clipper::Coord_orth pav_1 = 0.5 * (p11 + p21);
//          clipper::Coord_orth pav_2 = 0.5 * (p12 + p22);
//          clipper::Coord_orth pav_3 = 0.5 * (p13 + p23);
         clipper::Coord_orth pav_1 = p11;
         clipper::Coord_orth pav_2 = p12;
         clipper::Coord_orth pav_3 = p13;
         if (at_3) {
            mmdb::realtype bf = at_3->tempFactor;
            mmdb::Atom *at_H_0 = add_hydrogen_atom(at_name_1, pav_1, bf, alt_confs[i], residue_p);
            mmdb::Atom *at_H_1 = add_hydrogen_atom(at_name_2, pav_2, bf, alt_confs[i], residue_p);
            mmdb::Atom *at_H_2 = add_hydrogen_atom(at_name_3, pav_3, bf, alt_confs[i], residue_p);
            std::vector<mmdb::Atom *> h_atoms(3);
            h_atoms[0] = at_H_0;
            h_atoms[1] = at_H_1;
            h_atoms[2] = at_H_2;
            spinables.add(at_3, atom_with_attached_Hs::METHYL, h_atoms);
         }
      }
   }
}
void 
coot::reduce::add_methyl_Hs(const std::string &at_name_1,  // HB1 (for example)
                            const std::string &at_name_2,  // HB2 + 120 degress
                            const std::string &at_name_3,  // HB3 - 120 degree
                            torsion_info_t torsion_1,
                            mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      clipper::Coord_orth p11;
      clipper::Coord_orth p12;
      clipper::Coord_orth p13;
      bool have_1 = false;
      bool is_own = false;
      mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, torsion_1.at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         have_1 = true;
         p11 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg));
         p12 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg + 120));
         p13 = position_by_bond_length_angle_torsion(at_1, at_2, at_3,
                                                     torsion_1.bond_length,
                                                     clipper::Util::d2rad(torsion_1.angle_deg),
                                                     clipper::Util::d2rad(torsion_1.torsion_deg - 120));
      }
      if (have_1) {

         clipper::Coord_orth pav_1 = p11;
         clipper::Coord_orth pav_2 = p12;
         clipper::Coord_orth pav_3 = p13;
         mmdb::realtype bf = at_3->tempFactor;
         mmdb::Atom *at_0 = add_hydrogen_atom(at_name_1, pav_1, bf, alt_confs[i], residue_p);
         mmdb::Atom *at_1 = add_hydrogen_atom(at_name_2, pav_2, bf, alt_confs[i], residue_p);
         mmdb::Atom *at_2 = add_hydrogen_atom(at_name_3, pav_3, bf, alt_confs[i], residue_p);
         std::vector<mmdb::Atom *> h_atoms(3);
         h_atoms[0] = at_0;
         h_atoms[1] = at_1;
         h_atoms[2] = at_2;
         spinables.add(at_3, atom_with_attached_Hs::METHYL, h_atoms);
      }
   }
}


// choose_only_farthest_position is default false.
// if choose_only_farthest_position is true, only add the H_at_name_1 and
// add it in the position that is furthese from the averge of the second neighbours
// e.g. the single H on the N of piperidine.
//
void
coot::reduce::add_2_sp3_hydrogens(const std::string &H_at_name_1,
                                  const std::string &H_at_name_2,
                                  const std::string &at_name_1,
                                  const std::string &at_name_2,
                                  const std::string &at_name_3,
                                  double bond_length,
                                  double angle_between_Hs, // in degrees
                                  mmdb::Residue *residue_p,
                                  bool choose_only_farthest_position) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {

      bool is_own = false;
      mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         std::pair<clipper::Coord_orth, clipper::Coord_orth> Hs =
            position_pair_by_bisection(at_1, at_2, at_3, bond_length,
                                       clipper::Util::d2rad(angle_between_Hs));
         mmdb::realtype bf = at_2->tempFactor;
         if (! choose_only_farthest_position) {
            add_hydrogen_atom(H_at_name_1, Hs.first,  bf, alt_confs[i], residue_p);
            add_hydrogen_atom(H_at_name_2, Hs.second, bf, alt_confs[i], residue_p);
         } else {
            clipper::Coord_orth at_pos_1 = co(at_1);
            clipper::Coord_orth at_pos_3 = co(at_3);
            clipper::Coord_orth mp(0.5 * (at_pos_1 + at_pos_3));
            double d1 = (Hs.first).lengthsq();
            double d2 = (Hs.second).lengthsq();
            if (d1 > d2)
               add_hydrogen_atom(H_at_name_1, Hs.first,  bf, alt_confs[i], residue_p);
            else
               add_hydrogen_atom(H_at_name_1, Hs.second, bf, alt_confs[i], residue_p);
         }
      } else {
         if (!alt_confs[i].empty()) {
            if (verbose_output) {
               std::cout << "Residue " << residue_spec_t(residue_p) << " " << residue_p->GetResName()
                         << " alt-conf \"" << alt_confs[i] << "\"" << std::endl;
               if (false) { // 20240325-PE useful for debugging - but normally it's noise
                  std::cout << "Fail to add " << H_at_name_1 << " " << H_at_name_2 << " at_1: " << at_1 << std::endl;
                  std::cout << "            " << H_at_name_1 << " " << H_at_name_2 << " at_2: " << at_2 << std::endl;
                  std::cout << "            " << H_at_name_1 << " " << H_at_name_2 << " at_3: " << at_3 << std::endl;
               }
            }
         }
      }
   }
}

// choose_only_farthest_position is default false.
// if choose_only_farthest_position is true, only add the H_at_name_1 and
// add it in the position that is furthese from the averge of the second neighbours
//
void
coot::reduce::add_2_sp3_hydrogens(const std::string &H_at_name_1,
                                  const std::string &H_at_name_2,
                                  const std::string &first_neighb,
                                  const std::vector<std::string> &second_neighb_vec,
                                  double bond_length,
                                  double angle_between_Hs, // in degrees
                                  mmdb::Residue *residue_p,
                                  bool choose_only_farthest_position) {

   if (second_neighb_vec.size() == 2) {
      const std::string &second_1 = second_neighb_vec[0];
      const std::string &second_2 = second_neighb_vec[1];
      add_2_sp3_hydrogens(H_at_name_1, H_at_name_2, second_1, first_neighb, second_2, bond_length,
                          angle_between_Hs, residue_p, choose_only_farthest_position);
   } else {
      std::cout << "WARNING:: in add_2_sp3_hydrogens() second_neighb_vec.size() is "
                << second_neighb_vec.size() << std::endl;
   }
}



void
coot::reduce::add_tetrahedral_hydrogen(const std::string &H_at_name,
                                       const std::string &at_central_name,
                                       const std::string &neighb_at_name_1,
                                       const std::string &neighb_at_name_2,
                                       const std::string &neighb_at_name_3,
                                       double bond_length,
                                       mmdb::Residue *residue_p) {

   // Like on a CB of VAL
   //
   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_central = get_atom_for_alt_conf(residue_p, at_central_name, alt_confs[i], &is_own);
      mmdb::Atom *at_n_1 = get_atom_for_alt_conf(residue_p, neighb_at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_n_2 = get_atom_for_alt_conf(residue_p, neighb_at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_n_3 = get_atom_for_alt_conf(residue_p, neighb_at_name_3, alt_confs[i], &is_own);
      if (at_central && at_n_1 && at_n_2 && at_n_3 && is_own) {
         clipper::Coord_orth H_pos = position_by_tetrahedron(at_central, at_n_1, at_n_2, at_n_3,
                                                             bond_length);
         mmdb::realtype bf = at_central->tempFactor;
         add_hydrogen_atom(H_at_name, H_pos,  bf, alt_confs[i], residue_p);
      }
   }
}

void
coot::reduce::add_tetrahedral_hydrogen(const std::string &H_at_name,
                                       const std::string &first_neighb,
                                       const std::vector<std::string> &second_neighb_vec,
                                       double bl, mmdb::Residue *residue_p) {

   if (false) {
      std::cout << "atom " << first_neighb << " has " << second_neighb_vec.size()
                << " neighbours" << std::endl;
      for (unsigned int i=0; i<second_neighb_vec.size(); i++)
         std::cout << "   " << second_neighb_vec[i] << std::endl;
   }

   if (second_neighb_vec.size() == 3)
      add_tetrahedral_hydrogen(H_at_name, first_neighb,
                               second_neighb_vec[0],
                               second_neighb_vec[1],
                               second_neighb_vec[2],
                               bl, residue_p);
   else
      std::cout << "WARNING:: atom " << first_neighb << " had " << second_neighb_vec.size()
                << " neighbours  (not 3)" << std::endl;
}


// This does alphiphatic hydrogens just as well, also aldehyde hydrogens
void
coot::reduce::add_aromatic_hydrogen(const std::string &H_at_name,
                                    const std::string &neighb_at_name_1,
                                    const std::string &neighb_at_name_2, // add to this
                                    const std::string &neighb_at_name_3,
                                    double bl, mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_n_1 = get_atom_for_alt_conf(residue_p, neighb_at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_n_2 = get_atom_for_alt_conf(residue_p, neighb_at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_n_3 = get_atom_for_alt_conf(residue_p, neighb_at_name_3, alt_confs[i], &is_own);
      if (at_n_1 && at_n_2 && at_n_3 && is_own) {
         mmdb::realtype bf = at_n_2->tempFactor;
         clipper::Coord_orth H_pos = position_by_bisection(at_n_1, at_n_2, at_n_3, bl);
         add_hydrogen_atom(H_at_name, H_pos, bf, alt_confs[i], residue_p);
      } else {
         bool absent = (! residue_p->GetAtom(neighb_at_name_1.c_str(), 0, 0)) ||
                       (! residue_p->GetAtom(neighb_at_name_2.c_str(), 0, 0)) ||
                       (! residue_p->GetAtom(neighb_at_name_3.c_str(), 0, 0));
         if (absent) // otherwise the group simply belongs to a different alt conf
         std::cout << "WARNING:: in add_aromatic_hydrogen() Residue " << residue_spec_t(residue_p)
                   << " " << residue_p->GetResName()
                   << " alt-conf \"" << alt_confs[i] << "\""
                   << " missing atom" << std::endl;
         if (false) { // 20240325-PE useful for debugging - but normally it's noise
            std::cout << "Fail to add " << neighb_at_name_1 << " at_1: " << at_n_1 << std::endl;
            std::cout << "            " << neighb_at_name_2 << " at_2: " << at_n_2 << std::endl;
            std::cout << "            " << neighb_at_name_3 << " at_3: " << at_n_3 << std::endl;
         }
      }
   }
}

void
coot::reduce::add_amino_hydrogens(const std::string &H_at_name_1,
                                  const std::string &H_at_name_2,
                                  const std::string &at_name_1,   // NE2
                                  const std::string &at_name_2,   // CG
                                  const std::string &at_name_3,   // OE1
                                  double bl_amino,
                                  mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_n_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_n_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_n_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_confs[i], &is_own);
      if (at_n_1 && at_n_2 && at_n_3 && is_own) {
         bool add_them = true;
         std::string res_name(residue_p->GetResName());
         if (res_name == "ASN") {
            if (is_linked(at_name_1, residue_p)) {
               // Don't add hydrogens on ND2 linked to NAG
               add_them = false;
               // Should add one sp2 Hydrogen atom here
            }
         }
         if (add_them) {
            clipper::Coord_orth Hp1 = position_by_bond_length_angle_torsion(at_n_3, at_n_2, at_n_1,
                                                                         bl_amino,
                                                                         clipper::Util::d2rad(120),
                                                                         clipper::Util::d2rad(180));
            clipper::Coord_orth Hp2 = position_by_bond_length_angle_torsion(at_n_3, at_n_2, at_n_1,
                                                                         bl_amino,
                                                                         clipper::Util::d2rad(120),
                                                                         clipper::Util::d2rad(0));
            mmdb::realtype bf = at_n_1->tempFactor;
            add_hydrogen_atom(H_at_name_1, Hp1, bf, alt_confs[i], residue_p);
            add_hydrogen_atom(H_at_name_2, Hp2, bf, alt_confs[i], residue_p);
         }
      } else {
         std::cout << "WARNING:: in add_amino_hydrogens() " << residue_spec_t(residue_p) << " "
                   << residue_p->GetResName() << " alt-conf \"" << alt_confs[i] << "\""
                   << " missing neighb atom" << std::endl;
         if (false) { // 20240325-PE useful for debugging - but normally it's noise
            std::cout << "Fail to add " << at_name_1 << " at_1: " << at_name_1 << " " << at_n_1 << std::endl;
            std::cout << "            " << at_name_2 << " at_2: " << at_name_2 << " " << at_n_2 << std::endl;
            std::cout << "            " << at_name_3 << " at_3: " << at_name_3 << " " << at_n_3 << std::endl;
         }
      }
   }
}

void
coot::reduce::add_amino_hydrogens(const std::string &H_at_name_1,
                                  const std::string &H_at_name_2,
                                  const std::string &first_neighb,
                                  const std::vector<std::string> &second_neighb_vec,
                                  const std::map<std::string, std::vector<std::string> > &third_neighb_map,
                                  double bl_amino,
                                  mmdb::Residue *residue_p) {

   if (second_neighb_vec.size() > 0) {
      std::string second = second_neighb_vec[0];
      std::map<std::string, std::vector<std::string> >::const_iterator it;
      it = third_neighb_map.find(second);
      if (it != third_neighb_map.end()) {
         std::vector<std::string> thirds = it->second;
         if (thirds.size() > 0) {
            const std::string &third = thirds[0];
            add_amino_hydrogens(H_at_name_1, H_at_name_2, first_neighb, second, third, bl_amino, residue_p);
         }
      }
   }
}


void
coot::reduce::add_guanidinium_hydrogens(mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {

      // HE
      std::string H_at_name = " HE ";
      double bl = 0.86;
      bool is_own = false;
      mmdb::Atom *at_n_1 = get_atom_for_alt_conf(residue_p, " CD ", alt_confs[i], &is_own);
      mmdb::Atom *at_n_2 = get_atom_for_alt_conf(residue_p, " NE ", alt_confs[i], &is_own);
      mmdb::Atom *at_n_3 = get_atom_for_alt_conf(residue_p, " CZ ", alt_confs[i], &is_own);
      if (at_n_1 && at_n_2 && at_n_3 && is_own) {
         mmdb::realtype bf = at_n_2->tempFactor;
         clipper::Coord_orth H_pos = position_by_bisection(at_n_1, at_n_2, at_n_3, bl);
         add_hydrogen_atom(H_at_name, H_pos, bf, alt_confs[i], residue_p);
      } else {
         bool absent = (! residue_p->GetAtom(" CD ", 0, 0)) ||
                       (! residue_p->GetAtom(" NE ", 0, 0)) ||
                       (! residue_p->GetAtom(" CZ ", 0, 0));
         if (absent) // otherwise the group simply belongs to a different alt conf
         std::cout << "WARNING:: in add_guanidinium_hydrogens() " << residue_spec_t(residue_p)
                   << " " << residue_p->GetResName() << " alt-conf \"" << alt_confs[i] << "\""
                   << " missing neighb atom" << std::endl;

         if (false) { // 20240325-PE useful for debugging - but normally it's noise
            std::cout << "Fail to add guanidinium-H " << " CD " << " at_1: " << at_n_1 << std::endl;
            std::cout << "                          " << " NE " << " at_2: " << at_n_2 << std::endl;
            std::cout << "                          " << " CZ " << " at_3: " << at_n_3 << std::endl;
         }
      }

      // HH[12][12]
      //
      is_own = false;
      at_n_1 = get_atom_for_alt_conf(residue_p, " NE ", alt_confs[i], &is_own);
      at_n_2 = get_atom_for_alt_conf(residue_p, " CZ ", alt_confs[i], &is_own);
      mmdb::Atom *at_nh1 = get_atom_for_alt_conf(residue_p, " NH1", alt_confs[i], &is_own);
      mmdb::Atom *at_nh2 = get_atom_for_alt_conf(residue_p, " NH2", alt_confs[i], &is_own);
      if (at_n_1 && at_n_2 && at_nh1 && at_nh2 && is_own) {
         double bf_nh1 = at_nh1->tempFactor;
         double bf_nh2 = at_nh2->tempFactor;
         double a = clipper::Util::d2rad(120);
         double t = clipper::Util::d2rad(180);
         clipper::Coord_orth hh11 = position_by_bond_length_angle_torsion(at_n_1, at_n_2, at_nh1, bl, a, 0);
         clipper::Coord_orth hh12 = position_by_bond_length_angle_torsion(at_n_1, at_n_2, at_nh1, bl, a, t);
         clipper::Coord_orth hh21 = position_by_bond_length_angle_torsion(at_n_1, at_n_2, at_nh2, bl, a, 0);
         clipper::Coord_orth hh22 = position_by_bond_length_angle_torsion(at_n_1, at_n_2, at_nh2, bl, a, t);
         add_hydrogen_atom("HH11", hh11, bf_nh1, alt_confs[i], residue_p);
         add_hydrogen_atom("HH12", hh12, bf_nh2, alt_confs[i], residue_p);
         add_hydrogen_atom("HH21", hh21, bf_nh2, alt_confs[i], residue_p);
         add_hydrogen_atom("HH22", hh22, bf_nh2, alt_confs[i], residue_p);
      }
   }
}

void
coot::reduce::add_trp_indole_hydrogens(mmdb::Residue *residue_p, double bl_HN, double bl_arom) {

   add_trp_indole_hydrogen(" HD1", " CG ", " CD1", " NE1", bl_HN, residue_p);
   add_trp_indole_hydrogen(" HE1", " CD1", " NE1", " CE2", bl_arom, residue_p);
   add_trp_indole_hydrogen(" HE3", " CD2", " CE3", " CZ3", bl_arom, residue_p);
   add_trp_indole_hydrogen(" HZ3", " CE3", " CZ3", " CH2", bl_arom, residue_p);
   add_trp_indole_hydrogen(" HH2", " CZ3", " CH2", " CZ2", bl_arom, residue_p);
   add_trp_indole_hydrogen(" HZ2", " CH2", " CZ2", " CE2", bl_arom, residue_p);
}

void
coot::reduce::add_trp_indole_hydrogen(const std::string &H_name,
                                      const std::string &at_name_1,
                                      const std::string &at_name_2,
                                      const std::string &at_name_3,
                                      double bl,
                                      mmdb::Residue *residue_p) {

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         clipper::Coord_orth H_pos = position_by_bisection(at_1, at_2, at_3, bl);
         double bf = at_2->tempFactor;
         add_hydrogen_atom(H_name, H_pos, bf, alt_confs[i], residue_p);
      }
   }
}

// this will need a spin-search
void
coot::reduce::add_OH_H(const std::string &H_name,
                       const std::string &at_name_1,  // OG
                       const std::string &at_name_2,  // CB
                       const std::string &at_name_3,  // CA
                       double bl,
                       double angle,      // deg
                       double tor_inital, // deg
                       mmdb::Residue *residue_p) {

   add_xH_H(H_name, at_name_1, at_name_2, at_name_3, bl, angle, tor_inital, residue_p);

}

void
coot::reduce::add_OH_H(const std::string &H_at_name,
                       const std::string &first_neighb,
                       const std::vector<std::string> &second_neighb_vec,
                       const std::map<std::string, std::vector<std::string> > &third_neighb_map,
                       double bond_length,
                       double ang_deg,
                       double torsion_deg,
                       mmdb::Residue *residue_p) {

   if (second_neighb_vec.size() > 0) {
      std::string second = second_neighb_vec[0];
      std::map<std::string, std::vector<std::string> >::const_iterator it;
      it = third_neighb_map.find(second);
      if (it != third_neighb_map.end()) {
         std::vector<std::string> thirds = it->second;
         if (thirds.size() > 0) {
            std::string third = thirds[0];
            add_OH_H(H_at_name, first_neighb, second_neighb_vec[0], third,
                     bond_length, ang_deg, torsion_deg, residue_p);
         }
      } else {
         std::cout << "failed to find key " << second << " in thirds map" << std::endl;
      }
   }
}


// this will need a spin-search
std::vector<mmdb::Atom *>
coot::reduce::add_SH_H(const std::string &H_name,
                       const std::string &at_name_1,  // OG
                       const std::string &at_name_2,  // CB
                       const std::string &at_name_3,  // CA
                       double bl,
                       double angle,      // deg
                       double tor_inital, // deg
                       mmdb::Residue *residue_p) {

   std::vector<mmdb::Atom *> empty;
   if (is_ss_bonded(residue_p)) {
      // don't add an H on the S
      return empty;
   } else {
      if (is_linked(at_name_1, residue_p))
         return empty;
      else
         return add_xH_H(H_name, at_name_1, at_name_2, at_name_3, bl, angle, tor_inital, residue_p);
   }

}


// this will need a spin-search
std::vector<mmdb::Atom *>
coot::reduce::add_xH_H(const std::string &H_name,
                       const std::string &at_name_1,  // OG
                       const std::string &at_name_2,  // CB
                       const std::string &at_name_3,  // CA
                       double bl,
                       double angle,      // deg
                       double tor_inital, // deg
                       mmdb::Residue *residue_p) {

   std::vector<mmdb::Atom *> r;
   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      bool is_own = false;
      mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_confs[i], &is_own);
      mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_confs[i], &is_own);
      mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_confs[i], &is_own);
      if (at_1 && at_2 && at_3 && is_own) {
         clipper::Coord_orth H_pos = position_by_bond_length_angle_torsion(at_3, at_2, at_1, bl,
                                                                           clipper::Util::d2rad(angle),
                                                                           clipper::Util::d2rad(tor_inital));
         double bf = at_2->tempFactor;
         mmdb::Atom *at = add_hydrogen_atom(H_name, H_pos, bf, alt_confs[i], residue_p);
         r.push_back(at);
         atom_with_attached_Hs::hydrogen_t type = atom_with_attached_Hs::HYDROXYL;
         if (std::string(at_1->element) == " S") type = atom_with_attached_Hs::SULFHYDRYL;
         unsigned int n_fold = is_planar_centre(at_2, residue_p) ? 2 : 3;
         spinables.add(at_1, type, at, at_2, n_fold);
      } else {
         // a group that this alt conf does not have is not a failure - it belongs
         // to another alt conf. Missing from the residue altogether is a failure.
         bool absent = (! residue_p->GetAtom(at_name_1.c_str(), 0, 0)) ||
                       (! residue_p->GetAtom(at_name_2.c_str(), 0, 0)) ||
                       (! residue_p->GetAtom(at_name_3.c_str(), 0, 0));
         if (absent)
            std::cout << "WARNING:: reduce::add_xH_H a lookup fail for "
                      << at_name_1 << " " << at_name_2 << " " << at_name_3 << " placing " << H_name
                      << " in " << residue_spec_t(residue_p) << " " << residue_p->GetResName()
                      << " alt-conf \"" << alt_confs[i] << "\"" << std::endl;
      }
   }
   return r;
}

void
coot::reduce::add_his_ring_C_Hs(mmdb::Residue *residue_p, double bl_arom) {

   add_his_ring_H(" HD2", " CG ", " CD2", "NE2", bl_arom, residue_p);
   add_his_ring_H(" HE1", " ND1", " CE1", "NE2", bl_arom, residue_p);

}

std::vector<mmdb::Atom *>
coot::reduce::add_his_ring_H(const std::string &H_name,
                             const std::string &at_name_1,
                             const std::string &at_name_2,
                             const std::string &at_name_3,
                             double bl_arom_NH,
                             mmdb::Residue *residue_p) {

   std::vector<mmdb::Atom *> r;
   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i=0; i<alt_confs.size(); i++) {
      mmdb::Atom *at = add_his_ring_H(H_name, at_name_1, at_name_2, at_name_3,
                                      bl_arom_NH, alt_confs[i], residue_p);
      if (at)
         r.push_back(at);
   }
   return r;
}

// Add the ring hydrogen for just this alt conf. Returns null, having added
// nothing, if this alt conf does not have the ring atoms that the H hangs off.
//
mmdb::Atom *
coot::reduce::add_his_ring_H(const std::string &H_name,
                             const std::string &at_name_1,
                             const std::string &at_name_2,
                             const std::string &at_name_3,
                             double bl_arom_NH,
                             const std::string &alt_conf,
                             mmdb::Residue *residue_p) {

   mmdb::Atom *at = 0;
   bool is_own = false;
   mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_conf, &is_own);
   mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_conf, &is_own);
   mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_conf, &is_own);
   if (at_1 && at_2 && at_3 && is_own) {
      clipper::Coord_orth H_pos = position_by_bisection(at_1, at_2, at_3, bl_arom_NH);
      double bf = at_2->tempFactor;
      at = add_hydrogen_atom(H_name, H_pos, bf, alt_conf, residue_p);
   }
   return at;
}

void
coot::reduce::add_his_ring_H(const std::string &H_at_name,
                             const std::string &first_neigh,
                             const std::vector<std::string> &second_neighb_vec,
                             double bl,
                             mmdb::Residue *residue_p) {

   if (second_neighb_vec.size() == 2) {
      add_his_ring_H(H_at_name, second_neighb_vec[0], first_neigh, second_neighb_vec[1], bl, residue_p);
   }
}

void
coot::reduce::add_aromatic_hydrogen(const std::string &H_at_name,
                                    const std::string &first_neigh,
                                    const std::vector<std::string> &second_neighb_vec,
                                    double bl,
                                    mmdb::Residue *residue_p) {

   if (second_neighb_vec.size() == 2) {
      add_aromatic_hydrogen(H_at_name, second_neighb_vec[0], first_neigh, second_neighb_vec[1],
                            bl, residue_p);
   }
}

void
coot::reduce::find_best_his_protonation_orientation(mmdb::Residue *residue_p, int imol_enc, double bl_NH) {

   // The imidazole ring has two things to choose and they have to be chosen
   // together: which nitrogen carries the hydrogen, and whether the ring is the
   // right way round. ND1/CD2 and CE1/NE2 scatter alike, so the density does not
   // say which is which, and the ring as deposited is sometimes 180 degrees out.
   // Both are the same molecule, so neither arrangement has a base score: the
   // four states are scored and the best is taken.

   if (! geom_p) {
      std::cout << "WARNING:: in find_best_his_protonation_orientation(): No geometry" << std::endl;
      return;
   }

   std::string res_name = residue_p->GetResName();
   if (res_name != "HIS") return;

   std::vector<mmdb::Residue *> neighbs = coot::residues_near_residue(residue_p, mol, 5);

   // Add the ring H for this alt conf, score the residue, then take the H away
   // again - so that the scoring never sees two hypotheses at once.
   // Returns -1e100 if this alt conf has no imidazole for the H to go on.
   //
   // @return the score at the two dot densities - as for the amide flip, a ring
   // flip is only made when the decision is the same at both, so that a
   // difference of a dot or two does not turn the ring round.
   auto score_hypothesis = [&] (const std::string &H_name,
                                const std::string &at_name_1,
                                const std::string &at_name_2,
                                const std::string &at_name_3,
                                const std::string &alt_conf) {
                              std::pair<double, double> no_ring(-1e100, -1e100);
                              mmdb::Atom *at = add_his_ring_H(H_name, at_name_1, at_name_2, at_name_3,
                                                              bl_NH, alt_conf, residue_p);
                              if (! at) return no_ring;
                              mol->FinishStructEdit();
                              atom_overlaps_container_t ao(residue_p, neighbs, mol, imol_enc, geom_p, 0.5);
                              std::pair<double, double> s(ao.contact_dots_for_ligand(0.7).score(),
                                                          ao.contact_dots_for_ligand(1.5).score());
                              delete at;
                              mol->FinishStructEdit();
                              return s;
                           };

   // the ring atoms that change places in a flip (CG is on the axis, and the ring
   // NH is placed from the ring atoms after the flip, so neither is in here)
   auto ring_flip_atoms = [&] (const std::string &alt_conf, bool *is_own_p) {
                             std::vector<mmdb::Atom *> v;
                             const char *names[] = { " ND1", " CD2", " CE1", " NE2", " HD2", " HE1" };
                             for (unsigned int i=0; i<6; i++) {
                                mmdb::Atom *at = get_atom_for_alt_conf(residue_p, names[i], alt_conf, is_own_p);
                                if (at) v.push_back(at);
                             }
                             return v;
                          };

   // Each alt conf gets its own decision, and the chosen hydrogens are not put
   // back until every alt conf has been scored - otherwise one alt conf is
   // scored against another alt conf's hypothesis, and (worse) the hydrogen of
   // an alt conf that was scored earlier is left in place alongside the new one.
   //
   // the better of the two protonations of the ring as it currently stands, at
   // both dot densities, and which of them it was
   auto best_protonation = [&] (const std::string &alt_conf, bool *h_on_ne2_p) {
                              std::pair<double, double> s_ne2 =
                                 score_hypothesis(" HE2", " CE1", " NE2", " CD2", alt_conf);
                              std::pair<double, double> s_nd1 =
                                 score_hypothesis(" HD1", " CG ", " ND1", " CE1", alt_conf);
                              // Ties go to NE2, and that is the whole of the
                              // tautomer preference: Ne2-H is the favoured neutral
                              // tautomer of free histidine, so it is the answer when
                              // the hydrogen-bond network has no opinion - and on 23
                              // histidines of 6 structures the network has no opinion
                              // 9 times, scoring the two arrangements exactly equal
                              // because neither ring N-H reaches anything to make a
                              // dot against. A bonus added to the NE2 score was tried
                              // instead and swept from 0 to 10 dot units; everything
                              // from 0.5 to 2.0 does this and no more, and above that
                              // it starts overriding real margins. So there is no
                              // number here, which leaves the hydrogen-state
                              // optimisation with no tunable parameter at all.
                              *h_on_ne2_p = ! (s_nd1.first > s_ne2.first);
                              if (*h_on_ne2_p) return s_ne2;
                              return s_nd1;
                           };

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   std::vector<state_change_t> ring_flips;

   // alt conf, H goes on NE2, ring is flipped
   std::vector<std::pair<std::string, std::pair<bool, bool> > > winners;

   for (unsigned int i=0; i<alt_confs.size(); i++) {
      const std::string &alt_conf = alt_confs[i];

      bool h_on_ne2 = false;
      std::pair<double, double> s_as_deposited = best_protonation(alt_conf, &h_on_ne2);
      if (s_as_deposited.first < -1e99) continue; // not this alt conf's ring

      // and now with the ring turned round. An alt conf whose ring atoms are all
      // on the blank alt conf shares them with every conformer, so it is not the
      // one to turn them: that was done on the blank alt conf's pass.
      bool is_own = false;
      std::vector<mmdb::Atom *> flip_atoms = ring_flip_atoms(alt_conf, &is_own);
      mmdb::Atom *at_cb = get_atom_for_alt_conf(residue_p, " CB ", alt_conf, 0);
      mmdb::Atom *at_cg = get_atom_for_alt_conf(residue_p, " CG ", alt_conf, 0);

      bool flip_the_ring = false;
      bool h_on_ne2_flipped = false;
      if (is_own && at_cb && at_cg && flip_atoms.size() == 6) {
         rotate_terminal_atoms_180(at_cb, at_cg, flip_atoms);
         std::pair<double, double> s_flipped = best_protonation(alt_conf, &h_on_ne2_flipped);
         rotate_terminal_atoms_180(at_cb, at_cg, flip_atoms); // and back: see below
         flip_the_ring = (s_flipped.first  > s_as_deposited.first &&
                          s_flipped.second > s_as_deposited.second);
         if (flip_the_ring)
            ring_flips.push_back(state_change_t(residue_p, alt_conf, "His ring flip",
                                                s_as_deposited.first, s_flipped.first));
      }

      bool chosen_ne2 = flip_the_ring ? h_on_ne2_flipped : h_on_ne2;
      winners.push_back(std::make_pair(alt_conf,
                                       std::make_pair(chosen_ne2, flip_the_ring)));
   }

   // The ring is put back before scoring the next alt conf, and the winning state
   // is applied only once every alt conf has been decided - for the same reason
   // that the hydrogens are: no alt conf is scored against another's hypothesis.
   for (unsigned int i=0; i<winners.size(); i++) {
      const std::string &alt_conf = winners[i].first;
      if (winners[i].second.second) {
         bool is_own = false;
         std::vector<mmdb::Atom *> flip_atoms = ring_flip_atoms(alt_conf, &is_own);
         mmdb::Atom *at_cb = get_atom_for_alt_conf(residue_p, " CB ", alt_conf, 0);
         mmdb::Atom *at_cg = get_atom_for_alt_conf(residue_p, " CG ", alt_conf, 0);
         if (at_cb && at_cg && flip_atoms.size() == 6)
            rotate_terminal_atoms_180(at_cb, at_cg, flip_atoms);
      }
      if (winners[i].second.first)
         add_his_ring_H(" HE2", " CE1", " NE2", " CD2", bl_NH, alt_conf, residue_p);
      else
         add_his_ring_H(" HD1", " CG ", " ND1", " CE1", bl_NH, alt_conf, residue_p);
   }
   mol->FinishStructEdit();

   for (unsigned int i=0; i<ring_flips.size(); i++) {
      state_changes.push_back(ring_flips[i]);
      const state_change_t &sc = ring_flips[i];
      std::cout << "INFO:: reduce(): " << sc.what << " " << sc.residue;
      if (! sc.alt_conf.empty())
         std::cout << " alt conf \"" << sc.alt_conf << "\"";
      std::cout << " score " << std::setprecision(1) << std::fixed << sc.score_before
                << " -> " << std::setprecision(1) << std::fixed << sc.score_after << std::endl;
   }
}

void
coot::reduce::switch_his_protonation(mmdb::Residue *residue_p,
                                     mmdb::Atom *current_H_atom,
                                     double bl_arom_NH) {

   // double bl_arom = 0.93;
   if (current_H_atom) {
      std::string atom_name = current_H_atom->name;
      std::string new_atom_name;
      if (atom_name == " HD1") new_atom_name = " HE2";
      if (atom_name == " HE2") new_atom_name = " HD1";
      if (! new_atom_name.empty()) {

         // ND1 -> HD1   and   NE2 -> HE2 by dictionary
         //
         // New atom HD1 first
         std::cout << "switch_his_protonation() " << 1 << std::endl;
         std::string at_name_1 = " CG ";
         std::string at_name_2 = " ND1";
         std::string at_name_3 = " CE1";
         if (new_atom_name == " HE2") {
            at_name_1 = " CE1";
            at_name_2 = " NE2";
            at_name_3 = " CD2";
         }
         std::string alt_conf = current_H_atom->altLoc;
         bool is_own = false;
         mmdb::Atom *at_1 = get_atom_for_alt_conf(residue_p, at_name_1, alt_conf, &is_own);
         mmdb::Atom *at_2 = get_atom_for_alt_conf(residue_p, at_name_2, alt_conf, &is_own);
         mmdb::Atom *at_3 = get_atom_for_alt_conf(residue_p, at_name_3, alt_conf, &is_own);
         if (at_1 && at_2 && at_3) {
            std::cout << "switch_his_protonation() " << 2 << " " << new_atom_name << std::endl;
            current_H_atom->SetAtomName(new_atom_name.c_str());
            clipper::Coord_orth pos = position_by_bisection(at_1, at_2, at_3, bl_arom_NH);
            double bf = current_H_atom->tempFactor;
            current_H_atom->SetCoordinates(pos.x(), pos.y(), pos.z(), 1.0, bf);
         }
      }
   }
}

// The atoms keep their names, so their donor/acceptor typing travels with them.
// The axis passes through both axis atoms, so every distance from either of them
// is preserved - which is every bonded and 1-3 distance that the residue has to
// the moving atoms.
//
void
coot::reduce::rotate_terminal_atoms_180(mmdb::Atom *axis_at_1, mmdb::Atom *axis_at_2,
                                        const std::vector<mmdb::Atom *> &moving_atoms) const {

   if (! axis_at_1) return;
   if (! axis_at_2) return;

   clipper::Coord_orth origin_shift = co(axis_at_2);
   clipper::Coord_orth direction = origin_shift - co(axis_at_1);

   for (unsigned int i=0; i<moving_atoms.size(); i++) {
      mmdb::Atom *at = moving_atoms[i];
      if (! at) continue;
      clipper::Coord_orth pos = util::rotate_around_vector(direction, co(at), origin_shift, M_PI);
      at->x = pos.x();
      at->y = pos.y();
      at->z = pos.z();
   }
}

// Asn and Gln: the amide O and N scatter alike, so the density does not say
// which is which and the deposited assignment is often the wrong way round.
// Both arrangements are the same molecule, so neither has a base score and the
// decision is made entirely by the hydrogen-bond network.
//
void
coot::reduce::find_best_amide_flip(mmdb::Residue *residue_p, int imol_enc) {

   if (! geom_p) return;
   if (! residue_p) return;

   std::string res_name = residue_p->GetResName();
   std::string axis_name_1, axis_name_2, o_name, n_name, h_name_1, h_name_2;
   if (res_name == "ASN") {
      axis_name_1 = " CB "; axis_name_2 = " CG "; o_name = " OD1"; n_name = " ND2";
      h_name_1 = "HD21"; h_name_2 = "HD22";
   }
   if (res_name == "GLN") {
      axis_name_1 = " CG "; axis_name_2 = " CD "; o_name = " OE1"; n_name = " NE2";
      h_name_1 = "HE21"; h_name_2 = "HE22";
   }
   if (axis_name_1.empty()) return;

   std::vector<mmdb::Residue *> neighbs = residues_near_residue(residue_p, mol, 5);

   std::vector<std::string> alt_confs = util::get_residue_alt_confs(residue_p);
   for (unsigned int i_alt=0; i_alt<alt_confs.size(); i_alt++) {
      const std::string &alt_conf = alt_confs[i_alt];

      // is_own is set by the moving atoms only: the axis atoms can be on the
      // blank alt conf while the amide itself is split. If no moving atom
      // carries this alt conf then the amide is common to every conformer and
      // the blank alt conf's pass has it.
      bool is_own = false;
      mmdb::Atom *at_axis_1 = get_atom_for_alt_conf(residue_p, axis_name_1, alt_conf, 0);
      mmdb::Atom *at_axis_2 = get_atom_for_alt_conf(residue_p, axis_name_2, alt_conf, 0);
      mmdb::Atom *at_o     = get_atom_for_alt_conf(residue_p, o_name,   alt_conf, &is_own);
      mmdb::Atom *at_n     = get_atom_for_alt_conf(residue_p, n_name,   alt_conf, &is_own);
      mmdb::Atom *at_h_1   = get_atom_for_alt_conf(residue_p, h_name_1, alt_conf, &is_own);
      mmdb::Atom *at_h_2   = get_atom_for_alt_conf(residue_p, h_name_2, alt_conf, &is_own);

      if (! at_axis_1) continue;
      if (! at_axis_2) continue;
      if (! at_o) continue;
      if (! at_n) continue;
      if (! is_own) continue;

      std::vector<mmdb::Atom *> moving_atoms;
      moving_atoms.push_back(at_o);
      moving_atoms.push_back(at_n);
      if (at_h_1) moving_atoms.push_back(at_h_1);
      if (at_h_2) moving_atoms.push_back(at_h_2);

      // 4 atoms move, so score the whole residue rather than one atom at a time:
      // contact_dots_for_ligand() takes only central-residue to neighbour-residue
      // contacts, so the atoms that do not move contribute the same to both
      // arrangements. The container is built once - the rotation changes no atom's
      // donor/acceptor typing and no distance that the container holds.
      atom_overlaps_container_t ao(residue_p, neighbs, mol, imol_enc, geom_p, 0.5);

      auto score = [&] (double dot_density) {
                      return ao.contact_dots_for_ligand(dot_density).score();
                   };

      // A flip moves the amide oxygen and nitrogen, so an unnecessary one is a
      // nasty surprise rather than a detail. Score each arrangement at two dot
      // densities and flip only if both agree: a difference made of one or two
      // dots is an artefact of where the sampling sphere's points happen to fall,
      // and a flip decided by one is not reproducible. Measured on 84 amides of 6
      // structures, 10 decisions are not stable over a 3-fold range of density,
      // and every flip that this rejects on tutorial-modern is one that
      // molprobity.reduce also keeps.
      double s_as_deposited      = score(0.7);
      double s_as_deposited_fine = score(1.5);
      rotate_terminal_atoms_180(at_axis_1, at_axis_2, moving_atoms);
      double s_flipped      = score(0.7);
      double s_flipped_fine = score(1.5);

      if (s_flipped > s_as_deposited && s_flipped_fine > s_as_deposited_fine) {
         state_changes.push_back(state_change_t(residue_p, alt_conf, "amide flip",
                                                s_as_deposited, s_flipped));
      } else {
         rotate_terminal_atoms_180(at_axis_1, at_axis_2, moving_atoms); // put it back
      }
   }
}

void
coot::reduce::find_best_amide_flips(int imol_enc) {

   if (! geom_p) {
      std::cout << "WARNING:: in find_best_amide_flips(): No geometry" << std::endl;
      return;
   }

   int imod = 1;
   mmdb::Model *model_p = mol->GetModel(imod);
   if (! model_p) return;

   int n_chains = model_p->GetNumberOfChains();
   for (int ichain=0; ichain<n_chains; ichain++) {
      mmdb::Chain *chain_p = model_p->GetChain(ichain);
      if (! chain_p) continue;
      int nres = chain_p->GetNumberOfResidues();
      for (int ires=0; ires<nres; ires++) {
         mmdb::Residue *residue_p = chain_p->GetResidue(ires);
         if (! residue_p) continue;
         std::string res_name = residue_p->GetResName();
         if (res_name == "ASN" || res_name == "GLN")
            find_best_amide_flip(residue_p, imol_enc);
      }
   }

   // A flip moves the amide O and N, so say so - it is a change to the model and
   // not a hydrogen placement. get_state_changes() has them for a caller that
   // wants to do something better than printing.
   for (unsigned int i=0; i<state_changes.size(); i++) {
      const state_change_t &sc = state_changes[i];
      if (sc.what != "amide flip") continue;
      std::cout << "INFO:: reduce(): " << sc.what << " " << sc.residue;
      if (! sc.alt_conf.empty())
         std::cout << " alt conf \"" << sc.alt_conf << "\"";
      std::cout << " score " << std::setprecision(1) << std::fixed << sc.score_before
                << " -> " << std::setprecision(1) << std::fixed << sc.score_after << std::endl;
   }
}

bool
coot::reduce::hack_ss_bond_test(mmdb::Residue *CYS_1_residue_p, mmdb::Model *model_p) const {

   bool status = false;

   mmdb::Atom *CYS_1_SG = 0;
   int n_atoms = CYS_1_residue_p->GetNumberOfAtoms();
   for (int iat=0; iat<n_atoms; iat++) {
      mmdb::Atom *at = CYS_1_residue_p->GetAtom(iat);
      std::string atom_name = at->GetAtomName();
      if (atom_name == " SG ") {
         CYS_1_SG = at;
         break;
      }
   }
   if (! CYS_1_SG) return false;

   clipper::Coord_orth pt_1 = co(CYS_1_SG);
   int n_chains = model_p->GetNumberOfChains();
   for (int ichain=0; ichain<n_chains; ichain++) {
      mmdb::Chain *chain_p = model_p->GetChain(ichain);
      int nres = chain_p->GetNumberOfResidues();
      for (int ires=0; ires<nres; ires++) {
         mmdb::Residue *residue_p = chain_p->GetResidue(ires);
         std::string res_name = residue_p->GetResName();
         if (residue_p != CYS_1_residue_p) {
            if (res_name == "CYS") {
               int n_atoms = residue_p->GetNumberOfAtoms();
               for (int iat=0; iat<n_atoms; iat++) {
                  mmdb::Atom *at = residue_p->GetAtom(iat);
                  std::string atom_name = at->GetAtomName();
                  if (atom_name == " SG ") {
                     clipper::Coord_orth pt_2 = co(at);
                     double dd = (pt_2-pt_1).lengthsq();
                     if (dd < 3.0 * 3.0) {
                        status = true;
                        break;
                     }
                  }
               }
            }
         }
         if (status) break;
      }
   }

   return status;
}

bool
coot::reduce::is_ss_bonded(mmdb::Residue *residue_p) const {

   bool status = false;
   if (residue_p) {
      std::string res_name = residue_p->GetResName();
      if (res_name == "CYS") {
         int imod = 1;
         mmdb::Model *model_p = mol->GetModel(imod);
         if (model_p) {
            // check SS bonds here
            //
            // Oh dear, we can't interograte SSBONDs.
            bool i = hack_ss_bond_test(residue_p, model_p);
            if (i) status = true;
         }
      }
   }

   return status;
}

bool
coot::reduce::is_linked(const std::string &atom_name, mmdb::Residue *residue_p) const {

   bool status = false;

   std::string chain_id = residue_p->GetChainID();
   std::string ins_code = residue_p->GetInsCode();
   int res_no = residue_p->GetSeqNum();

   if (mol) {
      mmdb::Model *model_p = mol->GetModel(1);
      if (model_p) {
         unsigned int n_links = model_p->GetNumberOfLinks();
         for (unsigned int i=1; i<=n_links; i++) {
            mmdb::Link *link = model_p->GetLink(i);
            if (! link) {
               std::cout << "ERROR:: null link " << i << " in ref" << std::endl;
            } else {
               int link_res_no_1 = link->seqNum1;
               int link_res_no_2 = link->seqNum2;
               std::string link_ins_code_1 = link->insCode1;
               std::string link_ins_code_2 = link->insCode2;
               std::string link_chain_id_1 = link->chainID1;
               std::string link_chain_id_2 = link->chainID2;
               std::string link_atom_name_1 = link->atName1;
               std::string link_atom_name_2 = link->atName2;
               if (chain_id == link_chain_id_1) {
                  if (res_no == link_res_no_1) {
                     if (ins_code == link_ins_code_1) {
                        if (atom_name == link_atom_name_1) {
                           status = true;
                           break;
                        }
                     }
                  }
               }
               if (chain_id == link_chain_id_2) {
                  if (res_no == link_res_no_2) {
                     if (ins_code == link_ins_code_2) {
                        if (atom_name == link_atom_name_2) {
                           status = true;
                           break;
                        }
                     }
                  }
               }
            }
         }
      }
   }

   if (false)
      std::cout << "debug:: is_linked " << coot::residue_spec_t(residue_p) << " "
                << atom_name << " " << status << std::endl;
   return status;
}



void
coot::reduce::delete_atom_by_name(const std::string &at_name, mmdb::Residue *residue_p) {

   bool an_atom_was_deleted = true; // so we can start the while loop
   while (an_atom_was_deleted) {
      an_atom_was_deleted = false;
      int n_atoms = residue_p->GetNumberOfAtoms();
      for (int iat=0; iat<n_atoms; iat++) {
         mmdb::Atom *at = residue_p->GetAtom(iat);
         std::string ele(at->element);
         if (ele == " H" || ele == " D") {
            residue_p->DeleteAtom(iat);
            an_atom_was_deleted = true;
            break;
         }
      }
   }
}

void
coot::reduce::delete_hydrogen_atoms() {

   std::vector<mmdb::Atom *> atoms_to_be_deleted;

   for(int imod = 1; imod<=mol->GetNumberOfModels(); imod++) {
      mmdb::Model *model_p = mol->GetModel(imod);
      if (model_p) {
         mmdb::Chain *chain_p;
         int n_chains = model_p->GetNumberOfChains();
         for (int ichain=0; ichain<n_chains; ichain++) {
            chain_p = model_p->GetChain(ichain);
            int nres = chain_p->GetNumberOfResidues();
            mmdb::Residue *residue_p;
            for (int ires=0; ires<nres; ires++) {
               residue_p = chain_p->GetResidue(ires);
               int n_atoms = residue_p->GetNumberOfAtoms();
               for (int iat=0; iat<n_atoms; iat++) {
                  mmdb::Atom *at = residue_p->GetAtom(iat);
                  std::string ele(at->element);
                  if (ele == " H" || ele == " D") {
                     atoms_to_be_deleted.push_back(at);
                  }
               }
            }
         }
      }
   }
   if (! atoms_to_be_deleted.empty()) {
      std::cout << "INFO:: " << atoms_to_be_deleted.size() << " atoms to be deleted" << std::endl;
      for (unsigned int i=0; i<atoms_to_be_deleted.size(); i++) {
         delete atoms_to_be_deleted[i];
      }
      mol->PDBCleanup(mmdb::PDBCLEAN_SERIAL|mmdb::PDBCLEAN_INDEX);
      util::pdbcleanup_serial_residue_numbers(mol);
      mol->FinishStructEdit();
   }
}

// skip waters, HOH
bool
coot::reduce::hydrogen_placement_by_dictionary(mmdb::Residue *residue_p,
                                               double bl_aliph,
                                               double bl_arom,
                                               double bl_amino,
                                               double bl_oh,
                                               double bl_sh) {

   std::string res_name = residue_p->GetResName();

   if (res_name == "HOH") return true; // waters are skipped by design

   if (! geom_p) {
      std::cout << "WARNING:: in hydrogen_placement_by_dictionary(): null geom_p" << std::endl;
      return false;
   }

   std::pair<bool, dictionary_residue_restraints_t> p =
      geom_p->get_monomer_restraints(res_name, imol);

   if (! p.first) {
      // the caller needs to know which residue it was - a ligand that silently
      // keeps no hydrogens is the thing that is hard to notice
      std::cout << "WARNING:: no dictionary for " << res_name << " "
                << residue_spec_t(residue_p) << " - it gets no hydrogens" << std::endl;
      return false;
   }

   hydrogen_placement_by_dictionary(p.second, residue_p, bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);
   return true;
}

void
coot::reduce::hydrogen_placement_by_dictionary(const dictionary_residue_restraints_t &rest,
                                               mmdb::Residue *residue_p,
                                               double bl_aliph,
                                               double bl_arom,
                                               double bl_amino,
                                               double bl_oh,
                                               double bl_sh) {

   std::vector<std::string> done_atom_name_list; // so that we don't add some atoms twice
   for (unsigned int iat=0; iat<rest.atom_info.size(); iat++) {
      if (rest.atom_info[iat].is_hydrogen()) {
         const std::string &H_at_name = rest.atom_info[iat].atom_id_4c;
         // if we haven't done it already...
         if (std::find(done_atom_name_list.begin(), done_atom_name_list.end(), H_at_name) == done_atom_name_list.end()) {
            // skip the HO3' on RNA and DNA. I could instead test for presence/position of next
            // residue, but this easier and will be correct for most cases.
            if ((rest.residue_info.group == "DNA" || rest.residue_info.group == "RNA") &&
                H_at_name == "HO3'") {
               continue;
            } else {
               // to which atom is this hydrogen connected?
               std::vector<unsigned int> neighbs = rest.neighbours(iat, false);
               if (neighbs.size() == 1) {
                  // what else would it be?
                  const unsigned int &iat_neighb = neighbs[0];
                  const std::string &energy_type = rest.atom_info[iat_neighb].type_energy;
                  const std::string &first_neigh = rest.atom_info[iat_neighb].atom_id_4c;
                  if (! is_linked(first_neigh, residue_p)) {
                     if (! energy_type.empty()) {
                        std::vector<std::string> v =
                           place_hydrogen_by_connected_atom_energy_type(iat, iat_neighb, rest, residue_p,
                                                                        bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);
                        done_atom_name_list.insert(done_atom_name_list.end(), v.begin(), v.end());
                     } else {
                        place_hydrogen_by_connected_2nd_neighbours(iat, iat_neighb, rest, residue_p);
                     }
                  }
               }
            }
         }
      }
   }

}

// return a list of placed atoms (sometimes, e.g. NH2) placing one atom means placing two of them
//
std::vector<std::string>
coot::reduce::place_hydrogen_by_connected_atom_energy_type(unsigned int iat,
                                                           unsigned int iat_neighb,
                                                           const dictionary_residue_restraints_t &rest,
                                                           mmdb::Residue *residue_p,
                                                           double bl_aliph,
                                                           double bl_arom,
                                                           double bl_amino,
                                                           double bl_oh,
                                                           double bl_sh) {

   std::vector<std::string> v;
   const std::string &energy_type = rest.atom_info[iat_neighb].type_energy;
   const std::string &H_at_name = rest.atom_info[iat].atom_id_4c;
   return place_hydrogen_by_connected_atom_energy_type(energy_type, iat, iat_neighb, rest, residue_p,
                                                       bl_aliph, bl_arom, bl_amino, bl_oh, bl_sh);

}


// return a list of placed atoms (sometimes, e.g. NH2) placing one atom means placing two of them
//
std::vector<std::string>
coot::reduce::place_hydrogen_by_connected_atom_energy_type(const std::string &energy_type,
                                                           unsigned int iat,
                                                           unsigned int iat_neighb,
                                                           const dictionary_residue_restraints_t &rest,
                                                           mmdb::Residue *residue_p,
                                                           double bl_aliph,
                                                           double bl_arom,
                                                           double bl_amino,
                                                           double bl_oh,
                                                           double bl_sh) {

   std::vector<std::string> v;
   const std::string &H_at_name = rest.atom_info[iat].atom_id_4c;
   if (false)
      std::cout << " hydrogen atom " << H_at_name << " in residue type " << rest.residue_info.comp_id
                << " by_energy_type: " << energy_type << std::endl;
   const std::string &first_neighb = rest.atom_info[iat_neighb].atom_id_4c;
   std::vector<std::string> second_neighb_vec = rest.neighbours(first_neighb, false);

   if (false) {
      std::cout << " place_hydrogen_by_connected_atom_energy_type second_neighb_vec.size() "
                << second_neighb_vec.size() << std::endl;
      for (unsigned int ii=0; ii<second_neighb_vec.size(); ii++)
         std::cout << " place_hydrogen_by_connected_atom_energy_type second_neighb_vec: "
                   << ii << " " << second_neighb_vec[ii] << std::endl;
   }

   if (energy_type == "CR16" || energy_type == "CR15") {
      add_aromatic_hydrogen(H_at_name, first_neighb, second_neighb_vec, bl_arom, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "NR15" || energy_type == "NR16") {
      add_his_ring_H(H_at_name, first_neighb, second_neighb_vec, bl_amino, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "NR5") { // I think these atom energy types should be NR15, but, for 824, they are not.
      add_his_ring_H(H_at_name, first_neighb, second_neighb_vec, bl_amino, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "NH2" || energy_type == "C2") {
      // double bl_amino = 1.01; // makes refmac mon lib
      double bl = bl_aliph;
      if (energy_type == "NH2") bl = bl_amino;
      std::string H_at_other = get_other_H_name(first_neighb, H_at_name, rest);
      if (! H_at_other.empty()) {
         std::map<std::string, std::vector<std::string> >
            tnm = third_neighbour_map(first_neighb, second_neighb_vec, rest);
         add_amino_hydrogens(H_at_name, H_at_other, first_neighb, second_neighb_vec, tnm,
                             bl, residue_p);
         v.push_back(H_at_name);
         v.push_back(H_at_other);
      }
   }

   if (energy_type == "CH1") {
      // sp3 carbon with one H atom
      add_tetrahedral_hydrogen(H_at_name, first_neighb, second_neighb_vec, bl_aliph, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "CH2") {
      // sp3 carbon with 2 H atoms
      // double bl = 0.97;
      std::string H_at_other = get_other_H_name(first_neighb, H_at_name, rest);
      if (! H_at_other.empty()) {
         double angle_between_Hs = 107.0; // we could get this from the dictionary
         add_2_sp3_hydrogens(H_at_name, H_at_other, first_neighb, second_neighb_vec,
                             bl_aliph, angle_between_Hs, residue_p);
         v.push_back(H_at_name);
         v.push_back(H_at_other);
      }
   }

   if (energy_type == "NT1") {

      if (second_neighb_vec.size() == 3) {

         // H atom on a protonated tertiary amine (N+ with 3 carbon atoms)
         add_tetrahedral_hydrogen(H_at_name, first_neighb, second_neighb_vec, bl_amino, residue_p);
         v.push_back(H_at_name);

      } else {

         bool choose_only_farthest_position = true; // we find two H positions, choose
                                                    // the one farthest from the 2nd neighbs.

         // H atom on sp3 nitrogen connected to 2 sp3 carbon atoms, e.g. in piperidine
         // choose equitorial orientation, not axial.  Which means, build both hydrogen positions
         // and chose the one that is furthest from the average position of the second neighbours.
         //
         double angle_between_Hs = 107.0; // we could get this from the dictionary
         std::string H_at_other = "Hdum";
         add_2_sp3_hydrogens(H_at_name, H_at_other, first_neighb, second_neighb_vec,
                             bl_amino, angle_between_Hs, residue_p, choose_only_farthest_position);
         v.push_back(H_at_name);
      }
   }

   if (energy_type == "NT2") {
      double angle_between_Hs = 107.0; // we could get this from the dictionary
      std::string H_at_other = get_other_H_name(first_neighb, H_at_name, rest);
      add_2_sp3_hydrogens(H_at_name, H_at_other, first_neighb, second_neighb_vec,
                          bl_amino, angle_between_Hs, residue_p);
      v.push_back(H_at_name);
      v.push_back(H_at_other);
   }

   if (energy_type == "OH1") {
      // needs a spin-search
      std::map<std::string, std::vector<std::string> > tnm =
         third_neighbour_map(first_neighb, second_neighb_vec, rest);
      add_OH_H(H_at_name, first_neighb, second_neighb_vec, tnm, bl_oh, 109.5, 180, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "SH1") {
      // needs a spin-search
      std::map<std::string, std::vector<std::string> > tnm =
         third_neighbour_map(first_neighb, second_neighb_vec, rest);
      add_OH_H(H_at_name, first_neighb, second_neighb_vec, tnm, bl_sh, 109.5, 180, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "CH3" || energy_type == "NT3") {
      std::vector<std::string> H_other = get_other_H_names(H_at_name, first_neighb, rest);
      if (H_other.size() == 2) {
         std::map<std::string, std::vector<std::string> > tnm =
            third_neighbour_map(first_neighb, second_neighb_vec, rest);
         double ang = 109;
         double tor = 180;
         torsion_info_t tor_info(first_neighb, second_neighb_vec, tnm, bl_aliph, ang, tor); // fn reverses order
         add_methyl_Hs(H_at_name, H_other[0], H_other[1], tor_info, residue_p);
         v.push_back(H_at_name);
         v.push_back(H_other[0]);
         v.push_back(H_other[1]);
      }
   }

   if (energy_type == "NH1") {
      // e.g. H on the N in an amino acid peptide
      add_amino_single_H(H_at_name, first_neighb, second_neighb_vec, bl_amino, residue_p);
      v.push_back(H_at_name);
   }

   if (energy_type == "C1") {
      // aldehyde Hydrogen atom
      if (second_neighb_vec.size() == 2) {
         add_aromatic_hydrogen(H_at_name, second_neighb_vec[0], first_neighb, second_neighb_vec[1],
                               bl_aliph, residue_p);
         v.push_back(H_at_name);
      }
   }

   if (v.empty()) {
      std::cout << "FAIL: -------- place_hydrogen_by_connected_atom_energy_type()"
                << " H_at_name \"" << H_at_name << "\" neighb: \""
                << first_neighb << "\" energy_type "
                << energy_type << " for comp_id " << rest.residue_info.comp_id
                << std::endl;
   }
   return v;
}

// atoms that are connected to the second neighbour that aren't the first neighbour.
//
std::map<std::string, std::vector<std::string> >
coot::reduce::third_neighbour_map(const std::string &first_neighb,
                                  const std::vector<std::string> &second_neighb_vec,
                                  const coot::dictionary_residue_restraints_t &rest) const {

   std::map<std::string, std::vector<std::string> > m;
   for (unsigned int i=0; i<second_neighb_vec.size(); i++) {
      std::vector<std::string> nn = rest.neighbours(second_neighb_vec[i], false);
      for (unsigned int j=0; j<nn.size(); j++) {
         if (nn[j] != first_neighb)
            m[second_neighb_vec[i]].push_back(nn[j]);
      }
   }
   return m;
}

void
coot::reduce::place_hydrogen_by_connected_2nd_neighbours(unsigned int iat,
                                                         unsigned int iat_neighb,
                                                         const dictionary_residue_restraints_t &rest,
                                                         mmdb::Residue *residue_p) {

   std::vector<unsigned int> neighbs = rest.neighbours(iat_neighb, false);
   std::string ele_neighb = rest.atom_info[iat_neighb].type_symbol;

   // something complicated
   for (unsigned int iat=0; iat<neighbs.size(); iat++) {
   }
}

// return a null string on failure.
//
std::string
coot::reduce::get_other_H_name(const std::string &first_neighb,
                               const std::string &H_at_name,
                               const dictionary_residue_restraints_t &dict) const {

   return dict.get_other_H_name(H_at_name);
}

// return a empty vector on failure
//
std::vector<std::string>
coot::reduce::get_other_H_names(const std::string &H_at_name,
                                const std::string &first_neighb,
                                const dictionary_residue_restraints_t &dict) const {

   return dict.get_other_H_names(H_at_name);
}

void
coot::reduce::atoms_with_spinnable_Hs::add(mmdb::Atom *at,
                                           atom_with_attached_Hs::hydrogen_t type,
                                           const std::vector<mmdb::Atom *> &attached_hydrogen_atoms) {

   std::string alt_loc(at->altLoc);
   atom_with_attached_Hs awaH(at, type, attached_hydrogen_atoms);
   typed_atoms[alt_loc].push_back(awaH);
}

void
coot::reduce::atoms_with_spinnable_Hs::add(mmdb::Atom *at,
                                           atom_with_attached_Hs::hydrogen_t type,
                                           mmdb::Atom *attahed_hydrogen_atom) {

   std::string alt_loc(at->altLoc);
   std::vector<mmdb::Atom *> v;
   v.push_back(attahed_hydrogen_atom);
   atom_with_attached_Hs awaH(at, type, v);
   typed_atoms[alt_loc].push_back(awaH);
}

void
coot::reduce::atoms_with_spinnable_Hs::add(mmdb::Atom *at,
                                           atom_with_attached_Hs::hydrogen_t type,
                                           mmdb::Atom *attached_hydrogen_atom,
                                           mmdb::Atom *axis_atom,
                                           unsigned int n_fold) {

   std::string alt_loc(at->altLoc);
   atom_with_attached_Hs awaH(at, type, attached_hydrogen_atom, axis_atom, n_fold);
   typed_atoms[alt_loc].push_back(awaH);
}

bool
coot::reduce::is_planar_centre(mmdb::Atom *at, mmdb::Residue *residue_p) const {

   // the non-hydrogen atoms bonded to at (by distance) in this residue

   bool status = false;
   if (at && residue_p) {
      clipper::Coord_orth at_pos = co(at);
      std::string alt_loc(at->altLoc);
      std::vector<clipper::Coord_orth> neighbs;
      mmdb::Atom **residue_atoms = 0;
      int n_residue_atoms = 0;
      residue_p->GetAtomTable(residue_atoms, n_residue_atoms);
      for (int iat=0; iat<n_residue_atoms; iat++) {
         mmdb::Atom *n_at = residue_atoms[iat];
         if (n_at == at) continue;
         if (n_at->isTer()) continue;
         std::string ele(n_at->element);
         if (ele == " H" || ele == " D") continue;
         std::string n_alt_loc(n_at->altLoc);
         if (! n_alt_loc.empty() && ! alt_loc.empty() && n_alt_loc != alt_loc) continue;
         clipper::Coord_orth pos = co(n_at);
         if ((pos - at_pos).lengthsq() < 1.8 * 1.8)
            neighbs.push_back(pos);
      }
      if (neighbs.size() == 3) {
         // how far is at from the plane of its neighbours?
         // ~0 for sp2, ~0.5A for sp3 (e.g. THR CB)
         clipper::Coord_orth n(clipper::Coord_orth::cross(neighbs[1] - neighbs[0], neighbs[2] - neighbs[0]));
         double l = std::sqrt(n.lengthsq());
         if (l > 0.0001) {
            double d = std::fabs(clipper::Coord_orth::dot(at_pos - neighbs[0], n)) / l;
            if (d < 0.25)
               status = true;
         }
      }
   }
   return status;
}

std::vector<mmdb::Atom *>
coot::reduce::donor_hydrogens(mmdb::Residue *residue_p,
                              const std::vector<mmdb::Residue *> &neighbs) const {

   std::vector<mmdb::Atom *> v;
   std::vector<mmdb::Residue *> residues = neighbs;
   residues.push_back(residue_p);

   for (unsigned int ir=0; ir<residues.size(); ir++) {
      mmdb::Residue *r = residues[ir];
      if (! r) continue;
      mmdb::Atom **residue_atoms = 0;
      int n_residue_atoms = 0;
      r->GetAtomTable(residue_atoms, n_residue_atoms);
      for (int iat=0; iat<n_residue_atoms; iat++) {
         mmdb::Atom *at = residue_atoms[iat];
         if (at->isTer()) continue;
         if (std::string(at->element) != " H") continue;
         // the heavy atom that this hydrogen hangs off
         mmdb::Atom *parent = 0;
         double best_d_sqrd = 1.25 * 1.25;
         for (int jat=0; jat<n_residue_atoms; jat++) {
            mmdb::Atom *at_2 = residue_atoms[jat];
            if (at_2->isTer()) continue;
            if (std::string(at_2->element) == " H") continue;
            double d_sqrd = (co(at) - co(at_2)).lengthsq();
            if (d_sqrd < best_d_sqrd) {
               best_d_sqrd = d_sqrd;
               parent = at_2;
            }
         }
         if (parent) {
            std::string ele(parent->element);
            if (ele == " N" || ele == " O")
               v.push_back(at);
         }
      }
   }
   return v;
}

// A hydrogen attached to a N or an O cannot share space with another such
// hydrogen: two hydroxyls that both donate to each other is not a structure
// that exists.  The contact-dot score barely notices - a pair of them 1.2A
// apart raises no clash spikes at all and costs about one dot-unit, against
// the forty or so that each of the two impossible hydrogen bonds is paid - so
// the shortfall is made up here rather than in atom_overlaps, which the rest
// of Coot's validation shares.
//
double
coot::reduce::donor_H_repulsion(mmdb::Atom *H_at,
                                const std::vector<mmdb::Atom *> &donor_Hs) const {

   // Not called at the moment (2026-12-16).  This stood in for the contact-dot
   // score's under-reporting of a deep H...H overlap, and that is now fixed at
   // source: atom-overlaps.cc ranks each surface point's contenders by the
   // actual overlap, so a clashing hydrogen's parent heavy atom no longer takes
   // the deepest dots.  With that in place, sweeping the weight between 0 and 50
   // left all six test structures identical on both undesirable-contact ladders,
   // and 0 gained two hydrogen bonds on 1a0q.
   //
   // The one number that this adds.  A hydrogen bond is worth about 40 dots in
   // this scoring and the failure mode is a spurious extra one, so the penalty
   // at full overlap has to be of that order to cancel it.
   const double weight = 50.0;
   const double d_max = 2.0; // H...H below this is not a real arrangement

   double p = 0.0;
   clipper::Coord_orth pos = co(H_at);
   for (unsigned int i=0; i<donor_Hs.size(); i++) {
      mmdb::Atom *at = donor_Hs[i];
      if (at == H_at) continue;
      if (at->residue == H_at->residue) continue;
      double d_sqrd = (pos - co(at)).lengthsq();
      if (d_sqrd >= d_max * d_max) continue;
      p += weight * (d_max - sqrt(d_sqrd)) / d_max;
   }
   return p;
}

bool
coot::reduce::spin_search_hydroxyl(const atom_with_attached_Hs &awaH,
                                   const std::vector<mmdb::Residue *> &neighbs,
                                   int imol_enc,
                                   const std::vector<double> &base_angles) {

   bool moved = false;
   if (awaH.hydrogens.size() != 1) return false;
   mmdb::Atom *H_at = awaH.hydrogens[0];
   if (! H_at || ! awaH.at || ! awaH.axis_atom) return false;
   mmdb::Residue *residue_p = awaH.at->residue;
   if (! residue_p) return false;

   clipper::Coord_orth current_pos = co(H_at);
   clipper::Coord_orth origin_shift = co(awaH.at);
   clipper::Coord_orth direction = origin_shift - co(awaH.axis_atom);

   // Scoring as in find_best_his_protonation_orientation(), but only the dots of the
   // H atom (only the H moves, so only its dots change).
   // Construct the container (dictionary lookups, donor/acceptor marking) just once:
   // contact_dots_for_ligand() uses the current atom positions, and the H rotates
   // about the axis_atom->at bond so its bonded-neighbour (2.3A) map is still valid.
   atom_overlaps_container_t ao(residue_p, neighbs, mol, imol_enc, geom_p, 0.5);

   // returns the score (and moves the H)
   auto score_at_angle = [&] (double angle_deg, clipper::Coord_orth *pos_p) {
      double angle = clipper::Util::d2rad(angle_deg);
      clipper::Coord_orth pos = util::rotate_around_vector(direction, awaH.H_ideal_pos, origin_shift, angle);
      H_at->x = pos.x(); H_at->y = pos.y(); H_at->z = pos.z();
      *pos_p = pos;
      return ao.contact_dots_for_ligand(0.7, H_at).score();
   };

   // The "ideal" positions (3 staggered or 2 in-plane), each with a small grid around it
   // (-10, -5, +5, +10 degrees).
   //
   // Comparisons are "strictly better", so that ties go to the first-tested/ideal position.
   const std::vector<double> offsets = { 0.0, -5.0, 5.0, -10.0, 10.0 };

   // all of the staggered (or in-plane) positions, unless the caller has
   // already chosen one of them - which is what joint_spin_search_hydroxyls()
   // does for a clique of more than one hydroxyl.
   std::vector<double> bases = base_angles;
   if (bases.empty())
      for (unsigned int i_fold=0; i_fold<awaH.n_fold; i_fold++)
         bases.push_back(360.0 * static_cast<double>(i_fold) / static_cast<double>(awaH.n_fold));

   double best_score = -1e100;
   clipper::Coord_orth best_pos = current_pos;
   bool first = true;
   for (const double &base_angle : bases) {
      for (const double &offset : offsets) {
         clipper::Coord_orth pos;
         double s = score_at_angle(base_angle + offset, &pos);
         if (first || s > best_score) {
            best_score = s;
            best_pos = pos;
            first = false;
         }
      }
   }

   H_at->x = best_pos.x(); H_at->y = best_pos.y(); H_at->z = best_pos.z();
   if ((best_pos - current_pos).lengthsq() > 0.0001)
      moved = true;
   return moved;
}

void
coot::reduce::joint_spin_search_hydroxyls(const std::vector<const atom_with_attached_Hs *> &xHs,
                                          const std::vector<std::vector<mmdb::Residue *> > &neighbs_vec,
                                          int imol_enc,
                                          std::vector<double> *base_angles_p) {

   // Hydroxyls close enough to hydrogen bond to each other cannot be placed one
   // at a time.  For a pair of them 2.6A apart, each one's best answer given the
   // other is to point at the other, so both donating is a local optimum, and
   // going round again does not escape it - the second pass finds each one
   // already at its own best.  So choose the staggered (or in-plane) position of
   // all of the clique's hydroxyls together, by enumeration.  The cliques have
   // at most a handful of hydroxyls, so this is cheap; the small offsets around
   // the chosen position are a local matter, left to spin_search_hydroxyl().

   base_angles_p->clear();
   unsigned int n = xHs.size();

   std::vector<atom_overlaps_container_t *> aos(n, nullptr);
   std::vector<clipper::Coord_orth> origin_shifts(n), directions(n);
   std::vector<mmdb::Atom *> H_ats(n);

   unsigned long n_combinations = 1;
   for (unsigned int i=0; i<n; i++)
      n_combinations *= xHs[i]->n_fold;
   if (n_combinations > 2048) return; // pathological - leave it to the caller

   for (unsigned int i=0; i<n; i++) {
      const atom_with_attached_Hs &awaH = *xHs[i];
      H_ats[i] = awaH.hydrogens[0];
      origin_shifts[i] = co(awaH.at);
      directions[i] = origin_shifts[i] - co(awaH.axis_atom);
      // the other members are in here too - their positions are read as they move
      aos[i] = new atom_overlaps_container_t(awaH.at->residue, neighbs_vec[i], mol,
                                             imol_enc, geom_p, 0.5);
   }

   auto angle_for = [&] (unsigned int i, unsigned int i_fold) {
      return 360.0 * static_cast<double>(i_fold) / static_cast<double>(xHs[i]->n_fold);
   };

   auto set_H = [&] (unsigned int i, unsigned int i_fold) {
      double angle = clipper::Util::d2rad(angle_for(i, i_fold));
      clipper::Coord_orth pos = util::rotate_around_vector(directions[i], xHs[i]->H_ideal_pos,
                                                           origin_shifts[i], angle);
      H_ats[i]->x = pos.x(); H_ats[i]->y = pos.y(); H_ats[i]->z = pos.z();
   };

   // The score of a combination is the sum of the members' scores, so a contact
   // between two members is counted from both sides.  That is what is wanted
   // here: those are the contacts that the joint choice exists to resolve.
   std::vector<unsigned int> idx(n, 0);
   std::vector<unsigned int> best_idx(n, 0);
   double best_score = -1e100;
   bool first = true;
   while (true) {
      for (unsigned int i=0; i<n; i++) set_H(i, idx[i]);
      double s = 0.0;
      for (unsigned int i=0; i<n; i++)
         s += aos[i]->contact_dots_for_ligand(0.7, H_ats[i]).score();
      if (first || s > best_score) {
         best_score = s;
         best_idx = idx;
         first = false;
      }
      unsigned int i = 0;              // odometer over the combinations
      for ( ; i<n; i++) {
         idx[i]++;
         if (idx[i] < xHs[i]->n_fold) break;
         idx[i] = 0;
      }
      if (i == n) break;
   }

   for (unsigned int i=0; i<n; i++) {
      set_H(i, best_idx[i]);
      base_angles_p->push_back(angle_for(i, best_idx[i]));
      delete aos[i];
   }
}

void
coot::reduce::spin_search_hydroxyls(int imol_enc) {

   if (! geom_p) {
      std::cout << "WARNING:: in spin_search_hydroxyls(): No geometry" << std::endl;
      return;
   }

   // one (all-molecule) contact search, rather than one per residue
   std::map<mmdb::Residue *, std::set<mmdb::Residue *> > neighb_map = residues_near_residues(mol, 5.0);

   for (const auto &clique : spinables.cliques) {
      std::vector<const atom_with_attached_Hs *> xHs;
      for (const auto &awaH : clique)
         if (awaH.type == atom_with_attached_Hs::HYDROXYL || awaH.type == atom_with_attached_Hs::SULFHYDRYL)
            xHs.push_back(&awaH);
      if (xHs.empty()) continue;

      std::vector<std::vector<mmdb::Residue *> > neighbs_vec(xHs.size());
      for (unsigned int i=0; i<xHs.size(); i++) {
         auto it = neighb_map.find(xHs[i]->at->residue);
         if (it != neighb_map.end())
            neighbs_vec[i].assign(it->second.begin(), it->second.end());
      }

      // more than one hydroxyl: choose their positions together, then let each
      // one take the best of the small offsets around the position chosen.
      std::vector<double> base_angles;
      if (xHs.size() > 1)
         joint_spin_search_hydroxyls(xHs, neighbs_vec, imol_enc, &base_angles);

      for (unsigned int i=0; i<xHs.size(); i++) {
         std::vector<double> bases;
         if (i < base_angles.size())
            bases.push_back(base_angles[i]);
         spin_search_hydroxyl(*xHs[i], neighbs_vec[i], imol_enc, bases);
      }
   }
}

// the root of i's set, flattening the path on the way - for cliquize()
static unsigned int
uf_root(std::vector<unsigned int> *parent_p, unsigned int i) {

   std::vector<unsigned int> &parent = *parent_p;
   while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
   }
   return i;
}

void
coot::reduce::atoms_with_spinnable_Hs::cliquize() {

   // A clique is optimized as a unit, so it has to be a connected component:
   // if A is close to B and B is close to C then all three belong together,
   // even when A and C are far apart.  The previous version put each atom in
   // the first clique that it was close to and never merged two cliques, so
   // groups that are coupled by way of a third atom stayed apart, and which
   // ones did depended on the order that the atoms came in.
   //
   // Atoms of the same residue are not joined to each other - the dictionary
   // fixes their hydrogens relative to one another - but they can still end up
   // in the same component through an atom of another residue.

   // maybe the cliques need to be split on alt conf
   std::map<std::string, std::vector<atom_with_attached_Hs> >::const_iterator it;

   if (false) {
      for(it=typed_atoms.begin(); it!=typed_atoms.end(); ++it) {
         const std::string &key = it->first;
         std::cout << "cliquize " << typed_atoms[key].size() << " spinables for altconf "
                   << key << std::endl;
      }
   }

   std::vector<atom_with_attached_Hs> all;
   for(it=typed_atoms.begin(); it!=typed_atoms.end(); ++it)
      all.insert(all.end(), it->second.begin(), it->second.end());

   const double d_crit = 4.0;
   const double d_crit_sqrd = d_crit * d_crit;

   std::vector<clipper::Coord_orth> positions(all.size());
   std::vector<unsigned int> parent(all.size());
   for (unsigned int i=0; i<all.size(); i++) {
      positions[i] = co(all[i].at);
      parent[i] = i;
   }

   // maybe this loop is slow for big proteins
   // rethink using the results of SeekContacts()?
   //
   for (unsigned int i=0; i<all.size(); i++) {
      for (unsigned int j=i+1; j<all.size(); j++) {
         if (all[i].at->residue == all[j].at->residue) continue;
         clipper::Coord_orth diff(positions[i] - positions[j]);
         if (diff.lengthsq() > d_crit_sqrd) continue;
         unsigned int root_i = uf_root(&parent, i);
         unsigned int root_j = uf_root(&parent, j);
         if (root_i != root_j) parent[root_i] = root_j;
      }
   }

   std::map<unsigned int, std::vector<atom_with_attached_Hs> > components;
   for (unsigned int i=0; i<all.size(); i++)
      components[uf_root(&parent, i)].push_back(all[i]);

   cliques.clear();
   cliques.reserve(components.size());
   std::map<unsigned int, std::vector<atom_with_attached_Hs> >::const_iterator it_c;
   for (it_c=components.begin(); it_c!=components.end(); ++it_c)
      cliques.push_back(it_c->second);

}



void
coot::reduce::atoms_with_spinnable_Hs::resolve_clashing_clique(const std::vector<atom_with_attached_Hs> &clique) {



}
