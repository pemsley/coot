
#include <map>
#include <cmath>
#include <iostream>

#include <clipper/core/coords.h>

#include "conformation-interpolation.hh"
#include "domain-motion.hh"
#include "coot-coord-utils.hh"

// Atoms of a pair of corresponded residues are matched on name and alt conf.
// first is the atom of mol_1, second the atom of mol_2.
//
static std::vector<std::pair<mmdb::Atom *, mmdb::Atom *> >
make_atom_correspondence(const std::vector<std::pair<coot::residue_spec_t, coot::residue_spec_t> > &residue_correspondence,
                         mmdb::Manager *mol_1, mmdb::Manager *mol_2) {

   std::vector<std::pair<mmdb::Atom *, mmdb::Atom *> > atom_pairs;

   for (unsigned int ir=0; ir<residue_correspondence.size(); ir++) {
      mmdb::Residue *residue_1_p = coot::util::get_residue(residue_correspondence[ir].first,  mol_1);
      mmdb::Residue *residue_2_p = coot::util::get_residue(residue_correspondence[ir].second, mol_2);
      if (! residue_1_p) continue;
      if (! residue_2_p) continue;

      // index the atoms of residue 2 by name and alt conf
      std::map<std::string, mmdb::Atom *> atoms_2;
      int n_residue_2_atoms = residue_2_p->GetNumberOfAtoms();
      for (int iat=0; iat<n_residue_2_atoms; iat++) {
         mmdb::Atom *at = residue_2_p->GetAtom(iat);
         if (at) {
            if (! at->isTer()) {
               std::string k = std::string(at->name) + ":" + std::string(at->altLoc);
               atoms_2[k] = at;
            }
         }
      }

      int n_residue_1_atoms = residue_1_p->GetNumberOfAtoms();
      for (int iat=0; iat<n_residue_1_atoms; iat++) {
         mmdb::Atom *at = residue_1_p->GetAtom(iat);
         if (at) {
            if (! at->isTer()) {
               std::string k = std::string(at->name) + ":" + std::string(at->altLoc);
               std::map<std::string, mmdb::Atom *>::const_iterator it = atoms_2.find(k);
               if (it != atoms_2.end())
                  atom_pairs.push_back(std::pair<mmdb::Atom *, mmdb::Atom *>(at, it->second));
            }
         }
      }
   }
   return atom_pairs;
}

// One frame: copies of the mol_1 atoms of atom_pairs, each placed at the point frac of
// the way from its position_1 to its position_2, keeping the chain and residue it came
// from. The atoms are made in the order of atom_pairs, so they index positions directly.
//
// mmdb::Model::Copy() is not used here - see the note at coot-coord-utils.cc:4334.
//
static mmdb::Model *
make_frame_model(const std::vector<std::pair<mmdb::Atom *, mmdb::Atom *> > &atom_pairs,
                 const std::vector<clipper::Coord_orth> &positions_1,
                 const std::vector<clipper::Coord_orth> &positions_2,
                 double frac) {

   mmdb::Model *model_p = new mmdb::Model;
   std::map<std::string, mmdb::Chain *> chains;
   mmdb::Residue *current_residue_p = 0;
   std::string current_residue_key;

   for (unsigned int i=0; i<atom_pairs.size(); i++) {
      mmdb::Atom *at = atom_pairs[i].first;
      std::string chain_id = at->GetChainID();
      std::string residue_key = chain_id + "/" + std::to_string(at->GetSeqNum()) + "/" + at->GetInsCode();

      if (chains.find(chain_id) == chains.end()) {
         mmdb::Chain *chain_p = new mmdb::Chain;
         chain_p->SetChainID(chain_id.c_str());
         model_p->AddChain(chain_p);
         chains[chain_id] = chain_p;
      }

      if (residue_key != current_residue_key) {
         mmdb::Residue *residue_p = new mmdb::Residue;
         residue_p->SetResID(at->GetResName(), at->GetSeqNum(), at->GetInsCode());
         chains[chain_id]->AddResidue(residue_p);
         current_residue_p = residue_p;
         current_residue_key = residue_key;
      }

      const clipper::Coord_orth &p_1 = positions_1[i];
      const clipper::Coord_orth &p_2 = positions_2[i];
      mmdb::Atom *at_copy = new mmdb::Atom;
      at_copy->Copy(at);
      at_copy->x = p_1.x() + frac * (p_2.x() - p_1.x());
      at_copy->y = p_1.y() + frac * (p_2.y() - p_1.y());
      at_copy->z = p_1.z() + frac * (p_2.z() - p_1.z());
      current_residue_p->AddAtom(at_copy);
   }
   return model_p;
}

std::vector<std::pair<coot::residue_spec_t, coot::residue_spec_t> >
coot::matching_residue_specs(mmdb::Manager *mol_1, mmdb::Manager *mol_2) {

   std::vector<std::pair<residue_spec_t, residue_spec_t> > v;
   if (! mol_1) return v;
   if (! mol_2) return v;

   auto residue_key = [] (mmdb::Chain *chain_p, mmdb::Residue *residue_p) {
      return std::string(chain_p->GetChainID()) + "/" +
             std::to_string(residue_p->GetSeqNum()) + "/" + residue_p->GetInsCode();
   };

   // Waters are numbered by the order in which they were found, so the water that happens to
   // have a given number in one conformation has nothing to do with the water of that number in
   // the other.  Pairing them on the residue number makes a trajectory of waters flying across
   // the molecule, and - worse - they outvote the protein in the superposition and the statistics.
   auto is_water = [] (mmdb::Residue *residue_p) {
      std::string rn(residue_p->GetResName());
      return (rn == "HOH" || rn == "WAT" || rn == "DOD");
   };

   // index the residues of the first model of mol_2
   std::map<std::string, residue_spec_t> specs_2;
   mmdb::Model *model_2_p = mol_2->GetModel(1);
   if (model_2_p) {
      int n_chains = model_2_p->GetNumberOfChains();
      for (int ichain=0; ichain<n_chains; ichain++) {
         mmdb::Chain *chain_p = model_2_p->GetChain(ichain);
         int n_res = chain_p->GetNumberOfResidues();
         for (int ires=0; ires<n_res; ires++) {
            mmdb::Residue *residue_p = chain_p->GetResidue(ires);
            if (residue_p)
               if (! is_water(residue_p))
                  specs_2[residue_key(chain_p, residue_p)] = residue_spec_t(residue_p);
         }
      }
   }

   mmdb::Model *model_1_p = mol_1->GetModel(1);
   if (model_1_p) {
      int n_chains = model_1_p->GetNumberOfChains();
      for (int ichain=0; ichain<n_chains; ichain++) {
         mmdb::Chain *chain_p = model_1_p->GetChain(ichain);
         int n_res = chain_p->GetNumberOfResidues();
         for (int ires=0; ires<n_res; ires++) {
            mmdb::Residue *residue_p = chain_p->GetResidue(ires);
            if (residue_p && ! is_water(residue_p)) {
               std::map<std::string, residue_spec_t>::const_iterator it =
                  specs_2.find(residue_key(chain_p, residue_p));
               if (it != specs_2.end())
                  v.push_back(std::pair<residue_spec_t, residue_spec_t>(residue_spec_t(residue_p), it->second));
            }
         }
      }
   }
   return v;
}

mmdb::Manager *
coot::interpolate_conformations(mmdb::Manager *mol_1,
                                mmdb::Manager *mol_2,
                                const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence,
                                unsigned int n_frames,
                                bool superpose_flag,
                                interpolation_stats_t *stats_p) {

   interpolation_stats_t stats;

   auto bail_out = [stats_p] (interpolation_stats_t s, const std::string &message) {
      s.success = false;
      s.message = message;
      if (stats_p) *stats_p = s;
      std::cout << "WARNING:: interpolate_conformations(): " << message << std::endl;
      return static_cast<mmdb::Manager *>(0);
   };

   if (! mol_1) return bail_out(stats, "null first molecule");
   if (! mol_2) return bail_out(stats, "null second molecule");
   if (n_frames < 2) return bail_out(stats, "need 2 or more frames, not " + std::to_string(n_frames));
   if (residue_correspondence.empty()) return bail_out(stats, "empty residue correspondence");

   std::vector<std::pair<mmdb::Atom *, mmdb::Atom *> > atom_pairs =
      make_atom_correspondence(residue_correspondence, mol_1, mol_2);

   stats.n_residue_pairs = residue_correspondence.size();
   stats.n_atom_pairs    = atom_pairs.size();

   if (atom_pairs.size() < 3)
      return bail_out(stats, "only " + std::to_string(atom_pairs.size()) + " atoms in correspondence");

   // the start and end position of every corresponded atom, in the order of atom_pairs
   std::vector<clipper::Coord_orth> positions_1(atom_pairs.size());
   std::vector<clipper::Coord_orth> positions_2(atom_pairs.size());
   for (unsigned int i=0; i<atom_pairs.size(); i++) {
      positions_1[i] = coot::co(atom_pairs[i].first);
      positions_2[i] = coot::co(atom_pairs[i].second);
   }

   // Move conformation 2 onto conformation 1, so that frame 0 is mol_1 as it came in.
   // Neither input is touched - only this copy of the target positions moves.
   if (superpose_flag) {
      clipper::RTop_orth rtop(positions_2, positions_1); // maps positions_2 onto positions_1
      for (unsigned int i=0; i<positions_2.size(); i++)
         positions_2[i] = positions_2[i].transform(rtop);
   }

   double sum_sq = 0.0;
   double max_d_sq = -1.0;
   for (unsigned int i=0; i<atom_pairs.size(); i++) {
      double d_sq = (positions_2[i] - positions_1[i]).lengthsq();
      sum_sq += d_sq;
      if (d_sq > max_d_sq) {
         max_d_sq = d_sq;
         stats.most_displaced_atom = atom_spec_t(atom_pairs[i].first);
      }
   }
   stats.max_displacement = std::sqrt(max_d_sq);
   stats.rmsd = std::sqrt(sum_sq / static_cast<double>(atom_pairs.size()));

   mmdb::Manager *mol_out = new mmdb::Manager;

   for (unsigned int iframe=0; iframe<n_frames; iframe++) {
      double frac = static_cast<double>(iframe) / static_cast<double>(n_frames - 1);
      mmdb::Model *model_p = make_frame_model(atom_pairs, positions_1, positions_2, frac);
      mol_out->AddModel(model_p);
   }

   mol_out->PutPDBString("REMARK   3");
   mol_out->PutPDBString("REMARK   3 INTERPOLATED CONFORMATIONS - NOT OBSERVED STRUCTURES.");
   mol_out->PutPDBString("REMARK   3 ONLY THE FIRST AND LAST MODELS ARE EXPERIMENTAL; EVERY MODEL");
   mol_out->PutPDBString("REMARK   3 BETWEEN THEM WAS CONSTRUCTED BY LINEAR INTERPOLATION BY COOT.");
   mol_out->PutPDBString("REMARK   3 THESE MODELS ARE A PATH, NOT AN ENSEMBLE: NO STATISTICAL WEIGHT");
   mol_out->PutPDBString("REMARK   3 ATTACHES TO ANY OF THEM AND NOTHING IS CLAIMED ABOUT THE ROUTE");
   mol_out->PutPDBString("REMARK   3 BEING THE ONE THE MOLECULE TAKES.");
   mol_out->PutPDBString("REMARK   3");

   mol_out->PDBCleanup(mmdb::PDBCLEAN_SERIAL|mmdb::PDBCLEAN_INDEX);
   mol_out->FinishStructEdit();

   stats.success  = true;
   stats.n_frames = n_frames;
   stats.message  = "interpolated " + std::to_string(atom_pairs.size()) + " atoms of " +
                    std::to_string(residue_correspondence.size()) + " residues over " +
                    std::to_string(n_frames) + " frames";
   if (stats_p) *stats_p = stats;

   return mol_out;
}


mmdb::Manager *
coot::interpolate_conformations_on_domain(mmdb::Manager *mol_1,
                                          mmdb::Manager *mol_2,
                                          const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence,
                                          unsigned int n_frames,
                                          double tolerance,
                                          unsigned int domain_index,
                                          interpolation_stats_t *stats_p) {

   if (! mol_1) return 0;
   if (! mol_2) return 0;

   ca_correspondence_t cac = make_ca_correspondence(mol_1, mol_2, residue_correspondence);
   std::vector<rigid_domain_t> domains = find_rigid_domains(cac, tolerance, 15);

   if (domain_index >= domains.size()) {
      if (stats_p) {
         stats_p->success = false;
         stats_p->message = "no domain " + std::to_string(domain_index) + " - " +
                            std::to_string(domains.size()) + " domains were found";
      }
      std::cout << "WARNING:: " << __FUNCTION__ << "(): no domain " << domain_index
                << " - " << domains.size() << " domains were found" << std::endl;
      return 0;
   }

   // Move a copy of the second conformation onto the chosen domain of the first, then
   // interpolate without a further fit. The inputs are not touched.
   mmdb::Manager *mol_2_fitted = util::copy_molecule(mol_2);
   util::transform_mol(mol_2_fitted, domains[domain_index].rtop);

   mmdb::Manager *mol_out = interpolate_conformations(mol_1, mol_2_fitted, residue_correspondence,
                                                      n_frames, false, stats_p);
   delete mol_2_fitted;

   if (mol_out)
      if (stats_p)
         stats_p->message += " (fitted on domain " + std::to_string(domain_index) + " of " +
                             std::to_string(domains.size()) + ", " +
                             std::to_string(domains[domain_index].size()) + " residues)";

   return mol_out;
}
