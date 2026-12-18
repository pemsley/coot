#ifndef CONFORMATION_INTERPOLATION_HH
#define CONFORMATION_INTERPOLATION_HH

#include <string>
#include <vector>
#include <utility>

#include <mmdb2/mmdb_manager.h>

#include "geometry/residue-and-atom-specs.hh"

namespace coot {

   //! Status and statistics from interpolate_conformations().
   class interpolation_stats_t {
   public:
      interpolation_stats_t() : success(false), n_frames(0), n_residue_pairs(0), n_atom_pairs(0),
                                rmsd(-1.0), max_displacement(-1.0) {}
      //! was a trajectory made?
      bool success;
      //! the number of models in the returned molecule
      unsigned int n_frames;
      //! the number of residues in correspondence
      unsigned int n_residue_pairs;
      //! the number of atoms in correspondence - also the atom count of every frame
      unsigned int n_atom_pairs;
      //! the RMSD of the corresponded atoms of the two conformations, after superposition
      double rmsd;
      //! the largest corresponded-atom displacement between the two conformations,
      //! after superposition
      double max_displacement;
      //! the atom that moved furthest
      atom_spec_t most_displaced_atom;
      //! what happened
      std::string message;
   };

   //! Residue correspondence by matching chain-id, residue number and insertion code.
   //!
   //! This is the correspondence to use when the two molecules hold the same sequence
   //! with the same numbering - two conformations of one protein, say. Use a sequence
   //! or structure alignment instead when they do not.
   //!
   //! Waters are excluded: their numbering does not put them in correspondence.
   //!
   //! @return pairs of (residue of mol_1, residue of mol_2)
   std::vector<std::pair<residue_spec_t, residue_spec_t> >
   matching_residue_specs(mmdb::Manager *mol_1, mmdb::Manager *mol_2);

   //! Interpolate linearly between two conformations of a molecule.
   //!
   //! Atoms are put in correspondence by name and alt conf within each pair of
   //! corresponded residues. **Only corresponded atoms appear in the output**: an atom
   //! of one conformation with no counterpart in the other is dropped, because there is
   //! nothing to interpolate it towards. So each frame holds the same atoms, the first
   //! frame is mol_1 and the last is mol_2, both restricted to that common set.
   //!
   //! With superpose_flag set, mol_2 is least-squares fitted onto mol_1 over all the
   //! corresponded atoms before interpolating. Note that this is a *global* fit, and a
   //! global fit of a hinge motion seats one conformation symmetrically inside the other:
   //! it under-reports the displacement and it makes the trajectory look like a writhe
   //! rather than a hinge opening. Superposing on a rigid core instead is a job for the
   //! domain analysis, not for this function.
   //!
   //! Neither input molecule is modified.
   //!
   //! The frames are a path, not an ensemble: the intermediates are constructions, no
   //! statistical weight attaches to any of them, and nothing is claimed about the route
   //! being the one the molecule takes. The returned molecule carries REMARK records
   //! saying so.
   //!
   //! @param n_frames the number of models to make, counting both endpoints (so 2 or more)
   //! @param stats_p filled in with the status and statistics - may be null
   //! @return a new multi-model molecule, one MODEL per frame, or null on failure.
   //!         The caller owns it.
   mmdb::Manager *
   interpolate_conformations(mmdb::Manager *mol_1,
                             mmdb::Manager *mol_2,
                             const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence,
                             unsigned int n_frames,
                             bool superpose_flag,
                             interpolation_stats_t *stats_p);

   //! Interpolate with the second conformation fitted onto one rigid domain of the first.
   //!
   //! interpolate_conformations() with superpose_flag fits on everything, which for a
   //! molecule with more than one rigid domain seats each domain halfway and credits them
   //! all with a share of a motion that only some of them make. Fitting on one domain holds
   //! that domain still and lets the others move, which is the motion itself.
   //!
   //! The domains are found by find_rigid_domains() in domain-motion.hh; they come back
   //! largest first, so domain_index 0 holds the largest domain still.
   //!
   //! @param tolerance the CA deviation within which an atom conforms to a domain - set it
   //!        above the coordinate error of the two models
   //! @param domain_index which domain to hold still
   //!
   //! @return a new multi-model molecule, or null. The caller owns it. The statistics are
   //!         those of the domain-fitted comparison, not of a global fit.
   mmdb::Manager *
   interpolate_conformations_on_domain(mmdb::Manager *mol_1,
                                       mmdb::Manager *mol_2,
                                       const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence,
                                       unsigned int n_frames,
                                       double tolerance,
                                       unsigned int domain_index,
                                       interpolation_stats_t *stats_p);
}

#endif // CONFORMATION_INTERPOLATION_HH
