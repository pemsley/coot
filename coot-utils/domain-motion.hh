#ifndef DOMAIN_MOTION_HH
#define DOMAIN_MOTION_HH

#include <string>
#include <vector>
#include <utility>

#include <mmdb2/mmdb_manager.h>
#include <clipper/core/coords.h>

#include "geometry/residue-and-atom-specs.hh"

namespace coot {

   //! The CA atoms that the domain analysis works from.
   //!
   //! CA atoms only, and equal weights: a domain is a property of the main chain, and side
   //! chains move for their own reasons.
   class ca_correspondence_t {
   public:
      //! the residues, as specs of the first conformation
      std::vector<residue_spec_t> residues;
      //! CA positions of the first conformation
      std::vector<clipper::Coord_orth> positions_1;
      //! CA positions of the second conformation
      std::vector<clipper::Coord_orth> positions_2;
      unsigned int size() const { return residues.size(); }
   };

   //! A set of residues that move as one rigid body between the two conformations.
   class rigid_domain_t {
   public:
      rigid_domain_t() : rmsd(-1.0) {}
      //! indices into the ca_correspondence_t that found this domain
      std::vector<unsigned int> indices;
      //! maps the second conformation's CAs onto the first, for this domain alone
      clipper::RTop_orth rtop;
      //! CA rmsd of this domain under its own rtop
      double rmsd;
      //! centre of mass of this domain's CAs in the first conformation
      clipper::Coord_orth centre;
      unsigned int size() const { return indices.size(); }
   };

   //! The screw axis of the motion of one rigid domain relative to another.
   //!
   //! Unique by Chasles' theorem, and its location does not depend on which of the two
   //! domains is held fixed.
   class screw_axis_t {
   public:
      screw_axis_t() : is_set(false), angle(0.0), translation(0.0) {}
      //! false if the rotation was too small for an axis to be located
      bool is_set;
      //! unit vector along the axis
      clipper::Coord_orth direction;
      //! a point on the axis - the axis is the line through this point along direction
      clipper::Coord_orth point;
      //! rotation about the axis, in degrees
      double angle;
      //! rise along the axis, in Angstroms. Zero for a pure rotation
      double translation;
      //! perpendicular distance from the axis to a point
      double distance_to(const clipper::Coord_orth &p) const;
   };

   //! What the relative motion of two domains is, and whether "hinge" is the word for it.
   class domain_motion_t {
   public:
      domain_motion_t() : domain_1_index(0), domain_2_index(0), closure_fraction(-1.0),
                          distance_to_connections(-1.0), n_connections(0) {}
      //! which two domains this is the motion of, as indices into the vector of domains
      unsigned int domain_1_index;
      unsigned int domain_2_index;
      screw_axis_t axis;
      //! the fraction of the motion that is closure rather than twist, 0 to 1.
      //!
      //! The axis direction is decomposed against the line joining the two domain centres
      //! of mass: the component perpendicular to that line closes the two domains together,
      //! the parallel component slides them past one another. 1 is pure closure.
      double closure_fraction;
      //! least distance from the axis to the CA of a residue connecting the two domains,
      //! or -1 when no connecting residue was found
      //!
      //! This is the hinge test. An axis that passes through the connecting regions is a
      //! hinge axis. An axis that lies away from them - legitimately even outside the
      //! protein - says that the connections permit translation perpendicular to the
      //! rotation, so the motion is not a hinge, whatever its angle.
      double distance_to_connections;
      //! the residues that connect the two domains in sequence
      std::vector<residue_spec_t> connecting_residues;
      unsigned int n_connections;
      //! a human-readable account of the above
      std::string message;
   };

   //! The local rotation at one residue, as a fraction of the rotation of one domain
   //! relative to another.
   class residue_rotation_t {
   public:
      residue_rotation_t() : angle(0.0), percentage(0.0), n_in_window(0), is_set(false) {}
      residue_spec_t residue_spec;
      //! unit vector along the axis of the local rotation
      clipper::Coord_orth direction;
      //! the local rotation, in degrees, between 0 and 180
      double angle;
      //! the local rotation about the interdomain axis, as a percentage of the interdomain
      //! rotation: 0 at a residue of the first domain, 100 at a residue of the second
      double percentage;
      //! the number of residues in the window that this was fitted to
      unsigned int n_in_window;
      //! false if there was no window here to fit
      bool is_set;
   };

   //! Gather the CA atoms of corresponded residues.
   //!
   //! Residues without a CA in both conformations are dropped.
   //!
   //! @param residue_correspondence as from matching_residue_specs()
   ca_correspondence_t
   make_ca_correspondence(mmdb::Manager *mol_1,
                          mmdb::Manager *mol_2,
                          const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence);

   //! Partition the CAs into rigid domains (Wriggers & Schulten's adaptive selection).
   //!
   //! A seed sphere about one CA is superposed and then re-selected - every CA whose
   //! deviation under the current fit is less than the tolerance joins the selection -
   //! and that is iterated to convergence. The domain found is subtracted and the
   //! remainder partitioned the same way. Unlike a sieve fit this optimises the selection
   //! and the fit together, which is what a protein with more than one rigid domain needs.
   //!
   //! Domains come back largest first. CAs that belong to no domain are in none of them.
   //!
   //! @param tolerance the CA deviation (in Angstroms) within which an atom is taken to
   //!        conform to a domain. The only real parameter: set it above the coordinate
   //!        error of the two models. Too high and one domain swallows the protein; too
   //!        low and every domain is small and disoriented by local inhomogeneity.
   //! @param min_domain_size domains smaller than this are not reported
   std::vector<rigid_domain_t>
   find_rigid_domains(const ca_correspondence_t &cac,
                      double tolerance,
                      unsigned int min_domain_size);

   //! The screw axis of the transformation x -> rtop(x).
   //!
   //! @param rtop the motion of one domain relative to another, as
   //!        interdomain_rtop() returns
   screw_axis_t get_screw_axis(const clipper::RTop_orth &rtop);

   //! The motion of domain_2 relative to domain_1, as a transformation.
   //!
   //! This is what you get by holding domain_1 still: superpose the second conformation
   //! on the first using domain_1's rtop, and domain_2 is left needing this.
   clipper::RTop_orth interdomain_rtop(const rigid_domain_t &domain_1, const rigid_domain_t &domain_2);

   //! Describe the relative motion of two domains: axis, twist/closure, and the hinge test.
   domain_motion_t analyse_domain_motion(const ca_correspondence_t &cac,
                                         const rigid_domain_t &domain_1,
                                         const rigid_domain_t &domain_2);

   //! The relative motion of every pair of domains, largest rotation first.
   //!
   //! Use this rather than picking a pair by size. The two biggest domains need not be the
   //! two that move with respect to each other: in lactoferrin they are the C-lobe and the
   //! first subdomain of the N-lobe, which move together, and the 55 degree cleft closure
   //! is between the two subdomains of the N-lobe.
   std::vector<domain_motion_t> analyse_all_domain_motions(const ca_correspondence_t &cac,
                                                           const std::vector<rigid_domain_t> &domains);

   //! The rotation at each residue as a percentage of the rotation of domain_2 relative to
   //! domain_1 (DynDom's percentage rotation).
   //!
   //! The second conformation is moved onto the first by domain_1's fit, so that domain_1
   //! has no rotation left to make and domain_2 has all of it. A window of the chain centred
   //! on each residue in turn is then fitted by least squares, and the rotation of that
   //! window is projected onto the interdomain screw axis and divided by the interdomain
   //! rotation. A residue of domain_1 comes out at 0%, a residue of domain_2 at 100%, and
   //! the residues that bend to accommodate the motion are the ones in between.
   //!
   //! The percentage is signed: a window that turns against the interdomain rotation is
   //! negative, which is how a peptide that flips rather than bends shows itself.
   //!
   //! The returned vector runs parallel to cac.residues. Residues with too short a window -
   //! at a chain end, or in a short fragment - come back with is_set false.
   //!
   //! @param window_size the number of residues fitted at a time. The window is centred on
   //!        the residue, so an even number is rounded up to the next odd number. Too small
   //!        and the fit is turned by local geometry; too large and the transition is spread
   //!        over more residues than actually bend.
   std::vector<residue_rotation_t>
   per_residue_rotation(const ca_correspondence_t &cac,
                        const rigid_domain_t &domain_1,
                        const rigid_domain_t &domain_2,
                        unsigned int window_size);

}

#endif // DOMAIN_MOTION_HH
