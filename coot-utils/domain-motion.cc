
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>

#include <clipper/core/rotation.h>

#include "utils/coot-utils.hh"
#include "coot-coord-utils.hh"
#include "domain-motion.hh"

// The least-squares fit putting the second conformation's CAs of this selection onto the first's.
//
static clipper::RTop_orth
rtop_for_selection(const coot::ca_correspondence_t &cac, const std::vector<unsigned int> &selection) {

   std::vector<clipper::Coord_orth> src(selection.size());
   std::vector<clipper::Coord_orth> tgt(selection.size());
   for (unsigned int i=0; i<selection.size(); i++) {
      src[i] = cac.positions_2[selection[i]];
      tgt[i] = cac.positions_1[selection[i]];
   }
   return clipper::RTop_orth(src, tgt);
}

static double
rmsd_for_selection(const coot::ca_correspondence_t &cac, const std::vector<unsigned int> &selection,
                   const clipper::RTop_orth &rtop) {

   if (selection.empty()) return -1.0;
   double sum_sq = 0.0;
   for (unsigned int i=0; i<selection.size(); i++) {
      clipper::Coord_orth p(cac.positions_2[selection[i]].transform(rtop));
      sum_sq += (p - cac.positions_1[selection[i]]).lengthsq();
   }
   return std::sqrt(sum_sq / static_cast<double>(selection.size()));
}

static clipper::Coord_orth
centre_of_selection(const coot::ca_correspondence_t &cac, const std::vector<unsigned int> &selection) {

   clipper::Coord_orth sum(0.0, 0.0, 0.0);
   if (selection.empty()) return sum;
   for (unsigned int i=0; i<selection.size(); i++)
      sum += cac.positions_1[selection[i]];
   double f = 1.0 / static_cast<double>(selection.size());
   return clipper::Coord_orth(sum.x() * f, sum.y() * f, sum.z() * f);
}


double
coot::screw_axis_t::distance_to(const clipper::Coord_orth &p) const {

   if (! is_set) return -1.0;
   clipper::Coord_orth d(p - point);
   clipper::Vec3<double> x = clipper::Coord_orth::cross(d, direction);
   return std::sqrt(x * x);
}


coot::ca_correspondence_t
coot::make_ca_correspondence(mmdb::Manager *mol_1,
                             mmdb::Manager *mol_2,
                             const std::vector<std::pair<residue_spec_t, residue_spec_t> > &residue_correspondence) {

   ca_correspondence_t cac;
   if (! mol_1) return cac;
   if (! mol_2) return cac;

   for (unsigned int i=0; i<residue_correspondence.size(); i++) {
      mmdb::Residue *residue_1_p = util::get_residue(residue_correspondence[i].first,  mol_1);
      mmdb::Residue *residue_2_p = util::get_residue(residue_correspondence[i].second, mol_2);
      if (! residue_1_p) continue;
      if (! residue_2_p) continue;
      mmdb::Atom *at_1 = residue_1_p->GetAtom(" CA ", 0, "");
      mmdb::Atom *at_2 = residue_2_p->GetAtom(" CA ", 0, "");
      if (! at_1) continue;
      if (! at_2) continue;
      cac.residues.push_back(residue_correspondence[i].first);
      cac.positions_1.push_back(clipper::Coord_orth(at_1->x, at_1->y, at_1->z));
      cac.positions_2.push_back(clipper::Coord_orth(at_2->x, at_2->y, at_2->z));
   }
   return cac;
}


std::vector<coot::rigid_domain_t>
coot::find_rigid_domains(const ca_correspondence_t &cac, double tolerance, unsigned int min_domain_size) {

   std::vector<rigid_domain_t> domains;
   unsigned int n = cac.size();
   if (n < 4) return domains;
   if (tolerance <= 0.0) return domains;
   if (min_domain_size < 4) min_domain_size = 4;

   const double seed_radius = 15.0;       // Wriggers & Schulten
   const unsigned int max_cycles = 20;    // they report convergence in 5 to 10
   const unsigned int min_for_a_fit = 4;  // 3 non-collinear points define a rotation

   std::vector<bool> used(n, false);        // in a domain, or a seed that grew nothing
   std::vector<bool> in_a_domain(n, false);
   unsigned int n_remaining = n;

   while (n_remaining >= min_domain_size) {

      // Seed on the first CA not yet in a domain. The paper seeds at random and reports that
      // 97 to 98% of a domain's residues are independent of which of its CAs seeded it, so a
      // deterministic seed buys reproducibility at no cost.
      unsigned int seed = 0;
      bool found_seed = false;
      for (unsigned int i=0; i<n; i++) {
         if (! used[i]) {
            seed = i;
            found_seed = true;
            break;
         }
      }
      if (! found_seed) break;

      std::vector<unsigned int> selection;
      for (unsigned int i=0; i<n; i++) {
         if (used[i]) continue;
         if ((cac.positions_1[i] - cac.positions_1[seed]).lengthsq() < seed_radius * seed_radius)
            selection.push_back(i);
      }

      // Optimise the selection and the fit together: superpose on the current selection, then
      // let every CA that conforms to that fit into the next one.
      for (unsigned int cycle=0; cycle<max_cycles; cycle++) {
         if (selection.size() < min_for_a_fit) break;
         clipper::RTop_orth rtop = rtop_for_selection(cac, selection);
         std::vector<unsigned int> new_selection;
         for (unsigned int i=0; i<n; i++) {
            if (used[i]) continue;
            clipper::Coord_orth p(cac.positions_2[i].transform(rtop));
            if ((p - cac.positions_1[i]).lengthsq() < tolerance * tolerance)
               new_selection.push_back(i);
         }
         bool changed = (new_selection != selection);
         selection = new_selection;
         if (! changed) break;
      }

      if (selection.size() >= min_domain_size) {
         rigid_domain_t domain;
         domain.indices = selection;
         domain.rtop = rtop_for_selection(cac, selection);
         domain.rmsd = rmsd_for_selection(cac, selection, domain.rtop);
         domain.centre = centre_of_selection(cac, selection);
         domains.push_back(domain);
         for (unsigned int i=0; i<selection.size(); i++) {
            used[selection[i]] = true;
            in_a_domain[selection[i]] = true;
            n_remaining--;
         }
      } else {
         // this seed grew nothing that counts as a domain - set it aside so that the next
         // round starts somewhere else
         used[seed] = true;
         n_remaining--;
      }
   }

   if (domains.empty()) return domains;

   // Boundary update: a CA at the edge of a domain found early may conform better to one
   // found later, so give each assigned CA to the domain that fits it best, then refit.
   // Only CAs that are already in a domain take part - a CA that conformed to nothing stays
   // outside, rather than being recruited on geometry alone from anywhere in the sequence.
   std::vector<std::vector<unsigned int> > new_indices(domains.size());
   for (unsigned int i=0; i<n; i++) {
      if (! in_a_domain[i]) continue;
      int best = -1;
      double best_d_sq = tolerance * tolerance;
      for (unsigned int idom=0; idom<domains.size(); idom++) {
         clipper::Coord_orth p(cac.positions_2[i].transform(domains[idom].rtop));
         double d_sq = (p - cac.positions_1[i]).lengthsq();
         if (d_sq < best_d_sq) {
            best_d_sq = d_sq;
            best = idom;
         }
      }
      if (best >= 0)
         new_indices[best].push_back(i);
   }

   std::vector<rigid_domain_t> result;
   for (unsigned int idom=0; idom<domains.size(); idom++) {
      if (new_indices[idom].size() < min_domain_size) continue;
      rigid_domain_t domain;
      domain.indices = new_indices[idom];
      domain.rtop = rtop_for_selection(cac, domain.indices);
      domain.rmsd = rmsd_for_selection(cac, domain.indices, domain.rtop);
      domain.centre = centre_of_selection(cac, domain.indices);
      result.push_back(domain);
   }

   std::sort(result.begin(), result.end(),
             [] (const rigid_domain_t &a, const rigid_domain_t &b) { return a.size() > b.size(); });

   return result;
}


clipper::RTop_orth
coot::interdomain_rtop(const rigid_domain_t &domain_1, const rigid_domain_t &domain_2) {

   // Holding domain_1 still means moving the whole of the second conformation by domain_1's
   // rtop. Domain_2's CAs then sit at rtop_1(x) but belong at rtop_2(x), so what is left for
   // them to do is rtop_2 * rtop_1^-1.
   return clipper::RTop_orth(domain_2.rtop * domain_1.rtop.inverse());
}


coot::screw_axis_t
coot::get_screw_axis(const clipper::RTop_orth &rtop) {

   screw_axis_t axis;

   // Rotation angle and axis direction, by way of the quaternion. A quaternion and its
   // negative are the same rotation; taking w positive puts the angle in 0 to 180 degrees
   // and settles the direction with it.
   clipper::Rotation rot(rtop.rot());
   rot.norm();
   double w = rot.w(), qx = rot.x(), qy = rot.y(), qz = rot.z();
   if (w < 0.0) {
      w = -w; qx = -qx; qy = -qy; qz = -qz;
   }
   double s = std::sqrt(qx*qx + qy*qy + qz*qz);
   double phi = 2.0 * std::atan2(s, w);
   axis.angle = clipper::Util::rad2d(phi);

   // Below this the axis runs away to infinity and its location means nothing - which is the
   // honest answer for a motion that is a translation.
   const double min_angle_rad = clipper::Util::d2rad(0.1);
   if (phi < min_angle_rad) return axis;
   if (s < 1.0e-12) return axis;

   clipper::Coord_orth n(qx/s, qy/s, qz/s);
   clipper::Coord_orth t(rtop.trn()[0], rtop.trn()[1], rtop.trn()[2]);

   // The rise along the axis. (Ur - r) is perpendicular to n for a rotation about n, so this
   // does not depend on where it is measured.
   double t_par = t.x()*n.x() + t.y()*n.y() + t.z()*n.z();
   clipper::Coord_orth t_perp(t.x() - t_par*n.x(), t.y() - t_par*n.y(), t.z() - t_par*n.z());

   // A point on the axis. Solving (U - 1)p = -t_perp for p perpendicular to n gives
   //
   //    p = t_perp/2 + cot(phi/2) (n x t_perp) / 2
   //
   // Two traps here. The first is p = (1 - U)^-1 t, which does not exist: U has an eigenvalue
   // of 1 by Euler's theorem, so det(1 - U) = 0. The second is the small-angle form
   // (t_perp x n)/phi, which belongs to an infinitesimal displacement field and is wrong for
   // two conformations: on a 55 degree rotation it puts the axis 26 A from where it belongs.
   clipper::Vec3<double> n_x_t_perp = clipper::Coord_orth::cross(n, t_perp);
   double cot_half_phi = std::cos(0.5*phi) / std::sin(0.5*phi);
   axis.point = clipper::Coord_orth(0.5 * (t_perp.x() + cot_half_phi * n_x_t_perp[0]),
                                    0.5 * (t_perp.y() + cot_half_phi * n_x_t_perp[1]),
                                    0.5 * (t_perp.z() + cot_half_phi * n_x_t_perp[2]));
   axis.direction = n;
   axis.translation = t_par;
   axis.is_set = true;
   return axis;
}


std::vector<coot::domain_motion_t>
coot::analyse_all_domain_motions(const ca_correspondence_t &cac,
                                 const std::vector<rigid_domain_t> &domains) {

   std::vector<domain_motion_t> v;
   for (unsigned int a=0; a<domains.size(); a++) {
      for (unsigned int b=a+1; b<domains.size(); b++) {
         domain_motion_t dm = analyse_domain_motion(cac, domains[a], domains[b]);
         dm.domain_1_index = a;
         dm.domain_2_index = b;
         v.push_back(dm);
      }
   }
   std::sort(v.begin(), v.end(),
             [] (const domain_motion_t &p, const domain_motion_t &q) { return p.axis.angle > q.axis.angle; });
   return v;
}


coot::domain_motion_t
coot::analyse_domain_motion(const ca_correspondence_t &cac,
                            const rigid_domain_t &domain_1,
                            const rigid_domain_t &domain_2) {

   domain_motion_t dm;
   dm.axis = get_screw_axis(interdomain_rtop(domain_1, domain_2));

   // Twist against closure: the component of the axis perpendicular to the line joining the
   // two centres of mass brings those centres together, the parallel component slides the
   // domains past one another.
   clipper::Coord_orth c(domain_2.centre - domain_1.centre);
   double c_len = std::sqrt(c.lengthsq());
   if (dm.axis.is_set && c_len > 1.0e-6) {
      double gamma_t = (c.x()*dm.axis.direction.x() +
                        c.y()*dm.axis.direction.y() +
                        c.z()*dm.axis.direction.z()) / c_len;
      if (gamma_t >  1.0) gamma_t =  1.0;
      if (gamma_t < -1.0) gamma_t = -1.0;
      dm.closure_fraction = 1.0 - gamma_t * gamma_t;
   }

   // The residues that connect the two domains in sequence: a residue of one domain that is
   // followed (along the chain, with any residues of neither domain in between) by a residue
   // of the other.
   std::vector<int> membership(cac.size(), 0);
   for (unsigned int i=0; i<domain_1.indices.size(); i++) membership[domain_1.indices[i]] = 1;
   for (unsigned int i=0; i<domain_2.indices.size(); i++) membership[domain_2.indices[i]] = 2;

   std::set<unsigned int> connecting;
   int previous = -1;
   for (unsigned int i=0; i<cac.size(); i++) {
      if (membership[i] == 0) continue;
      if (previous >= 0) {
         if (membership[i] != membership[previous]) {
            if (cac.residues[i].chain_id == cac.residues[previous].chain_id)
               for (unsigned int j=previous; j<=i; j++)
                  connecting.insert(j);
         }
      }
      previous = i;
   }

   double least = -1.0;
   for (std::set<unsigned int>::const_iterator it=connecting.begin(); it!=connecting.end(); it++) {
      dm.connecting_residues.push_back(cac.residues[*it]);
      double d = dm.axis.distance_to(cac.positions_1[*it]);
      if (d >= 0.0)
         if (least < 0.0 || d < least)
            least = d;
   }
   dm.n_connections = dm.connecting_residues.size();
   dm.distance_to_connections = least;

   if (! dm.axis.is_set) {
      dm.message = "no axis: the relative motion is a translation";
   } else {
      std::string closure = "closure " + util::float_to_string_using_dec_pl(100.0 * dm.closure_fraction, 1) + "%";
      std::string hinge = "no connecting residues found";
      if (dm.n_connections > 0)
         hinge = "axis passes " + util::float_to_string_using_dec_pl(least, 2) + " A from " +
                 std::to_string(dm.n_connections) + " connecting residues";
      dm.message = util::float_to_string_using_dec_pl(dm.axis.angle, 1) + " degrees, rise " +
                   util::float_to_string_using_dec_pl(dm.axis.translation, 2) + " A, " +
                   closure + ", " + hinge;
   }
   return dm;
}


// The rotation of rtop as a unit vector along the axis and an angle in degrees.
//
// A quaternion and its negative are the same rotation; taking w positive puts the angle
// between 0 and 180 degrees and settles the direction of the axis with it.
//
static std::pair<clipper::Coord_orth, double>
axis_and_angle(const clipper::RTop_orth &rtop) {

   clipper::Rotation rot(rtop.rot());
   rot.norm();
   double w = rot.w(), qx = rot.x(), qy = rot.y(), qz = rot.z();
   if (w < 0.0) {
      w = -w; qx = -qx; qy = -qy; qz = -qz;
   }
   double s = std::sqrt(qx*qx + qy*qy + qz*qz);
   double angle = clipper::Util::rad2d(2.0 * std::atan2(s, w));
   clipper::Coord_orth direction(0.0, 0.0, 0.0);
   if (s > 1.0e-12)
      direction = clipper::Coord_orth(qx/s, qy/s, qz/s);
   return std::make_pair(direction, angle);
}


std::vector<coot::residue_rotation_t>
coot::per_residue_rotation(const ca_correspondence_t &cac,
                           const rigid_domain_t &domain_1,
                           const rigid_domain_t &domain_2,
                           unsigned int window_size) {

   std::vector<residue_rotation_t> v(cac.size());
   for (unsigned int i=0; i<cac.size(); i++)
      v[i].residue_spec = cac.residues[i];

   // 3 CAs are enough to fix a rotation, so 5 is the least worth fitting.
   const unsigned int min_window = 5;
   if (window_size < min_window) return v;

   screw_axis_t axis = get_screw_axis(interdomain_rtop(domain_1, domain_2));
   if (! axis.is_set) return v;

   // Hold domain_1 still. What is then left for a window to do is the rotation measured
   // here: none at a residue of domain_1, the whole interdomain rotation at a residue of
   // domain_2. The sense is that of interdomain_rtop(), so that the projection on the
   // interdomain axis is positive for domain_2.
   std::vector<clipper::Coord_orth> moved(cac.size());
   for (unsigned int i=0; i<cac.size(); i++)
      moved[i] = cac.positions_2[i].transform(domain_1.rtop);

   // A window does not reach across a chain break: residues that are not consecutive along
   // the chain do not belong to the same window, however close they are in space.
   std::vector<unsigned int> segment(cac.size(), 0);
   for (unsigned int i=1; i<cac.size(); i++) {
      int step = cac.residues[i].res_no - cac.residues[i-1].res_no;
      bool consecutive = (cac.residues[i].chain_id == cac.residues[i-1].chain_id) && (step >= 0) && (step <= 1);
      segment[i] = consecutive ? segment[i-1] : segment[i-1] + 1;
   }

   unsigned int half = window_size / 2;
   for (unsigned int i=0; i<cac.size(); i++) {
      unsigned int start = (i > half) ? i - half : 0;
      unsigned int stop = i + half;
      if (stop >= cac.size()) stop = cac.size() - 1;
      std::vector<clipper::Coord_orth> src;
      std::vector<clipper::Coord_orth> tgt;
      for (unsigned int j=start; j<=stop; j++) {
         if (segment[j] != segment[i]) continue;
         src.push_back(moved[j]);
         tgt.push_back(cac.positions_1[j]);
      }
      if (src.size() < min_window) continue;
      std::pair<clipper::Coord_orth, double> aa = axis_and_angle(clipper::RTop_orth(src, tgt));
      double along_axis = aa.first.x()*axis.direction.x() + aa.first.y()*axis.direction.y() +
                          aa.first.z()*axis.direction.z();
      v[i].direction = aa.first;
      v[i].angle = aa.second;
      v[i].percentage = 100.0 * aa.second * along_axis / axis.angle;
      v[i].n_in_window = src.size();
      v[i].is_set = true;
   }
   return v;
}
