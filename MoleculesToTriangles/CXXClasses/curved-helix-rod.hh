#ifndef M2T_CURVED_HELIX_ROD_HH
#define M2T_CURVED_HELIX_ROD_HH

// Geometry for the "TubeCurvedHelices" representation: a smooth rod that follows a
// (possibly curved) helix axis. Like everything in MoleculesToTriangles, this uses only
// clipper, glm and the standard library - nothing from the rest of Coot.

#include <utility>
#include <vector>
#include <clipper/core/coords.h>
#include "m2t-mesh.hh"

namespace coot {
   namespace m2t {

      //! \brief a point on the local axis of a helix
      class helix_axis_point_t {
      public:
         double t;                 //!< index of the CA this axis point belongs to
         clipper::Coord_orth pos;  //!< a point on the local helix axis
         double radius;            //!< local helix radius from its 4-CA window
      };

      //! \brief local helix axis points from consecutive CA positions (the HELANAL method)
      //!
      //! Each window of 4 consecutive CAs i..i+3 gives two axis points, at t = i+1 and t = i+2:
      //! the bisectors of the CA angles at the two middle CAs point at the axis, and the angle
      //! between them is the twist per residue, which gives the local radius.
      //!
      //! @param ca_positions the CA positions of one helix, in sequence order
      //! @param radius_min windows with a smaller local radius are skipped
      //! @param radius_max windows with a larger local radius are skipped
      //! @return the axis points, in window order (none for a near-straight or degenerate stretch)
      std::vector<helix_axis_point_t>
      helix_axis_points(const std::vector<clipper::Coord_orth> &ca_positions,
                        double radius_min = 1.0, double radius_max = 4.0);

      //! \brief a path x(t), y(t), z(t), each a polynomial in t
      //!
      //! The polynomials are in s, where s = 2 (t - t_low)/(t_high - t_low) - 1, so that s
      //! runs from -1 to 1 over the fitted data.
      class polynomial_path_t {
      public:
         std::vector<double> cx, cy, cz; //!< coefficients in s, lowest power first; empty = unset
         double t_low = 0.0;             //!< lowest t in the fitted data
         double t_high = 1.0;            //!< highest t in the fitted data
         //! @return true if the path has been fitted
         bool is_set() const;
         //! @return the degree of the polynomials
         unsigned int degree() const;
         //! Outside [t_low, t_high] the path continues in a straight line along the end
         //! tangent, rather than following the polynomial away from its data.
         //! @return the position on the path at t
         clipper::Coord_orth position(double t) const;
         //! @return d(position)/dt at t (not normalised; constant outside [t_low, t_high])
         clipper::Coord_orth derivative(double t) const;
      };

      //! \brief least-squares polynomial path through points at given t
      //!
      //! Each coordinate is fitted separately. The degree is min(max_degree, n_distinct_t - 1).
      //!
      //! @param t_and_points the (t, position) pairs; repeated t values are allowed
      //! @param max_degree the highest polynomial degree to use
      //! @return the path - unset if there are fewer than 2 distinct t values
      polynomial_path_t
      fit_polynomial_path(const std::vector<std::pair<double, clipper::Coord_orth> > &t_and_points,
                          unsigned int max_degree = 3);

      //! \brief the path for one helix's rod
      //!
      //! The traced axis (helix_axis_points() then fit_polynomial_path()) when its axis
      //! points cover at least half of the helix's n-2 possible t values; otherwise a
      //! straight line fitted through the CAs themselves, so that a helix whose axis is
      //! poorly defined can't send the rod off.
      //!
      //! @param ca_positions the CA positions of one helix, in sequence order
      //! @return the path, for t from 0 to n-1 (unset if there are fewer than 2 CAs)
      polynomial_path_t
      helix_rod_path(const std::vector<clipper::Coord_orth> &ca_positions);

      //! \brief a rod swept along a path, with flat end caps
      //!
      //! The rings are oriented by parallel transport, so the rod does not twist.
      //! The vertices are n_rings * n_slices side-wall vertices (ring by ring), then the start
      //! cap (its centre, then a ring of n_slices) and then the end cap (likewise), where
      //! n_rings = ceil((t_end - t_start) * rings_per_unit_t) + 1 (at least 2).
      //! Every triangle winds counter-clockwise seen from outside.
      //!
      //! @param path the path to follow
      //! @param t_start the t at the start of the rod
      //! @param t_end the t at the end of the rod
      //! @param rings_per_unit_t the number of rings per unit of t (e.g. per residue)
      //! @param radius the radius of the rod
      //! @param n_slices the number of points in each ring
      //! @param colour the colour of every vertex
      //! @return the mesh - empty if the path is unset or t_end <= t_start
      simple_mesh_t
      make_polynomial_path_rod_mesh(const polynomial_path_t &path, double t_start, double t_end,
                                    unsigned int rings_per_unit_t, float radius,
                                    unsigned int n_slices, const glm::vec4 &colour);
   }
}

#endif // M2T_CURVED_HELIX_ROD_HH
