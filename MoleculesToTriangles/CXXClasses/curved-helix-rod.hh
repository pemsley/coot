#ifndef M2T_CURVED_HELIX_ROD_HH
#define M2T_CURVED_HELIX_ROD_HH

// Geometry for the "TubeCurvedHelices" representation: a smooth rod that follows a
// (possibly curved) helix axis. Like everything in MoleculesToTriangles, this uses only
// clipper, glm and the standard library - nothing from the rest of Coot.

#include <utility>
#include <vector>
#include <clipper/core/coords.h>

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
         //! @return the position on the path at t
         clipper::Coord_orth position(double t) const;
         //! @return d(position)/dt at t (not normalised)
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
   }
}

#endif // M2T_CURVED_HELIX_ROD_HH
