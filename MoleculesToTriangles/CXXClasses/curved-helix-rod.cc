
#include <algorithm>
#include <cmath>

#include "curved-helix-rod.hh"

std::vector<coot::m2t::helix_axis_point_t>
coot::m2t::helix_axis_points(const std::vector<clipper::Coord_orth> &ca_positions,
                             double radius_min, double radius_max) {

   // For an ideal helix of radius r and twist theta per residue, the bisector
   // b = (P[i-1] - P[i]) + (P[i+1] - P[i]) points from the CA straight at the axis
   // (the components along the axis cancel), and |b| = 2 r (1 - cos(theta)).
   // The angle between two successive bisectors is theta.

   std::vector<helix_axis_point_t> v;
   for (unsigned int i=0; (i+3)<ca_positions.size(); i++) {
      const clipper::Coord_orth &P0 = ca_positions[i];
      const clipper::Coord_orth &P1 = ca_positions[i+1];
      const clipper::Coord_orth &P2 = ca_positions[i+2];
      const clipper::Coord_orth &P3 = ca_positions[i+3];
      clipper::Coord_orth b1 = (P0 - P1) + (P2 - P1);
      clipper::Coord_orth b2 = (P1 - P2) + (P3 - P2);
      double l1 = std::sqrt(b1.lengthsq());
      double l2 = std::sqrt(b2.lengthsq());
      if (l1 < 1e-6 || l2 < 1e-6) continue; // straight: no bend at the CA
      clipper::Coord_orth u1 = (1.0/l1) * b1;
      clipper::Coord_orth u2 = (1.0/l2) * b2;
      double one_minus_cos_theta = 1.0 - clipper::Coord_orth::dot(u1, u2);
      if (one_minus_cos_theta < 1e-6) continue; // no twist
      double r = std::sqrt(l1 * l2) / (2.0 * one_minus_cos_theta);
      if (r < radius_min || r > radius_max) continue;
      v.push_back(helix_axis_point_t{static_cast<double>(i+1), P1 + r * u1, r});
      v.push_back(helix_axis_point_t{static_cast<double>(i+2), P2 + r * u2, r});
   }
   return v;
}

bool
coot::m2t::polynomial_path_t::is_set() const {
   return ! cx.empty();
}

unsigned int
coot::m2t::polynomial_path_t::degree() const {
   if (cx.empty()) return 0;
   return cx.size() - 1;
}

clipper::Coord_orth
coot::m2t::polynomial_path_t::position(double t) const {

   double s = 2.0 * (t - t_low) / (t_high - t_low) - 1.0;
   double x = 0.0, y = 0.0, z = 0.0;
   for (unsigned int k=cx.size(); k-- > 0; ) { // Horner
      x = x * s + cx[k];
      y = y * s + cy[k];
      z = z * s + cz[k];
   }
   return clipper::Coord_orth(x, y, z);
}

clipper::Coord_orth
coot::m2t::polynomial_path_t::derivative(double t) const {

   double s = 2.0 * (t - t_low) / (t_high - t_low) - 1.0;
   double dx = 0.0, dy = 0.0, dz = 0.0;
   for (unsigned int k=cx.size(); k-- > 1; ) { // Horner on k c_k s^(k-1)
      dx = dx * s + k * cx[k];
      dy = dy * s + k * cy[k];
      dz = dz * s + k * cz[k];
   }
   double ds_dt = 2.0 / (t_high - t_low);
   return clipper::Coord_orth(dx * ds_dt, dy * ds_dt, dz * ds_dt);
}

coot::m2t::polynomial_path_t
coot::m2t::fit_polynomial_path(const std::vector<std::pair<double, clipper::Coord_orth> > &t_and_points,
                               unsigned int max_degree) {

   polynomial_path_t path;

   std::vector<double> ts;
   for (const auto &tp : t_and_points) ts.push_back(tp.first);
   std::sort(ts.begin(), ts.end());
   unsigned int n_distinct = std::unique(ts.begin(), ts.end()) - ts.begin();
   if (n_distinct < 2) return path;

   unsigned int degree = std::min(max_degree, n_distinct - 1);
   unsigned int nc = degree + 1;
   double t_low  = ts.front();
   double t_high = ts[n_distinct - 1];

   // Normal equations (X^T X) beta = X^T x, with the x, y and z right-hand sides
   // side by side in one augmented matrix: nc rows of nc + 3 columns.
   unsigned int n_cols = nc + 3;
   std::vector<double> m(nc * n_cols, 0.0);
   std::vector<double> s_powers(2 * degree + 1);
   for (const auto &tp : t_and_points) {
      double s = 2.0 * (tp.first - t_low) / (t_high - t_low) - 1.0;
      s_powers[0] = 1.0;
      for (unsigned int k=1; k<s_powers.size(); k++) s_powers[k] = s_powers[k-1] * s;
      for (unsigned int j=0; j<nc; j++) {
         for (unsigned int k=0; k<nc; k++)
            m[j * n_cols + k] += s_powers[j + k];
         m[j * n_cols + nc    ] += s_powers[j] * tp.second.x();
         m[j * n_cols + nc + 1] += s_powers[j] * tp.second.y();
         m[j * n_cols + nc + 2] += s_powers[j] * tp.second.z();
      }
   }

   // Gaussian elimination with partial pivoting
   for (unsigned int col=0; col<nc; col++) {
      unsigned int i_pivot = col;
      for (unsigned int row=col+1; row<nc; row++)
         if (std::fabs(m[row * n_cols + col]) > std::fabs(m[i_pivot * n_cols + col]))
            i_pivot = row;
      if (std::fabs(m[i_pivot * n_cols + col]) < 1e-12) return path; // singular
      if (i_pivot != col)
         for (unsigned int k=0; k<n_cols; k++)
            std::swap(m[col * n_cols + k], m[i_pivot * n_cols + k]);
      for (unsigned int row=col+1; row<nc; row++) {
         double f = m[row * n_cols + col] / m[col * n_cols + col];
         for (unsigned int k=col; k<n_cols; k++)
            m[row * n_cols + k] -= f * m[col * n_cols + k];
      }
   }
   std::vector<double> cx(nc), cy(nc), cz(nc);
   for (unsigned int row=nc; row-- > 0; ) {
      double sx = m[row * n_cols + nc];
      double sy = m[row * n_cols + nc + 1];
      double sz = m[row * n_cols + nc + 2];
      for (unsigned int k=row+1; k<nc; k++) {
         sx -= m[row * n_cols + k] * cx[k];
         sy -= m[row * n_cols + k] * cy[k];
         sz -= m[row * n_cols + k] * cz[k];
      }
      double d = m[row * n_cols + row];
      cx[row] = sx / d;
      cy[row] = sy / d;
      cz[row] = sz / d;
   }

   path.cx = cx;
   path.cy = cy;
   path.cz = cz;
   path.t_low  = t_low;
   path.t_high = t_high;
   return path;
}
