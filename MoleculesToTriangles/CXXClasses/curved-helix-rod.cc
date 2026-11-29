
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

   // Outside the fitted range, continue in a straight line along the end tangent: a
   // polynomial extrapolated far from its data can head off anywhere.
   if (t < t_low)  return position(t_low)  + (t - t_low)  * derivative(t_low);
   if (t > t_high) return position(t_high) + (t - t_high) * derivative(t_high);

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

   if (t < t_low)  t = t_low;  // the straight-line continuation of position()
   if (t > t_high) t = t_high;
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

coot::m2t::polynomial_path_t
coot::m2t::helix_rod_path(const std::vector<clipper::Coord_orth> &ca_positions) {

   std::vector<std::pair<double, clipper::Coord_orth> > t_and_points;
   std::vector<double> ts;
   for (const auto &ap : helix_axis_points(ca_positions)) {
      t_and_points.push_back(std::make_pair(ap.t, ap.pos));
      ts.push_back(ap.t);
   }
   std::sort(ts.begin(), ts.end());
   unsigned int n_distinct_t = std::unique(ts.begin(), ts.end()) - ts.begin();
   unsigned int n_possible_t = (ca_positions.size() > 2) ? ca_positions.size() - 2 : 0;
   unsigned int n_needed_t = std::max(2u, (n_possible_t + 1) / 2);

   if (n_distinct_t >= n_needed_t) {
      polynomial_path_t path = fit_polynomial_path(t_and_points);
      if (path.is_set())
         return path;
   }

   // too little of the axis is defined: a straight line through the CAs
   std::vector<std::pair<double, clipper::Coord_orth> > t_and_cas;
   for (unsigned int i=0; i<ca_positions.size(); i++)
      t_and_cas.push_back(std::make_pair(static_cast<double>(i), ca_positions[i]));
   return fit_polynomial_path(t_and_cas, 1);
}

coot::m2t::simple_mesh_t
coot::m2t::make_polynomial_path_rod_mesh(const polynomial_path_t &path, double t_start, double t_end,
                                         unsigned int rings_per_unit_t, float radius,
                                         unsigned int n_slices, const glm::vec4 &colour) {

   simple_mesh_t m;
   if (! path.is_set()) return m;
   if (! (t_end > t_start)) return m;
   if (n_slices < 3) return m;

   unsigned int n_rings = static_cast<unsigned int>(std::ceil((t_end - t_start) * rings_per_unit_t)) + 1;
   if (n_rings < 2) n_rings = 2;

   auto to_glm = [] (const clipper::Coord_orth &c) {
      return glm::dvec3(c.x(), c.y(), c.z());
   };
   auto any_perpendicular = [] (const glm::dvec3 &t) {
      glm::dvec3 arbitrary = (std::fabs(t.x) < 0.9) ? glm::dvec3(1,0,0) : glm::dvec3(0,1,0);
      return glm::normalize(glm::cross(t, arbitrary));
   };

   // ring centres and frames. The reference direction is carried from ring to ring
   // (parallel transport) rather than made afresh from the tangent, so the rings don't twist.
   std::vector<glm::dvec3> centres(n_rings);
   std::vector<glm::dvec3> tangents(n_rings);
   std::vector<glm::dvec3> refs(n_rings);
   glm::dvec3 tangent_prev(0,0,1);
   for (unsigned int k=0; k<n_rings; k++) {
      double t = t_start + static_cast<double>(k) * (t_end - t_start) / static_cast<double>(n_rings - 1);
      centres[k] = to_glm(path.position(t));
      glm::dvec3 d = to_glm(path.derivative(t));
      double l = glm::length(d);
      tangents[k] = (l > 1e-9) ? d / l : tangent_prev;
      tangent_prev = tangents[k];
      if (k == 0) {
         refs[k] = any_perpendicular(tangents[k]);
      } else {
         glm::dvec3 r = refs[k-1] - glm::dot(refs[k-1], tangents[k]) * tangents[k];
         refs[k] = (glm::length(r) > 1e-6) ? glm::normalize(r) : any_perpendicular(tangents[k]);
      }
   }

   // ring offset directions: increasing slice index goes anticlockwise around the tangent
   std::vector<double> cos_phi(n_slices), sin_phi(n_slices);
   for (unsigned int j=0; j<n_slices; j++) {
      double phi = 2.0 * M_PI * static_cast<double>(j) / static_cast<double>(n_slices);
      cos_phi[j] = std::cos(phi);
      sin_phi[j] = std::sin(phi);
   }
   auto ring_dir = [&] (unsigned int k, unsigned int j) {
      glm::dvec3 binormal = glm::cross(tangents[k], refs[k]);
      return cos_phi[j] * refs[k] + sin_phi[j] * binormal;
   };

   // side wall
   for (unsigned int k=0; k<n_rings; k++) {
      for (unsigned int j=0; j<n_slices; j++) {
         glm::dvec3 dir = ring_dir(k, j);
         glm::dvec3 pos = centres[k] + static_cast<double>(radius) * dir;
         m.vertices.push_back(mesh_vertex_t(glm::vec3(pos), glm::vec3(dir), colour));
      }
   }
   for (unsigned int k=0; (k+1)<n_rings; k++) {
      unsigned int base_0 =  k    * n_slices;
      unsigned int base_1 = (k+1) * n_slices;
      for (unsigned int j=0; j<n_slices; j++) {
         unsigned int j_next = (j + 1) % n_slices;
         m.triangles.push_back(mesh_triangle_t(base_0 + j,      base_0 + j_next, base_1 + j));
         m.triangles.push_back(mesh_triangle_t(base_0 + j_next, base_1 + j_next, base_1 + j));
      }
   }

   // flat end caps, each a centre vertex and a fan, facing out along -/+ the end tangent
   auto add_cap = [&] (unsigned int k, bool is_start) {
      glm::dvec3 n = is_start ? -tangents[k] : tangents[k];
      unsigned int idx_centre = m.vertices.size();
      m.vertices.push_back(mesh_vertex_t(glm::vec3(centres[k]), glm::vec3(n), colour));
      unsigned int idx_ring = m.vertices.size();
      for (unsigned int j=0; j<n_slices; j++) {
         glm::dvec3 pos = centres[k] + static_cast<double>(radius) * ring_dir(k, j);
         m.vertices.push_back(mesh_vertex_t(glm::vec3(pos), glm::vec3(n), colour));
      }
      for (unsigned int j=0; j<n_slices; j++) {
         unsigned int j_next = (j + 1) % n_slices;
         if (is_start)
            m.triangles.push_back(mesh_triangle_t(idx_centre, idx_ring + j_next, idx_ring + j));
         else
            m.triangles.push_back(mesh_triangle_t(idx_centre, idx_ring + j, idx_ring + j_next));
      }
   };
   add_cap(0, true);
   add_cap(n_rings - 1, false);

   return m;
}
