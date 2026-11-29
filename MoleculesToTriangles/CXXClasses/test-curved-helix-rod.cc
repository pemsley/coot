
// Tests for curved-helix-rod: HELANAL helix axis points, the polynomial path fit
// and the rod mesh along it. Links only MoleculesToTriangles, clipper and mmdb.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>
#include <clipper/core/coords.h>

#include "curved-helix-rod.hh"
#include "tubes.hh"

// An ideal CA helix along z: radius r, rise and twist (degrees) per residue.
static std::vector<clipper::Coord_orth>
ideal_helix_cas(unsigned int n, double r=2.3, double rise=1.5, double twist_deg=100.0) {

   std::vector<clipper::Coord_orth> v;
   double tw = twist_deg * M_PI / 180.0;
   for (unsigned int i=0; i<n; i++) {
      double a = tw * static_cast<double>(i);
      v.push_back(clipper::Coord_orth(r * cos(a), r * sin(a), rise * static_cast<double>(i)));
   }
   return v;
}

// An ideal CA helix wound around the arc c(s) = (R - R cos(s/R), 0, R sin(s/R)),
// which starts at the origin heading along z and bends towards +x (centre (R,0,0)).
static std::vector<clipper::Coord_orth>
arc_helix_cas(unsigned int n, double R, double r=2.3, double rise=1.5, double twist_deg=100.0) {

   std::vector<clipper::Coord_orth> v;
   double tw = twist_deg * M_PI / 180.0;
   for (unsigned int i=0; i<n; i++) {
      double s = rise * static_cast<double>(i);
      double phi = s / R;
      double a = tw * static_cast<double>(i);
      clipper::Coord_orth c(R - R * cos(phi), 0.0, R * sin(phi));
      clipper::Coord_orth N(cos(phi), 0.0, -sin(phi));
      clipper::Coord_orth B(0.0, 1.0, 0.0);
      v.push_back(c + r * cos(a) * N + r * sin(a) * B);
   }
   return v;
}

static double distance_to_arc(const clipper::Coord_orth &p, double R) {
   double dxz = sqrt((p.x() - R) * (p.x() - R) + p.z() * p.z());
   return sqrt((dxz - R) * (dxz - R) + p.y() * p.y());
}

static double distance_from_z_axis(const clipper::Coord_orth &p) {
   return sqrt(p.x() * p.x() + p.y() * p.y());
}

static bool is_finite(const clipper::Coord_orth &p) {
   return std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z());
}

static std::vector<std::pair<double, clipper::Coord_orth> >
as_t_and_points(const std::vector<coot::m2t::helix_axis_point_t> &aps) {
   std::vector<std::pair<double, clipper::Coord_orth> > v;
   for (const auto &ap : aps)
      v.push_back(std::make_pair(ap.t, ap.pos));
   return v;
}

static int fail(const std::string &name, const std::string &detail) {
   std::cout << "FAIL " << name << ": " << detail << std::endl;
   return 0;
}

static int pass(const std::string &name) {
   std::cout << "PASS " << name << std::endl;
   return 1;
}

int test_axis_points_ideal_helix() {

   std::string name = "test_axis_points_ideal_helix";
   std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(ideal_helix_cas(12));
   if (aps.size() != 18) return fail(name, "n points " + std::to_string(aps.size()) + " want 18");
   for (unsigned int i=0; i<9; i++) {
      if (aps[2*i].t != static_cast<double>(i+1) || aps[2*i+1].t != static_cast<double>(i+2))
         return fail(name, "window " + std::to_string(i) + " t values " +
                     std::to_string(aps[2*i].t) + " " + std::to_string(aps[2*i+1].t));
   }
   for (const auto &ap : aps) {
      if (distance_from_z_axis(ap.pos) > 1e-6) return fail(name, "off axis: " + ap.pos.format());
      if (std::fabs(ap.radius - 2.3) > 1e-6)   return fail(name, "radius " + std::to_string(ap.radius));
      if (std::fabs(ap.pos.z() - 1.5 * ap.t) > 1e-6) return fail(name, "z " + std::to_string(ap.pos.z()));
   }
   return pass(name);
}

int test_axis_points_collinear() {

   std::string name = "test_axis_points_collinear";
   std::vector<clipper::Coord_orth> cas;
   for (unsigned int i=0; i<8; i++)
      cas.push_back(clipper::Coord_orth(3.8 * static_cast<double>(i), 0.0, 0.0));
   std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(cas);
   for (const auto &ap : aps)
      if (! is_finite(ap.pos) || ! std::isfinite(ap.radius)) return fail(name, "NaN point");
   if (! aps.empty()) return fail(name, "n points " + std::to_string(aps.size()) + " want 0");
   return pass(name);
}

int test_axis_points_one_displaced_ca() {

   std::string name = "test_axis_points_one_displaced_ca";
   std::vector<clipper::Coord_orth> cas = ideal_helix_cas(12);
   double sf = (2.3 + 0.5) / 2.3; // CA 6 moved 0.5 A radially outward
   cas[6] = clipper::Coord_orth(cas[6].x() * sf, cas[6].y() * sf, cas[6].z());
   std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(cas);
   // only 4 of the 9 windows include CA 6, so at least the other 5 windows' points remain
   if (aps.size() < 10) return fail(name, "n points " + std::to_string(aps.size()) + " want >= 10");
   for (const auto &ap : aps) {
      if (! is_finite(ap.pos)) return fail(name, "NaN point");
      if (ap.radius < 1.0 || ap.radius > 4.0) return fail(name, "radius " + std::to_string(ap.radius));
   }
   coot::m2t::polynomial_path_t path = coot::m2t::fit_polynomial_path(as_t_and_points(aps));
   if (! path.is_set()) return fail(name, "path not set");
   for (double t=0.0; t<=11.0; t+=0.25) {
      double d = distance_from_z_axis(path.position(t));
      if (! (d < 0.5)) return fail(name, "t " + std::to_string(t) + " off axis by " + std::to_string(d));
   }
   return pass(name);
}

int test_fit_reproduces_line() {

   std::string name = "test_fit_reproduces_line";
   std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(ideal_helix_cas(12));
   coot::m2t::polynomial_path_t path = coot::m2t::fit_polynomial_path(as_t_and_points(aps));
   if (path.degree() != 3) return fail(name, "degree " + std::to_string(path.degree()) + " want 3");
   for (double t=0.0; t<=11.0; t+=0.25) {
      clipper::Coord_orth p = path.position(t);
      if (! (distance_from_z_axis(p) < 1e-6)) return fail(name, "off axis at t " + std::to_string(t) + ": " + p.format());
      if (! (std::fabs(p.z() - 1.5 * t) < 1e-6)) return fail(name, "z at t " + std::to_string(t) + ": " + p.format());
      clipper::Coord_orth d = path.derivative(t) - clipper::Coord_orth(0.0, 0.0, 1.5);
      if (! (std::sqrt(d.lengthsq()) < 1e-6)) return fail(name, "derivative at t " + std::to_string(t) + ": " + path.derivative(t).format());
   }
   return pass(name);
}

static int fit_arc_test(const std::string &name, unsigned int n, double R, double tol) {

   std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(arc_helix_cas(n, R));
   coot::m2t::polynomial_path_t path = coot::m2t::fit_polynomial_path(as_t_and_points(aps));
   if (! path.is_set()) return fail(name, "path not set");
   double d_max = 0.0;
   for (double t=0.0; t<=static_cast<double>(n-1); t+=0.25) {
      double d = distance_to_arc(path.position(t), R);
      if (! (d < tol)) return fail(name, "t " + std::to_string(t) + " off the arc by " + std::to_string(d));
      if (d > d_max) d_max = d;
   }
   std::cout << "INFO " << name << " max distance from the arc " << d_max << std::endl;
   return pass(name);
}

int test_fit_arc() {
   return fit_arc_test("test_fit_arc", 20, 50.0, 0.2);
}

int test_fit_long_arc() {
   return fit_arc_test("test_fit_long_arc", 40, 30.0, 1.0);
}

int test_fit_short_helices() {

   std::string name = "test_fit_short_helices";
   for (unsigned int n=4; n<=5; n++) {
      std::vector<coot::m2t::helix_axis_point_t> aps = coot::m2t::helix_axis_points(ideal_helix_cas(n));
      coot::m2t::polynomial_path_t path = coot::m2t::fit_polynomial_path(as_t_and_points(aps));
      unsigned int degree_expected = n - 3; // n-2 distinct t
      if (path.degree() != degree_expected)
         return fail(name, std::to_string(n) + " CAs: degree " + std::to_string(path.degree()) +
                     " want " + std::to_string(degree_expected));
      for (double t=0.0; t<=static_cast<double>(n-1); t+=0.25)
         if (! is_finite(path.position(t))) return fail(name, std::to_string(n) + " CAs: NaN at t " + std::to_string(t));
   }
   return pass(name);
}

int test_fit_unset() {

   std::string name = "test_fit_unset";
   std::vector<std::pair<double, clipper::Coord_orth> > one = { {1.0, clipper::Coord_orth(1,2,3)} };
   if (coot::m2t::fit_polynomial_path(one).is_set()) return fail(name, "single point gave a path");
   std::vector<std::pair<double, clipper::Coord_orth> > same_t = { {2.0, clipper::Coord_orth(1,2,3)},
                                                                   {2.0, clipper::Coord_orth(4,5,6)} };
   if (coot::m2t::fit_polynomial_path(same_t).is_set()) return fail(name, "one distinct t gave a path");
   return pass(name);
}

static coot::m2t::polynomial_path_t
fitted_path(const std::vector<clipper::Coord_orth> &cas) {
   return coot::m2t::fit_polynomial_path(as_t_and_points(coot::m2t::helix_axis_points(cas)));
}

static const glm::vec4 test_colour(0.5f, 0.1f, 0.1f, 1.0f);

// the ideal helix rod: t 0 to 11, 4 rings per residue (45 rings), radius 2.5, 16 slices
static coot::m2t::simple_mesh_t ideal_rod() {
   return coot::m2t::make_polynomial_path_rod_mesh(fitted_path(ideal_helix_cas(12)), 0.0, 11.0,
                                                   4, 2.5f, 16, test_colour);
}

static bool is_finite(const glm::vec3 &v) {
   return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

// index of the first triangle whose winding faces against its vertex normals, or -1
static int first_inward_triangle(const coot::m2t::simple_mesh_t &m) {
   for (unsigned int i=0; i<m.triangles.size(); i++) {
      const auto &tri = m.triangles[i];
      const auto &v0 = m.vertices[tri.point_id[0]];
      const auto &v1 = m.vertices[tri.point_id[1]];
      const auto &v2 = m.vertices[tri.point_id[2]];
      glm::vec3 face_normal = glm::cross(v1.pos - v0.pos, v2.pos - v0.pos);
      if (! (glm::dot(face_normal, v0.normal + v1.normal + v2.normal) > 0.0f))
         return i;
   }
   return -1;
}

int test_rod_mesh_counts() {

   std::string name = "test_rod_mesh_counts";
   coot::m2t::simple_mesh_t m = ideal_rod();
   if (m.vertices.size() != 754)  return fail(name, "n vertices "  + std::to_string(m.vertices.size())  + " want 754");
   if (m.triangles.size() != 1440) return fail(name, "n triangles " + std::to_string(m.triangles.size()) + " want 1440");
   for (const auto &tri : m.triangles)
      for (unsigned int i=0; i<3; i++)
         if (tri.point_id[i] >= m.vertices.size()) return fail(name, "index out of range");
   return pass(name);
}

int test_rod_mesh_geometry() {

   std::string name = "test_rod_mesh_geometry";
   coot::m2t::simple_mesh_t m = ideal_rod();
   if (m.vertices.size() != 754) return fail(name, "n vertices " + std::to_string(m.vertices.size()) + " want 754");
   for (unsigned int i=0; i<m.vertices.size(); i++) {
      const auto &v = m.vertices[i];
      if (! is_finite(v.pos) || ! is_finite(v.normal)) return fail(name, "NaN at vertex " + std::to_string(i));
      if (std::fabs(glm::length(v.normal) - 1.0f) > 1e-4) return fail(name, "normal length at vertex " + std::to_string(i));
      if (i < 720) { // side wall
         float d = std::sqrt(v.pos.x * v.pos.x + v.pos.y * v.pos.y);
         if (std::fabs(d - 2.5f) > 1e-3) return fail(name, "side vertex " + std::to_string(i) + " at " + std::to_string(d) + " from the axis");
         if (std::fabs(v.normal.z) > 1e-4) return fail(name, "side normal " + std::to_string(i) + " not perpendicular to z");
      } else { // caps: 720-736 start, 737-753 end
         if (v.pos.z < -1e-3 || v.pos.z > 16.5 + 1e-3) return fail(name, "cap vertex z " + std::to_string(v.pos.z));
         glm::vec3 n_want = (i < 737) ? glm::vec3(0,0,-1) : glm::vec3(0,0,1);
         if (glm::length(v.normal - n_want) > 1e-4) return fail(name, "cap normal at vertex " + std::to_string(i));
      }
   }
   return pass(name);
}

int test_rod_mesh_winding() {

   std::string name = "test_rod_mesh_winding";
   coot::m2t::simple_mesh_t m_line = ideal_rod();
   coot::m2t::simple_mesh_t m_arc =
      coot::m2t::make_polynomial_path_rod_mesh(fitted_path(arc_helix_cas(20, 50.0)), 0.0, 19.0,
                                               4, 2.5f, 16, test_colour);
   if (m_line.triangles.empty() || m_arc.triangles.empty()) return fail(name, "empty mesh");
   int i_bad = first_inward_triangle(m_line);
   if (i_bad != -1) return fail(name, "straight rod triangle " + std::to_string(i_bad) + " winds inward");
   i_bad = first_inward_triangle(m_arc);
   if (i_bad != -1) return fail(name, "arc rod triangle " + std::to_string(i_bad) + " winds inward");
   return pass(name);
}

int test_rod_mesh_no_twist() {

   std::string name = "test_rod_mesh_no_twist";
   unsigned int n_slices = 16;
   unsigned int n_rings = 39 * 4 + 1;
   coot::m2t::simple_mesh_t m =
      coot::m2t::make_polynomial_path_rod_mesh(fitted_path(arc_helix_cas(40, 30.0)), 0.0, 39.0,
                                               4, 2.5f, n_slices, test_colour);
   if (m.vertices.size() < n_rings * n_slices) return fail(name, "too few vertices " + std::to_string(m.vertices.size()));
   float cos_10 = std::cos(10.0 * M_PI / 180.0);
   for (unsigned int k=0; (k+1)<n_rings; k++) {
      const glm::vec3 &n0 = m.vertices[k * n_slices].normal;
      const glm::vec3 &n1 = m.vertices[(k+1) * n_slices].normal;
      if (! (glm::dot(n0, n1) > cos_10)) return fail(name, "slice 0 normal turned > 10 degrees at ring " + std::to_string(k));
   }
   return pass(name);
}

int test_rod_mesh_empty() {

   std::string name = "test_rod_mesh_empty";
   coot::m2t::polynomial_path_t unset;
   if (! coot::m2t::make_polynomial_path_rod_mesh(unset, 0.0, 11.0, 4, 2.5f, 16, test_colour).vertices.empty())
      return fail(name, "unset path gave vertices");
   coot::m2t::polynomial_path_t path = fitted_path(ideal_helix_cas(12));
   if (! coot::m2t::make_polynomial_path_rod_mesh(path, 5.0, 5.0, 4, 2.5f, 16, test_colour).vertices.empty())
      return fail(name, "t_end == t_start gave vertices");
   if (! coot::m2t::make_polynomial_path_rod_mesh(path, 6.0, 5.0, 4, 2.5f, 16, test_colour).vertices.empty())
      return fail(name, "t_end < t_start gave vertices");
   return pass(name);
}

// a deterministic 0.2 A displacement for CA i, in a direction that varies with i
static clipper::Coord_orth noise_02(unsigned int i) {
   double di = static_cast<double>(i);
   clipper::Coord_orth d(cos(2.3 * di + 0.4), sin(1.7 * di + 1.1), cos(0.9 * di + 2.0));
   return (0.2 / std::sqrt(d.lengthsq())) * d;
}

// review finding: outside the fitted t range, the path must continue straight along the end
// tangent rather than follow the polynomial, which can shoot off when extrapolated far
int test_fit_linear_extension() {

   std::string name = "test_fit_linear_extension";
   coot::m2t::polynomial_path_t path = fitted_path(arc_helix_cas(20, 50.0)); // data t 1 to 18
   if (! path.is_set()) return fail(name, "path not set");
   if (path.t_low != 1.0 || path.t_high != 18.0) return fail(name, "t range " + std::to_string(path.t_low) +
                                                              " " + std::to_string(path.t_high));
   for (double t : {-10.0, -1.0, 0.0, 19.0, 25.0, 40.0}) {
      double t_end = (t < path.t_low) ? path.t_low : path.t_high;
      clipper::Coord_orth p_want = path.position(t_end) + (t - t_end) * path.derivative(t_end);
      clipper::Coord_orth dp = path.position(t) - p_want;
      clipper::Coord_orth dd = path.derivative(t) - path.derivative(t_end);
      if (! (std::sqrt(dp.lengthsq()) < 1e-9)) return fail(name, "position at t " + std::to_string(t) + " not on the end tangent");
      if (! (std::sqrt(dd.lengthsq()) < 1e-9)) return fail(name, "derivative at t " + std::to_string(t) + " not the end derivative");
   }
   return pass(name);
}

// review finding: windows survive at only one end of a long helix (here CAs 6-19 are
// squashed to a 0.5 A radius, so their windows fail the radius filter) - the rod must not
// shoot off along a polynomial fitted to a few points at that end
int test_helix_rod_path_partial_windows() {

   std::string name = "test_helix_rod_path_partial_windows";
   std::vector<clipper::Coord_orth> cas = ideal_helix_cas(20);
   for (unsigned int i=0; i<cas.size(); i++) {
      if (i < 6) {
         cas[i] = cas[i] + noise_02(i);
      } else {
         double sf = 0.5 / 2.3;
         cas[i] = clipper::Coord_orth(cas[i].x() * sf, cas[i].y() * sf, cas[i].z());
      }
   }
   coot::m2t::polynomial_path_t path = coot::m2t::helix_rod_path(cas);
   if (! path.is_set()) return fail(name, "path not set");
   for (double t=0.0; t<=19.0; t+=0.25) {
      clipper::Coord_orth p = path.position(t);
      double d = distance_from_z_axis(p);
      if (! (d < 1.5)) return fail(name, "t " + std::to_string(t) + " " + std::to_string(d) + " from the z axis");
      if (! (std::fabs(p.z() - 1.5 * t) < 1.5)) return fail(name, "t " + std::to_string(t) + " z " + std::to_string(p.z()));
   }
   return pass(name);
}

// review finding: short helices (5 to 8 residues) with realistic 0.2 A CA noise - the rod,
// including its ends, must stay close to the true axis rather than hook off
int test_helix_rod_path_noisy_short() {

   std::string name = "test_helix_rod_path_noisy_short";
   for (unsigned int n=5; n<=8; n++) {
      std::vector<clipper::Coord_orth> cas = ideal_helix_cas(n);
      for (unsigned int i=0; i<n; i++)
         cas[i] = cas[i] + noise_02(i + 7 * n);
      coot::m2t::polynomial_path_t path = coot::m2t::helix_rod_path(cas);
      if (! path.is_set()) return fail(name, std::to_string(n) + " CAs: path not set");
      double d_max = 0.0;
      for (double t=0.0; t<=static_cast<double>(n-1); t+=0.25) {
         clipper::Coord_orth p = path.position(t);
         clipper::Coord_orth axis_pt(0.0, 0.0, 1.5 * t);
         double d = std::sqrt((p - axis_pt).lengthsq());
         if (d > d_max) d_max = d;
      }
      std::cout << "INFO " << name << " " << n << " CAs: degree " << path.degree()
                << " max distance from the true axis point " << d_max << std::endl;
      if (! (d_max < 1.0)) return fail(name, std::to_string(n) + " CAs: " + std::to_string(d_max) + " from the true axis");
   }
   return pass(name);
}

// A CA-only model: chain A, ALA residues numbered from 1, every residue's SSE set to helix.
// The residue at index no_atoms_index (if any) gets no atoms at all.
static mmdb::Manager *
ca_only_helix_mol(const std::vector<clipper::Coord_orth> &cas, int no_atoms_index = -1) {

   mmdb::Manager *mol = new mmdb::Manager;
   mmdb::Model *model_p = new mmdb::Model;
   mmdb::Chain *chain_p = new mmdb::Chain;
   chain_p->SetChainID("A");
   model_p->AddChain(chain_p);
   mol->AddModel(model_p);
   for (unsigned int i=0; i<cas.size(); i++) {
      mmdb::Residue *residue_p = new mmdb::Residue;
      residue_p->SetResID("ALA", i+1, "");
      chain_p->AddResidue(residue_p);
      if (static_cast<int>(i) != no_atoms_index) {
         mmdb::Atom *at = new mmdb::Atom;
         at->SetAtomName(" CA ");
         at->SetElementName(" C");
         at->SetCoordinates(cas[i].x(), cas[i].y(), cas[i].z(), 1.0, 20.0);
         residue_p->AddAtom(at);
      }
   }
   mol->FinishStructEdit();
   int n_res = chain_p->GetNumberOfResidues();
   for (int ires=0; ires<n_res; ires++)
      chain_p->GetResidue(ires)->SSE = mmdb::SSE_Helix;
   return mol;
}

static coot::m2t::simple_mesh_t curved_helices_mesh(mmdb::Manager *mol) {
   int secondary_structure_usage_flag = 1; // use the per-residue SSE as set
   return make_curved_cylinder_helices_mesh(mol, "//", 2.5f, 16, secondary_structure_usage_flag);
}

static bool all_finite(const coot::m2t::simple_mesh_t &m) {
   for (const auto &v : m.vertices)
      if (! is_finite(v.pos) || ! is_finite(v.normal)) return false;
   return true;
}

int test_curved_mesh_ideal_helix() {

   std::string name = "test_curved_mesh_ideal_helix";
   mmdb::Manager *mol = ca_only_helix_mol(ideal_helix_cas(12));
   coot::m2t::simple_mesh_t m = curved_helices_mesh(mol);
   delete mol;
   if (m.vertices.size() != 754)   return fail(name, "n vertices "  + std::to_string(m.vertices.size())  + " want 754");
   if (m.triangles.size() != 1440) return fail(name, "n triangles " + std::to_string(m.triangles.size()) + " want 1440");
   if (! all_finite(m)) return fail(name, "NaN vertex");
   glm::vec4 col_want(0.5f, 0.1f, 0.1f, 1.0f);
   for (const auto &v : m.vertices) {
      float d = std::sqrt(v.pos.x * v.pos.x + v.pos.y * v.pos.y);
      if (d > 2.5f + 1e-3f) return fail(name, "vertex " + std::to_string(d) + " from the z axis");
      if (v.pos.z < -1e-3f || v.pos.z > 16.5f + 1e-3f) return fail(name, "vertex z " + std::to_string(v.pos.z));
      if (glm::length(v.color - col_want) > 1e-6f) return fail(name, "colour " + std::to_string(v.color.r) + " " +
                                                               std::to_string(v.color.g) + " " + std::to_string(v.color.b));
   }
   return pass(name);
}

int test_curved_mesh_collinear_fallback() {

   std::string name = "test_curved_mesh_collinear_fallback";
   std::vector<clipper::Coord_orth> cas;
   for (unsigned int i=0; i<8; i++)
      cas.push_back(clipper::Coord_orth(3.8 * static_cast<double>(i), 0.0, 0.0));
   mmdb::Manager *mol = ca_only_helix_mol(cas);
   coot::m2t::simple_mesh_t m = curved_helices_mesh(mol);
   delete mol;
   if (m.vertices.empty()) return fail(name, "no rod");
   if (! all_finite(m)) return fail(name, "NaN vertex");
   for (const auto &v : m.vertices) {
      float d = std::sqrt(v.pos.y * v.pos.y + v.pos.z * v.pos.z);
      if (d > 2.5f + 1e-3f) return fail(name, "vertex " + std::to_string(d) + " from the x axis");
      if (v.pos.x < -1e-3f || v.pos.x > 26.6f + 1e-3f) return fail(name, "vertex x " + std::to_string(v.pos.x));
   }
   return pass(name);
}

int test_curved_mesh_missing_ca() {

   std::string name = "test_curved_mesh_missing_ca";
   mmdb::Manager *mol = ca_only_helix_mol(ideal_helix_cas(12), 6);
   coot::m2t::simple_mesh_t m = curved_helices_mesh(mol);
   delete mol;
   if (! all_finite(m)) return fail(name, "NaN vertex");
   unsigned int n_want = (21 * 16 + 34) + (17 * 16 + 34); // rods for helices of 6 and 5 residues
   if (m.vertices.size() != n_want) return fail(name, "n vertices " + std::to_string(m.vertices.size()) +
                                                " want " + std::to_string(n_want));
   return pass(name);
}

int test_curved_mesh_three_residues() {

   std::string name = "test_curved_mesh_three_residues";
   mmdb::Manager *mol = ca_only_helix_mol(ideal_helix_cas(3));
   coot::m2t::simple_mesh_t m = curved_helices_mesh(mol);
   delete mol;
   if (! m.vertices.empty()) return fail(name, "n vertices " + std::to_string(m.vertices.size()) + " want 0");
   return pass(name);
}

int main(int argc, char **argv) {

   int n_tests = 0;
   int n_pass = 0;
   auto run = [&n_tests, &n_pass] (int (*f)()) { n_tests++; n_pass += f(); };

   run(test_axis_points_ideal_helix);
   run(test_axis_points_collinear);
   run(test_axis_points_one_displaced_ca);
   run(test_fit_reproduces_line);
   run(test_fit_arc);
   run(test_fit_long_arc);
   run(test_fit_short_helices);
   run(test_fit_unset);
   run(test_rod_mesh_counts);
   run(test_rod_mesh_geometry);
   run(test_rod_mesh_winding);
   run(test_rod_mesh_no_twist);
   run(test_rod_mesh_empty);
   run(test_curved_mesh_ideal_helix);
   run(test_curved_mesh_collinear_fallback);
   run(test_curved_mesh_missing_ca);
   run(test_curved_mesh_three_residues);
   run(test_fit_linear_extension);
   run(test_helix_rod_path_partial_windows);
   run(test_helix_rod_path_noisy_short);

   std::cout << n_pass << "/" << n_tests << " passed" << std::endl;
   return (n_pass == n_tests) ? 0 : 1;
}
