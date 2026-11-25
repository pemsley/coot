
#ifndef COOT_LOCRES_HH
#define COOT_LOCRES_HH

// The local resolution of a cryo-EM reconstruction, from its two half-maps.
//
// The Fourier Shell Correlation (FSC) of the half-maps is calculated in small
// spherical windows with soft edges, on a regular lattice across the map, as
// "relion_postprocess --locres" does.
//
// Beware of two things.
//
// Multiplying both half-maps by the same window spreads what they have in common
// at low resolution to higher resolution, and so raises their FSC there. In weak
// density that makes the resolution look better than it is. It is corrected only
// if locres_params_t::phase_randomization is set (RELION's correction).
//
// The result depends on the size of the window: the smaller the window, the
// better the resolution comes out, with or without that correction. In a window
// less than about 20 Angstroms across the result is not to be trusted.
//
// This library uses clipper and the standard library only.

#include <cstddef>
#include <string>
#include <functional>

#include <clipper/core/xmap.h>

namespace coot {

   //! \brief The parameters of coot::local_resolution()
   //!
   //! The defaults are those of RELION with "--locres_sampling 25", where the mask
   //! radius is half of the sampling and the edge width is equal to it.
   class locres_params_t {
   public:
      //! the distance between the centres of neighbouring windows, in Angstroms
      float sampling_A;
      //! the radius within which a window has its full weight, in Angstroms
      float mask_radius_A;
      //! the width of the soft edge of a window, outside the mask radius, in Angstroms
      float edge_width_A;
      //! the resolution of a window is where its FSC first falls below this
      float fsc_threshold;
      //! the resolution, in Angstroms, of a window that has no signal, and the worst resolution that is reported
      float low_resolution_limit_A;
      //! a grid point is inside the mask if the mask is greater than this there
      float mask_threshold;
      //! the number of threads to use, 0 means one for each core
      int n_threads;
      //! \brief Find the resolution of a window from its FSC as RELION does
      //!
      //! If this is false, the resolution of a window is where its FSC crosses the threshold,
      //! interpolated between shells. If it is true, it is the resolution of the last whole
      //! shell before that, where shell i is at (the length of the longest side of the map) / i,
      //! as in RELION. That is a larger number, by half a shell on average.
      //!
      //! The map then agrees with RELION's where the density is good. In weak density and
      //! solvent it is more optimistic than RELION's, which is corrected for the effect of
      //! the window. Setting phase_randomization too brings it closer.
      bool match_relion;
      //! \brief Correct the FSC of each window for the effect of the window, as RELION does
      //!
      //! Multiplying both half-maps by the same window raises their FSC: the window spreads
      //! what the half-maps have in common at low resolution to higher resolution. If this
      //! is true, that is measured and removed. The phases of both half-maps are replaced
      //! by random numbers beyond a resolution of 25 Angstroms, so that the two have nothing
      //! in common there, and the FSC of those two maps in a window is then what the window
      //! alone gives. From just beyond 25 Angstroms on, the FSC of the window becomes
      //! (FSC - FSC_random) / (1 - FSC_random).
      //!
      //! It makes little difference where the density is good. It does not remove the
      //! dependence of the result on the size of the window (see the top of this file).
      //!
      //! This takes about twice the time, and two more copies of the map in memory. The
      //! random numbers are the same every time, so a run can be repeated. If a side of the
      //! map has a prime factor greater than 7, the map is transformed in a slightly bigger
      //! box that has none, which is not quite what RELION does and is much faster.
      bool phase_randomization;
      //! \brief The grid point of the unit cell at which the box of the half-maps starts
      //!
      //! A map file holds a box of grid points, and its header says at which grid point of
      //! the unit cell the box starts. An Xmap holds the whole unit cell, so a box that does
      //! not start at 0 0 0 wraps around the edge of it. The windows do not wrap (a cryo-EM
      //! map is not periodic): they are laid out in the box, so the start of the box must be
      //! given here. Take it from the header of the first half-map. The default is 0 0 0.
      clipper::Coord_grid box_origin;
      //! \brief The number of grid points along each side of the box of the half-maps
      //!
      //! 0 0 0, the default, means the whole unit cell. A box can be smaller than the unit
      //! cell (a map cut out of a bigger one, with the unit cell of that). The grid points
      //! of the unit cell outside the box are then given no estimate.
      clipper::Coord_grid box_size;
      //! \brief A function that runs the tasks, to use in place of the threads of this library
      //!
      //! If this is set, it must call task(i) once for each i from 0 to n - 1, in any order
      //! and on any threads, and return when every call has returned. n_threads is then not
      //! used. Use it to run the calculation on a thread pool that already exists.
      std::function<void(std::size_t n, const std::function<void(std::size_t)> &task)> parallel_for;

      locres_params_t() :
         sampling_A(25.0f), mask_radius_A(12.5f), edge_width_A(25.0f), fsc_threshold(0.143f),
         low_resolution_limit_A(50.0f), mask_threshold(0.5f), n_threads(0), match_relion(false),
         phase_randomization(false), box_origin(0, 0, 0), box_size(0, 0, 0) {}
   };

   //! \brief Estimate the local resolution of a reconstruction from its two half-maps
   //!
   //! Everything is done in the box of the half-maps (see locres_params_t::box_origin),
   //! which is the whole unit cell, starting at grid point 0 0 0, unless the parameters
   //! say otherwise. The windows are centred on the grid points of the box whose indices
   //! in it are multiples of the sampling, inside the ellipsoid that fits in the box less
   //! the mask radius (a sphere, for a cubic box). The resolution of a window is where the FSC of the
   //! two half-maps in that window first falls below the threshold. The resolution at a
   //! grid point is the reciprocal of the mean of 1/resolution of the windows that reach
   //! it, each weighted by the weight of the window at that grid point.
   //!
   //! Beware: in weak density these resolutions are optimistic, because the half-maps are
   //! multiplied by the same window, unless that is corrected by setting phase_randomization
   //! in the parameters. And they depend on the size of the window. See the top of this file.
   //!
   //! A mask does not change the values inside it. It saves time, because a window that
   //! reaches no grid point inside the mask is not calculated, and the grid points
   //! outside it are set to 99.9.
   //!
   //! This function throws a std::runtime_error if the maps or the parameters cannot be
   //! used. It does not write to standard output.
   //!
   //! \param half_1 the first half-map, in P1, with an orthogonal cell and the same grid
   //!        spacing along each axis (as cryo-EM maps have)
   //! \param half_2 the second half-map, with the same cell and grid as the first
   //! \param xmap_mask_p a mask with the same cell and grid as the half-maps, or nullptr
   //!        for no mask
   //! \param params the size and spacing of the windows, the thresholds and the threads
   //! \return the resolution in Angstroms at each grid point, on the grid of the half-maps.
   //!         0 means that no window reaches that grid point (or that it is outside the box),
   //!         and 99.9 that it is outside the mask: there is no estimate for either. Other values are between twice the
   //!         grid spacing (the FSC did not fall below the threshold) and the low resolution
   //!         limit.
   clipper::Xmap<float> local_resolution(const clipper::Xmap<float> &half_1,
                                         const clipper::Xmap<float> &half_2,
                                         const clipper::Xmap<float> *xmap_mask_p = nullptr,
                                         const locres_params_t &params = locres_params_t());
}

extern "C" {

   //! \brief coot::local_resolution(), for a program that loads this library while it is running
   //!
   //! A program that is not linked with this library can load it with dlopen() and find
   //! this function with dlsym(), by the name "coot_local_resolution". That is why it has
   //! C linkage. No exception leaves it.
   //!
   //! The program and this library must be built with the same compiler, the same
   //! clipper and the same coot-locres.hh, because C++ objects are passed between them.
   //!
   //! \param half_1_p the first half-map
   //! \param half_2_p the second half-map
   //! \param xmap_mask_p a mask, or nullptr for no mask
   //! \param params_p the size and spacing of the windows, the thresholds and the threads
   //! \param xmap_result_p where to put what coot::local_resolution() returns. If this
   //!        function fails, it is left as it was
   //! \param message_p where to put what went wrong, if this function fails
   //! \return 1 on success, 0 on failure
   int coot_local_resolution(const clipper::Xmap<float> *half_1_p,
                             const clipper::Xmap<float> *half_2_p,
                             const clipper::Xmap<float> *xmap_mask_p,
                             const coot::locres_params_t *params_p,
                             clipper::Xmap<float> *xmap_result_p,
                             std::string *message_p);
}

#endif // COOT_LOCRES_HH
