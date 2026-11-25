/* coot-utils/slurp-map.hh
 *
 * Copyright 2019 by Medical Research Council
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
 * 02110-1301, USA
 */

#ifndef COOT_UTILS_SLURP_MAP_HH
#define COOT_UTILS_SLURP_MAP_HH

#include <sys/stat.h>

#include <string>

#include <clipper/ccp4/ccp4_map_io.h>
#include "utils/ctpl.h"

namespace coot {
   namespace util {

      // 20250531-PE this is how to do enum class variables

      enum class slurp_map_result_t { OK=1,
                                      IS_SLURPABLE_EM_MAP=100,
                                      IS_NON_SLURPABLE_EM_MAP=600,
                                      NOT_AN_EM_MAP=200,
                                      FAIL=300,
                                      FILE_NOT_FOUND=400,
                                      UNRESOLVED=500 };
      std::string to_string(slurp_map_result_t r);
      std::ostream& operator<<(std::ostream& os, slurp_map_result_t smr);

      std::vector<std::string> get_map_labels(const std::string &file_name);

      // PANDDA::, or that is.
      bool map_labels_contain_PANDDA(const std::string &file_name);

      slurp_map_result_t is_basic_em_map_file(const std::string &file_name);

      // inf check_only is true, then just read the header, check that it is sane
      // and return that status (don't touch the xmap). Otherwise, fill the xmap.
      //
      // If data_range_p is given, it is set to the grid points that the file's data covers (from
      // its NCSTART, NRSTART, NSSTART and NC, NR, NS, in the xmap's u, v, w), when the xmap is filled.
      // An EM map's data need not start at 0 (EMD-5524: 288 points from -144 on each axis), and
      // the xmap, being periodic, cannot say where it did.
      //
      slurp_map_result_t slurp_fill_xmap_from_map_file(const std::string &file_name,
                                                       clipper::Xmap<float> *xmap_p,
                                                       bool check_only=false,
                                                       clipper::Grid_range *data_range_p=nullptr);

      slurp_map_result_t slurp_parse_xmap_data(char *data, clipper::Xmap<float> *xmap_p,
                                               bool check_only=false,
                                               clipper::Grid_range *data_range_p=nullptr);

      //! \brief The box of grid points that a map file holds, and the grid of its unit cell
      class map_file_box_t {
      public:
         //! false if the header could not be read or is not the header of a map
         bool status;
         //! the grid of the unit cell
         clipper::Grid_sampling cell_grid;
         //! the grid points that the file holds, in the grid of the unit cell, in x, y, z order
         clipper::Grid_range box;
         map_file_box_t() : status(false), box(clipper::Coord_grid(0, 0, 0), clipper::Coord_grid(-1, -1, -1)) {}
      };

      //! \brief Read the box of grid points that a CCP4/MRC map file holds from its header
      //!
      //! The header says how many grid points the file holds along each axis, and at which
      //! grid point of the unit cell they start. That need not be 0 0 0, and the box can be
      //! smaller than the unit cell. An Xmap that is read from the file holds the whole unit
      //! cell, with the box put into it where it starts, and does not keep the box.
      //!
      //! Only the header is read. The file can be gzipped.
      //!
      //! @param file_name the name of the map file
      //! @return the box, and the grid of the unit cell. Its status is false if the file
      //!         cannot be read or its header is not that of a map
      map_file_box_t map_file_box(const std::string &file_name);

   }

}

#endif // COOT_UTILS_SLURP_MAP_HH

