
// Tests for coot::util::map_file_box(), which reads from the header of a map file the box
// of grid points that the file holds.
//
// The map files are made here, so this needs no data files. They are written to the current
// directory and deleted afterwards.

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cstdint>
#include <filesystem>
#include <zlib.h>

#include <clipper/ccp4/ccp4_map_io.h>

#include "slurp-map.hh"

int n_tests = 0;
std::vector<std::string> files_to_delete;

// clipper reads the box of a map file from its header, but keeps it to itself
class clipper_map_file_t : public clipper::CCP4MAPfile {
public:
   const clipper::Grid_range &box() const { return grid_map_; }
};

clipper::Xmap<float> make_xmap(int nu, int nv, int nw) {
   clipper::Spacegroup spacegroup(clipper::Spacegroup::P1);
   clipper::Cell cell(clipper::Cell_descr(nu * 1.5, nv * 1.5, nw * 1.5, 90.0, 90.0, 90.0));
   clipper::Xmap<float> xmap(spacegroup, cell, clipper::Grid_sampling(nu, nv, nw));
   clipper::Xmap_base::Map_reference_index ix;
   for (ix = xmap.first(); !ix.last(); ix.next())
      xmap[ix] = static_cast<float>(ix.coord().u() + 2 * ix.coord().v() + 3 * ix.coord().w());
   return xmap;
}

// write the box of this map that starts at origin and has size grid points along each axis
void write_box(const clipper::Xmap<float> &xmap, const clipper::Coord_grid &origin, const clipper::Coord_grid &size,
               const std::string &file_name) {
   clipper::Grid_range box(origin, origin + size - clipper::Coord_grid(1, 1, 1));
   clipper::NXmap<float> nxmap(xmap.cell(), xmap.grid_sampling(), box);
   for (int u=0; u<size.u(); u++)
      for (int v=0; v<size.v(); v++)
         for (int w=0; w<size.w(); w++)
            nxmap.set_data(clipper::Coord_grid(u, v, w), xmap.get_data(origin + clipper::Coord_grid(u, v, w)));
   clipper::CCP4MAPfile file;
   file.open_write(file_name);
   file.set_cell(xmap.cell());
   file.export_nxmap(nxmap);
   file.close_write();
   files_to_delete.push_back(file_name);
}

// Write the header of a map file (and no data, which map_file_box() does not read). n and
// start are along the columns, rows and sections, m along x, y and z, and axes says which of
// x, y and z (1, 2 and 3) the columns, rows and sections are along.
void write_header(const std::string &file_name, const int n[3], const int start[3], const int m[3], const int axes[3],
                  bool big_endian) {
   std::vector<unsigned char> header(1024, 0);
   auto set_word = [&header, big_endian] (int i, std::uint32_t value) {
      for (int b=0; b<4; b++) {
         int shift = big_endian ? 8 * (3 - b) : 8 * b;
         header[4 * i + b] = static_cast<unsigned char>((value >> shift) & 0xff);
      }
   };
   for (int i=0; i<3; i++) {
      set_word(i, n[i]);
      set_word(4 + i, static_cast<std::uint32_t>(start[i]));
      set_word(7 + i, m[i]);
      set_word(16 + i, axes[i]);
   }
   set_word(3, 2); // mode: 4-byte floats
   header[208] = 'M'; header[209] = 'A'; header[210] = 'P'; header[211] = ' ';
   header[212] = big_endian ? 0x11 : 0x44;
   header[213] = big_endian ? 0x11 : 0x41;
   std::ofstream f(file_name, std::ios::binary);
   f.write(reinterpret_cast<const char *>(header.data()), header.size());
   files_to_delete.push_back(file_name);
}

bool same_box(const clipper::Grid_range &a, const clipper::Grid_range &b) {
   return a.min() == b.min() && a.max() == b.max();
}

// map_file_box() reads what clipper reads
int check_against_clipper(const std::string &file_name) {
   int status = 1;
   clipper_map_file_t file;
   file.open_read(file_name);
   coot::util::map_file_box_t mfb = coot::util::map_file_box(file_name);
   if (! mfb.status) {
      std::cout << "   " << file_name << ": no box" << std::endl;
      status = 0;
   } else {
      if (! same_box(mfb.box, file.box())) {
         std::cout << "   " << file_name << ": box " << mfb.box.min().format() << " to " << mfb.box.max().format()
                   << ", clipper: " << file.box().min().format() << " to " << file.box().max().format() << std::endl;
         status = 0;
      }
      if (mfb.cell_grid.format() != file.grid_sampling().format()) {
         std::cout << "   " << file_name << ": cell grid " << mfb.cell_grid.format() << ", clipper: "
                   << file.grid_sampling().format() << std::endl;
         status = 0;
      }
   }
   file.close_read();
   return status;
}

// a map of the whole unit cell, from grid point 0 0 0
int test_whole_unit_cell() {
   int status = 1;
   std::string file_name = "test-map-file-box-whole-cell.map";
   clipper::Xmap<float> xmap = make_xmap(64, 48, 40);
   clipper::CCP4MAPfile file;
   file.open_write(file_name);
   file.export_xmap(xmap);
   file.close_write();
   files_to_delete.push_back(file_name);
   coot::util::map_file_box_t mfb = coot::util::map_file_box(file_name);
   if (! same_box(mfb.box, clipper::Grid_range(clipper::Coord_grid(0, 0, 0), clipper::Coord_grid(63, 47, 39))))
      status = 0;
   if (! check_against_clipper(file_name))
      status = 0;
   return status;
}

// a box smaller than the unit cell, that starts at a negative grid point and wraps around
// the edge of the unit cell
int test_box_that_wraps() {
   int status = 1;
   std::string file_name = "test-map-file-box-wraps.map";
   clipper::Xmap<float> xmap = make_xmap(64, 48, 40);
   write_box(xmap, clipper::Coord_grid(-5, 7, 30), clipper::Coord_grid(20, 30, 25), file_name);
   coot::util::map_file_box_t mfb = coot::util::map_file_box(file_name);
   if (! same_box(mfb.box, clipper::Grid_range(clipper::Coord_grid(-5, 7, 30), clipper::Coord_grid(14, 36, 54))))
      status = 0;
   if (mfb.cell_grid.nu() != 64 || mfb.cell_grid.nv() != 48 || mfb.cell_grid.nw() != 40)
      status = 0;
   if (! check_against_clipper(file_name))
      status = 0;
   return status;
}

// the columns, rows and sections along z, x and y, in either byte order
int test_axis_order_and_byte_order() {
   int status = 1;
   const int n[3]     = { 25, 20, 30 };   // along z, x, y
   const int start[3] = { 30, -5, 7 };
   const int m[3]     = { 64, 48, 40 };   // along x, y, z
   const int axes[3]  = { 3, 1, 2 };
   clipper::Grid_range expected(clipper::Coord_grid(-5, 7, 30), clipper::Coord_grid(14, 36, 54));
   for (bool big_endian : { false, true }) {
      std::string file_name = big_endian ? "test-map-file-box-big-endian.map" : "test-map-file-box-little-endian.map";
      write_header(file_name, n, start, m, axes, big_endian);
      coot::util::map_file_box_t mfb = coot::util::map_file_box(file_name);
      if (! mfb.status || ! same_box(mfb.box, expected) ||
          mfb.cell_grid.nu() != 64 || mfb.cell_grid.nv() != 48 || mfb.cell_grid.nw() != 40) {
         std::cout << "   " << file_name << ": status " << mfb.status << " box " << mfb.box.min().format() << " to "
                   << mfb.box.max().format() << " cell grid " << mfb.cell_grid.format() << std::endl;
         status = 0;
      }
   }
   return status;
}

// a gzipped map file
int test_gzipped() {
   int status = 1;
   std::string file_name = "test-map-file-box-to-gzip.map";
   std::string gz_file_name = "test-map-file-box.map.gz";
   clipper::Xmap<float> xmap = make_xmap(64, 48, 40);
   write_box(xmap, clipper::Coord_grid(-5, 7, 30), clipper::Coord_grid(20, 30, 25), file_name);
   std::ifstream in(file_name, std::ios::binary);
   std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
   gzFile gz = gzopen(gz_file_name.c_str(), "wb");
   gzwrite(gz, bytes.data(), static_cast<unsigned int>(bytes.size()));
   gzclose(gz);
   files_to_delete.push_back(gz_file_name);
   coot::util::map_file_box_t mfb = coot::util::map_file_box(gz_file_name);
   if (! mfb.status || ! same_box(mfb.box, clipper::Grid_range(clipper::Coord_grid(-5, 7, 30), clipper::Coord_grid(14, 36, 54))))
      status = 0;
   return status;
}

// a file that is not a map, and one that is not there
int test_not_a_map() {
   int status = 1;
   std::string file_name = "test-map-file-box-not-a-map.txt";
   std::ofstream f(file_name);
   for (int i=0; i<100; i++)
      f << "This is not a map file.\n";
   f.close();
   files_to_delete.push_back(file_name);
   if (coot::util::map_file_box(file_name).status) status = 0;
   if (coot::util::map_file_box("test-map-file-box-no-such-file.map").status) status = 0;
   return status;
}

int run_test(int (*test_func)(), const std::string &test_name) {
   n_tests++;
   int status = test_func();
   std::cout << (status == 1 ? "PASS: " : "FAIL: ") << test_name << std::endl;
   return status;
}

int main() {

   int status = 0;
   status += run_test(test_whole_unit_cell,           "a map of the whole unit cell");
   status += run_test(test_box_that_wraps,            "a box that wraps around the edge of the unit cell");
   status += run_test(test_axis_order_and_byte_order, "axis order and byte order");
   status += run_test(test_gzipped,                   "a gzipped map");
   status += run_test(test_not_a_map,                 "files that are not maps");
   for (const auto &file_name : files_to_delete)
      std::filesystem::remove(file_name);
   return (status == n_tests) ? 0 : 1;
}
