#include <thread>
#include <fstream>
#include <filesystem>

#include "utils/subprocess.hpp"
#include "graphics-info.h"
#include "cc-interface.hh"
#include "c-interface.h"

std::pair<bool, std::string> graphics_info_t::nucleofind_result = std::pair<bool, std::string>(false, "");
bool graphics_info_t::nucleofind_running = false;
std::string graphics_info_t::nucleofind_command_output;

namespace {

   // the maps that nucleofind writes (it names them itself) - and the colours that
   // we will use to display them.
   struct nucleofind_map_type_t {
      std::string type;
      float r, g, b;
   };

   std::vector<nucleofind_map_type_t> nucleofind_map_types() {
      // phosphate: coral red, sugar: warm gold, base: emerald green
      return { {"phosphate", 0.93f, 0.26f, 0.28f},
               {"sugar",     0.98f, 0.79f, 0.20f},
               {"base",      0.18f, 0.76f, 0.47f} };
   }

   // nucleofind-local names its output maps with a hash of the position, which it
   // writes (alone) to stdout, so the suffix is "-<hash>". nucleofind names them
   // without a suffix. Set by the nucleofind thread.
   std::string nucleofind_map_suffix;

   std::string nucleofind_map_file_name(const std::string &output_dir, const std::string &type,
                                        const std::string &suffix) {
      std::filesystem::path p = std::filesystem::path(output_dir) / ("nucleofind-" + type + suffix + ".map");
      return p.string();
   }

   bool program_in_path(const std::string &program) {
      gchar *path = g_find_program_in_path(program.c_str());
      bool found = path != nullptr;
      g_free(path);
      return found;
   }

   // the last non-blank line of s, trimmed
   std::string last_line(const std::string &s) {
      std::string line;
      std::istringstream iss(s);
      std::string l;
      while (std::getline(iss, l)) {
         l.erase(0, l.find_first_not_of(" \t\r"));
         l.erase(l.find_last_not_of(" \t\r") + 1);
         if (! l.empty()) line = l;
      }
      return line;
   }
}

// Run NucleoFind on the map coefficients from which imol_map was made. nucleofind-local
// (a box centred on the rotation centre) is preferred if it is in the PATH, otherwise
// nucleofind (the whole map) is used. NucleoFind runs in a detached thread and the predicted
// phosphate, sugar and base maps are read in by a timeout function when it has finished
// (so that the GUI is not blocked while nucleofind runs).
//
void
graphics_info_t::nucleofind_async(int imol_map, const std::string &model_type) {

   // This runs the nucleofind subprocess and, on success, stores the output directory
   // in nucleofind_result.second. It always sets the "finished" flag nucleofind_result.first
   // when it is done (the stored directory is empty on failure).
   //
   auto nucleofind_func = [] (const std::vector<std::string> &cmd_list,
                              const std::string &output_dir,
                              const std::filesystem::file_time_type &start_time,
                              bool is_local) {

      const std::string &program = cmd_list[0];
      std::string result_dir; // empty means "failed"
      graphics_info_t::nucleofind_command_output.clear();
      nucleofind_map_suffix.clear();
      try {
         std::cout << "running " << program << "..." << std::endl;
         subprocess::Popen p(cmd_list, subprocess::output{subprocess::PIPE}, subprocess::error{subprocess::PIPE});
         auto res = p.communicate();
         std::string captured_stdout(res.first.buf.data(), res.first.length);
         std::string captured_stderr(res.second.buf.data(), res.second.length);
         std::string log_file_name = (std::filesystem::path(output_dir) / "nucleofind-output.log").string();
         std::ofstream log_ofs(log_file_name);
         log_ofs << captured_stderr << captured_stdout;
         log_ofs.close();
         if (p.retcode() == 0) {
            std::string suffix;
            bool all_new = true;
            if (is_local) {
               std::string position_hash = last_line(captured_stdout);
               all_new = ! position_hash.empty();
               suffix = "-" + position_hash;
            }
            // only accept the output if all the maps exist and were (re-)written by this run
            for (const auto &t : nucleofind_map_types()) {
               std::filesystem::path mp(nucleofind_map_file_name(output_dir, t.type, suffix));
               if (! std::filesystem::exists(mp)) {
                  std::cout << "WARNING:: nucleofind_async(): path does not exist " << mp << std::endl;
                  all_new = false;
               } else {
                  if (std::filesystem::last_write_time(mp) < start_time)
                     all_new = false;
               }
            }
            if (all_new) {
               nucleofind_map_suffix = suffix;
               result_dir = output_dir;
            } else {
               graphics_info_t::nucleofind_command_output = program + " did not write new output maps";
            }
         } else {
            graphics_info_t::nucleofind_command_output = captured_stderr + captured_stdout;
            std::cout << "WARNING:: " << program << " exited with retcode " << p.retcode() << std::endl;
         }
      }
      catch (const subprocess::CalledProcessError &e) {
         std::cout << "WARNING:: " << e.what() << std::endl;
         graphics_info_t::nucleofind_command_output = e.what();
      }
      catch (const subprocess::OSError &e) {
         std::cout << "WARNING:: " << e.what() << std::endl;
         graphics_info_t::nucleofind_command_output = e.what();
      }
      graphics_info_t::nucleofind_result.second = result_dir;
      graphics_info_t::nucleofind_result.first = true; // mark nucleofind as finished
   };

   auto check_it = +[] (G_GNUC_UNUSED gpointer data) {

      if (graphics_info_t::nucleofind_result.first) {
         const std::string output_dir = graphics_info_t::nucleofind_result.second;
         graphics_info_t::nucleofind_result.first = false; // turn it off
         graphics_info_t::nucleofind_running = false;
         if (output_dir.empty()) {
            std::string ss = "WARNING:: NucleoFind failed.\n";
            const std::string &captured = graphics_info_t::nucleofind_command_output;
            if (captured.find("execve failed") != std::string::npos) {
               ss += "\nNucleoFind could not be started: " + captured +
                  "\n\nMake sure that nucleofind-local or nucleofind is available on your PATH " +
                  "before starting Coot, then try again.";
            } else if (! captured.empty()) {
               ss += "\n" + captured;
            }
            add_status_bar_text("NucleoFind failed");
            graphics_info_t::info_dialog(ss, false);
         } else {
            // hide the other maps so that the predictions stand out
            for (int i=0; i<graphics_n_molecules(); i++)
               if (is_valid_map_molecule(i))
                  set_map_displayed(i, 0);
            for (const auto &t : nucleofind_map_types()) {
               std::string fn = nucleofind_map_file_name(output_dir, t.type, nucleofind_map_suffix);
               int imol = handle_read_ccp4_map(fn, 0);
               if (is_valid_map_molecule(imol)) {
                  // the predictions are 0 or 1
                  set_contour_level_absolute(imol, 0.5);
                  set_map_colour(imol, t.r, t.g, t.b);
                  // semi-transparent solid surfaces rather than mesh, so that the
                  // predicted blobs read clearly and the model shows through
                  set_solid_density_surface_opacity(imol, 0.6);
                  set_draw_solid_density_surface(imol, 1);
               }
            }
            add_status_bar_text("NucleoFind finished - read predicted maps from " + output_dir);
            graphics_info_t g;
            g.graphics_draw();
         }
         return gboolean(FALSE); // all done, remove the timeout
      }
      return gboolean(TRUE); // not finished yet, call me again
   };

   if (nucleofind_running) {
      info_dialog("NucleoFind is already running");
      return;
   }

   if (! is_valid_map_molecule(imol_map)) {
      std::cout << "WARNING:: " << __FUNCTION__ << "(): not a valid map molecule " << imol_map << std::endl;
      return;
   }

   const std::string &mtz_file_name = molecules[imol_map].save_mtz_file_name;
   const std::string &f_col         = molecules[imol_map].save_f_col;
   const std::string &phi_col       = molecules[imol_map].save_phi_col;
   if (mtz_file_name.empty() || f_col.empty() || phi_col.empty()) {
      info_dialog("WARNING:: NucleoFind needs a map that was made from map coefficients in an MTZ file");
      return;
   }
   if (! coot::file_exists(mtz_file_name)) {
      info_dialog("WARNING:: MTZ file not found: " + mtz_file_name);
      return;
   }

   bool is_local = program_in_path("nucleofind-local");
   if (! is_local && ! program_in_path("nucleofind")) {
      info_dialog("WARNING:: Neither nucleofind-local nor nucleofind was found in the PATH");
      return;
   }

   std::string dir_1 = "coot-nucleofind";
   coot::util::create_directory(dir_1);
   std::string output_dir = coot::util::append_dir_file(dir_1, "map-" + std::to_string(imol_map));
   coot::util::create_directory(output_dir);

   // so that the thread can tell whether nucleofind actually wrote new maps
   std::filesystem::file_time_type start_time = std::filesystem::file_time_type::clock::now();

   std::vector<std::string> cmd_list;
   if (is_local) {
      coot::Cartesian rc = RotationCentre();
      cmd_list = {"nucleofind-local", "-i", mtz_file_name,
                  "-p", std::to_string(rc.x()), std::to_string(rc.y()), std::to_string(rc.z()),
                  "-o", output_dir,
                  "-m", model_type,
                  "--amplitude", f_col, "--phase", phi_col};
   } else {
      cmd_list = {"nucleofind", "-i", mtz_file_name,
                  "-o", output_dir,
                  "-m", model_type,
                  "--amplitude", f_col, "--phase", phi_col,
                  "--silent"};
   }
   std::cout << "commandline: ";
   for (unsigned int i=0; i<cmd_list.size(); i++) std::cout << " " << cmd_list[i];
   std::cout << "\n";

   add_status_bar_text("Running NucleoFind...");
   nucleofind_running = true;
   nucleofind_result.first = false;
   std::thread thread(nucleofind_func, cmd_list, output_dir, start_time, is_local);
   thread.detach();

   GSourceFunc f = GSourceFunc(check_it);
   g_timeout_add(400, f, nullptr);
}
