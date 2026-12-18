/*
 * src/coot.i
 *
 * Copyright 2007 by University of York
 * Author: Paul Emsley
 *
 * This file is part of Coot
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation; either version 3 of the License, or (at
 * your option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copies of the GNU General Public License and
 * the GNU Lesser General Public License along with this program; if not,
 * write to the Free Software Foundation, Inc., 51 Franklin Street,
 * Fifth Floor, Boston, MA, 02110-1301, USA.
 * See http://www.gnu.org/licenses/
 *
 */

%module coot

%{
#include <cstdio>
#include <cstddef>
#include "globjects.h"  //includes gtk/gtk.h
#include "coot-utils/coot-coord-utils.hh"
#include "c-interface.h"
#include "c-interface-preferences.h"
#include "c-interface-refine.hh"
#include "c-interface-database.hh"
#include "c-interface-python.hh"
#include "c-interface-ligands-swig.hh"
#include "c-interface-mogul.hh"
#include "c-interface-sequence.hh"
#include "c-interface-refine.h"
#include "read-molecule.hh"
#include "file-system-utils.hh"
#include "cc-interface.hh"
#include "cc-interface-image.hh"
#include "cc-interface-scripting.hh"
#include "c-interface-refmac.h"
#include "cc-interface-ncs.hh"
#include "c-interface-generic-objects.h"
#include "generic-display-objects-c.h"
#include "manipulation-modes.hh"
#include "network-get.hh"
#include "rotamer-search-modes.hh"
#include "lbg-interface.hh"
#include "sdf-interface.hh"
#include "probe-clash-score.hh"
#include "cmtz-interface.hh"
#include "coot-version.hh"
#include "get-monomer.hh"
#include "globularize.hh"
#include "curlew.hh"
#include "validation.hh"
#include "pythonic-cfc.hh"
#include "rsr-functions.hh"
#include "cc-interface-user-defined-atom-colours.hh"
#include "cc-interface-selections.hh"
#include "dynamic-validation.hh"
#include "cc-interface-alignment.hh"
#include "cc-interface-graphics.hh"
#include "init_coot_as_python_module.hh"
#include "curl-utils.hh"
#include "cfc-2025.hh"
#include "M2T-interface.hh"
#ifdef USE_MOLECULES_TO_TRIANGLES
#include "cc-interface-molecular-representation.hh"
#endif // USE_MOLECULES_TO_TRIANGLES
#include "nef.hh"
%}


%include "std_string.i"
%include "std_vector.i"
%include "std_pair.i"

namespace std {
%template(vector_string) vector<std::string>;
%template(pairbf) pair<bool, float>;
%template(IntVector) vector<int>;
%template(vector_atom_spec)      vector<coot::atom_spec_t>;
%template(vector_mtz_type_label) vector<coot::mtz_type_label>;
%template(pair_string_string)    pair<std::string, std::string>;
%template(vector_pair_string_string) vector<std::pair<std::string, std::string> >;
}

%init %{
  init_coot_as_python_module();
%}

// %feature("autodoc", "1"); // add doc string for Intellisense (hopefully)
%feature("autodoc", "1"); // add type hints hopefully

// If the following line is enabled, then the comments extracted
// using -doxygen on the command line are lost.
// %feature("docstring");
// 2025-12-14-PE because, I guess, %feature("docstring") needs to be
// specified for each function!

// 2025-12-15-PE modern method
%include "coot_cc_interface_docs.i"
%include "coot_c_interface_docs.i"
%include "coot_rsr_functions_docs.i"
%include "coot_network_functions_docs.i"
%include "coot_read_molecule_functions_docs.i"
%include "coot_cc_interface_user_defined_atom_colours.i"
%include "coot_cc_interface_molecular_representation.i"
%include "coot_c_interface_refine_docs.i"
%include "coot_c_interface_ligands_swig_docs.i"
%include "coot_c_interface_generic_objects_docs.i"
%include "coot_probe_clash_score_docs.i"
%include "coot_sdf_interface_docs.i"
%include "coot_get_monomer_docs.i"
%include "coot_curlew_docs.i"
%include "coot_c_interface_refmac_docs.i"
%include "coot_generic_display_objects_c_docs.i"
%include "coot_cc_interface_alignment_docs.i"
%include "coot_cc_interface_graphics.i"
%include "coot_c_interface_preferences_docs.i"
%include "coot_cc_interface_scripting_docs.i"
%include "coot_curl_utils_docs.i"
%include "coot_pythonic_cfc_docs.i"
%include "coot_c_interface_mogul_docs.i"
%include "coot_c_interface_sequence_docs.i"
%include "coot_validation_docs.i"
%include "coot_cmtz_interface_docs.i"
%include "coot_c_interface_database_docs.i"
%include "coot_c_interface_python_docs.i"
%include "coot_c_interface_refine_c_docs.i"
%include "coot_cc_interface_ncs_docs.i"
%include "coot_nef_docs.i"
%include "coot_M2T_interface_docs.i"
%include "coot_lbg_interface_docs.i"
%include "coot_coot_version_docs.i"
%include "coot_globularize_docs.i"
%include "coot_file_system_utils_docs.i"
%include "coot_cfc_2025_docs.i"
%include "coot_cc_interface_image_docs.i"

#include "globjects.h"  //includes gtk/gtk.h
#include "coot-utils/coot-coord-utils.hh"
/* actually we should ignore all GtkWidgets or similar.... */
%ignore main_window();
%ignore main_menubar();
%ignore main_statusbar();
%ignore main_toolbar();
/* conflicts with redefinition */
%ignore list_nomenclature_errors(int);

%include "c-interface.h"
%include "c-interface-preferences.h"
%include "c-interface-refine.hh"
%include "cc-interface-ncs.hh"
%include "cc-interface-molecular-representation.hh"
%include "cc-interface.hh"
%include "read-molecule.hh"
%include "file-system-utils.hh"
%include "cc-interface-image.hh"
%include "cc-interface-scripting.hh"
%include "c-interface-database.hh"
%include "c-interface-python.hh"
%include "c-interface-ligands-swig.hh"
%include "c-interface-mogul.hh"
%include "c-interface-sequence.hh"
%include "c-interface-refmac.h"
%include "c-interface-refine.h"
%include "c-interface-generic-objects.h"
%include "cmtz-interface.hh"
%include "manipulation-modes.hh"
%include "network-get.hh"
%include "rotamer-search-modes.hh"
%include "lbg-interface.hh"
%include "sdf-interface.hh"
%include "geometry/residue-and-atom-specs.hh" // for atom_spec_t
%include "probe-clash-score.hh"
%include "coot-version.hh"
%include "get-monomer.hh"
%include "globularize.hh"
%include "curlew.hh"
%include "validation.hh"
%include "generic-display-objects-c.h"
%include "pythonic-cfc.hh"
%include "rsr-functions.hh"
%include "cc-interface-user-defined-atom-colours.hh"
%include "cc-interface-selections.hh"
void dynamic_validation_internal(int imol, int imol_map);
%include "../coords/phenix-geo.hh"
%include "curl-utils.hh"
%include "M2T-interface.hh"
%include "cc-interface-alignment.hh"
%include "cc-interface-graphics.hh"
%include "cfc-2025.hh"
%include "nef.hh"

// # ignore some functions with c++ objects
%ignore rigid_body_fit_with_residue_range();
