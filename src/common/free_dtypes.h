#pragma once
#include "dtypes.h"
#include "elphC.h"

void free_lattice_type(struct Lattice* lattice);
void free_phonon_type(struct Phonon* phonon);
void free_Vloc_table_type(struct Vloc_table* vloc_tab);
void free_Radial_proj_set_type(struct Radial_proj_set* proj_set);
void free_Radial_proj_table_type(struct Radial_proj_table* proj_tab);
void free_Hubbard_type(struct Hubbard* hubbard);
void free_local_pseudo_type(struct local_pseudo* lpseudo);
void free_Pseudo_type(struct Pseudo* pseudo);
void free_wfc_type(struct WFC* wfc);
