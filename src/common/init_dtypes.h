#pragma once
#include "dtypes.h"
#include "elphC.h"

void init_lattice_type(struct Lattice* lattice);
void init_phonon_type(struct Phonon* phonon);
void init_Vloc_table_type(struct Vloc_table* vloc_tab);
void init_Radial_proj_set_type(struct Radial_proj_set* proj_set);
void init_Radial_proj_table_type(struct Radial_proj_table* proj_tab);
void init_Hubbard_type(struct Hubbard* hubbard);
void init_local_pseudo_type(struct local_pseudo* lpseudo);
void init_Pseudo_type(struct Pseudo* pseudo);
void init_wfc_type(struct WFC* wfc);
