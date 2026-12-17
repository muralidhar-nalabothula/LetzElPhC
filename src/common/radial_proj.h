#pragma once
#include <mpi.h>
#include <stdbool.h>

#include "common/dtypes.h"
#include "elphC.h"

enum Radial_proj_kind parse_radial_proj_key(const char* key);

ELPH_float sph_bes_l(int l, ELPH_float x);

ELPH_float Ylm_qe(int l, int im_qe, const ELPH_float* vec);

void create_radial_proj_table(const char* key, const struct WFC* wfcs,
                              const struct Lattice* lattice,
                              struct Pseudo* pseudo, bool active_only,
                              const struct ELPH_MPI_Comms* Comm);

ELPH_float eval_radial_proj(const struct Radial_proj_table* table, ND_int itype,
                            ND_int ichan, ELPH_float q_bohr);

void compute_radial_proj_pw(const char* key, const struct Pseudo* pseudo,
                            const ELPH_float* kplusG_cart, ND_int npw,
                            const ELPH_float* atom_pos, ND_int itype,
                            ND_int ichan, bool include_il_phase,
                            bool qe_ylm_order, bool conj_proj, bool with_deriv,
                            ELPH_cmplx* proj_G);

void compute_hubbard_atomic_proj_pw(const struct Pseudo* pseudo,
                                    const ELPH_float* kplusG_cart, ND_int npw,
                                    const ELPH_float* atom_pos, ND_int itype,
                                    bool conj_proj, bool with_deriv,
                                    ELPH_cmplx* proj_G);
