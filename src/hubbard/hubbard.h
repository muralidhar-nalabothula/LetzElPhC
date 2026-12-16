#pragma once
#include <mpi.h>
#include <stdbool.h>

#include "common/dtypes.h"
#include "elphC.h"

ELPH_float sph_bes_l(int l, ELPH_float x);

ELPH_float Ylm_qe(int l, int im_qe, const ELPH_float* vec);

void create_atwfc_table(const struct WFC* wfcs, const struct Lattice* lattice,
                        struct Pseudo* pseudo, bool hubbard_only,
                        const struct ELPH_MPI_Comms* Comm);

ELPH_float eval_atwfc_radial(const struct Atwfc_table* table, ND_int itype,
                             ND_int iwfc, ELPH_float q_bohr);

void compute_atom_orbital_proj_pw(const ELPH_float* kplusG_cart, ND_int npw,
                                  const ELPH_float* atom_pos, int l,
                                  const struct Atwfc_table* table, ND_int itype,
                                  ND_int iwfc, bool include_il_phase,
                                  bool qe_ylm_order, bool conj_proj,
                                  bool with_deriv, ELPH_cmplx* phi_G);

void symmetrize_dnsbare_qe(const ELPH_float* qpt_crys,
                           const struct Lattice* lattice,
                           const struct Phonon* phonon,
                           const struct Pseudo* pseudo,
                           ELPH_cmplx* dnsbare_cart);

void add_elphHubbard(struct WFC* wfcs, struct Lattice* lattice,
                     struct Pseudo* pseudo, int ikq, int ik, int kqsym,
                     int ksym, const ELPH_cmplx* eigVec,
                     const ELPH_cmplx* dnsbare_cart,
                     const ELPH_cmplx* dnsscf_mode, bool include_scf,
                     ELPH_cmplx* elph_kq_mn, const struct ELPH_MPI_Comms* Comm);
