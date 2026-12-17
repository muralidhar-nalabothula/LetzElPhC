#pragma once
#include <stdbool.h>

#include "common/dtypes.h"
#include "elphC.h"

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
