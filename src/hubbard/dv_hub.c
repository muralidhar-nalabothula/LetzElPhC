#include <complex.h>
#include <limits.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "common/ELPH_timers.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/numerical_func.h"
#include "elphC.h"
#include "hubbard.h"
#include "wfc/wfc.h"

static void extract_band_component(const ELPH_cmplx* bandbuffer, const int nlm,
                                   const int comp, const ND_int is,
                                   const ND_int nspin, const ND_int nbnds,
                                   ELPH_cmplx* out)
{
    const ND_int spin_nbnds = nspin * nbnds;
    const ND_int is_offset = is * nbnds;
    for (int im = 0; im < nlm; ++im)
    {
        const ELPH_cmplx* src =
            bandbuffer + ((size_t)im * 4 + comp) * spin_nbnds + is_offset;
        memcpy(out + (size_t)im * nbnds, src,
               (size_t)nbnds * sizeof(ELPH_cmplx));
    }
}

static void contract_orbital_matrix(const ELPH_cmplx* mat_nlm,
                                    const ELPH_cmplx* A_nlm_nbnd,
                                    const ELPH_cmplx* B_nlm_nbnd, const int nlm,
                                    const ND_int nbnds,
                                    ELPH_cmplx* tmp_nlm_nbnd,
                                    ELPH_cmplx* out_nbnd_nbnd)
{
    // Accumulates out[b1, b2] += sum_{m1, m2} mat[m1, m2] * B[m2, b1] * A[m1,
    // b2]
    matmul_cmplx('N', 'N', mat_nlm, B_nlm_nbnd, tmp_nlm_nbnd, 1.0, 0.0, nlm,
                 nbnds, nbnds, nlm, nbnds, nlm);
    matmul_cmplx('T', 'N', tmp_nlm_nbnd, A_nlm_nbnd, out_nbnd_nbnd, 1.0, 1.0,
                 nbnds, nbnds, nbnds, nbnds, nbnds, nlm);
}

void add_elphHubbard(struct WFC* wfcs, struct Lattice* lattice,
                     struct Pseudo* pseudo, const int ikq, const int ik,
                     const int kqsym, const int ksym, const ELPH_cmplx* eigVec,
                     const ELPH_cmplx* dnsbare_cart,
                     const ELPH_cmplx* dnsscf_mode, const bool include_scf,
                     ELPH_cmplx* elph_kq_mn, const struct ELPH_MPI_Comms* Comm)
{
    /**
     * @brief Add the DFT+U Hubbard derivative (bare + optional SCF) to
     * elph_kq_mn[nu, is, b1(k), b2(k+q)] for a single (k+q, k) pair.
     */
    const struct Hubbard* hub = pseudo->hubbard;
    if (!hub || !hub->is_hubbard)
    {
        return;
    }

    if (lattice->nspinor != 1)
    {
        error_msg(
            "DFT+U Hubbard electron-phonon supports only collinear "
            "(nspinor == 1) calculations.");
    }

    ELPH_start_clock("Hubbard dV");

    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int nmodes = lattice->nmodes;
    const ND_int nbnds = lattice->nbnds;
    const ND_int ldim = hub->ldim;
    const int* atom_type = lattice->atom_type;

    const ND_int npwK = wfcs[ikq].npw_loc;
    const ND_int npwKp = wfcs[ik].npw_loc;
    const ELPH_float* Kvec = lattice->kpt_iredBZ + 3 * ikq;
    const ELPH_float* Kpvec = lattice->kpt_iredBZ + 3 * ik;

    const ELPH_float* SymK = lattice->syms[kqsym].Rmat;
    const ELPH_float* tauK = lattice->syms[kqsym].tau;
    const bool timerevK = lattice->syms[kqsym].time_rev;

    const ELPH_float* SymKp = lattice->syms[ksym].Rmat;
    const ELPH_float* tauKp = lattice->syms[ksym].tau;
    const bool timerevKp = lattice->syms[ksym].time_rev;

    ELPH_float* GvecK = malloc(sizeof(ELPH_float) * 3 * npwK);
    CHECK_ALLOC(GvecK);
    ELPH_float* GvecKp = malloc(sizeof(ELPH_float) * 3 * npwKp);
    CHECK_ALLOC(GvecKp);

    for (ND_int ig = 0; ig < npwK; ++ig)
    {
        const ELPH_float* g_in = wfcs[ikq].gvec + 3 * ig;
        ELPH_float tmp_g[3] = {Kvec[0] + g_in[0], Kvec[1] + g_in[1],
                               Kvec[2] + g_in[2]};
        MatVec3f(SymK, tmp_g, false, GvecK + 3 * ig);
    }

    for (ND_int ig = 0; ig < npwKp; ++ig)
    {
        const ELPH_float* g_in = wfcs[ik].gvec + 3 * ig;
        ELPH_float tmp_g[3] = {Kpvec[0] + g_in[0], Kpvec[1] + g_in[1],
                               Kpvec[2] + g_in[2]};
        MatVec3f(SymKp, tmp_g, false, GvecKp + 3 * ig);
    }

    const ND_int wfc_K_len = nspin * nbnds * npwK;
    const ND_int wfc_Kp_len = nspin * nbnds * npwKp;
    ELPH_cmplx* wfc_K = malloc((size_t)wfc_K_len * sizeof(ELPH_cmplx));
    CHECK_ALLOC(wfc_K);
    ELPH_cmplx* wfc_Kp = malloc((size_t)wfc_Kp_len * sizeof(ELPH_cmplx));
    CHECK_ALLOC(wfc_Kp);

    memcpy(wfc_K, wfcs[ikq].wfc, (size_t)wfc_K_len * sizeof(ELPH_cmplx));
    memcpy(wfc_Kp, wfcs[ik].wfc, (size_t)wfc_Kp_len * sizeof(ELPH_cmplx));

    ELPH_float kzero[3] = {0.0, 0.0, 0.0};
    const ND_int nsets = nspin * nbnds;
    for (ND_int iset = 0; iset < nsets; ++iset)
    {
        apply_trans_wfc(tauK, kzero, 1, npwK, GvecK, wfc_K + iset * npwK,
                        false);
        apply_trans_wfc(tauKp, kzero, 1, npwKp, GvecKp, wfc_Kp + iset * npwKp,
                        false);
    }

    const char blasK = timerevK ? 'T' : 'C';
    const char blasKp = timerevKp ? 'C' : 'T';

    ELPH_cmplx* phiK = malloc((size_t)ldim * 4 * npwK * sizeof(ELPH_cmplx));
    CHECK_ALLOC(phiK);
    ELPH_cmplx* phiKp = malloc((size_t)ldim * 4 * npwKp * sizeof(ELPH_cmplx));
    CHECK_ALLOC(phiKp);

    const ND_int bandbuf_len = ldim * 4 * nspin * nbnds;
    ELPH_cmplx* bandbufferK = malloc((size_t)bandbuf_len * sizeof(ELPH_cmplx));
    CHECK_ALLOC(bandbufferK);
    ELPH_cmplx* bandbufferKp = malloc((size_t)bandbuf_len * sizeof(ELPH_cmplx));
    CHECK_ALLOC(bandbufferKp);

    const ND_int elph_stride = nspin * nbnds * nbnds;
    ELPH_cmplx* hub_cart_buf = NULL;
    ELPH_cmplx* A_comp = NULL;
    ELPH_cmplx* B_comp = NULL;
    ELPH_cmplx* M_nlm = NULL;
    ELPH_cmplx* tmp_nlm_nbnd = NULL;

    if (Comm->commK_rank == 0)
    {
        hub_cart_buf = calloc((size_t)nmodes * elph_stride, sizeof(ELPH_cmplx));
        CHECK_ALLOC(hub_cart_buf);
        A_comp = malloc((size_t)4 * ldim * nbnds * sizeof(ELPH_cmplx));
        CHECK_ALLOC(A_comp);
        B_comp = malloc((size_t)4 * ldim * nbnds * sizeof(ELPH_cmplx));
        CHECK_ALLOC(B_comp);
        M_nlm = malloc((size_t)ldim * ldim * sizeof(ELPH_cmplx));
        CHECK_ALLOC(M_nlm);
        tmp_nlm_nbnd = malloc((size_t)ldim * nbnds * sizeof(ELPH_cmplx));
        CHECK_ALLOC(tmp_nlm_nbnd);
    }

    const ND_int nspin_ldim2 = nspin * ldim * ldim;
    const ND_int atom_dns_stride = natom * nspin_ldim2;
    const ND_int max_int_val = ((ND_int)INT_MAX) - 10;

    for (ND_int nah = 0; nah < natom; ++nah)
    {
        const int itype = atom_type[nah];
        if (!hub->species_has_hubbard[itype])
        {
            continue;
        }

        const int l = hub->l[itype];
        const int nlm = 2 * l + 1;
        const int iwfc = hub->upf_wfc_idx[itype];
        const ELPH_float* tau_atom = lattice->atomic_pos + 3 * nah;

        compute_atom_orbital_proj_pw(GvecK, npwK, tau_atom, l,
                                     pseudo->atwfc_table, itype, iwfc, true,
                                     true, false, true, phiK);
        compute_atom_orbital_proj_pw(GvecKp, npwKp, tau_atom, l,
                                     pseudo->atwfc_table, itype, iwfc, true,
                                     true, true, true, phiKp);

        matmul_cmplx('N', blasK, phiK, wfc_K, bandbufferK, 1.0, 0.0, npwK, npwK,
                     nspin * nbnds, 4 * nlm, nspin * nbnds, npwK);
        matmul_cmplx('N', blasKp, phiKp, wfc_Kp, bandbufferKp, 1.0, 0.0, npwKp,
                     npwKp, nspin * nbnds, 4 * nlm, nspin * nbnds, npwKp);

        const ND_int reduce_count = (ND_int)4 * nlm * nspin * nbnds;
        if (reduce_count > max_int_val)
        {
            error_msg("int overflow in MPI_Reduce inside add_elphHubbard");
        }

        int mpi_error = 0;
        if (Comm->commK_rank == 0)
        {
            mpi_error = MPI_Reduce(MPI_IN_PLACE, bandbufferK, (int)reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
            mpi_error =
                MPI_Reduce(MPI_IN_PLACE, bandbufferKp, (int)reduce_count,
                           ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
        }
        else
        {
            mpi_error = MPI_Reduce(bandbufferK, NULL, (int)reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
            mpi_error = MPI_Reduce(bandbufferKp, NULL, (int)reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
        }

        if (Comm->commK_rank == 0)
        {
            const ELPH_float effU = hub->effU[itype];
            const ELPH_float J0 = hub->J0[itype];

            for (ND_int is = 0; is < nspin; ++is)
            {
                const ND_int op_spin = (nspin == 1) ? 0 : (1 - is);
                const ND_int spin_offset = is * nbnds * nbnds;

                for (int comp = 0; comp < 4; ++comp)
                {
                    extract_band_component(bandbufferK, nlm, comp, is, nspin,
                                           nbnds,
                                           A_comp + (size_t)comp * nlm * nbnds);
                    extract_band_component(bandbufferKp, nlm, comp, is, nspin,
                                           nbnds,
                                           B_comp + (size_t)comp * nlm * nbnds);
                }

                const ELPH_cmplx* A0 = A_comp;
                const ELPH_cmplx* B0 = B_comp;

                // 1) Bare projector-derivative term (only for displacement of
                // atom nah).
                const ELPH_float* ns_is =
                    hub->ns + (nah * nspin + is) * ldim * ldim;
                const ELPH_float* ns_op =
                    hub->ns + (nah * nspin + op_spin) * ldim * ldim;
                for (int m1 = 0; m1 < nlm; ++m1)
                {
                    for (int m2 = 0; m2 < nlm; ++m2)
                    {
                        const ELPH_float diag = (m1 == m2) ? 0.5 : 0.0;
                        M_nlm[m1 * nlm + m2] =
                            effU * (diag - ns_is[m1 * ldim + m2]) +
                            J0 * ns_op[m1 * ldim + m2];
                    }
                }

                for (int jcart = 0; jcart < 3; ++jcart)
                {
                    const ELPH_cmplx* Aj =
                        A_comp + (size_t)(jcart + 1) * nlm * nbnds;
                    const ELPH_cmplx* Bj =
                        B_comp + (size_t)(jcart + 1) * nlm * nbnds;
                    ELPH_cmplx* out_cart = hub_cart_buf +
                                           (nah * 3 + jcart) * elph_stride +
                                           spin_offset;

                    contract_orbital_matrix(M_nlm, Aj, B0, nlm, nbnds,
                                            tmp_nlm_nbnd, out_cart);
                    contract_orbital_matrix(M_nlm, A0, Bj, nlm, nbnds,
                                            tmp_nlm_nbnd, out_cart);
                }

                // 2) Bare occupation-response term (-effU * dnsbare + J0 *
                // dnsbare_op) for all Cartesian modes.
                if (dnsbare_cart != NULL)
                {
                    for (ND_int icart_mode = 0; icart_mode < nmodes;
                         ++icart_mode)
                    {
                        const ELPH_cmplx* d_is =
                            dnsbare_cart + icart_mode * atom_dns_stride +
                            (nah * nspin + is) * ldim * ldim;
                        const ELPH_cmplx* d_op =
                            dnsbare_cart + icart_mode * atom_dns_stride +
                            (nah * nspin + op_spin) * ldim * ldim;

                        for (int m1 = 0; m1 < nlm; ++m1)
                        {
                            for (int m2 = 0; m2 < nlm; ++m2)
                            {
                                M_nlm[m1 * nlm + m2] =
                                    -effU * d_is[m1 * ldim + m2] +
                                    J0 * d_op[m1 * ldim + m2];
                            }
                        }

                        ELPH_cmplx* out_cart = hub_cart_buf +
                                               icart_mode * elph_stride +
                                               spin_offset;
                        contract_orbital_matrix(M_nlm, A0, B0, nlm, nbnds,
                                                tmp_nlm_nbnd, out_cart);
                    }
                }

                // 3) SCF occupation-response term (-effU * dnsscf + J0 *
                // dnsscf_op) already in mode basis.
                if (include_scf && dnsscf_mode != NULL)
                {
                    for (ND_int nu = 0; nu < nmodes; ++nu)
                    {
                        const ELPH_cmplx* s_is =
                            dnsscf_mode + nu * atom_dns_stride +
                            (nah * nspin + is) * ldim * ldim;
                        const ELPH_cmplx* s_op =
                            dnsscf_mode + nu * atom_dns_stride +
                            (nah * nspin + op_spin) * ldim * ldim;

                        for (int m1 = 0; m1 < nlm; ++m1)
                        {
                            for (int m2 = 0; m2 < nlm; ++m2)
                            {
                                M_nlm[m1 * nlm + m2] =
                                    -effU * s_is[m1 * ldim + m2] +
                                    J0 * s_op[m1 * ldim + m2];
                            }
                        }

                        ELPH_cmplx* out_mode =
                            elph_kq_mn + nu * elph_stride + spin_offset;
                        contract_orbital_matrix(M_nlm, A0, B0, nlm, nbnds,
                                                tmp_nlm_nbnd, out_mode);
                    }
                }
            }
        }
    }

    if (Comm->commK_rank == 0)
    {
        matmul_cmplx('N', 'N', eigVec, hub_cart_buf, elph_kq_mn, 1.0, 1.0,
                     nmodes, elph_stride, elph_stride, nmodes, elph_stride,
                     nmodes);
        free(tmp_nlm_nbnd);
        free(M_nlm);
        free(B_comp);
        free(A_comp);
        free(hub_cart_buf);
    }

    int mpi_error = MPI_Barrier(Comm->commK);
    MPI_error_msg(mpi_error);

    free(bandbufferKp);
    free(bandbufferK);
    free(phiKp);
    free(phiK);
    free(wfc_Kp);
    free(wfc_K);
    free(GvecKp);
    free(GvecK);

    ELPH_stop_clock("Hubbard dV");
}
