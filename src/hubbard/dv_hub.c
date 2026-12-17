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
#include "common/radial_proj.h"
#include "elphC.h"
#include "hubbard.h"
#include "wfc/wfc.h"

static void extract_band_component(const ELPH_cmplx* bandbuffer,
                                   const ND_int nlm, const ND_int comp,
                                   const ND_int is, const ND_int nspin,
                                   const ND_int nspinor, const ND_int nbnds,
                                   ELPH_cmplx* out)
{
    const ND_int ncols = nspin * nbnds * nspinor;
    const ND_int spin_offset = is * nbnds * nspinor;
    for (ND_int isp = 0; isp < nspinor; ++isp)
    {
        for (ND_int im = 0; im < nlm; ++im)
        {
            const ELPH_cmplx* src =
                bandbuffer + (im * 4 + comp) * ncols + spin_offset + isp;
            ELPH_cmplx* dst = out + (isp * nlm + im) * nbnds;
            for (ND_int ib = 0; ib < nbnds; ++ib)
            {
                dst[ib] = src[ib * nspinor];
            }
        }
    }
}

static void build_hubbard_dv_matrix(const ELPH_cmplx* dns_atom_base,
                                    const ND_int is, const ND_int op_spin,
                                    const ND_int nspinor,
                                    const ND_int nspin_hub, const ND_int nlm,
                                    const ND_int ldim, const ELPH_float effU,
                                    const ELPH_float J0, ELPH_cmplx* m_mat)
{
    if (nspinor == 1)
    {
        const ELPH_cmplx* d_is = dns_atom_base + is * ldim * ldim;
        const ELPH_cmplx* d_op = dns_atom_base + op_spin * ldim * ldim;

        for (ND_int m1 = 0; m1 < nlm; ++m1)
        {
            for (ND_int m2 = 0; m2 < nlm; ++m2)
            {
                m_mat[m1 * nlm + m2] =
                    -effU * d_is[m2 * ldim + m1] + J0 * d_op[m2 * ldim + m1];
            }
        }
        return;
    }

    const ND_int nlm_spin = nspinor * nlm;
    for (ND_int s1 = 0; s1 < 2; ++s1)
    {
        for (ND_int s2 = 0; s2 < 2; ++s2)
        {
            const ND_int is_ns = 2 * s2 + s1;
            const ELPH_cmplx* d_sub =
                dns_atom_base + (is_ns % nspin_hub) * ldim * ldim;
            for (ND_int m1 = 0; m1 < nlm; ++m1)
            {
                const ND_int row = s1 * nlm + m1;
                for (ND_int m2 = 0; m2 < nlm; ++m2)
                {
                    const ND_int col = s2 * nlm + m2;
                    m_mat[row * nlm_spin + col] = -effU * d_sub[m2 * ldim + m1];
                }
            }
        }
    }
}

static void build_hubbard_v_matrix(const ELPH_cmplx* ns_atom_base,
                                   const ND_int is, const ND_int op_spin,
                                   const ND_int nspinor, const ND_int nspin_hub,
                                   const ND_int nlm, const ND_int ldim,
                                   const ELPH_float effU, const ELPH_float J0,
                                   ELPH_cmplx* m_mat)
{
    if (nspinor == 1)
    {
        const ELPH_cmplx* ns_is = ns_atom_base + is * ldim * ldim;
        const ELPH_cmplx* ns_op = ns_atom_base + op_spin * ldim * ldim;

        for (ND_int m1 = 0; m1 < nlm; ++m1)
        {
            for (ND_int m2 = 0; m2 < nlm; ++m2)
            {
                const ELPH_float diag = (m1 == m2) ? 0.5 : 0.0;
                m_mat[m1 * nlm + m2] = effU * (diag - ns_is[m2 * ldim + m1]) +
                                       J0 * ns_op[m2 * ldim + m1];
            }
        }
        return;
    }

    const ND_int nlm_spin = nspinor * nlm;
    for (ND_int s1 = 0; s1 < 2; ++s1)
    {
        for (ND_int s2 = 0; s2 < 2; ++s2)
        {
            const ND_int is_ns = 2 * s2 + s1;
            const ELPH_cmplx* ns_sub =
                ns_atom_base + (is_ns % nspin_hub) * ldim * ldim;
            for (ND_int m1 = 0; m1 < nlm; ++m1)
            {
                const ND_int row = s1 * nlm + m1;
                for (ND_int m2 = 0; m2 < nlm; ++m2)
                {
                    const ND_int col = s2 * nlm + m2;
                    const ELPH_float diag = (s1 == s2 && m1 == m2) ? 0.5 : 0.0;
                    m_mat[row * nlm_spin + col] =
                        effU * (diag - ns_sub[m2 * ldim + m1]);
                }
            }
        }
    }
}

static void contract_orbital_matrix(const ELPH_cmplx* mat_nlm,
                                    const ELPH_cmplx* A_nlm_nbnd,
                                    const ELPH_cmplx* B_nlm_nbnd,
                                    const ND_int nlm_spin, const ND_int nbnds,
                                    ELPH_cmplx* tmp_nlm_nbnd,
                                    ELPH_cmplx* out_nbnd_nbnd)
{
    // Accumulates out[b1, b2] += sum_{r, c} mat[r, c] * B[c, b1] * A[r, b2]
    matmul_cmplx('N', 'N', mat_nlm, B_nlm_nbnd, tmp_nlm_nbnd, 1.0, 0.0,
                 nlm_spin, nbnds, nbnds, nlm_spin, nbnds, nlm_spin);
    matmul_cmplx('T', 'N', tmp_nlm_nbnd, A_nlm_nbnd, out_nbnd_nbnd, 1.0, 1.0,
                 nbnds, nbnds, nbnds, nbnds, nbnds, nlm_spin);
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

    ELPH_start_clock("Hubbard dV");

    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int nspinor = lattice->nspinor;
    const ND_int nspin_hub = hub->nspin_hub;
    const ND_int nmodes = lattice->nmodes;
    const ND_int nbnds = lattice->nbnds;
    const ND_int ldim = hub->ldim;
    const ND_int ldim_spin = nspinor * ldim;
    const int* atom_type = lattice->atom_type;

    const ND_int npwK = wfcs[ikq].npw_loc;
    const ND_int npwKp = wfcs[ik].npw_loc;
    const ND_int ikq_idx = ikq;
    const ND_int ik_idx = ik;
    const ELPH_float* Kvec = lattice->kpt_iredBZ + 3 * ikq_idx;
    const ELPH_float* Kpvec = lattice->kpt_iredBZ + 3 * ik_idx;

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

    const ND_int nsets = nspin * nbnds;
    const ND_int ncols = nsets * nspinor;
    const ND_int wfc_K_len = ncols * npwK;
    const ND_int wfc_Kp_len = ncols * npwKp;
    ELPH_cmplx* wfc_K = malloc(sizeof(ELPH_cmplx) * wfc_K_len);
    CHECK_ALLOC(wfc_K);
    ELPH_cmplx* wfc_Kp = malloc(sizeof(ELPH_cmplx) * wfc_Kp_len);
    CHECK_ALLOC(wfc_Kp);

    memcpy(wfc_K, wfcs[ikq].wfc, sizeof(ELPH_cmplx) * wfc_K_len);
    memcpy(wfc_Kp, wfcs[ik].wfc, sizeof(ELPH_cmplx) * wfc_Kp_len);

    ELPH_cmplx su2K[4] = {1, 0, 0, 1};
    ELPH_cmplx su2Kp[4] = {1, 0, 0, 1};
    SU2mat(SymK, nspinor, false, timerevK, su2K);
    SU2mat(SymKp, nspinor, false, timerevKp, su2Kp);

    ELPH_float kzero[3] = {0.0, 0.0, 0.0};
    for (ND_int iset = 0; iset < nsets; ++iset)
    {
        ELPH_cmplx* tmpK = wfc_K + iset * nspinor * npwK;
        su2rotate(nspinor, npwK, 1, su2K, tmpK);
        apply_trans_wfc(tauK, kzero, nspinor, npwK, GvecK, tmpK, false);

        ELPH_cmplx* tmpKp = wfc_Kp + iset * nspinor * npwKp;
        su2rotate(nspinor, npwKp, 1, su2Kp, tmpKp);
        apply_trans_wfc(tauKp, kzero, nspinor, npwKp, GvecKp, tmpKp, false);
    }

    const char blasK = timerevK ? 'T' : 'C';
    const char blasKp = timerevKp ? 'C' : 'T';

    ELPH_cmplx* phiK = malloc(sizeof(ELPH_cmplx) * ldim * 4 * npwK);
    CHECK_ALLOC(phiK);
    ELPH_cmplx* phiKp = malloc(sizeof(ELPH_cmplx) * ldim * 4 * npwKp);
    CHECK_ALLOC(phiKp);

    const ND_int bandbuf_len = ldim * 4 * ncols;
    ELPH_cmplx* bandbufferK = malloc(sizeof(ELPH_cmplx) * bandbuf_len);
    CHECK_ALLOC(bandbufferK);
    ELPH_cmplx* bandbufferKp = malloc(sizeof(ELPH_cmplx) * bandbuf_len);
    CHECK_ALLOC(bandbufferKp);

    const ND_int elph_stride = nspin * nbnds * nbnds;
    ELPH_cmplx* hub_cart_buf = NULL;
    ELPH_cmplx* A_comp = NULL;
    ELPH_cmplx* B_comp = NULL;
    ELPH_cmplx* M_nlm = NULL;
    ELPH_cmplx* tmp_nlm_nbnd = NULL;

    if (Comm->commK_rank == 0)
    {
        hub_cart_buf = calloc(nmodes * elph_stride, sizeof(ELPH_cmplx));
        CHECK_ALLOC(hub_cart_buf);
        A_comp = malloc(sizeof(ELPH_cmplx) * 4 * ldim_spin * nbnds);
        CHECK_ALLOC(A_comp);
        B_comp = malloc(sizeof(ELPH_cmplx) * 4 * ldim_spin * nbnds);
        CHECK_ALLOC(B_comp);
        M_nlm = malloc(sizeof(ELPH_cmplx) * ldim_spin * ldim_spin);
        CHECK_ALLOC(M_nlm);
        tmp_nlm_nbnd = malloc(sizeof(ELPH_cmplx) * ldim_spin * nbnds);
        CHECK_ALLOC(tmp_nlm_nbnd);
    }

    const ND_int nspin_ldim2 = nspin_hub * ldim * ldim;
    const ND_int atom_dns_stride = natom * nspin_ldim2;

    for (ND_int nah = 0; nah < natom; ++nah)
    {
        const int itype = atom_type[nah];
        if (!hub->species_has_hubbard[itype])
        {
            continue;
        }

        const int l = hub->l[itype];
        const ND_int nlm = 2 * l + 1;
        const ND_int nlm_spin = nspinor * nlm;
        const ELPH_float* tau_atom = lattice->atomic_pos + 3 * nah;

        compute_hubbard_atomic_proj_pw(pseudo, GvecK, npwK, tau_atom, itype,
                                       false, true, phiK);
        compute_hubbard_atomic_proj_pw(pseudo, GvecKp, npwKp, tau_atom, itype,
                                       true, true, phiKp);

        matmul_cmplx('N', blasK, phiK, wfc_K, bandbufferK, 1.0, 0.0, npwK, npwK,
                     ncols, 4 * nlm, ncols, npwK);
        matmul_cmplx('N', blasKp, phiKp, wfc_Kp, bandbufferKp, 1.0, 0.0, npwKp,
                     npwKp, ncols, 4 * nlm, ncols, npwKp);

        const ND_int reduce_count = 4 * nlm * ncols;
        CHECK_OVERFLOW_ERROR(reduce_count, INT_MAX - 10);

        int mpi_error = 0;
        if (Comm->commK_rank == 0)
        {
            mpi_error = MPI_Reduce(MPI_IN_PLACE, bandbufferK, reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
            mpi_error = MPI_Reduce(MPI_IN_PLACE, bandbufferKp, reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
        }
        else
        {
            mpi_error = MPI_Reduce(bandbufferK, NULL, reduce_count,
                                   ELPH_MPI_cmplx, MPI_SUM, 0, Comm->commK);
            MPI_error_msg(mpi_error);
            mpi_error = MPI_Reduce(bandbufferKp, NULL, reduce_count,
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

                for (ND_int comp = 0; comp < 4; ++comp)
                {
                    extract_band_component(bandbufferK, nlm, comp, is, nspin,
                                           nspinor, nbnds,
                                           A_comp + comp * nlm_spin * nbnds);
                    extract_band_component(bandbufferKp, nlm, comp, is, nspin,
                                           nspinor, nbnds,
                                           B_comp + comp * nlm_spin * nbnds);
                }

                const ELPH_cmplx* A0 = A_comp;
                const ELPH_cmplx* B0 = B_comp;

                // 1) Bare projector-derivative term (only for displacement of
                // atom nah).
                build_hubbard_v_matrix(hub->ns + nah * nspin_ldim2, is, op_spin,
                                       nspinor, nspin_hub, nlm, ldim, effU, J0,
                                       M_nlm);

                for (ND_int jcart = 0; jcart < 3; ++jcart)
                {
                    const ELPH_cmplx* Aj =
                        A_comp + (jcart + 1) * nlm_spin * nbnds;
                    const ELPH_cmplx* Bj =
                        B_comp + (jcart + 1) * nlm_spin * nbnds;
                    ELPH_cmplx* out_cart = hub_cart_buf +
                                           (nah * 3 + jcart) * elph_stride +
                                           spin_offset;

                    contract_orbital_matrix(M_nlm, Aj, B0, nlm_spin, nbnds,
                                            tmp_nlm_nbnd, out_cart);
                    contract_orbital_matrix(M_nlm, A0, Bj, nlm_spin, nbnds,
                                            tmp_nlm_nbnd, out_cart);
                }

                // 2) Bare occupation-response term (-effU * dnsbare + J0 *
                // dnsbare_op) for all Cartesian modes.
                if (dnsbare_cart != NULL)
                {
                    for (ND_int icart_mode = 0; icart_mode < nmodes;
                         ++icart_mode)
                    {
                        const ELPH_cmplx* dnsb_atom =
                            dnsbare_cart + icart_mode * atom_dns_stride +
                            nah * nspin_ldim2;
                        build_hubbard_dv_matrix(dnsb_atom, is, op_spin, nspinor,
                                                nspin_hub, nlm, ldim, effU, J0,
                                                M_nlm);

                        ELPH_cmplx* out_cart = hub_cart_buf +
                                               icart_mode * elph_stride +
                                               spin_offset;
                        contract_orbital_matrix(M_nlm, A0, B0, nlm_spin, nbnds,
                                                tmp_nlm_nbnd, out_cart);
                    }
                }

                // 3) SCF occupation-response term (-effU * dnsscf + J0 *
                // dnsscf_op) already in mode basis.
                if (include_scf && dnsscf_mode != NULL)
                {
                    for (ND_int nu = 0; nu < nmodes; ++nu)
                    {
                        const ELPH_cmplx* dnss_atom = dnsscf_mode +
                                                      nu * atom_dns_stride +
                                                      nah * nspin_ldim2;
                        build_hubbard_dv_matrix(dnss_atom, is, op_spin, nspinor,
                                                nspin_hub, nlm, ldim, effU, J0,
                                                M_nlm);

                        ELPH_cmplx* out_mode =
                            elph_kq_mn + nu * elph_stride + spin_offset;
                        contract_orbital_matrix(M_nlm, A0, B0, nlm_spin, nbnds,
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
