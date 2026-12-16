#include <complex.h>
#include <math.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "common/ELPH_timers.h"
#include "common/constants.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/numerical_func.h"
#include "common/parallel.h"
#include "elphC.h"
#include "hubbard.h"

static ELPH_cmplx phase_i_pow(int l)
{
    int rem = l % 4;
    if (rem < 0)
    {
        rem += 4;
    }
    if (rem == 0)
    {
        return 1.0;
    }
    if (rem == 1)
    {
        return I;
    }
    if (rem == 2)
    {
        return -1.0;
    }
    return -I;
}

ELPH_float sph_bes_l(const int l, const ELPH_float x)
{
    /**
     * @brief Evaluate the spherical Bessel function j_l(x) for l >= 0, x >= 0.
     *
     * Uses power series for tiny x, upward recurrence from j_0/j_1 when
     * x > l + 2, and Miller's downward recurrence otherwise to avoid upward
     * cancellation errors.
     */
    if (l < 0)
    {
        error_msg("Invalid angular momentum l < 0 in sph_bes_l");
    }

    const ELPH_float ax = fabs(x);
    if (ax < (ELPH_float)1e-10)
    {
        if (l == 0)
        {
            return (ELPH_float)1.0 - (ax * ax) / (ELPH_float)6.0;
        }
        return 0.0;
    }

    if (l == 0)
    {
        return sin(ax) / ax;
    }
    if (l == 1)
    {
        if (ax < (ELPH_float)0.05)
        {
            const ELPH_float x2 = ax * ax;
            return (ax / (ELPH_float)3.0) *
                   ((ELPH_float)1.0 - x2 / (ELPH_float)10.0 +
                    (x2 * x2) / (ELPH_float)280.0);
        }
        return (sin(ax) / ax - cos(ax)) / ax;
    }

    if (ax < (ELPH_float)0.05)
    {
        // Power series: x^l / (2l+1)!! * sum_k (-x^2/2)^k / (k! (2l+2k+1)!! /
        // (2l+1)!!)
        ELPH_float dfact = 1.0;
        ELPH_float xl = 1.0;
        for (int i = 1; i <= l; ++i)
        {
            dfact *= (ELPH_float)(2 * i + 1);
            xl *= ax;
        }
        ELPH_float term = xl / dfact;
        ELPH_float sum = term;
        const ELPH_float mx2_half = (ELPH_float)(-0.5) * ax * ax;
        for (int k = 1; k < 32; ++k)
        {
            term *=
                mx2_half / ((ELPH_float)k * (ELPH_float)(2 * l + 2 * k + 1));
            sum += term;
            if (fabs(term) <= (ELPH_float)1e-16 * fabs(sum))
            {
                break;
            }
        }
        return (x < 0.0 && (l % 2 != 0)) ? -sum : sum;
    }

    if (ax > (ELPH_float)l + (ELPH_float)2.0)
    {
        ELPH_float jm1 = sin(ax) / ax;
        ELPH_float j0 = (jm1 - cos(ax)) / ax;
        ELPH_float j1 = 0.0;
        for (int n = 1; n < l; ++n)
        {
            j1 = ((ELPH_float)(2 * n + 1) / ax) * j0 - jm1;
            jm1 = j0;
            j0 = j1;
        }
        return (x < 0.0 && (l % 2 != 0)) ? -j0 : j0;
    }

    // Miller's downward recurrence when 0.05 <= ax <= l + 2.0
    const int m_start = l + 32 + (int)ceil(2.0 * (double)ax);
    ELPH_float jp1 = 0.0;
    ELPH_float jn = 1.0e-30;
    ELPH_float jl_unnorm = 0.0;
    ELPH_float f1_unnorm = 0.0;

    for (int n = m_start; n >= 1; --n)
    {
        ELPH_float jm1 = ((ELPH_float)(2 * n + 1) / ax) * jn - jp1;
        if (n == l + 1)
        {
            jl_unnorm = jm1;
        }
        if (n == 2)
        {
            f1_unnorm = jm1;
        }
        jp1 = jn;
        jn = jm1;
        if (fabs(jn) > (ELPH_float)1e20)
        {
            const ELPH_float scale = 1.0e-20;
            jn *= scale;
            jp1 *= scale;
            jl_unnorm *= scale;
            f1_unnorm *= scale;
        }
    }

    const ELPH_float f0_unnorm = jn;
    const ELPH_float j0_exact = sin(ax) / ax;
    const ELPH_float j1_exact = (j0_exact - cos(ax)) / ax;
    ELPH_float norm = 0.0;
    if (fabs(f0_unnorm) >= fabs(f1_unnorm))
    {
        norm = j0_exact / f0_unnorm;
    }
    else
    {
        norm = j1_exact / f1_unnorm;
    }
    const ELPH_float res = jl_unnorm * norm;
    return (x < 0.0 && (l % 2 != 0)) ? -res : res;
}

ELPH_float Ylm_qe(const int l, const int im_qe, const ELPH_float* vec)
{
    /**
     * @brief Evaluate real spherical harmonics in QE upflib/ylmr2 ordering
     * and Condon-Shortley phase convention.
     *
     * QE orders m as [0, +1c, -1s, +2c, -2s, ...], with (-1)^m relative to
     * LetzElPhC's Blanco Ylm(l, m, vec).
     */
    if (l < 0 || im_qe < 0 || im_qe > 2 * l)
    {
        error_msg("Invalid (l, im_qe) index in Ylm_qe");
    }

    ELPH_float vec_tmp[3] = {vec[0], vec[1], vec[2]};
    if (im_qe == 0)
    {
        return Ylm(l, 0, vec_tmp);
    }

    const int am = (im_qe + 1) / 2;
    const int m = (im_qe % 2 == 1) ? am : -am;
    const ELPH_float cs_sign =
        (am % 2 == 1) ? (ELPH_float)(-1.0) : (ELPH_float)1.0;
    return cs_sign * Ylm(l, m, vec_tmp);
}

void create_atwfc_table(const struct WFC* wfcs, const struct Lattice* lattice,
                        struct Pseudo* pseudo, const bool hubbard_only,
                        const struct ELPH_MPI_Comms* Comm)
{
    /**
     * @brief Tabulate and spline-fit radial Fourier transforms F_{it,iw}(q) of
     * atomic pseudo-wavefunctions chi(r) on a uniform Bohr^-1 grid.
     *
     * F_l(q) = (4*pi / sqrt(Omega)) * \int_0^\infty r * chi(r) * j_l(q * r) dr,
     * matching Yambo p2y and QE upflib/atwfc_mod units/factors.
     */
    ELPH_start_clock("Atwfc table");

    const struct Hubbard* hub = pseudo->hubbard;
    struct Atwfc_table* tab = pseudo->atwfc_table;

    if (hubbard_only && !hub->is_hubbard)
    {
        ELPH_stop_clock("Atwfc table");
        return;
    }

    const ND_int ntype = pseudo->ntype;
    const struct local_pseudo* loc_pseudo = pseudo->loc_pseudo;
    ND_int nwfc_max = 0;
    ND_int ngrid_max = 0;
    for (ND_int it = 0; it < ntype; ++it)
    {
        if (loc_pseudo[it].nwfc > nwfc_max)
        {
            nwfc_max = loc_pseudo[it].nwfc;
        }
        if (loc_pseudo[it].ngrid > ngrid_max)
        {
            ngrid_max = loc_pseudo[it].ngrid;
        }
    }

    if (nwfc_max == 0 || ngrid_max == 0)
    {
        ELPH_stop_clock("Atwfc table");
        return;
    }

    // Find global max |k+G| in Bohr^-1 across all iBZ k-points and G-vectors.
    // Symmetry rotations are orthogonal in Cartesian coordinates, so rotated
    // |S(k+G)| equals |k+G|.
    ELPH_float qmax_loc = 0.0;
    for (ND_int ik = 0; ik < lattice->nkpts_iBZ; ++ik)
    {
        const ELPH_float* kvec = lattice->kpt_iredBZ + 3 * ik;
        const struct WFC* wfc_ik = wfcs + ik;
        for (ND_int ig = 0; ig < wfc_ik->npw_loc; ++ig)
        {
            const ELPH_float* gvec = wfc_ik->gvec + 3 * ig;
            const ELPH_float qx = kvec[0] + gvec[0];
            const ELPH_float qy = kvec[1] + gvec[1];
            const ELPH_float qz = kvec[2] + gvec[2];
            const ELPH_float qnorm =
                2.0 * ELPH_PI * sqrt(qx * qx + qy * qy + qz * qz);
            if (qnorm > qmax_loc)
            {
                qmax_loc = qnorm;
            }
        }
    }

    ELPH_float qmax_global = 0.0;
    int mpi_error = MPI_Allreduce(&qmax_loc, &qmax_global, 1, ELPH_MPI_float,
                                  MPI_MAX, Comm->commW);
    MPI_error_msg(mpi_error);

    const ELPH_float dq = 0.01;  // Bohr^-1 (matches QE atwfc_mod)
    const ELPH_float qmax_bohr = ceil((double)qmax_global) + 2.0;
    const ND_int npts = (ND_int)ceil((double)(qmax_bohr / dq)) + 1;

    tab->qmax = qmax_bohr;
    tab->dq = dq;
    tab->npts_co = npts;
    tab->ntype = ntype;
    tab->nwfc_max = nwfc_max;

    tab->q_co = malloc(sizeof(ELPH_float) * npts);
    CHECK_ALLOC(tab->q_co);

    tab->fk = calloc((size_t)ntype * nwfc_max * npts, sizeof(ELPH_float));
    CHECK_ALLOC(tab->fk);

    tab->dfk = calloc((size_t)ntype * nwfc_max * npts, sizeof(ELPH_float));
    CHECK_ALLOC(tab->dfk);

    tab->tabulated = calloc((size_t)ntype * nwfc_max, sizeof(bool));
    CHECK_ALLOC(tab->tabulated);

    for (ND_int iq = 0; iq < npts; ++iq)
    {
        tab->q_co[iq] = (ELPH_float)iq * dq;
    }

    ND_int n_shift = 0;
    const int npts_loc = get_mpi_local_size_idx(npts, &n_shift, Comm->commW);

    ELPH_float* aux_r = malloc(sizeof(ELPH_float) * (ngrid_max + npts_loc + 1));
    CHECK_ALLOC(aux_r);
    ELPH_float* fk_loc = aux_r + ngrid_max;

    int* counts_recv = malloc(sizeof(int) * 2 * Comm->commW_size);
    CHECK_ALLOC(counts_recv);
    int* displacements = counts_recv + Comm->commW_size;

    mpi_error = MPI_Allgather(&npts_loc, 1, MPI_INT, counts_recv, 1, MPI_INT,
                              Comm->commW);
    MPI_error_msg(mpi_error);

    int n_shift_int = (int)n_shift;
    mpi_error = MPI_Allgather(&n_shift_int, 1, MPI_INT, displacements, 1,
                              MPI_INT, Comm->commW);
    MPI_error_msg(mpi_error);

    const ELPH_float factor = 4.0 * ELPH_PI / sqrt(lattice->volume);
    ELPH_float* chi_norm = malloc(sizeof(ELPH_float) * (size_t)ngrid_max);
    CHECK_ALLOC(chi_norm);

    for (ND_int it = 0; it < ntype; ++it)
    {
        const struct local_pseudo* loc_t = loc_pseudo + it;
        const ND_int ngrid = loc_t->ngrid;
        const ELPH_float* r_grid = loc_t->r_grid;
        const ELPH_float* rab_grid = loc_t->rab_grid;

        for (ND_int iw = 0; iw < loc_t->nwfc; ++iw)
        {
            if (hubbard_only &&
                (!hub->species_has_hubbard[it] || iw != hub->upf_wfc_idx[it]))
            {
                continue;
            }

            const int l = loc_t->wfc_l[iw];
            const ND_int wfc_ngrid = loc_t->wfc_ngrid[iw];
            const ELPH_float* chi = loc_t->wfc_chi + iw * ngrid;

            // Match QE upflib/upf_auxtools.f90: normalize occupied orbitals on
            // the full UPF mesh when norm deviates from 1.
            ELPH_float norm_inv = 1.0;
            if (loc_t->wfc_occ[iw] >= 0.0 && wfc_ngrid >= 3)
            {
                for (ND_int ir = 0; ir < wfc_ngrid; ++ir)
                {
                    aux_r[ir] = chi[ir] * chi[ir];
                }
                const ELPH_float norm2 = simpson(aux_r, rab_grid, wfc_ngrid);
                if (norm2 > (ELPH_float)1e-16)
                {
                    const ELPH_float norm = sqrt(norm2);
                    if (fabs(norm - (ELPH_float)1.0) > (ELPH_float)1e-6)
                    {
                        norm_inv = (ELPH_float)1.0 / norm;
                    }
                }
            }
            for (ND_int ir = 0; ir < wfc_ngrid; ++ir)
            {
                chi_norm[ir] = chi[ir] * norm_inv;
            }

            // If a fully-relativistic UPF (has_so) is used in collinear
            // (nspinor == 1) DFT+U, QE atomic_wfc_mod j-averages l+-1/2 states.
            if (loc_t->has_so && lattice->nspinor == 1 && l > 0)
            {
                const ELPH_float j1 = loc_t->wfc_j[iw];
                const char* lbl1 = loc_t->wfc_label + iw * 16;
                for (ND_int iw2 = 0; iw2 < loc_t->nwfc; ++iw2)
                {
                    if (iw2 == iw || loc_t->wfc_l[iw2] != l)
                    {
                        continue;
                    }
                    const char* lbl2 = loc_t->wfc_label + iw2 * 16;
                    if (strcmp(lbl1, lbl2) != 0)
                    {
                        continue;
                    }
                    const ELPH_float j2 = loc_t->wfc_j[iw2];
                    const ND_int wfc2_ngrid = loc_t->wfc_ngrid[iw2];
                    if (wfc2_ngrid == wfc_ngrid &&
                        fabs(fabs(j1 - j2) - (ELPH_float)1.0) <
                            (ELPH_float)1e-4)
                    {
                        const ELPH_float* chi2 = loc_t->wfc_chi + iw2 * ngrid;
                        ELPH_float norm2_inv = 1.0;
                        if (loc_t->wfc_occ[iw2] >= 0.0 && wfc2_ngrid >= 3)
                        {
                            for (ND_int ir = 0; ir < wfc2_ngrid; ++ir)
                            {
                                aux_r[ir] = chi2[ir] * chi2[ir];
                            }
                            const ELPH_float n2 =
                                sqrt(simpson(aux_r, rab_grid, wfc2_ngrid));
                            if (n2 > (ELPH_float)1e-8 &&
                                fabs(n2 - (ELPH_float)1.0) > (ELPH_float)1e-6)
                            {
                                norm2_inv = (ELPH_float)1.0 / n2;
                            }
                        }
                        const ELPH_float w1 =
                            (j1 > j2) ? (ELPH_float)(l + 1) : (ELPH_float)l;
                        const ELPH_float w2 =
                            (j1 > j2) ? (ELPH_float)l : (ELPH_float)(l + 1);
                        const ELPH_float denom = (ELPH_float)(2 * l + 1);
                        for (ND_int ir = 0; ir < wfc_ngrid; ++ir)
                        {
                            chi_norm[ir] = (w1 * chi_norm[ir] +
                                            w2 * chi2[ir] * norm2_inv) /
                                           denom;
                        }
                        break;
                    }
                }
            }

            // Match QE Modules/read_pseudo.f90: integrate atomic wfcs up to
            // odd msh where r <= 10.0 Bohr.
            ND_int msh = wfc_ngrid;
            for (ND_int ir = 0; ir < wfc_ngrid; ++ir)
            {
                if (r_grid[ir] > (ELPH_float)10.0)
                {
                    msh = ir + 1;
                    break;
                }
            }
            if (msh > 1)
            {
                msh = 2 * ((msh + 1) / 2) - 1;
                if (msh > wfc_ngrid)
                {
                    msh = 2 * (wfc_ngrid / 2) - 1;
                    if (msh < 1)
                    {
                        msh = wfc_ngrid;
                    }
                }
            }

            for (int iq = 0; iq < npts_loc; ++iq)
            {
                const ELPH_float q = tab->q_co[iq + n_shift];
                for (ND_int ir = 0; ir < msh; ++ir)
                {
                    const ELPH_float r = r_grid[ir];
                    aux_r[ir] = chi_norm[ir] * r * sph_bes_l(l, q * r);
                }
                fk_loc[iq] = factor * simpson(aux_r, rab_grid, msh);
            }

            const size_t offset = ((size_t)it * nwfc_max + (size_t)iw) * npts;
            ELPH_float* fk_full = tab->fk + offset;
            ELPH_float* dfk_full = tab->dfk + offset;

            mpi_error = MPI_Allgatherv(fk_loc, npts_loc, ELPH_MPI_float,
                                       fk_full, counts_recv, displacements,
                                       ELPH_MPI_float, Comm->commW);
            MPI_error_msg(mpi_error);

            prepare_spline(npts, tab->q_co, fk_full, dfk_full);
            tab->tabulated[it * nwfc_max + iw] = true;
        }
    }

    free(chi_norm);
    free(counts_recv);
    free(aux_r);
    ELPH_stop_clock("Atwfc table");
}

ELPH_float eval_atwfc_radial(const struct Atwfc_table* table,
                             const ND_int itype, const ND_int iwfc,
                             const ELPH_float q_bohr)
{
    /**
     * @brief Evaluate splined radial Fourier transform F_{itype,iwfc}(q_bohr).
     */
    if (itype < 0 || itype >= table->ntype || iwfc < 0 ||
        iwfc >= table->nwfc_max ||
        !table->tabulated[itype * table->nwfc_max + iwfc])
    {
        error_msg("Attempted to evaluate untabulated atomic orbital in table");
    }

    const ND_int npts = table->npts_co;
    if (npts < 2)
    {
        error_msg("Atomic orbital interpolation table has too few grid points");
    }

    if (q_bohr < 0.0 || q_bohr > table->qmax)
    {
        error_msg(
            "|k+G| exceeds atomic orbital interpolation table upper bound");
    }

    ND_int inear = (ND_int)floor((double)(q_bohr / table->dq));
    if (inear < 0)
    {
        inear = 0;
    }
    if (inear >= npts - 1)
    {
        inear = npts - 2;
    }

    const size_t offset =
        ((size_t)itype * table->nwfc_max + (size_t)iwfc) * npts;
    return spline_interpolate(q_bohr, inear, table->q_co, table->fk + offset,
                              table->dfk + offset);
}

void compute_atom_orbital_proj_pw(const ELPH_float* kplusG_cart,
                                  const ND_int npw, const ELPH_float* atom_pos,
                                  const int l, const struct Atwfc_table* table,
                                  const ND_int itype, const ND_int iwfc,
                                  const bool include_il_phase,
                                  const bool qe_ylm_order, const bool conj_proj,
                                  const bool with_deriv, ELPH_cmplx* phi_G)
{
    /**
     * @brief Generic plane-wave atomic orbital projector <k+G | phi_{a,l,m,k}>
     * (or its conjugate <phi | k+G>) and optional atomic-displacement
     * derivatives.
     *
     * @param[in] kplusG_cart Cartesian k+G vectors without 2*pi, shape (npw,
     * 3).
     * @param[in] npw         Number of plane waves.
     * @param[in] atom_pos    Atomic position tau_a in Cartesian Bohr, shape
     * (3).
     * @param[in] l           Angular momentum quantum number (l >= 0).
     * @param[in] table       Tabulated radial transforms F_{it,iw}(q).
     * @param[in] itype       Atomic species index.
     * @param[in] iwfc        Orbital index in loc_pseudo[itype].
     * @param[in] include_il_phase Include (+i)^l factor (matches QE
     * atomic_wfc).
     * @param[in] qe_ylm_order     Use QE Ylm_qe ordering/CS phase if true; else
     *                             LetzElPhC Ylm(l, m) with m in [-l..+l].
     * @param[in] conj_proj   If true, compute <phi | k+G> = conj(<k+G | phi>).
     * @param[in] with_deriv  If true, output 4 components per m: [val,
     * d/dtau_x, d/dtau_y, d/dtau_z] with layout (2l+1, 4, npw); otherwise shape
     * is (2l+1, npw).
     * @param[out] phi_G      Output buffer, caller-allocated.
     */
    const ND_int nlm = 2 * l + 1;
    const ND_int ncomp = with_deriv ? 4 : 1;
    const ELPH_cmplx pref = include_il_phase ? phase_i_pow(l) : (ELPH_cmplx)1.0;

    for (ND_int ig = 0; ig < npw; ++ig)
    {
        const ELPH_float* kg = kplusG_cart + 3 * ig;
        const ELPH_float gx = kg[0];
        const ELPH_float gy = kg[1];
        const ELPH_float gz = kg[2];

        const ELPH_float q_bohr =
            2.0 * ELPH_PI * sqrt(gx * gx + gy * gy + gz * gz);
        const ELPH_float fk_val = eval_atwfc_radial(table, itype, iwfc, q_bohr);

        const ELPH_float phase =
            -2.0 * ELPH_PI *
            (gx * atom_pos[0] + gy * atom_pos[1] + gz * atom_pos[2]);

        ELPH_cmplx base = pref * cexp(I * phase) * fk_val;
        if (conj_proj)
        {
            base = conj(base);
        }

        const ELPH_cmplx dpref =
            conj_proj ? (2.0 * ELPH_PI * I) : (-2.0 * ELPH_PI * I);

        for (int im = 0; im < nlm; ++im)
        {
            ELPH_float y_val = 0.0;
            if (qe_ylm_order)
            {
                y_val = Ylm_qe(l, im, kg);
            }
            else
            {
                ELPH_float kg_tmp[3] = {gx, gy, gz};
                y_val = Ylm(l, im - l, kg_tmp);
            }

            const ELPH_cmplx p0 = base * y_val;
            ELPH_cmplx* out = phi_G + ((size_t)im * ncomp) * npw + ig;
            out[0] = p0;

            if (with_deriv)
            {
                out[npw] = dpref * gx * p0;
                out[2 * npw] = dpref * gy * p0;
                out[3 * npw] = dpref * gz * p0;
            }
        }
    }
}
