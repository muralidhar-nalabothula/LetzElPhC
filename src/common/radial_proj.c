/*
Generalized routines for computing radial projector/orbital Fourier tables
and plane-wave overlaps <k+G|proj> keyed by projector family ("atomic", "kb").
*/

#include "common/radial_proj.h"

#include <complex.h>
#include <limits.h>
#include <math.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/ELPH_timers.h"
#include "common/constants.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/free_dtypes.h"
#include "common/init_dtypes.h"
#include "common/numerical_func.h"
#include "common/omp_pragma_def.h"
#include "common/parallel.h"
#include "common/string_func.h"
#include "elphC.h"

static const char* radial_proj_kind_name(enum Radial_proj_kind kind)
{
    if (kind == RADIAL_PROJ_ATOMIC)
    {
        return "atomic";
    }
    if (kind == RADIAL_PROJ_KB)
    {
        return "kb";
    }
    return "unknown";
}

enum Radial_proj_kind parse_radial_proj_key(const char* key)
{
    if (!key)
    {
        error_msg("NULL projector key passed to radial projector routine");
    }

    char key_buf[32];
    strlcpy_custom(key_buf, key, sizeof(key_buf));
    lowercase_str(key_buf);

    if (strcmp(key_buf, "atomic") == 0)
    {
        return RADIAL_PROJ_ATOMIC;
    }
    if (strcmp(key_buf, "kb") == 0)
    {
        return RADIAL_PROJ_KB;
    }

    error_msg("Unknown radial projector key (expected atomic or kb)");
    return RADIAL_PROJ_ATOMIC;
}

static ELPH_cmplx phase_i_pow(int l)
{
    const int r = ((l % 4) + 4) % 4;
    if (r == 0)
    {
        return 1.0;
    }
    if (r == 1)
    {
        return I;
    }
    if (r == 2)
    {
        return -1.0;
    }
    return -I;
}

ELPH_float sph_bes_l(const int l, const ELPH_float x)
{
    if (l < 0)
    {
        error_msg("Negative angular momentum l in sph_bes_l");
    }

    const ELPH_float ax = fabs(x);
    if (ax < ELPH_EPS6)
    {
        if (l == 0)
        {
            return 1.0 - (ax * ax) / 6.0;
        }
        return 0.0;
    }

    ELPH_float res = 0.0;

    if (l == 0)
    {
        if (ax < 0.05)
        {
            const ELPH_float x2 = ax * ax;
            res = 1.0 - x2 / 6.0 + (x2 * x2) / 120.0;
        }
        else
        {
            res = sin(ax) / ax;
        }
    }
    else if (l == 1)
    {
        if (ax < 0.05)
        {
            const ELPH_float x2 = ax * ax;
            res = (ax / 3.0) * (1.0 - x2 / 10.0 + (x2 * x2) / 280.0);
        }
        else
        {
            res = (sin(ax) / (ax * ax)) - (cos(ax) / ax);
        }
    }
    else if (ax < 0.05)
    {
        ELPH_float dfact = 1.0;
        for (int i = 1; i <= l; ++i)
        {
            dfact *= (2 * i + 1);
        }
        ELPH_float pre = pow(ax, l) / dfact;
        const ELPH_float mx2_half = -0.5 * ax * ax;
        ELPH_float term = 1.0;
        ELPH_float sum = 1.0;
        for (int k = 1; k <= 8; ++k)
        {
            term *= mx2_half / (1.0 * k * (2 * l + 2 * k + 1));
            sum += term;
            if (fabs(term) <= ELPH_EPS6 * ELPH_EPS6 * fabs(sum))
            {
                break;
            }
        }
        res = pre * sum;
    }
    else if (ax > l + 2.0)
    {
        ELPH_float jm1 = sin(ax) / ax;
        ELPH_float j0 = (sin(ax) / (ax * ax)) - (cos(ax) / ax);
        ELPH_float j1 = 0.0;
        for (int n = 1; n < l; ++n)
        {
            j1 = ((2.0 * n + 1.0) / ax) * j0 - jm1;
            jm1 = j0;
            j0 = j1;
        }
        res = j0;
    }
    else
    {
        // Downward Miller recurrence avoids instability when x <= l
        const int m_start = l + 32 + ceil(2.0 * ax);
        ELPH_float jp1 = 0.0;
        ELPH_float jn = 1.0e-30;
        ELPH_float j_l = 0.0;
        ELPH_float f1_unnorm = 0.0;
        for (int n = m_start; n >= 1; --n)
        {
            ELPH_float jm1 = (((2.0 * n) + 1.0) / ax) * jn - jp1;
            if (n - 1 == l)
            {
                j_l = jm1;
            }
            if (n == 1)
            {
                f1_unnorm = jn;
            }
            if (fabs(jm1) > 1e20)
            {
                jm1 *= 1e-20;
                jn *= 1e-20;
                j_l *= 1e-20;
                f1_unnorm *= 1e-20;
            }
            jp1 = jn;
            jn = jm1;
        }
        const ELPH_float j0_exact = sin(ax) / ax;
        const ELPH_float j1_exact = (j0_exact - cos(ax)) / ax;
        const ELPH_float scale = (fabs(jn) >= fabs(f1_unnorm))
                                     ? (j0_exact / jn)
                                     : (j1_exact / f1_unnorm);
        res = j_l * scale;
    }

    if (x < 0.0 && (l % 2 != 0))
    {
        res = -res;
    }
    return res;
}

ELPH_float Ylm_qe(const int l, const int im_qe, const ELPH_float* vec)
{
    if (im_qe < 0 || im_qe > 2 * l)
    {
        error_msg("Invalid QE spherical harmonic index");
    }

    // QE orders each l-block as m = 0, +1, -1, +2, -2, ..., +l, -l.
    // LetzElPhC's Ylm(l, m, vec) applies Condon-Shortley (-1)^|m| to BOTH
    // cos and sin components, whereas QE omits it, so multiply both signs
    // of m by (-1)^|m|.
    ELPH_float vec_tmp[3] = {vec[0], vec[1], vec[2]};
    if (im_qe == 0)
    {
        return Ylm(l, 0, vec_tmp);
    }

    const int am = (im_qe + 1) / 2;
    const int m_signed = (im_qe % 2 == 1) ? am : -am;
    const ELPH_float phase = (am % 2 == 1) ? -1.0 : 1.0;
    return phase * Ylm(l, m_signed, vec_tmp);
}

static bool should_tabulate_channel(enum Radial_proj_kind kind,
                                    const struct Pseudo* pseudo, ND_int itype,
                                    ND_int ichan, bool active_only)
{
    const struct Radial_proj_set* set =
        pseudo->loc_pseudo[itype].radial_proj + kind;
    if (ichan < 0 || ichan >= set->nchan)
    {
        return false;
    }
    if (set->l[ichan] < 0 || set->ngrid[ichan] < 3)
    {
        return false;
    }

    if (kind == RADIAL_PROJ_ATOMIC)
    {
        if (active_only)
        {
            const struct Hubbard* hub = pseudo->hubbard;
            if (!hub->is_hubbard || !hub->species_has_hubbard[itype])
            {
                return false;
            }
            return ichan == hub->upf_proj_idx[itype] ||
                   (hub->upf_proj_idx2 && ichan == hub->upf_proj_idx2[itype]);
        }
        return set->weight[ichan] >= 0.0;
    }

    if (kind == RADIAL_PROJ_KB)
    {
        if (active_only && fabs(set->weight[ichan]) == 0.0)
        {
            return false;
        }
        return true;
    }

    return false;
}

static ND_int prepare_channel_radial(enum Radial_proj_kind kind,
                                     const struct Lattice* lattice,
                                     const struct local_pseudo* lp,
                                     ND_int ichan, ELPH_float* aux_r,
                                     ELPH_float* chi_work,
                                     ELPH_float* channel_scale)
{
    const struct Radial_proj_set* set = lp->radial_proj + kind;
    const ND_int ngrid = lp->ngrid;
    const ND_int chan_ngrid = MIN(set->ngrid[ichan], ngrid);
    const int l = set->l[ichan];

    if (kind == RADIAL_PROJ_KB)
    {
        memcpy(chi_work, set->radial + ichan * ngrid,
               sizeof(ELPH_float) * chan_ngrid);
        // Convert UPF D_l (Ry) to Yambo Hartree KB units: sqrt(|D_l| / 2)
        *channel_scale = sqrt(0.5 * fabs(set->weight[ichan]));
        return chan_ngrid;
    }

    *channel_scale = 1.0;
    const ELPH_float* chi_src = set->radial + ichan * ngrid;
    for (ND_int ir = 0; ir < ngrid; ++ir)
    {
        chi_work[ir] = 0.0;
    }

    ELPH_float norm_inv = 1.0;
    if (set->weight[ichan] >= 0.0 && chan_ngrid >= 3)
    {
        for (ND_int ir = 0; ir < chan_ngrid; ++ir)
        {
            aux_r[ir] = chi_src[ir] * chi_src[ir];
        }
        const ELPH_float norm2 = simpson(aux_r, lp->rab_grid, chan_ngrid);
        if (norm2 > ELPH_EPS6 * ELPH_EPS6)
        {
            const ELPH_float norm = sqrt(norm2);
            if (norm > ELPH_EPS6 && fabs(norm - 1.0) > ELPH_EPS6)
            {
                norm_inv = 1.0 / norm;
            }
        }
    }
    for (ND_int ir = 0; ir < chan_ngrid; ++ir)
    {
        chi_work[ir] = chi_src[ir] * norm_inv;
    }

    // For collinear/scalar DFT using a relativistic UPF, average spin-orbit
    // partner radial orbitals (j = l +/- 1/2) with degeneracy weights.
    if (lp->has_so && lattice->nspinor == 1 && l > 0)
    {
        const char* lbl1 = set->label + ichan * 16;
        const ELPH_float j1 = set->j[ichan];
        if (j1 > 0.0)
        {
            for (ND_int iw2 = 0; iw2 < set->nchan; ++iw2)
            {
                if (iw2 == ichan || set->l[iw2] != l)
                {
                    continue;
                }
                const char* lbl2 = set->label + iw2 * 16;
                const ELPH_float j2 = set->j[iw2];
                const ND_int wfc2_ngrid = MIN(set->ngrid[iw2], ngrid);
                if (wfc2_ngrid == chan_ngrid && strcmp(lbl1, lbl2) == 0 &&
                    fabs(fabs(j1 - j2) - 1.0) < ELPH_EPS)
                {
                    const ELPH_float* chi2 = set->radial + iw2 * ngrid;
                    ELPH_float norm2_inv = 1.0;
                    if (set->weight[iw2] >= 0.0 && wfc2_ngrid >= 3)
                    {
                        for (ND_int ir = 0; ir < wfc2_ngrid; ++ir)
                        {
                            aux_r[ir] = chi2[ir] * chi2[ir];
                        }
                        const ELPH_float s2 =
                            simpson(aux_r, lp->rab_grid, wfc2_ngrid);
                        if (s2 > ELPH_EPS6 * ELPH_EPS6)
                        {
                            const ELPH_float n2 = sqrt(s2);
                            if (n2 > ELPH_EPS6 && fabs(n2 - 1.0) > ELPH_EPS6)
                            {
                                norm2_inv = 1.0 / n2;
                            }
                        }
                    }
                    const ELPH_float w1 = (j1 > j2) ? (l + 1.0) : l;
                    const ELPH_float w2 = (j1 > j2) ? l : (l + 1.0);
                    const ELPH_float denom = 2.0 * l + 1.0;
                    for (ND_int ir = 0; ir < chan_ngrid; ++ir)
                    {
                        chi_work[ir] =
                            (w1 * chi_work[ir] + w2 * chi2[ir] * norm2_inv) /
                            denom;
                    }
                    break;
                }
            }
        }
    }

    ND_int msh = chan_ngrid;
    for (ND_int ir = 0; ir < chan_ngrid; ++ir)
    {
        if (lp->r_grid[ir] > 10.0)
        {
            msh = ir + 1;
            break;
        }
    }
    if (msh > 1)
    {
        msh = 2 * ((msh + 1) / 2) - 1;
        if (msh > chan_ngrid)
        {
            msh = 2 * (chan_ngrid / 2) - 1;
            if (msh < 1)
            {
                msh = chan_ngrid;
            }
        }
    }

    return msh;
}

void create_radial_proj_table(const char* key, const struct WFC* wfcs,
                              const struct Lattice* lattice,
                              struct Pseudo* pseudo, const bool active_only,
                              const struct ELPH_MPI_Comms* Comm)
{
    if (!wfcs)
    {
        error_msg("NULL wavefunctions passed to create_radial_proj_table");
    }

    ELPH_start_clock("Radial proj table");
    const enum Radial_proj_kind kind = parse_radial_proj_key(key);

    struct Radial_proj_table* tab = pseudo->proj_tables + kind;
    free_Radial_proj_table_type(tab);
    init_Radial_proj_table_type(tab);
    tab->kind = kind;

    const ND_int ntype = pseudo->ntype;
    const ND_int nibz = lattice->nkpts_iBZ;

    ELPH_float qmax_loc = 0.0;
    for (ND_int ik = 0; ik < nibz; ++ik)
    {
        const ELPH_float* k_cart = lattice->kpt_iredBZ + 3 * ik;
        const ELPH_float* gvecs = wfcs[ik].gvec;
        const ND_int npw = wfcs[ik].npw_loc;
        for (ND_int ig = 0; ig < npw; ++ig)
        {
            const ELPH_float kx = 2.0 * ELPH_PI * (k_cart[0] + gvecs[3 * ig]);
            const ELPH_float ky =
                2.0 * ELPH_PI * (k_cart[1] + gvecs[3 * ig + 1]);
            const ELPH_float kz =
                2.0 * ELPH_PI * (k_cart[2] + gvecs[3 * ig + 2]);
            const ELPH_float q = sqrt(kx * kx + ky * ky + kz * kz);
            if (q > qmax_loc)
            {
                qmax_loc = q;
            }
        }
    }

    ELPH_float qmax_global = 0.0;
    int mpi_error = MPI_Allreduce(&qmax_loc, &qmax_global, 1, ELPH_MPI_float,
                                  MPI_MAX, Comm->commW);
    MPI_error_msg(mpi_error);

    const ELPH_float qmax_bohr = ceil(qmax_global) + 2.0;
    const ELPH_float dq = 0.01;
    const ND_int npts = ceil(qmax_bohr / dq) + 1;

    ND_int nchan_max = 0;
    for (ND_int it = 0; it < ntype; ++it)
    {
        const ND_int nchan = pseudo->loc_pseudo[it].radial_proj[kind].nchan;
        if (nchan > nchan_max)
        {
            nchan_max = nchan;
        }
    }

    tab->qmax = qmax_bohr;
    tab->dq = dq;
    tab->npts_co = npts;
    tab->ntype = ntype;
    tab->nchan_max = nchan_max;

    if (nchan_max == 0 || npts < 3)
    {
        ELPH_stop_clock("Radial proj table");
        return;
    }

    tab->q_co = malloc(sizeof(ELPH_float) * npts);
    CHECK_ALLOC(tab->q_co);
    tab->fk = calloc(ntype * nchan_max * npts, sizeof(ELPH_float));
    CHECK_ALLOC(tab->fk);
    tab->dfk = calloc(ntype * nchan_max * npts, sizeof(ELPH_float));
    CHECK_ALLOC(tab->dfk);
    tab->tabulated = calloc(ntype * nchan_max, sizeof(bool));
    CHECK_ALLOC(tab->tabulated);

    for (ND_int iq = 0; iq < npts; ++iq)
    {
        tab->q_co[iq] = iq * dq;
    }

    ND_int ngrid_max = pseudo->ngrid_max;
    for (ND_int it = 0; it < ntype; ++it)
    {
        if (pseudo->loc_pseudo[it].ngrid > ngrid_max)
        {
            ngrid_max = pseudo->loc_pseudo[it].ngrid;
        }
    }

    ND_int n_shift = 0;
    const ND_int npts_loc = get_mpi_local_size_idx(npts, &n_shift, Comm->commW);

    ELPH_float* aux_r = malloc(sizeof(ELPH_float) * (ngrid_max + npts_loc + 1));
    CHECK_ALLOC(aux_r);
    ELPH_float* fk_loc = aux_r + ngrid_max;

    int* counts_recv = malloc(sizeof(int) * 2 * Comm->commW_size);
    CHECK_ALLOC(counts_recv);
    int* displs = counts_recv + Comm->commW_size;

    CHECK_OVERFLOW_ERROR(npts_loc, INT_MAX);
    CHECK_OVERFLOW_ERROR(n_shift, INT_MAX);
    int n_shift_int = n_shift;
    int npts_loc_int = npts_loc;

    mpi_error = MPI_Allgather(&npts_loc_int, 1, MPI_INT, counts_recv, 1,
                              MPI_INT, Comm->commW);
    MPI_error_msg(mpi_error);
    mpi_error = MPI_Allgather(&n_shift_int, 1, MPI_INT, displs, 1, MPI_INT,
                              Comm->commW);
    MPI_error_msg(mpi_error);

    ELPH_float* chi_work = malloc(sizeof(ELPH_float) * ngrid_max);
    CHECK_ALLOC(chi_work);

    const ELPH_float pref_vol = 4.0 * ELPH_PI / sqrt(lattice->volume);

    for (ND_int it = 0; it < ntype; ++it)
    {
        const struct local_pseudo* lp = pseudo->loc_pseudo + it;
        const struct Radial_proj_set* set = lp->radial_proj + kind;
        const ELPH_float* r_grid = lp->r_grid;
        const ELPH_float* rab_grid = lp->rab_grid;

        for (ND_int ic = 0; ic < set->nchan; ++ic)
        {
            if (!should_tabulate_channel(kind, pseudo, it, ic, active_only))
            {
                continue;
            }

            ELPH_float channel_scale = 1.0;
            const ND_int msh = prepare_channel_radial(
                kind, lattice, lp, ic, aux_r, chi_work, &channel_scale);
            const int l = set->l[ic];
            const ND_int offset = (it * nchan_max + ic) * npts;
            ELPH_float* fk_chan = tab->fk + offset;
            ELPH_float* dfk_chan = tab->dfk + offset;
            tab->tabulated[it * nchan_max + ic] = true;

            if (channel_scale == 0.0)
            {
                continue;
            }

            const ELPH_float pref_chan = pref_vol * channel_scale;

            for (ND_int iq_l = 0; iq_l < npts_loc; ++iq_l)
            {
                const ELPH_float q_val = tab->q_co[n_shift + iq_l];
                ELPH_OMP_PAR_FOR_SIMD
                for (ND_int ir = 0; ir < msh; ++ir)
                {
                    aux_r[ir] = r_grid[ir] * chi_work[ir] *
                                sph_bes_l(l, q_val * r_grid[ir]);
                }
                fk_loc[iq_l] = pref_chan * simpson(aux_r, rab_grid, msh);
            }

            mpi_error = MPI_Allgatherv(fk_loc, npts_loc_int, ELPH_MPI_float,
                                       fk_chan, counts_recv, displs,
                                       ELPH_MPI_float, Comm->commW);
            MPI_error_msg(mpi_error);

            prepare_spline(npts, tab->q_co, fk_chan, dfk_chan);
        }
    }

    free(chi_work);
    free(counts_recv);
    free(aux_r);

    ELPH_stop_clock("Radial proj table");
}

ELPH_float eval_radial_proj(const struct Radial_proj_table* table,
                            const ND_int itype, const ND_int ichan,
                            const ELPH_float q_bohr)
{
    const ND_int npts = table->npts_co;
    if (npts < 2)
    {
        return 0.0;
    }

    if (q_bohr <= 0.0)
    {
        const ND_int offset = (itype * table->nchan_max + ichan) * npts;
        return table->fk[offset];
    }

    ND_int inear = floor(q_bohr / table->dq);
    if (inear < 0)
    {
        inear = 0;
    }
    if (inear >= npts - 1)
    {
        if (q_bohr > table->qmax + 1e-3)
        {
            fprintf(stderr,
                    "Error: |k+G| = %g exceeded %s radial table qmax = %g\n",
                    q_bohr, radial_proj_kind_name(table->kind), table->qmax);
            error_msg("|k+G| exceeds radial projector interpolation table");
        }
        inear = npts - 2;
    }

    const ND_int offset = (itype * table->nchan_max + ichan) * npts;
    return spline_interpolate(q_bohr, inear, table->q_co, table->fk + offset,
                              table->dfk + offset);
}

void compute_radial_proj_pw(const char* key, const struct Pseudo* pseudo,
                            const ELPH_float* kplusG_cart, const ND_int npw,
                            const ELPH_float* atom_pos, const ND_int itype,
                            const ND_int ichan, const bool include_il_phase,
                            const bool qe_ylm_order, const bool conj_proj,
                            const bool with_deriv, ELPH_cmplx* proj_G)
{
    const enum Radial_proj_kind kind = parse_radial_proj_key(key);
    const struct Radial_proj_table* table = pseudo->proj_tables + kind;
    const struct Radial_proj_set* set =
        pseudo->loc_pseudo[itype].radial_proj + kind;

    if (ichan < 0 || ichan >= set->nchan)
    {
        error_msg("Projector channel index out of bounds");
    }

    const int l = set->l[ichan];
    const ND_int nlm = 2 * l + 1;
    const ND_int ncomp = with_deriv ? 4 : 1;

    if (l < 0 || !table->tabulated)
    {
        memset(proj_G, 0, sizeof(ELPH_cmplx) * nlm * ncomp * npw);
        return;
    }
    if (!table->tabulated[itype * table->nchan_max + ichan])
    {
        error_msg(
            "Requested projector channel was not tabulated in proj_tables");
    }

    const ELPH_cmplx pref = include_il_phase ? phase_i_pow(l) : 1.0;
    const ELPH_cmplx deriv_sign =
        conj_proj ? (I * 2.0 * ELPH_PI) : (-I * 2.0 * ELPH_PI);

    ELPH_OMP_PAR_FOR
    for (ND_int ig = 0; ig < npw; ++ig)
    {
        const ELPH_float gx = kplusG_cart[3 * ig + 0];
        const ELPH_float gy = kplusG_cart[3 * ig + 1];
        const ELPH_float gz = kplusG_cart[3 * ig + 2];
        ELPH_float gvec_bohr[3] = {gx, gy, gz};

        const ELPH_float q_bohr =
            2.0 * ELPH_PI * sqrt(gx * gx + gy * gy + gz * gz);
        const ELPH_float fk_val = eval_radial_proj(table, itype, ichan, q_bohr);

        const ELPH_float gdot_tau =
            gx * atom_pos[0] + gy * atom_pos[1] + gz * atom_pos[2];
        const ELPH_cmplx struct_fac =
            cexp(-I * 2.0 * ELPH_PI * gdot_tau) * pref * fk_val;

        for (ND_int im = 0; im < nlm; ++im)
        {
            const ELPH_float ylm_val = qe_ylm_order ? Ylm_qe(l, im, gvec_bohr)
                                                    : Ylm(l, im - l, gvec_bohr);
            ELPH_cmplx val = struct_fac * ylm_val;
            if (conj_proj)
            {
                val = conj(val);
            }

            ELPH_cmplx* out = proj_G + (im * ncomp) * npw + ig;
            out[0] = val;
            if (with_deriv)
            {
                out[npw] = deriv_sign * gx * val;
                out[2 * npw] = deriv_sign * gy * val;
                out[3 * npw] = deriv_sign * gz * val;
            }
        }
    }
}

void compute_hubbard_atomic_proj_pw(const struct Pseudo* pseudo,
                                    const ELPH_float* kplusG_cart, ND_int npw,
                                    const ELPH_float* atom_pos, ND_int itype,
                                    bool conj_proj, bool with_deriv,
                                    ELPH_cmplx* proj_G)
{
    const struct Hubbard* hub = pseudo->hubbard;
    const int idx1 = hub->upf_proj_idx[itype];
    const int idx2 = hub->upf_proj_idx2 ? hub->upf_proj_idx2[itype] : -1;

    compute_radial_proj_pw("atomic", pseudo, kplusG_cart, npw, atom_pos, itype,
                           idx1, true, true, conj_proj, with_deriv, proj_G);
    if (idx2 < 0)
    {
        return;
    }

    // Fully relativistic UPFs with has_so split l > 0 shells into j = l + 1/2
    // and j = l - 1/2; QE's DFT+U atomic projectors average both with
    // degeneracy weights (l + 1) / (2l + 1) and l / (2l + 1).
    const int l = hub->l[itype];
    const ND_int ncomp = with_deriv ? 4 : 1;
    const ND_int ntot = (2 * l + 1) * ncomp * npw;

    ELPH_cmplx* buf_jm = malloc(sizeof(ELPH_cmplx) * ntot);
    CHECK_ALLOC(buf_jm);

    compute_radial_proj_pw("atomic", pseudo, kplusG_cart, npw, atom_pos, itype,
                           idx2, true, true, conj_proj, with_deriv, buf_jm);

    const ELPH_float wp = (l + 1.0) / (2.0 * l + 1.0);
    const ELPH_float wm = l / (2.0 * l + 1.0);
    for (ND_int i = 0; i < ntot; ++i)
    {
        proj_G[i] = wp * proj_G[i] + wm * buf_jm[i];
    }

    free(buf_jm);
}
