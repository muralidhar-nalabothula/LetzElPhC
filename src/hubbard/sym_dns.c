#include <complex.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "common/constants.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/numerical_func.h"
#include "common/radial_proj.h"
#include "elphC.h"
#include "hubbard.h"

static bool is_crys_integer(const ELPH_float* vec_crys, const ELPH_float tol)
{
    for (int i = 0; i < 3; ++i)
    {
        if (fabs(vec_crys[i] - rint(vec_crys[i])) > tol)
        {
            return false;
        }
    }
    return true;
}

static bool invert_real_matrix(const int n, double* mat)
{
    // Gauss-Jordan elimination with partial pivoting (n <= 2*lmax+1).
    double* aug = calloc(sizeof(double) * n * n, 1);
    CHECK_ALLOC(aug);
    for (int i = 0; i < n; ++i)
    {
        aug[i * n + i] = 1.0;
    }

    for (int col = 0; col < n; ++col)
    {
        int piv = col;
        double max_val = fabs(mat[col * n + col]);
        for (int row = col + 1; row < n; ++row)
        {
            const double val = fabs(mat[row * n + col]);
            if (val > max_val)
            {
                max_val = val;
                piv = row;
            }
        }
        if (max_val < ELPH_EPS6)
        {
            free(aug);
            return false;
        }

        if (piv != col)
        {
            for (int k = 0; k < n; ++k)
            {
                double tmp = mat[col * n + k];
                mat[col * n + k] = mat[piv * n + k];
                mat[piv * n + k] = tmp;

                tmp = aug[col * n + k];
                aug[col * n + k] = aug[piv * n + k];
                aug[piv * n + k] = tmp;
            }
        }

        const double diag = mat[col * n + col];
        for (int k = 0; k < n; ++k)
        {
            mat[col * n + k] /= diag;
            aug[col * n + k] /= diag;
        }

        for (int row = 0; row < n; ++row)
        {
            if (row == col)
            {
                continue;
            }
            const double factor = mat[row * n + col];
            if (factor == 0.0)
            {
                continue;
            }
            for (int k = 0; k < n; ++k)
            {
                mat[row * n + k] -= factor * mat[col * n + k];
                aug[row * n + k] -= factor * aug[col * n + k];
            }
        }
    }

    memcpy(mat, aug, sizeof(double) * n * n);
    free(aug);
    return true;
}

static void init_sphere_points_and_yinv(const int l, ELPH_float* pts_out,
                                        double* y_orig_inv_out)
{
    const int nlm = 2 * l + 1;
    if (l == 0)
    {
        pts_out[0] = 0.0;
        pts_out[1] = 0.0;
        pts_out[2] = 1.0;
        y_orig_inv_out[0] = 1.0 / Ylm_qe(0, 0, pts_out);
        return;
    }

    double* y_mat = malloc(sizeof(double) * nlm * nlm);
    CHECK_ALLOC(y_mat);

    bool ok = false;
    const double golden = 1.6180339887498949;
    for (int attempt = 0; attempt < 32; ++attempt)
    {
        for (int n = 0; n < nlm; ++n)
        {
            const double z = 0.91 * (1.0 - 2.0 * (n + 0.5) / nlm);
            const double rxy = sqrt(1.0 - z * z);
            const double phi =
                2.0 * 3.14159265358979323846 * ((n + 0.5) / golden) +
                0.37 * attempt + 0.13 * sin(2.1 * n + 0.5);
            pts_out[3 * n + 0] = rxy * cos(phi);
            pts_out[3 * n + 1] = rxy * sin(phi);
            pts_out[3 * n + 2] = z;
        }

        for (int m = 0; m < nlm; ++m)
        {
            for (int n = 0; n < nlm; ++n)
            {
                y_mat[m * nlm + n] = Ylm_qe(l, m, pts_out + 3 * n);
            }
        }

        if (invert_real_matrix(nlm, y_mat))
        {
            memcpy(y_orig_inv_out, y_mat, sizeof(double) * nlm * nlm);
            ok = true;
            break;
        }
    }

    free(y_mat);
    if (!ok)
    {
        error_msg("Failed to construct invertible spherical harmonics basis");
    }
}

static void compute_dmat_l(const int l, const ELPH_float* rmat,
                           const ELPH_float* pts, const double* y_orig_inv,
                           ELPH_float* d_out)
{
    const int nlm = 2 * l + 1;
    if (l == 0)
    {
        d_out[0] = 1.0;
        return;
    }

    double* y_rot = malloc(sizeof(double) * nlm * nlm);
    CHECK_ALLOC(y_rot);

    for (int n = 0; n < nlm; ++n)
    {
        ELPH_float r_rot[3];
        MatVec3f(rmat, pts + 3 * n, false, r_rot);
        for (int m = 0; m < nlm; ++m)
        {
            y_rot[m * nlm + n] = Ylm_qe(l, m, r_rot);
        }
    }

    for (int m = 0; m < nlm; ++m)
    {
        for (int m0 = 0; m0 < nlm; ++m0)
        {
            double sum = 0.0;
            for (int n = 0; n < nlm; ++n)
            {
                sum += y_rot[m * nlm + n] * y_orig_inv[n * nlm + m0];
            }
            d_out[m * nlm + m0] = sum;
        }
    }

    free(y_rot);

    // Verify orthogonality D_l^T * D_l = I.
    for (int m1 = 0; m1 < nlm; ++m1)
    {
        for (int m2 = 0; m2 < nlm; ++m2)
        {
            double dot = 0.0;
            for (int m = 0; m < nlm; ++m)
            {
                const double d1 = d_out[m * nlm + m1];
                const double d2 = d_out[m * nlm + m2];
                dot += d1 * d2;
            }
            const double expected = (m1 == m2) ? 1.0 : 0.0;
            if (fabs(dot - expected) > 10.0 * ELPH_EPS)
            {
                error_msg(
                    "Wigner D_l matrix in symmetrize_dnsbare_qe not "
                    "orthogonal");
            }
        }
    }
}

static void apply_dns_sym_op(const struct Lattice* lattice,
                             const struct Hubbard* hub,
                             const ELPH_float* q_bohr, const ELPH_float* rmat,
                             const ND_int* irt_op, const ELPH_float* rtau_op,
                             const ELPH_float* d_mats, const ELPH_cmplx* dnr_in,
                             ELPH_cmplx* out, const bool accumulate,
                             const bool conj_out, ELPH_cmplx* tmp_mat)
{
    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int ldim = hub->ldim;
    const int* atom_type = lattice->atom_type;
    const ND_int nspin_ldim2 = nspin * ldim * ldim;
    const ND_int atom_stride = natom * nspin_ldim2;

    for (ND_int na_L = 0; na_L < natom; ++na_L)
    {
        const ND_int Lp = irt_op[na_L];
        for (int beta = 0; beta < 3; ++beta)
        {
            const ND_int ip_mode = na_L * 3 + beta;
            ELPH_cmplx* out_mode = out + ip_mode * atom_stride;

            for (ND_int nah = 0; nah < natom; ++nah)
            {
                const int itype = atom_type[nah];
                if (!hub->species_has_hubbard[itype])
                {
                    continue;
                }

                const ND_int l = hub->l[itype];
                const int nlm = 2 * l + 1;
                const ELPH_float* dl = d_mats + l * ldim * ldim;
                const ND_int nb = irt_op[nah];

                const ELPH_float arg =
                    q_bohr[0] * (rtau_op[3 * nah + 0] - rtau_op[3 * na_L + 0]) +
                    q_bohr[1] * (rtau_op[3 * nah + 1] - rtau_op[3 * na_L + 1]) +
                    q_bohr[2] * (rtau_op[3 * nah + 2] - rtau_op[3 * na_L + 2]);
                const ELPH_cmplx phase = cexp(I * arg);

                for (ND_int is = 0; is < nspin; ++is)
                {
                    for (int m0 = 0; m0 < nlm; ++m0)
                    {
                        for (int m00 = 0; m00 < nlm; ++m00)
                        {
                            ELPH_cmplx acc = 0.0;
                            for (int alpha = 0; alpha < 3; ++alpha)
                            {
                                const ND_int jp_mode = Lp * 3 + alpha;
                                const ELPH_cmplx* dnr_ptr =
                                    dnr_in + jp_mode * atom_stride +
                                    (nb * nspin + is) * ldim * ldim;
                                acc += rmat[alpha * 3 + beta] *
                                       dnr_ptr[m0 * ldim + m00];
                            }
                            tmp_mat[m0 * nlm + m00] = acc;
                        }
                    }

                    ELPH_cmplx* dst_ptr =
                        out_mode + (nah * nspin + is) * ldim * ldim;
                    for (int m1 = 0; m1 < nlm; ++m1)
                    {
                        for (int m2 = 0; m2 < nlm; ++m2)
                        {
                            ELPH_cmplx rot_val = 0.0;
                            for (int m0 = 0; m0 < nlm; ++m0)
                            {
                                const ELPH_float dm0 = dl[m0 * nlm + m1];
                                if (dm0 == 0.0)
                                {
                                    continue;
                                }
                                for (int m00 = 0; m00 < nlm; ++m00)
                                {
                                    rot_val += dm0 * dl[m00 * nlm + m2] *
                                               tmp_mat[m0 * nlm + m00];
                                }
                            }
                            rot_val *= phase;
                            if (conj_out)
                            {
                                rot_val = conj(rot_val);
                            }
                            if (accumulate)
                            {
                                dst_ptr[m1 * ldim + m2] += rot_val;
                            }
                            else
                            {
                                dst_ptr[m1 * ldim + m2] = rot_val;
                            }
                        }
                    }
                }
            }
        }
    }
}

void symmetrize_dnsbare_qe(const ELPH_float* qpt_crys,
                           const struct Lattice* lattice,
                           const struct Phonon* phonon,
                           const struct Pseudo* pseudo,
                           ELPH_cmplx* dnsbare_cart)
{
    // Symmetrize bare dns in Cartesian coordinates over the small group
    // of q (and -q when time-reversal invariance applies).
    const struct Hubbard* hub = pseudo->hubbard;
    if (!hub || !hub->is_hubbard || lattice->natom <= 0 || hub->ldim <= 0 ||
        hub->lmax < 0 || phonon->nph_sym <= 0)
    {
        return;
    }

    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hub->ldim;
    const int lmax = hub->lmax;
    const int* atom_type = lattice->atom_type;

    ELPH_float q_bohr[3];
    MatVec3f(lattice->blat_vec, qpt_crys, false, q_bohr);

    // Collect spatial symmetries (time_rev == false) forming the small group
    // G_q.
    ND_int* gq_syms = malloc(sizeof(ND_int) * phonon->nph_sym);
    CHECK_ALLOC(gq_syms);

    ND_int nsymq = 0;
    for (ND_int isym = 0; isym < phonon->nph_sym; ++isym)
    {
        if (phonon->ph_syms[isym].time_rev)
        {
            continue;
        }
        ELPH_float qrot_cart[3];
        ELPH_float qrot_crys[3];
        MatVec3f(phonon->ph_syms[isym].Rmat, q_bohr, false, qrot_cart);
        MatVec3f(lattice->alat_vec, qrot_cart, true, qrot_crys);
        for (int k = 0; k < 3; ++k)
        {
            qrot_crys[k] = qrot_crys[k] / (2.0 * ELPH_PI) - qpt_crys[k];
        }
        if (is_crys_integer(qrot_crys, ELPH_EPS))
        {
            gq_syms[nsymq++] = isym;
        }
    }

    if (nsymq == 0)
    {
        free(gq_syms);
        error_msg("Empty small group of q in symmetrize_dnsbare_qe");
    }

    // Check inversion/time-reversal partner q -> -q (2*q in Z^3).
    ELPH_float two_q[3] = {2.0 * qpt_crys[0], 2.0 * qpt_crys[1],
                           2.0 * qpt_crys[2]};
    const bool minus_q = (!hub->noinv) && is_crys_integer(two_q, ELPH_EPS);

    if (nsymq == 1 && !minus_q)
    {
        free(gq_syms);
        return;
    }

    ND_int gq_mq_idx = 0;
    if (minus_q)
    {
        // Prefer identity symmetry if present in G_q.
        for (ND_int igq = 0; igq < nsymq; ++igq)
        {
            const ELPH_float* R = phonon->ph_syms[gq_syms[igq]].Rmat;
            ELPH_float max_diff = 0.0;
            for (int r = 0; r < 3; ++r)
            {
                for (int c = 0; c < 3; ++c)
                {
                    const ELPH_float expected = (r == c) ? 1.0 : 0.0;
                    const ELPH_float d = fabs(R[r * 3 + c] - expected);
                    if (d > max_diff)
                    {
                        max_diff = d;
                    }
                }
            }
            if (max_diff < 10.0 * ELPH_EPS)
            {
                gq_mq_idx = igq;
                break;
            }
        }
    }

    // Identify which angular momenta l need D_l matrices.
    bool* need_l = calloc(lmax + 1, sizeof(bool));
    CHECK_ALLOC(need_l);
    for (ND_int it = 0; it < pseudo->ntype; ++it)
    {
        if (hub->species_has_hubbard[it])
        {
            need_l[hub->l[it]] = true;
        }
    }

    // Precompute sphere points and inverse Ylm_orig matrices per active l.
    ELPH_float* sphere_pts = malloc(sizeof(ELPH_float) * (lmax + 1) * ldim * 3);
    CHECK_ALLOC(sphere_pts);
    double* y_orig_inv = malloc(sizeof(double) * (lmax + 1) * ldim * ldim);
    CHECK_ALLOC(y_orig_inv);
    for (ND_int l = 0; l <= lmax; ++l)
    {
        if (need_l[l])
        {
            init_sphere_points_and_yinv(l, sphere_pts + l * ldim * 3,
                                        y_orig_inv + l * ldim * ldim);
        }
    }

    // Precompute irt, rtau_cart, and D_l matrices for each op in G_q.
    ND_int* irt = malloc(sizeof(ND_int) * nsymq * natom);
    CHECK_ALLOC(irt);
    ELPH_float* rtau = malloc(sizeof(ELPH_float) * nsymq * natom * 3);
    CHECK_ALLOC(rtau);
    ELPH_float* d_mats =
        calloc(nsymq * (lmax + 1) * ldim * ldim, sizeof(ELPH_float));
    CHECK_ALLOC(d_mats);

    const ELPH_float* atom_pos = lattice->atomic_pos;
    for (ND_int igq = 0; igq < nsymq; ++igq)
    {
        const struct symmetry* sym = phonon->ph_syms + gq_syms[igq];
        ND_int* irt_op = irt + igq * natom;
        ELPH_float* rtau_op = rtau + igq * natom * 3;

        for (ND_int na = 0; na < natom; ++na)
        {
            ELPH_float r_rot[3];
            MatVec3f(sym->Rmat, atom_pos + 3 * na, false, r_rot);

            ND_int found_nb = -1;
            for (ND_int nb = 0; nb < natom; ++nb)
            {
                if (atom_type[nb] != atom_type[na])
                {
                    continue;
                }
                ELPH_float diff_cart[3];
                ELPH_float diff_crys[3];
                for (int k = 0; k < 3; ++k)
                {
                    diff_cart[k] =
                        r_rot[k] + sym->tau[k] - atom_pos[3 * nb + k];
                }
                MatVec3f(lattice->blat_vec, diff_cart, true, diff_crys);
                for (int k = 0; k < 3; ++k)
                {
                    diff_crys[k] /= (2.0 * ELPH_PI);
                }
                if (is_crys_integer(diff_crys, 10.0 * ELPH_EPS))
                {
                    found_nb = nb;
                    break;
                }
            }
            if (found_nb < 0)
            {
                error_msg(
                    "Failed to find rotated equivalent atom in "
                    "symmetrize_dnsbare_qe");
            }
            irt_op[na] = found_nb;
            for (int k = 0; k < 3; ++k)
            {
                rtau_op[3 * na + k] = r_rot[k] - atom_pos[3 * found_nb + k];
            }
        }

        ELPH_float* d_op = d_mats + igq * (lmax + 1) * ldim * ldim;
        for (ND_int l = 0; l <= lmax; ++l)
        {
            if (need_l[l])
            {
                compute_dmat_l(l, sym->Rmat, sphere_pts + l * ldim * 3,
                               y_orig_inv + l * ldim * ldim,
                               d_op + l * ldim * ldim);
            }
        }
    }

    const ND_int dns_len = nmodes * natom * nspin * ldim * ldim;
    ELPH_cmplx* dnr = calloc(dns_len, sizeof(ELPH_cmplx));
    CHECK_ALLOC(dnr);
    ELPH_cmplx* dns_work = calloc(dns_len, sizeof(ELPH_cmplx));
    CHECK_ALLOC(dns_work);
    ELPH_cmplx* tmp_mat = malloc(sizeof(ELPH_cmplx) * ldim * ldim);
    CHECK_ALLOC(tmp_mat);

    const ND_int nspin_ldim2 = nspin * ldim * ldim;
    const ND_int atom_stride = natom * nspin_ldim2;

    // Step 1: Symmetrize orbital indices m1 <-> m2 of bare response matrix.
    for (ND_int imode = 0; imode < nmodes; ++imode)
    {
        for (ND_int nah = 0; nah < natom; ++nah)
        {
            const int itype = atom_type[nah];
            if (!hub->species_has_hubbard[itype])
            {
                continue;
            }
            const int nlm = 2 * hub->l[itype] + 1;
            const ND_int base = imode * atom_stride + nah * nspin_ldim2;
            for (ND_int is = 0; is < nspin; ++is)
            {
                const ELPH_cmplx* src = dnsbare_cart + base + is * ldim * ldim;
                ELPH_cmplx* dst = dnr + base + is * ldim * ldim;
                for (int m1 = 0; m1 < nlm; ++m1)
                {
                    for (int m2 = 0; m2 < nlm; ++m2)
                    {
                        dst[m1 * ldim + m2] =
                            0.5 * (src[m1 * ldim + m2] + src[m2 * ldim + m1]);
                    }
                }
            }
        }
    }

    // Step 2: Symmetrize with -q if present.
    if (minus_q)
    {
        const struct symmetry* sym_mq = phonon->ph_syms + gq_syms[gq_mq_idx];
        apply_dns_sym_op(lattice, hub, q_bohr, sym_mq->Rmat,
                         irt + gq_mq_idx * natom, rtau + gq_mq_idx * natom * 3,
                         d_mats + gq_mq_idx * (lmax + 1) * ldim * ldim, dnr,
                         dns_work, false, true, tmp_mat);

        for (ND_int idx = 0; idx < dns_len; ++idx)
        {
            dnr[idx] = 0.5 * (dnr[idx] + dns_work[idx]);
        }
    }

    // Step 3: Average over small group G_q.
    memset(dns_work, 0, sizeof(ELPH_cmplx) * dns_len);
    for (ND_int igq = 0; igq < nsymq; ++igq)
    {
        const struct symmetry* sym = phonon->ph_syms + gq_syms[igq];
        apply_dns_sym_op(lattice, hub, q_bohr, sym->Rmat, irt + igq * natom,
                         rtau + igq * natom * 3,
                         d_mats + igq * (lmax + 1) * ldim * ldim, dnr, dns_work,
                         true, false, tmp_mat);
    }

    const ELPH_float inv_nsymq = 1.0 / nsymq;
    for (ND_int idx = 0; idx < dns_len; ++idx)
    {
        dnsbare_cart[idx] = dns_work[idx] * inv_nsymq;
    }

    free(tmp_mat);
    free(dns_work);
    free(dnr);
    free(d_mats);
    free(rtau);
    free(irt);
    free(y_orig_inv);
    free(sphere_pts);
    free(need_l);
    free(gq_syms);
}
