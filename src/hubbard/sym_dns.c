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
#include "wfc/wfc.h"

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

static void apply_dns_sym_op(
    const struct Lattice* lattice, const struct Hubbard* hub,
    const ELPH_float* q_bohr, const ELPH_float* r_spatial,
    const ELPH_cmplx* su2_eff, const ND_int* irt_op, const ELPH_float* rtau_op,
    const ELPH_float* d_mats, const ELPH_cmplx* dnr_in, ELPH_cmplx* out,
    const bool timerev, ELPH_cmplx* tmp_mat, ELPH_cmplx* orb_rot)
{
    const ND_int natom = lattice->natom;
    const ND_int nspinor = lattice->nspinor;
    const ND_int nspin_hub = hub->nspin_hub;
    const ND_int ldim = hub->ldim;
    const int* atom_type = lattice->atom_type;
    const ND_int nspin_ldim2 = nspin_hub * ldim * ldim;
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
                ELPH_cmplx phase = cexp(I * arg);
                if (timerev)
                {
                    phase = conj(phase);
                }

                for (ND_int is = 0; is < nspin_hub; ++is)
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
                                    (nb * nspin_hub + is) * ldim * ldim;
                                ELPH_cmplx val = dnr_ptr[m0 * ldim + m00];
                                if (timerev)
                                {
                                    val = conj(val);
                                }
                                acc += r_spatial[alpha * 3 + beta] * val;
                            }
                            tmp_mat[(is * nlm + m0) * nlm + m00] = acc;
                        }
                    }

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
                                    rot_val +=
                                        dm0 * dl[m00 * nlm + m2] *
                                        tmp_mat[(is * nlm + m0) * nlm + m00];
                                }
                            }
                            orb_rot[(is * nlm + m1) * nlm + m2] = rot_val;
                        }
                    }
                }

                if (nspinor == 1)
                {
                    for (ND_int is = 0; is < nspin_hub; ++is)
                    {
                        ELPH_cmplx* dst_ptr =
                            out_mode + (nah * nspin_hub + is) * ldim * ldim;
                        for (int m1 = 0; m1 < nlm; ++m1)
                        {
                            for (int m2 = 0; m2 < nlm; ++m2)
                            {
                                dst_ptr[m1 * ldim + m2] +=
                                    orb_rot[(is * nlm + m1) * nlm + m2] * phase;
                            }
                        }
                    }
                }
                else
                {
                    for (int s1 = 0; s1 < 2; ++s1)
                    {
                        for (int s2 = 0; s2 < 2; ++s2)
                        {
                            const ND_int is_out = 2 * s1 + s2;
                            ELPH_cmplx* dst_ptr =
                                out_mode +
                                (nah * nspin_hub + is_out) * ldim * ldim;

                            for (int m1 = 0; m1 < nlm; ++m1)
                            {
                                for (int m2 = 0; m2 < nlm; ++m2)
                                {
                                    ELPH_cmplx rot_val = 0.0;
                                    for (int s3 = 0; s3 < 2; ++s3)
                                    {
                                        for (int s4 = 0; s4 < 2; ++s4)
                                        {
                                            const ELPH_cmplx src_blk =
                                                orb_rot[((2 * s3 + s4) * nlm +
                                                         m1) *
                                                            nlm +
                                                        m2];
                                            rot_val +=
                                                su2_eff[s3 * 2 + s1] * src_blk *
                                                conj(su2_eff[s4 * 2 + s2]);
                                        }
                                    }
                                    dst_ptr[m1 * ldim + m2] += rot_val * phase;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

static void get_spatial_sym_part(const struct symmetry* sym,
                                 ELPH_float* r_spatial, ELPH_float* tau_spatial)
{
    for (int i = 0; i < 9; ++i)
    {
        r_spatial[i] = sym->time_rev ? -sym->Rmat[i] : sym->Rmat[i];
    }
    for (int i = 0; i < 3; ++i)
    {
        tau_spatial[i] = sym->time_rev ? -sym->tau[i] : sym->tau[i];
    }
}

void symmetrize_dnsbare_qe(const ELPH_float* qpt_crys,
                           const struct Lattice* lattice,
                           const struct Phonon* phonon,
                           const struct Pseudo* pseudo,
                           ELPH_cmplx* dnsbare_cart)
{
    // Symmetrize bare dns in Cartesian coordinates over the small group
    // of q (including magnetic time-reversal symmetries when present,
    // and -q partner at TRIM points for non-magnetic systems).
    const struct Hubbard* hub = pseudo->hubbard;
    if (!hub || !hub->is_hubbard || lattice->natom <= 0 || hub->ldim <= 0 ||
        hub->lmax < 0 || phonon->nph_sym <= 0)
    {
        return;
    }

    const ND_int natom = lattice->natom;
    const ND_int nspinor = lattice->nspinor;
    const ND_int nspin_hub = hub->nspin_hub;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hub->ldim;
    const int lmax = hub->lmax;
    const int* atom_type = lattice->atom_type;
    const bool use_mag_group = (nspinor == 2 && lattice->nmag == 4);

    ELPH_float q_bohr[3];
    MatVec3f(lattice->blat_vec, qpt_crys, false, q_bohr);

    // Collect all symmetries in the small group of q (both unitary ops
    // R*q = q mod G and anti-unitary time-reversal ops -R_sp*q = q mod G,
    // which already appear with time_rev = true in phonon->ph_syms when
    // enabled).
    ND_int* gq_syms = malloc(sizeof(ND_int) * phonon->nph_sym);
    CHECK_ALLOC(gq_syms);

    ND_int nsymq = 0;
    for (ND_int isym = 0; isym < phonon->nph_sym; ++isym)
    {
        if (!use_mag_group && hub->noinv && phonon->ph_syms[isym].time_rev)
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

    const ND_int nspin_ldim2 = nspin_hub * ldim * ldim;
    const ND_int atom_stride = natom * nspin_ldim2;
    const ND_int dns_len = nmodes * atom_stride;

    // Step 1: Symmetrize bare response matrix (safe in-place when nsymq == 1):
    // collinear: orbital symmetry m1 <-> m2;
    // non-collinear: spin-orbital Hermiticity (s1, m1) <-> (s2, m2).
    ELPH_cmplx* dnr = NULL;
    ELPH_cmplx* herm_dst = dnsbare_cart;
    if (nsymq > 1)
    {
        dnr = calloc(dns_len, sizeof(ELPH_cmplx));
        CHECK_ALLOC(dnr);
        herm_dst = dnr;
    }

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
            if (nspinor == 1)
            {
                for (ND_int is = 0; is < nspin_hub; ++is)
                {
                    const ELPH_cmplx* src =
                        dnsbare_cart + base + is * ldim * ldim;
                    ELPH_cmplx* dst = herm_dst + base + is * ldim * ldim;
                    for (int m1 = 0; m1 < nlm; ++m1)
                    {
                        for (int m2 = m1; m2 < nlm; ++m2)
                        {
                            const ELPH_cmplx avg = 0.5 * (src[m1 * ldim + m2] +
                                                          src[m2 * ldim + m1]);
                            dst[m1 * ldim + m2] = avg;
                            dst[m2 * ldim + m1] = avg;
                        }
                    }
                }
            }
            else
            {
                for (int s1 = 0; s1 < 2; ++s1)
                {
                    for (int m1 = 0; m1 < nlm; ++m1)
                    {
                        const int p1 = s1 * nlm + m1;
                        for (int s2 = 0; s2 < 2; ++s2)
                        {
                            for (int m2 = 0; m2 < nlm; ++m2)
                            {
                                const int p2 = s2 * nlm + m2;
                                if (p2 < p1)
                                {
                                    continue;
                                }
                                const ELPH_cmplx* src12 =
                                    dnsbare_cart + base +
                                    (2 * s1 + s2) * ldim * ldim;
                                const ELPH_cmplx* src21 =
                                    dnsbare_cart + base +
                                    (2 * s2 + s1) * ldim * ldim;
                                ELPH_cmplx* dst12 = herm_dst + base +
                                                    (2 * s1 + s2) * ldim * ldim;
                                ELPH_cmplx* dst21 = herm_dst + base +
                                                    (2 * s2 + s1) * ldim * ldim;
                                const ELPH_cmplx avg =
                                    0.5 * (src12[m1 * ldim + m2] +
                                           conj(src21[m2 * ldim + m1]));
                                dst12[m1 * ldim + m2] = avg;
                                dst21[m2 * ldim + m1] = conj(avg);
                            }
                        }
                    }
                }
            }
        }
    }

    if (nsymq == 1)
    {
        free(gq_syms);
        return;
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

    // Precompute irt, rtau_cart, spatial matrices, SU(2) spin matrices, and
    // D_l matrices for each op in G_q.
    ND_int* irt = malloc(sizeof(ND_int) * nsymq * natom);
    CHECK_ALLOC(irt);
    ELPH_float* rtau = malloc(sizeof(ELPH_float) * nsymq * natom * 3);
    CHECK_ALLOC(rtau);
    ELPH_float* r_spatial_all = malloc(sizeof(ELPH_float) * nsymq * 9);
    CHECK_ALLOC(r_spatial_all);
    ELPH_cmplx* su2_all = malloc(sizeof(ELPH_cmplx) * nsymq * 4);
    CHECK_ALLOC(su2_all);
    ELPH_float* d_mats =
        calloc(nsymq * (lmax + 1) * ldim * ldim, sizeof(ELPH_float));
    CHECK_ALLOC(d_mats);

    const ELPH_float* atom_pos = lattice->atomic_pos;
    for (ND_int igq = 0; igq < nsymq; ++igq)
    {
        const struct symmetry* sym = phonon->ph_syms + gq_syms[igq];
        ELPH_float* r_sp = r_spatial_all + igq * 9;
        ELPH_float tau_sp[3];
        get_spatial_sym_part(sym, r_sp, tau_sp);
        SU2mat(sym->Rmat, nspinor, false, sym->time_rev, su2_all + igq * 4);

        ND_int* irt_op = irt + igq * natom;
        ELPH_float* rtau_op = rtau + igq * natom * 3;

        for (ND_int na = 0; na < natom; ++na)
        {
            ELPH_float r_rot[3];
            MatVec3f(r_sp, atom_pos + 3 * na, false, r_rot);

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
                    diff_cart[k] = r_rot[k] + tau_sp[k] - atom_pos[3 * nb + k];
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
                compute_dmat_l(l, r_sp, sphere_pts + l * ldim * 3,
                               y_orig_inv + l * ldim * ldim,
                               d_op + l * ldim * ldim);
            }
        }
    }

    ELPH_cmplx* dns_work = malloc(sizeof(ELPH_cmplx) * dns_len);
    CHECK_ALLOC(dns_work);
    ELPH_cmplx* tmp_mat = malloc(sizeof(ELPH_cmplx) * nspin_hub * ldim * ldim);
    CHECK_ALLOC(tmp_mat);
    ELPH_cmplx* orb_rot = malloc(sizeof(ELPH_cmplx) * nspin_hub * ldim * ldim);
    CHECK_ALLOC(orb_rot);

    // Step 2: Average over the magnetic/crystal small group G_q (both
    // spatial and time-reversal operations).
    memset(dns_work, 0, sizeof(ELPH_cmplx) * dns_len);
    for (ND_int igq = 0; igq < nsymq; ++igq)
    {
        const struct symmetry* sym = phonon->ph_syms + gq_syms[igq];
        apply_dns_sym_op(lattice, hub, q_bohr, r_spatial_all + igq * 9,
                         su2_all + igq * 4, irt + igq * natom,
                         rtau + igq * natom * 3,
                         d_mats + igq * (lmax + 1) * ldim * ldim, dnr, dns_work,
                         sym->time_rev, tmp_mat, orb_rot);
    }

    const ELPH_float inv_nsymq = 1.0 / nsymq;
    for (ND_int idx = 0; idx < dns_len; ++idx)
    {
        dnsbare_cart[idx] = dns_work[idx] * inv_nsymq;
    }

    free(orb_rot);
    free(tmp_mat);
    free(dns_work);
    free(dnr);
    free(d_mats);
    free(su2_all);
    free(r_spatial_all);
    free(rtau);
    free(irt);
    free(y_orig_inv);
    free(sphere_pts);
    free(need_l);
    free(gq_syms);
}
