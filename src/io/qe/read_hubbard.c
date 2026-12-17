#include <complex.h>
#include <ctype.h>
#include <limits.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/constants.h"
#include "common/cwalk/cwalk.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/numerical_func.h"
#include "common/omp_pragma_def.h"
#include "common/parallel.h"
#include "common/radial_proj.h"
#include "elphC.h"
#include "qe_io.h"
#include "wfc/wfc.h"

static bool parse_fortran_double(FILE* fp, const char delim, double* out)
{
    char buf[128];
    size_t pos = 0;
    int ch = 0;

    while ((ch = fgetc(fp)) != EOF && isspace((unsigned char)ch))
    {
    }
    if (ch == EOF)
    {
        return false;
    }

    while (ch != EOF && ch != delim && !isspace((unsigned char)ch))
    {
        if (pos + 1 < sizeof(buf))
        {
            if (ch == 'd' || ch == 'D')
            {
                ch = 'e';
            }
            buf[pos++] = ch;
        }
        ch = fgetc(fp);
    }
    buf[pos] = '\0';

    while (ch != EOF && ch != delim)
    {
        if (!isspace((unsigned char)ch))
        {
            return false;
        }
        ch = fgetc(fp);
    }
    if (ch != delim || pos == 0)
    {
        return false;
    }

    char* endptr = NULL;
    const double val = strtod(buf, &endptr);
    if (endptr == buf || *endptr != '\0')
    {
        return false;
    }
    *out = val;
    return true;
}

static void read_fortran_complex(FILE* fp, ELPH_cmplx* out)
{
    int ch = 0;
    while ((ch = fgetc(fp)) != EOF && isspace((unsigned char)ch))
    {
    }
    if (ch != '(')
    {
        error_msg("Expected '(' while reading Fortran complex number");
    }

    double re = 0.0;
    double im = 0.0;
    if (!parse_fortran_double(fp, ',', &re) ||
        !parse_fortran_double(fp, ')', &im))
    {
        error_msg("Error parsing Fortran complex pair (re, im)");
    }

    *out = re + I * im;
}

static void read_dns_array_qe(const char* dns_file,
                              const struct Lattice* lattice,
                              const struct Hubbard* hubbard, ELPH_cmplx* out)
{
    FILE* fp = fopen(dns_file, "r");
    if (fp == NULL)
    {
        error_msg(
            "Opening dnsbare/dnsscf file in ph_save failed. Ensure DFT+U "
            "preprocessing copied dnsbare* and dnsscf*.");
    }

    const ND_int natom = lattice->natom;
    const ND_int nspin_hub = hubbard->nspin_hub;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hubbard->ldim;

    // QE writes Fortran array dns(m1, m2, is, nah, mode) in column-major order:
    // m1 fastest, then m2, then is, then nah, then mode.
    for (ND_int imode = 0; imode < nmodes; ++imode)
    {
        for (ND_int nah = 0; nah < natom; ++nah)
        {
            for (ND_int is = 0; is < nspin_hub; ++is)
            {
                for (ND_int m2 = 0; m2 < ldim; ++m2)
                {
                    for (ND_int m1 = 0; m1 < ldim; ++m1)
                    {
                        ELPH_cmplx val = 0.0;
                        read_fortran_complex(fp, &val);
                        const ND_int idx =
                            (((imode * natom + nah) * nspin_hub + is) * ldim +
                             m1) *
                                ldim +
                            m2;
                        out[idx] = val;
                    }
                }
            }
        }
    }

    fclose(fp);
}

void read_occup_txt_qe(const char* occup_file, const struct Lattice* lattice,
                       struct Hubbard* hubbard)
{
    if (!hubbard || !hubbard->is_hubbard || hubbard->ldim <= 0)
    {
        return;
    }

    FILE* fp = fopen(occup_file, "r");
    if (fp == NULL)
    {
        error_msg(
            "Opening occup.txt in ph_save failed. Make sure DFT+U "
            "preprocessing copied occup.txt.");
    }

    const ND_int natom = lattice->natom;
    const ND_int nspin_hub = hubbard->nspin_hub;
    const ND_int ldim = hubbard->ldim;
    const ND_int ntotal = natom * nspin_hub * ldim * ldim;
    const bool is_noncolin = (lattice->nspinor == 2);

    free(hubbard->ns);
    hubbard->ns = malloc(sizeof(ELPH_cmplx) * ntotal);
    CHECK_ALLOC(hubbard->ns);

    // QE write_scf writes Fortran array rho%ns(m1, m2, is, na) (real) or
    // rho%ns_nc(m1, m2, is, na) (complex) in column-major order:
    // m1 fastest, then m2, then is, then na.
    for (ND_int na = 0; na < natom; ++na)
    {
        for (ND_int is = 0; is < nspin_hub; ++is)
        {
            for (ND_int m2 = 0; m2 < ldim; ++m2)
            {
                for (ND_int m1 = 0; m1 < ldim; ++m1)
                {
                    ELPH_cmplx val = 0.0;
                    if (is_noncolin)
                    {
                        read_fortran_complex(fp, &val);
                    }
                    else
                    {
                        double re = 0.0;
                        if (fscanf(fp, "%lf", &re) != 1)
                        {
                            fclose(fp);
                            error_msg(
                                "Error reading occupation matrix from "
                                "occup.txt");
                        }
                        val = re;
                    }
                    const ND_int idx =
                        ((na * nspin_hub + is) * ldim + m1) * ldim + m2;
                    hubbard->ns[idx] = val;
                }
            }
        }
    }

    fclose(fp);
}

void read_dnsbare_qe(const char* dnsbare_file, const struct Lattice* lattice,
                     const struct Hubbard* hubbard, ELPH_cmplx* dnsbare_cart)
{
    if (!hubbard || !hubbard->is_hubbard || hubbard->ldim <= 0)
    {
        return;
    }
    read_dns_array_qe(dnsbare_file, lattice, hubbard, dnsbare_cart);
}

void read_dnsscf_qe(const char* dnsscf_file, const struct Lattice* lattice,
                    const struct Hubbard* hubbard, const ELPH_cmplx* eig,
                    const ELPH_cmplx* pats, ELPH_cmplx* dnsscf_mode)
{
    if (!hubbard || !hubbard->is_hubbard || hubbard->ldim <= 0)
    {
        return;
    }

    const ND_int natom = lattice->natom;
    const ND_int nspin_hub = hubbard->nspin_hub;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hubbard->ldim;
    const ND_int rest = natom * nspin_hub * ldim * ldim;
    const ND_int ntotal = nmodes * rest;

    ELPH_cmplx* dnsscf_pat = malloc(sizeof(ELPH_cmplx) * ntotal);
    CHECK_ALLOC(dnsscf_pat);

    ELPH_cmplx* eig_pat = malloc(sizeof(ELPH_cmplx) * nmodes * nmodes);
    CHECK_ALLOC(eig_pat);

    read_dns_array_qe(dnsscf_file, lattice, hubbard, dnsscf_pat);

    // eig_pat[nu, ipat] = sum_icart eig[nu, icart] * conj(pats[ipat, icart])
    matmul_cmplx('N', 'C', eig, pats, eig_pat, 1.0, 0.0, nmodes, nmodes, nmodes,
                 nmodes, nmodes, nmodes);

    // dnsscf_mode[nu, rest] = sum_ipat eig_pat[nu, ipat] * dnsscf_pat[ipat,
    // rest]
    matmul_cmplx('N', 'N', eig_pat, dnsscf_pat, dnsscf_mode, 1.0, 0.0, nmodes,
                 rest, rest, nmodes, rest, nmodes);

    free(eig_pat);
    free(dnsscf_pat);
}

static void compute_dnsbare_internal_qe(const struct WFC* wfcs,
                                        const struct Lattice* lattice,
                                        const struct Pseudo* pseudo,
                                        ELPH_cmplx* dnsbare_cart,
                                        const struct ELPH_MPI_Comms* Comm)
{
    const struct Hubbard* hub = pseudo->hubbard;
    if (!hub->has_occ || !hub->band_occ)
    {
        error_msg(
            "dnsbare file not found in ph_save and occupied band weights are "
            "unavailable (use start_bnd = 1 including all occupied bands, or "
            "provide dnsbare* in ph_save).");
    }

    const ND_int nmodes = lattice->nmodes;
    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int nspinor = lattice->nspinor;
    const ND_int nspin_hub = hub->nspin_hub;
    const ND_int nbnds = lattice->nbnds;
    const ND_int nibz = lattice->nkpts_iBZ;
    const ND_int nk_bz = lattice->nkpts_BZ;
    const ND_int ldim = hub->ldim;
    const ND_int dns_len = nmodes * natom * nspin_hub * ldim * ldim;
    const ND_int nsets = nspin * nbnds;
    const ND_int ncols = nsets * nspinor;

    memset(dnsbare_cart, 0, sizeof(ELPH_cmplx) * dns_len);

    ND_int max_npw_loc = 0;
    for (ND_int ik = 0; ik < nibz; ++ik)
    {
        if (wfcs[ik].npw_loc > max_npw_loc)
        {
            max_npw_loc = wfcs[ik].npw_loc;
        }
    }

    ELPH_float* g_rot_cart =
        malloc(sizeof(ELPH_float) * 3 * MAX(max_npw_loc, 1));
    CHECK_ALLOC(g_rot_cart);
    ELPH_float* kg_rot_cart =
        malloc(sizeof(ELPH_float) * 3 * MAX(max_npw_loc, 1));
    CHECK_ALLOC(kg_rot_cart);
    ELPH_float* kg_rot_crys =
        malloc(sizeof(ELPH_float) * 3 * MAX(max_npw_loc, 1));
    CHECK_ALLOC(kg_rot_crys);

    ELPH_cmplx* wfc_bz =
        malloc(sizeof(ELPH_cmplx) * MAX(nsets * nspinor * max_npw_loc, 1));
    CHECK_ALLOC(wfc_bz);
    ELPH_cmplx* phi_G =
        malloc(sizeof(ELPH_cmplx) * MAX(ldim * 4 * max_npw_loc, 1));
    CHECK_ALLOC(phi_G);
    ELPH_cmplx* proj = calloc(ldim * 4 * ncols, sizeof(ELPH_cmplx));
    CHECK_ALLOC(proj);

    const ELPH_float inv_nk = 1.0 / nk_bz;
    const ELPH_float kzero[3] = {0.0, 0.0, 0.0};

    for (ND_int ikbz = 0; ikbz < nk_bz; ++ikbz)
    {
        if (ikbz % Comm->nkpools != Comm->commRq_rank)
        {
            continue;
        }

        const int ik = lattice->kmap[2 * ikbz];
        const int isym = lattice->kmap[2 * ikbz + 1];
        const ELPH_float* symR = lattice->syms[isym].Rmat;
        const ELPH_float* sym_tau = lattice->syms[isym].tau;
        const bool timerev = lattice->syms[isym].time_rev;
        const ELPH_float* k_cart = lattice->kpt_fullBZ + 3 * ikbz;

        const ND_int npw = wfcs[ik].npw_loc;
        const ELPH_float* g_ibz = wfcs[ik].gvec;

        rotateGvecs(g_ibz, symR, npw, lattice->alat_vec, false, false, NULL,
                    g_rot_cart);
        ELPH_OMP_PAR_FOR
        for (ND_int ig = 0; ig < npw; ++ig)
        {
            kg_rot_cart[3 * ig + 0] = k_cart[0] + g_rot_cart[3 * ig + 0];
            kg_rot_cart[3 * ig + 1] = k_cart[1] + g_rot_cart[3 * ig + 1];
            kg_rot_cart[3 * ig + 2] = k_cart[2] + g_rot_cart[3 * ig + 2];
        }
        matmul_float('N', 'N', kg_rot_cart, lattice->alat_vec, kg_rot_crys, 1.0,
                     0.0, 3, 3, 3, npw, 3, 3);

        ELPH_float tau_crys[3];
        MatVec3f(lattice->blat_vec, sym_tau, true, tau_crys);
        for (int xi = 0; xi < 3; ++xi)
        {
            tau_crys[xi] /= (2.0 * ELPH_PI);
        }

        ELPH_cmplx su2[4] = {1, 0, 0, 1};
        SU2mat(symR, nspinor, false, timerev, su2);

        memcpy(wfc_bz, wfcs[ik].wfc, sizeof(ELPH_cmplx) * ncols * npw);
        for (ND_int iset = 0; iset < nsets; ++iset)
        {
            ELPH_cmplx* wfc_tmp = wfc_bz + iset * nspinor * npw;
            su2rotate(nspinor, npw, 1, su2, wfc_tmp);
            apply_trans_wfc(tau_crys, kzero, nspinor, npw, kg_rot_crys, wfc_tmp,
                            false);
        }

        const char blas_k = timerev ? 'T' : 'C';

        for (ND_int ia = 0; ia < natom; ++ia)
        {
            const int itype = lattice->atom_type[ia];
            if (!hub->species_has_hubbard[itype])
            {
                continue;
            }
            const int l = hub->l[itype];
            const ND_int ld = 2 * l + 1;

            compute_hubbard_atomic_proj_pw(pseudo, kg_rot_cart, npw,
                                           lattice->atomic_pos + 3 * ia, itype,
                                           false, true, phi_G);

            matmul_cmplx('N', blas_k, phi_G, wfc_bz, proj, 1.0, 0.0, npw, npw,
                         ncols, 4 * ld, ncols, npw);

            const ND_int reduce_cnt = 4 * ld * ncols;
            if (Comm->commK_rank == 0)
            {
                int mpi_error =
                    MPI_Reduce(MPI_IN_PLACE, proj, reduce_cnt, ELPH_MPI_cmplx,
                               MPI_SUM, 0, Comm->commK);
                MPI_error_msg(mpi_error);
            }
            else
            {
                int mpi_error =
                    MPI_Reduce(proj, proj, reduce_cnt, ELPH_MPI_cmplx, MPI_SUM,
                               0, Comm->commK);
                MPI_error_msg(mpi_error);
                continue;
            }

            // Norm-conserving bare derivative vanishes unless nah == ia.
            for (ND_int icart = 0; icart < 3; ++icart)
            {
                const ND_int imode = 3 * ia + icart;
                ELPH_cmplx* dst_base = dnsbare_cart + (imode * natom + ia) *
                                                          nspin_hub * ldim *
                                                          ldim;

                for (ND_int ispin = 0; ispin < nspin; ++ispin)
                {
                    const ELPH_float* occ_k =
                        hub->band_occ + (ispin * nibz + ik) * nbnds;
                    for (ND_int s1 = 0; s1 < nspinor; ++s1)
                    {
                        for (ND_int s2 = 0; s2 < nspinor; ++s2)
                        {
                            const ND_int is_hub =
                                (nspinor == 2) ? (2 * s1 + s2) : ispin;
                            ELPH_cmplx* dst = dst_base + is_hub * ldim * ldim;

                            for (ND_int m1 = 0; m1 < ld; ++m1)
                            {
                                const ELPH_cmplx* p1_0 =
                                    proj + (m1 * 4 + 0) * ncols +
                                    ispin * nbnds * nspinor + s1;
                                const ELPH_cmplx* p1_d =
                                    proj + (m1 * 4 + 1 + icart) * ncols +
                                    ispin * nbnds * nspinor + s1;

                                for (ND_int m2 = 0; m2 < ld; ++m2)
                                {
                                    const ELPH_cmplx* p2_0 =
                                        proj + (m2 * 4 + 0) * ncols +
                                        ispin * nbnds * nspinor + s2;
                                    const ELPH_cmplx* p2_d =
                                        proj + (m2 * 4 + 1 + icart) * ncols +
                                        ispin * nbnds * nspinor + s2;

                                    ELPH_cmplx acc = 0.0;
                                    for (ND_int ib = 0; ib < nbnds; ++ib)
                                    {
                                        const ELPH_float w = occ_k[ib] * inv_nk;
                                        if (w == 0.0)
                                        {
                                            continue;
                                        }
                                        const ELPH_cmplx a0 =
                                            p1_0[ib * nspinor];
                                        const ELPH_cmplx ad =
                                            p1_d[ib * nspinor];
                                        const ELPH_cmplx b0 =
                                            p2_0[ib * nspinor];
                                        const ELPH_cmplx bd =
                                            p2_d[ib * nspinor];
                                        acc +=
                                            w * (ad * conj(b0) + a0 * conj(bd));
                                    }
                                    dst[m1 * ldim + m2] += acc;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (Comm->commK_rank == 0)
    {
        int mpi_error = MPI_Allreduce(MPI_IN_PLACE, dnsbare_cart, dns_len,
                                      ELPH_MPI_cmplx, MPI_SUM, Comm->commRq);
        MPI_error_msg(mpi_error);
    }
    int mpi_error =
        MPI_Bcast(dnsbare_cart, dns_len, ELPH_MPI_cmplx, 0, Comm->commK);
    MPI_error_msg(mpi_error);

    free(proj);
    free(phi_G);
    free(wfc_bz);
    free(kg_rot_crys);
    free(kg_rot_cart);
    free(g_rot_cart);
}

void get_hubbard_dns_qe(const char* ph_save_dir, const ND_int iq_BZ,
                        const struct WFC* wfcs, struct Lattice* lattice,
                        const struct Pseudo* pseudo, const ELPH_cmplx* eigVec,
                        const bool read_scf, ELPH_cmplx* dnsbare_cart,
                        ELPH_cmplx* dnsscf_mode,
                        const struct ELPH_MPI_Comms* Comm)
{
    const struct Hubbard* hubbard = pseudo->hubbard;
    if (!hubbard || !hubbard->is_hubbard || hubbard->ldim <= 0)
    {
        return;
    }

    const ND_int nmodes = lattice->nmodes;
    const ND_int natom = lattice->natom;
    const ND_int nspin_hub = hubbard->nspin_hub;
    const ND_int ldim = hubbard->ldim;
    const ND_int dns_len = nmodes * natom * nspin_hub * ldim * ldim;

    CHECK_OVERFLOW_ERROR(dns_len, INT_MAX - 10);

    const size_t tmp_len = strlen(ph_save_dir) + 64;
    char* tmp_path = malloc(tmp_len);
    CHECK_ALLOC(tmp_path);

    bool dnsbare_file_exists = false;
    char small_buf[48];
    snprintf(small_buf, sizeof(small_buf), "dnsbare%lld", iq_BZ + 1);
    cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);

    if (Comm->commQ_rank == 0)
    {
        FILE* fp_chk = fopen(tmp_path, "r");
        if (fp_chk != NULL)
        {
            dnsbare_file_exists = true;
            fclose(fp_chk);
        }
    }
    int mpi_error =
        MPI_Bcast(&dnsbare_file_exists, 1, MPI_C_BOOL, 0, Comm->commQ);
    MPI_error_msg(mpi_error);

    if (dnsbare_file_exists)
    {
        if (Comm->commRq_rank == 0)
        {
            read_dnsbare_qe(tmp_path, lattice, hubbard, dnsbare_cart);
        }
        mpi_error =
            MPI_Bcast(dnsbare_cart, dns_len, ELPH_MPI_cmplx, 0, Comm->commRq);
        MPI_error_msg(mpi_error);
    }
    else
    {
        compute_dnsbare_internal_qe(wfcs, lattice, pseudo, dnsbare_cart, Comm);
    }

    if (read_scf && dnsscf_mode != NULL)
    {
        if (Comm->commRq_rank == 0)
        {
            ELPH_cmplx* pat_vecs = malloc(sizeof(ELPH_cmplx) * nmodes * nmodes);
            CHECK_ALLOC(pat_vecs);

            snprintf(small_buf, sizeof(small_buf), "patterns.%lld.xml",
                     iq_BZ + 1);
            cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);
            read_pattern_qe(tmp_path, lattice, pat_vecs);

            snprintf(small_buf, sizeof(small_buf), "dnsscf%lld", iq_BZ + 1);
            cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);
            read_dnsscf_qe(tmp_path, lattice, hubbard, eigVec, pat_vecs,
                           dnsscf_mode);

            free(pat_vecs);
        }
        mpi_error =
            MPI_Bcast(dnsscf_mode, dns_len, ELPH_MPI_cmplx, 0, Comm->commRq);
        MPI_error_msg(mpi_error);
    }

    free(tmp_path);
}
