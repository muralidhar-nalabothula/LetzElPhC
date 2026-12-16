#include <complex.h>
#include <ctype.h>
#include <limits.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/cwalk/cwalk.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/numerical_func.h"
#include "elphC.h"
#include "qe_io.h"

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
            buf[pos++] = (char)ch;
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

    *out = (ELPH_cmplx)(re + I * im);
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
    const ND_int nspin = lattice->nspin;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hubbard->ldim;

    // QE writes Fortran array dns(m1, m2, is, nah, mode) in column-major order:
    // m1 fastest, then m2, then is, then nah, then mode.
    for (ND_int imode = 0; imode < nmodes; ++imode)
    {
        for (ND_int nah = 0; nah < natom; ++nah)
        {
            for (ND_int is = 0; is < nspin; ++is)
            {
                for (ND_int m2 = 0; m2 < ldim; ++m2)
                {
                    for (ND_int m1 = 0; m1 < ldim; ++m1)
                    {
                        ELPH_cmplx val = 0.0;
                        read_fortran_complex(fp, &val);
                        const ND_int idx =
                            (((imode * natom + nah) * nspin + is) * ldim + m1) *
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
    const ND_int nspin = lattice->nspin;
    const ND_int ldim = hubbard->ldim;
    const ND_int ntotal = natom * nspin * ldim * ldim;

    free(hubbard->ns);
    hubbard->ns = malloc((size_t)ntotal * sizeof(ELPH_float));
    CHECK_ALLOC(hubbard->ns);

    // QE write_scf writes Fortran array rho%ns(m1, m2, is, na) in column-major
    // order: m1 fastest, then m2, then is, then na.
    for (ND_int na = 0; na < natom; ++na)
    {
        for (ND_int is = 0; is < nspin; ++is)
        {
            for (ND_int m2 = 0; m2 < ldim; ++m2)
            {
                for (ND_int m1 = 0; m1 < ldim; ++m1)
                {
                    double val = 0.0;
                    if (fscanf(fp, "%lf", &val) != 1)
                    {
                        fclose(fp);
                        error_msg(
                            "Error reading occupation matrix from occup.txt");
                    }
                    const ND_int idx =
                        ((na * nspin + is) * ldim + m1) * ldim + m2;
                    hubbard->ns[idx] = (ELPH_float)val;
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
    const ND_int nspin = lattice->nspin;
    const ND_int nmodes = lattice->nmodes;
    const ND_int ldim = hubbard->ldim;
    const ND_int rest = natom * nspin * ldim * ldim;
    const ND_int ntotal = nmodes * rest;

    ELPH_cmplx* dnsscf_pat = malloc((size_t)ntotal * sizeof(ELPH_cmplx));
    CHECK_ALLOC(dnsscf_pat);

    ELPH_cmplx* eig_pat = malloc((size_t)nmodes * nmodes * sizeof(ELPH_cmplx));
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

void get_hubbard_dns_qe(const char* ph_save_dir, const ND_int iq_BZ,
                        struct Lattice* lattice, const struct Hubbard* hubbard,
                        const ELPH_cmplx* eigVec, const bool read_scf,
                        ELPH_cmplx* dnsbare_cart, ELPH_cmplx* dnsscf_mode,
                        const struct ELPH_MPI_Comms* Comm)
{
    if (!hubbard || !hubbard->is_hubbard || hubbard->ldim <= 0)
    {
        return;
    }

    const ND_int nmodes = lattice->nmodes;
    const ND_int natom = lattice->natom;
    const ND_int nspin = lattice->nspin;
    const ND_int ldim = hubbard->ldim;
    const ND_int dns_len = nmodes * natom * nspin * ldim * ldim;

    const ND_int max_int_val = ((ND_int)INT_MAX) - 10;
    if (dns_len > max_int_val)
    {
        error_msg("Buffer overflow in get_hubbard_dns_qe. Contact developer");
    }

    if (Comm->commRq_rank == 0)
    {
        const size_t tmp_len = strlen(ph_save_dir) + 64;
        char* tmp_path = malloc(tmp_len);
        CHECK_ALLOC(tmp_path);

        char small_buf[48];
        snprintf(small_buf, sizeof(small_buf), "dnsbare%d", (int)(iq_BZ + 1));
        cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);
        read_dnsbare_qe(tmp_path, lattice, hubbard, dnsbare_cart);

        if (read_scf && dnsscf_mode != NULL)
        {
            ELPH_cmplx* pat_vecs =
                malloc(sizeof(ELPH_cmplx) * (size_t)nmodes * nmodes);
            CHECK_ALLOC(pat_vecs);

            snprintf(small_buf, sizeof(small_buf), "patterns.%d.xml",
                     (int)(iq_BZ + 1));
            cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);
            read_pattern_qe(tmp_path, lattice, pat_vecs);

            snprintf(small_buf, sizeof(small_buf), "dnsscf%d",
                     (int)(iq_BZ + 1));
            cwk_path_join(ph_save_dir, small_buf, tmp_path, tmp_len);
            read_dnsscf_qe(tmp_path, lattice, hubbard, eigVec, pat_vecs,
                           dnsscf_mode);

            free(pat_vecs);
        }

        free(tmp_path);
    }

    int mpi_error =
        MPI_Bcast(dnsbare_cart, (int)dns_len, ELPH_MPI_cmplx, 0, Comm->commRq);
    MPI_error_msg(mpi_error);

    if (read_scf && dnsscf_mode != NULL)
    {
        mpi_error = MPI_Bcast(dnsscf_mode, (int)dns_len, ELPH_MPI_cmplx, 0,
                              Comm->commRq);
        MPI_error_msg(mpi_error);
    }
}
