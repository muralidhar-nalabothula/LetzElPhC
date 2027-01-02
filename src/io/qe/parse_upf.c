/*
This file contains functions that parse UPF (v1 and v2) pseudopotential files
for local potentials, radial grids, atomic orbitals ("atomic"), and
Kleinman-Bylander projectors ("kb").
*/

#include "parse_upf.h"

#include <complex.h>
#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/constants.h"
#include "common/dtypes.h"
#include "common/error.h"
#include "common/free_dtypes.h"
#include "common/init_dtypes.h"
#include "common/numerical_func.h"
#include "common/string_func.h"
#include "elphC.h"
#include "io/ezxml/ezxml.h"

struct upf_parse_flags
{
    bool want_atomic;
    bool want_kb;
};

static struct upf_parse_flags decode_upf_proj_key(const char* key);

static void alloc_radial_proj_set(struct Radial_proj_set* set, ND_int nchan,
                                  ND_int ngrid);

static void normalize_orbital_label(char* label);

static bool parse_upf_bool_attr(const char* attr);

static void trim_attr_copy(const char* attr, char* out, size_t out_size);

static ND_int parse_upf_floats(const char* str, ELPH_float* out, ND_int max_n,
                               const char** end_ptr);

static bool parse_upf1_addinfo(ezxml_t upfFP, ND_int nwfc, ELPH_float* j_out);

static bool read_upf_line(const char** ptr, char* line_buf, size_t buf_size);

static void parse_upf_common_mesh_vloc(ezxml_t upfFP,
                                       struct local_pseudo* loc_pseudo,
                                       ND_int ngrid, ELPH_float Zval,
                                       const char* format_tag);

static void canonicalize_kb_projectors(struct Radial_proj_set* kb, ND_int ngrid,
                                       const ELPH_float* beta_raw,
                                       ELPH_float* dij, bool has_so);

static void parse_upf2_atomic(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                              ND_int nwfc);

static void parse_upf2_kb(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                          ND_int nbeta);

static void parse_upf1_atomic(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                              ND_int nwfc);

static void parse_upf1_kb(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                          ND_int nbeta);

static void parse_upf2(FILE* fp, struct upf_parse_flags flags,
                       struct local_pseudo* loc_pseudo);

static void parse_upf1(FILE* fp, struct upf_parse_flags flags,
                       struct local_pseudo* loc_pseudo);

static int get_upf_version(FILE* fp);

// ===================================================================================

void parse_upf(const char* filename, const char* key,
               struct local_pseudo* loc_pseudo)
{
    struct upf_parse_flags flags = decode_upf_proj_key(key);

    free_local_pseudo_type(loc_pseudo);
    init_local_pseudo_type(loc_pseudo);

    FILE* fp = fopen(filename, "r");
    if (fp == NULL)
    {
        error_msg("Unable to open the upf file");
    }

    int upf_version = get_upf_version(fp);

    if (upf_version == 1)
    {
        parse_upf1(fp, flags, loc_pseudo);
    }
    else if (upf_version == 2)
    {
        parse_upf2(fp, flags, loc_pseudo);
    }
    else
    {
        error_msg("Only UPF-1 or UPF-2 file formats supported");
    }
    fclose(fp);
}

static struct upf_parse_flags decode_upf_proj_key(const char* key)
{
    struct upf_parse_flags flags = {false, false};
    if (!key)
    {
        return flags;
    }

    char key_buf[32];
    strlcpy_custom(key_buf, key, sizeof(key_buf));
    lowercase_str(key_buf);

    if (strcmp(key_buf, "local") == 0)
    {
        return flags;
    }
    if (strcmp(key_buf, "atomic") == 0)
    {
        flags.want_atomic = true;
        return flags;
    }
    if (strcmp(key_buf, "kb") == 0)
    {
        flags.want_kb = true;
        return flags;
    }
    if (strcmp(key_buf, "all") == 0)
    {
        flags.want_atomic = true;
        flags.want_kb = true;
        return flags;
    }

    error_msg("Unknown UPF projector key (expected local, atomic, kb, or all)");
    return flags;
}

static void alloc_radial_proj_set(struct Radial_proj_set* set, ND_int nchan,
                                  ND_int ngrid)
{
    free_Radial_proj_set_type(set);
    set->nchan = nchan;
    if (nchan <= 0)
    {
        return;
    }

    set->l = calloc(nchan, sizeof(int));
    CHECK_ALLOC(set->l);

    set->ngrid = calloc(nchan, sizeof(ND_int));
    CHECK_ALLOC(set->ngrid);

    set->weight = calloc(nchan, sizeof(ELPH_float));
    CHECK_ALLOC(set->weight);

    set->j = calloc(nchan, sizeof(ELPH_float));
    CHECK_ALLOC(set->j);

    set->label = calloc(nchan * 16, sizeof(char));
    CHECK_ALLOC(set->label);

    set->radial = calloc(nchan * ngrid, sizeof(ELPH_float));
    CHECK_ALLOC(set->radial);
}

static void normalize_orbital_label(char* label)
{
    if (!label)
    {
        return;
    }
    const char* start = label;
    while (*start != '\0' && isspace((unsigned char)*start))
    {
        ++start;
    }
    size_t len = strlen(start);
    while (len > 0 && isspace((unsigned char)start[len - 1]))
    {
        --len;
    }
    if (start != label && len > 0)
    {
        memmove(label, start, len);
    }
    label[len] = '\0';
    for (size_t i = 0; i < len; ++i)
    {
        label[i] = toupper((unsigned char)label[i]);
    }
}

static bool parse_upf_bool_attr(const char* attr)
{
    if (!attr)
    {
        return false;
    }
    while (*attr != '\0' && isspace((unsigned char)*attr))
    {
        ++attr;
    }
    if (*attr == '.')
    {
        ++attr;
    }
    return (*attr == 'T' || *attr == 't');
}

static void trim_attr_copy(const char* attr, char* out, size_t out_size)
{
    if (!out || out_size == 0)
    {
        return;
    }
    out[0] = '\0';
    if (!attr)
    {
        return;
    }
    while (*attr != '\0' && isspace((unsigned char)*attr))
    {
        ++attr;
    }
    size_t len = strlen(attr);
    while (len > 0 && isspace((unsigned char)attr[len - 1]))
    {
        --len;
    }
    if (len >= out_size)
    {
        len = out_size - 1;
    }
    memcpy(out, attr, len);
    out[len] = '\0';
}

static ND_int parse_upf_floats(const char* str, ELPH_float* out, ND_int max_n,
                               const char** end_ptr)
{
    if (end_ptr)
    {
        *end_ptr = str;
    }
    if (!str || max_n <= 0)
    {
        return 0;
    }
    const char* p = str;
    ND_int count = 0;
    char tok_buf[128];
    while (count < max_n)
    {
        while (*p != '\0' && isspace((unsigned char)*p))
        {
            ++p;
        }
        if (*p == '\0')
        {
            break;
        }
        const char* tok_start = p;
        size_t len = 0;
        while (*p != '\0' && !isspace((unsigned char)*p))
        {
            if (len + 1 >= sizeof(tok_buf))
            {
                if (end_ptr)
                {
                    *end_ptr = tok_start;
                }
                return count;
            }
            char c = *p++;
            if (c == 'd' || c == 'D')
            {
                c = 'e';
            }
            tok_buf[len++] = c;
        }
        tok_buf[len] = '\0';
        char* num_end = NULL;
        double val = strtod(tok_buf, &num_end);
        if (num_end != tok_buf + len)
        {
            if (end_ptr)
            {
                *end_ptr = tok_start;
            }
            return count;
        }
        out[count++] = val;
    }
    if (end_ptr)
    {
        *end_ptr = p;
    }
    return count;
}

static bool read_upf_line(const char** ptr, char* line_buf, size_t buf_size)
{
    const char* p = *ptr;
    while (*p != '\0' && isspace((unsigned char)*p))
    {
        ++p;
    }
    if (*p == '\0')
    {
        *ptr = p;
        return false;
    }

    const char* line_end = strchr(p, '\n');
    size_t line_len = strlen(p);
    if (line_end)
    {
        line_len = line_end - p;
    }

    size_t copy_len = line_len < buf_size - 1 ? line_len : buf_size - 1;
    memcpy(line_buf, p, copy_len);
    line_buf[copy_len] = '\0';

    *ptr = line_end ? (line_end + 1) : (p + line_len);
    return true;
}

static void parse_upf_common_mesh_vloc(ezxml_t upfFP,
                                       struct local_pseudo* loc_pseudo,
                                       ND_int ngrid, ELPH_float Zval,
                                       const char* format_tag)
{
    ezxml_t mesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_R", -1);
    if (mesh == NULL || !mesh->txt)
    {
        error_msg("Reading radial mesh from pseudo potential file failed");
    }

    ezxml_t dmesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_RAB", -1);
    if (dmesh == NULL || !dmesh->txt)
    {
        error_msg("Reading radial rab from pseudo potential file failed");
    }

    ezxml_t loc_pot = ezxml_get(upfFP, "PP_LOCAL", -1);
    if (loc_pot == NULL || !loc_pot->txt)
    {
        error_msg("Reading local part from pseudo potential file failed");
    }

    loc_pseudo->ngrid = ngrid;
    loc_pseudo->Zval = Zval;

    loc_pseudo->Vloc_atomic = malloc(sizeof(ELPH_float) * ngrid);
    CHECK_ALLOC(loc_pseudo->Vloc_atomic);

    loc_pseudo->r_grid = malloc(sizeof(ELPH_float) * ngrid);
    CHECK_ALLOC(loc_pseudo->r_grid);

    loc_pseudo->rab_grid = malloc(sizeof(ELPH_float) * ngrid);
    CHECK_ALLOC(loc_pseudo->rab_grid);

    if (parse_upf_floats(loc_pot->txt, loc_pseudo->Vloc_atomic, ngrid, NULL) !=
        ngrid)
    {
        fprintf(stderr, "Error parsing PP_LOCAL from %s\n", format_tag);
        error_msg("Parsing local potential from UPF failed");
    }
    if (parse_upf_floats(mesh->txt, loc_pseudo->r_grid, ngrid, NULL) != ngrid)
    {
        fprintf(stderr, "Error parsing PP_R from %s\n", format_tag);
        error_msg("Parsing radial mesh from UPF failed");
    }
    if (parse_upf_floats(dmesh->txt, loc_pseudo->rab_grid, ngrid, NULL) !=
        ngrid)
    {
        fprintf(stderr, "Error parsing PP_RAB from %s\n", format_tag);
        error_msg("Parsing Rab from UPF failed");
    }
}

static void canonicalize_kb_projectors(struct Radial_proj_set* kb, ND_int ngrid,
                                       const ELPH_float* beta_raw,
                                       ELPH_float* dij, bool has_so)
{
    const ND_int nbeta = kb->nchan;
    if (nbeta <= 0)
    {
        return;
    }

    ELPH_float max_offdiag = 0.0;
    for (ND_int i = 0; i < nbeta; ++i)
    {
        for (ND_int k = i + 1; k < nbeta; ++k)
        {
            ELPH_float sym_val =
                0.5 * (dij[i * nbeta + k] + dij[k * nbeta + i]);
            dij[i * nbeta + k] = sym_val;
            dij[k * nbeta + i] = sym_val;
            ELPH_float abs_val = fabs(sym_val);
            if (abs_val > max_offdiag)
            {
                max_offdiag = abs_val;
            }
            if (abs_val > ELPH_EPS6 &&
                (kb->l[i] != kb->l[k] ||
                 (has_so && fabs(kb->j[i] - kb->j[k]) > ELPH_EPS)))
            {
                error_msg("Unsupported cross-(l,j) coupling in UPF PP_DIJ");
            }
        }
    }

    if (max_offdiag <= ELPH_EPS6)
    {
        memcpy(kb->radial, beta_raw, sizeof(ELPH_float) * nbeta * ngrid);
        for (ND_int ib = 0; ib < nbeta; ++ib)
        {
            kb->weight[ib] = dij[ib * nbeta + ib];
        }
        return;
    }

    // Diagonalize PP_DIJ independently inside each (l, j) manifold
    // so eigenvectors cannot mix channels with different angular momentum.
    bool* done = calloc(nbeta, sizeof(bool));
    CHECK_ALLOC(done);
    ND_int* grp = malloc(sizeof(ND_int) * nbeta);
    CHECK_ALLOC(grp);

    for (ND_int i = 0; i < nbeta; ++i)
    {
        if (done[i])
        {
            continue;
        }
        ND_int m = 0;
        for (ND_int k = i; k < nbeta; ++k)
        {
            if (done[k])
            {
                continue;
            }
            if (kb->l[k] == kb->l[i] &&
                (!has_so || fabs(kb->j[k] - kb->j[i]) <= ELPH_EPS))
            {
                grp[m++] = k;
                done[k] = true;
            }
        }

        bool grp_diag = true;
        for (ND_int a = 0; a < m && grp_diag; ++a)
        {
            for (ND_int b = a + 1; b < m; ++b)
            {
                if (fabs(dij[grp[a] * nbeta + grp[b]]) > ELPH_EPS6)
                {
                    grp_diag = false;
                    break;
                }
            }
        }

        if (grp_diag)
        {
            for (ND_int a = 0; a < m; ++a)
            {
                ND_int idx = grp[a];
                kb->weight[idx] = dij[idx * nbeta + idx];
                memcpy(kb->radial + idx * ngrid, beta_raw + idx * ngrid,
                       sizeof(ELPH_float) * ngrid);
            }
            continue;
        }

        ELPH_cmplx* hmat = calloc(m * m, sizeof(ELPH_cmplx));
        CHECK_ALLOC(hmat);
        ELPH_float* evals = malloc(sizeof(ELPH_float) * m);
        CHECK_ALLOC(evals);

        ND_int max_ng = 0;
        for (ND_int a = 0; a < m; ++a)
        {
            if (kb->ngrid[grp[a]] > max_ng)
            {
                max_ng = kb->ngrid[grp[a]];
            }
            for (ND_int b = 0; b < m; ++b)
            {
                hmat[a * m + b] = dij[grp[a] * nbeta + grp[b]];
            }
        }

        if (diagonalize_hermitian('V', 'U', m, m, hmat, evals) != 0)
        {
            error_msg("Failed to diagonalize UPF PP_DIJ block");
        }

        for (ND_int a = 0; a < m; ++a)
        {
            ND_int idx_a = grp[a];
            kb->weight[idx_a] = evals[a];
            kb->ngrid[idx_a] = max_ng;
            ELPH_float* out_rad = kb->radial + idx_a * ngrid;
            memset(out_rad, 0, sizeof(ELPH_float) * ngrid);
            for (ND_int b = 0; b < m; ++b)
            {
                const ELPH_float coeff = creal(hmat[a * m + b]);
                const ELPH_float* in_rad = beta_raw + grp[b] * ngrid;
                for (ND_int ir = 0; ir < max_ng; ++ir)
                {
                    out_rad[ir] += coeff * in_rad[ir];
                }
            }
        }

        free(evals);
        free(hmat);
    }

    free(grp);
    free(done);
}

static void parse_upf2_atomic(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                              const ND_int nwfc)
{
    if (nwfc <= 0)
    {
        return;
    }

    CHECK_OVERFLOW_ERROR(nwfc, INT_MAX);

    ezxml_t pswfc = ezxml_get(upfFP, "PP_PSWFC", -1);
    if (pswfc == NULL)
    {
        error_msg("Reading PP_PSWFC from UPF-2 pseudo potential file failed");
    }

    const ND_int ngrid = loc_pseudo->ngrid;
    struct Radial_proj_set* atomic =
        loc_pseudo->radial_proj + RADIAL_PROJ_ATOMIC;
    alloc_radial_proj_set(atomic, nwfc, ngrid);

    char tag[64];
    for (int iw = 0; iw < nwfc; ++iw)
    {
        snprintf(tag, sizeof(tag), "PP_CHI.%d", iw + 1);
        ezxml_t chi = ezxml_get(pswfc, tag, -1);
        if (chi == NULL)
        {
            chi = ezxml_get(pswfc, "PP_CHI", iw, "");
        }
        if (chi == NULL)
        {
            error_msg("Error reading PP_CHI entry in UPF-2 PP_PSWFC");
        }

        const char* attr_l = ezxml_attr(chi, "l");
        if (!attr_l)
        {
            error_msg("Missing angular momentum attribute in UPF-2 PP_CHI");
        }
        atomic->l[iw] = atoi(attr_l);

        const char* attr_occ = ezxml_attr(chi, "occupation");
        atomic->weight[iw] = attr_occ ? atof(attr_occ) : 0.0;

        const char* attr_label = ezxml_attr(chi, "label");
        if (attr_label)
        {
            strlcpy_custom(atomic->label + iw * 16, attr_label, 16);
            normalize_orbital_label(atomic->label + iw * 16);
        }

        ND_int chi_size = ngrid;
        const char* attr_size = ezxml_attr(chi, "size");
        if (attr_size)
        {
            chi_size = atoll(attr_size);
        }
        if (chi_size <= 0 || chi_size > ngrid)
        {
            error_msg("Invalid PP_CHI size in UPF-2 pseudo potential file");
        }
        atomic->ngrid[iw] = chi_size;

        if (!chi->txt || parse_upf_floats(chi->txt, atomic->radial + iw * ngrid,
                                          chi_size, NULL) != chi_size)
        {
            error_msg("Parsing atomic wavefunction data from UPF-2 failed");
        }
    }

    if (loc_pseudo->has_so)
    {
        ezxml_t spin_orb = ezxml_get(upfFP, "PP_SPIN_ORB", -1);
        if (spin_orb)
        {
            for (int iw = 0; iw < nwfc; ++iw)
            {
                snprintf(tag, sizeof(tag), "PP_RELWFC.%d", iw + 1);
                ezxml_t relwfc = ezxml_get(spin_orb, tag, -1);
                if (!relwfc)
                {
                    relwfc = ezxml_get(spin_orb, "PP_RELWFC", iw, "");
                }
                if (relwfc)
                {
                    const char* attr_j = ezxml_attr(relwfc, "jchi");
                    if (attr_j)
                    {
                        atomic->j[iw] = atof(attr_j);
                    }
                }
            }
        }
    }
}

static void parse_upf2_kb(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                          const ND_int nbeta)
{
    if (nbeta <= 0)
    {
        return;
    }

    CHECK_OVERFLOW_ERROR(nbeta, INT_MAX);

    ezxml_t nonlocal = ezxml_get(upfFP, "PP_NONLOCAL", -1);
    if (nonlocal == NULL)
    {
        error_msg(
            "Reading PP_NONLOCAL from UPF-2 pseudo potential file failed");
    }

    const ND_int ngrid = loc_pseudo->ngrid;
    struct Radial_proj_set* kb = loc_pseudo->radial_proj + RADIAL_PROJ_KB;
    alloc_radial_proj_set(kb, nbeta, ngrid);

    ELPH_float* beta_raw = calloc(nbeta * ngrid, sizeof(ELPH_float));
    CHECK_ALLOC(beta_raw);
    ELPH_float* dij = calloc(nbeta * nbeta, sizeof(ELPH_float));
    CHECK_ALLOC(dij);

    char tag[64];
    for (int ib = 0; ib < nbeta; ++ib)
    {
        snprintf(tag, sizeof(tag), "PP_BETA.%d", ib + 1);
        ezxml_t beta = ezxml_get(nonlocal, tag, -1);
        if (beta == NULL)
        {
            beta = ezxml_get(nonlocal, "PP_BETA", ib, "");
        }
        if (beta == NULL)
        {
            error_msg("Error reading PP_BETA entry in UPF-2 PP_NONLOCAL");
        }

        const char* attr_l = ezxml_attr(beta, "angular_momentum");
        if (!attr_l)
        {
            error_msg("Missing angular_momentum attribute in UPF-2 PP_BETA");
        }
        kb->l[ib] = atoi(attr_l);

        const char* attr_label = ezxml_attr(beta, "label");
        if (attr_label)
        {
            strlcpy_custom(kb->label + ib * 16, attr_label, 16);
            normalize_orbital_label(kb->label + ib * 16);
        }
        else
        {
            snprintf(kb->label + ib * 16, 16, "KB%d", ib + 1);
        }

        ND_int beta_size = ngrid;
        const char* attr_size = ezxml_attr(beta, "size");
        if (attr_size)
        {
            beta_size = atoll(attr_size);
        }
        if (beta_size <= 0 || beta_size > ngrid)
        {
            error_msg("Invalid PP_BETA size in UPF-2 pseudo potential file");
        }

        ND_int active_ngrid = beta_size;
        const char* attr_rcut_idx = ezxml_attr(beta, "cutoff_radius_index");
        if (attr_rcut_idx)
        {
            ND_int rcut_idx = atoll(attr_rcut_idx);
            if (rcut_idx > 0 && rcut_idx <= beta_size)
            {
                active_ngrid =
                    (rcut_idx < beta_size) ? (rcut_idx + 1) : rcut_idx;
            }
        }
        kb->ngrid[ib] = active_ngrid;

        if (!beta->txt || parse_upf_floats(beta->txt, beta_raw + ib * ngrid,
                                           beta_size, NULL) != beta_size)
        {
            error_msg("Parsing KB beta projector data from UPF-2 failed");
        }
    }

    ezxml_t dij_xml = ezxml_get(nonlocal, "PP_DIJ", -1);
    if (dij_xml == NULL || !dij_xml->txt)
    {
        error_msg("Missing PP_DIJ in UPF-2 PP_NONLOCAL");
    }
    if (parse_upf_floats(dij_xml->txt, dij, nbeta * nbeta, NULL) !=
        nbeta * nbeta)
    {
        error_msg("Parsing PP_DIJ from UPF-2 failed");
    }

    if (loc_pseudo->has_so)
    {
        ezxml_t spin_orb = ezxml_get(upfFP, "PP_SPIN_ORB", -1);
        if (spin_orb == NULL)
        {
            error_msg("Missing PP_SPIN_ORB in fully relativistic UPF-2 file");
        }
        for (int ib = 0; ib < nbeta; ++ib)
        {
            snprintf(tag, sizeof(tag), "PP_RELBETA.%d", ib + 1);
            ezxml_t relbeta = ezxml_get(spin_orb, tag, -1);
            if (!relbeta)
            {
                relbeta = ezxml_get(spin_orb, "PP_RELBETA", ib, "");
            }
            const char* attr_j = relbeta ? ezxml_attr(relbeta, "jjj") : NULL;
            if (!attr_j)
            {
                error_msg("Missing PP_RELBETA jjj attribute in UPF-2");
            }
            kb->j[ib] = atof(attr_j);
        }
    }

    canonicalize_kb_projectors(kb, ngrid, beta_raw, dij, loc_pseudo->has_so);

    free(dij);
    free(beta_raw);
}

static bool parse_upf1_addinfo(ezxml_t upfFP, const ND_int nwfc,
                               ELPH_float* j_out)
{
    ezxml_t addinfo = ezxml_get(upfFP, "PP_ADDINFO", -1);
    if (!addinfo || !addinfo->txt)
    {
        return false;
    }
    const char* aptr = addinfo->txt;
    char line_buf[256];
    if (nwfc <= 0)
    {
        return read_upf_line(&aptr, line_buf, sizeof(line_buf));
    }
    for (ND_int iw = 0; iw < nwfc; ++iw)
    {
        if (!read_upf_line(&aptr, line_buf, sizeof(line_buf)))
        {
            return false;
        }
        char lbl_tmp[16] = "";
        int nchi_tmp = 0;
        int lchi_tmp = 0;
        char jchi_tok[64] = "";
        ELPH_float jchi_tmp = 0.0;
        if (sscanf(line_buf, "%15s %d %d %63s", lbl_tmp, &nchi_tmp, &lchi_tmp,
                   jchi_tok) < 4 ||
            parse_upf_floats(jchi_tok, &jchi_tmp, 1, NULL) != 1)
        {
            return false;
        }
        if (j_out)
        {
            j_out[iw] = jchi_tmp;
        }
    }
    return true;
}

static void parse_upf1_atomic(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                              const ND_int nwfc)
{
    if (nwfc <= 0)
    {
        return;
    }

    ezxml_t pswfc = ezxml_get(upfFP, "PP_PSWFC", -1);
    if (pswfc == NULL)
    {
        error_msg("Reading PP_PSWFC from UPF-1 pseudo potential file failed");
    }

    const ND_int ngrid = loc_pseudo->ngrid;
    struct Radial_proj_set* atomic =
        loc_pseudo->radial_proj + RADIAL_PROJ_ATOMIC;
    alloc_radial_proj_set(atomic, nwfc, ngrid);

    const char* ptr = pswfc->txt;
    if (!ptr)
    {
        error_msg("Empty PP_PSWFC in UPF-1 pseudo potential file");
    }

    char line_buf[256];
    for (ND_int iw = 0; iw < nwfc; ++iw)
    {
        if (!read_upf_line(&ptr, line_buf, sizeof(line_buf)))
        {
            error_msg("Unexpected EOF in UPF-1 PP_PSWFC header");
        }

        char wfc_lbl[16] = "";
        int lval = -1;
        char occ_tok[64] = "";
        ELPH_float occ_val = 0.0;
        int nfields = sscanf(line_buf, "%15s %d %63s", wfc_lbl, &lval, occ_tok);
        if (nfields < 2)
        {
            error_msg("Error parsing orbital header line in UPF-1 PP_PSWFC");
        }
        if (nfields >= 3 && parse_upf_floats(occ_tok, &occ_val, 1, NULL) != 1)
        {
            error_msg(
                "Error parsing orbital occupation in UPF-1 PP_PSWFC header");
        }
        strlcpy_custom(atomic->label + iw * 16, wfc_lbl, 16);
        normalize_orbital_label(atomic->label + iw * 16);
        atomic->l[iw] = lval;
        atomic->weight[iw] = occ_val;
        atomic->ngrid[iw] = ngrid;

        ELPH_float* chi_ptr = atomic->radial + iw * ngrid;
        if (parse_upf_floats(ptr, chi_ptr, ngrid, &ptr) != ngrid)
        {
            error_msg("Parsing atomic wavefunction data from UPF-1 failed");
        }
    }

    if (loc_pseudo->has_so)
    {
        parse_upf1_addinfo(upfFP, nwfc, atomic->j);
    }
}

static void parse_upf1_kb(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                          const ND_int nbeta)
{
    if (nbeta <= 0)
    {
        return;
    }

    CHECK_OVERFLOW_ERROR(nbeta, INT_MAX);

    if (loc_pseudo->has_so)
    {
        error_msg(
            "Spin-orbit KB projectors not supported for UPF-1 file format");
    }

    ezxml_t nonlocal = ezxml_get(upfFP, "PP_NONLOCAL", -1);
    if (nonlocal == NULL)
    {
        error_msg(
            "Reading PP_NONLOCAL from UPF-1 pseudo potential file failed");
    }

    const ND_int ngrid = loc_pseudo->ngrid;
    struct Radial_proj_set* kb = loc_pseudo->radial_proj + RADIAL_PROJ_KB;
    alloc_radial_proj_set(kb, nbeta, ngrid);

    ELPH_float* beta_raw = calloc(nbeta * ngrid, sizeof(ELPH_float));
    CHECK_ALLOC(beta_raw);
    ELPH_float* dij = calloc(nbeta * nbeta, sizeof(ELPH_float));
    CHECK_ALLOC(dij);

    char line_buf[256];
    for (int ib = 0; ib < nbeta; ++ib)
    {
        ezxml_t beta = ezxml_get(nonlocal, "PP_BETA", ib, "");
        if (beta == NULL || !beta->txt)
        {
            error_msg("Error reading PP_BETA block from UPF-1 PP_NONLOCAL");
        }

        const char* ptr = beta->txt;
        if (!read_upf_line(&ptr, line_buf, sizeof(line_buf)))
        {
            error_msg("Unexpected EOF in UPF-1 PP_BETA header");
        }
        int beta_idx = 0;
        int lval = -1;
        if (sscanf(line_buf, "%d %d", &beta_idx, &lval) < 2)
        {
            error_msg("Error parsing orbital index and l in UPF-1 PP_BETA");
        }
        kb->l[ib] = lval;
        snprintf(kb->label + ib * 16, 16, "KB%d", ib + 1);

        if (!read_upf_line(&ptr, line_buf, sizeof(line_buf)))
        {
            error_msg("Missing radial size line in UPF-1 PP_BETA");
        }
        long long mesh_beta_tmp = 0;
        if (sscanf(line_buf, "%lld", &mesh_beta_tmp) != 1 ||
            mesh_beta_tmp <= 0 || mesh_beta_tmp > ngrid)
        {
            error_msg("Invalid beta mesh size in UPF-1 PP_BETA");
        }
        ND_int mesh_beta = mesh_beta_tmp;
        kb->ngrid[ib] = mesh_beta;

        if (parse_upf_floats(ptr, beta_raw + ib * ngrid, mesh_beta, NULL) !=
            mesh_beta)
        {
            error_msg("Parsing KB beta projector data from UPF-1 failed");
        }
    }

    ezxml_t dij_xml = ezxml_get(nonlocal, "PP_DIJ", -1);
    if (dij_xml == NULL || !dij_xml->txt)
    {
        error_msg("Missing PP_DIJ in UPF-1 PP_NONLOCAL");
    }

    const char* dptr = dij_xml->txt;
    if (!read_upf_line(&dptr, line_buf, sizeof(line_buf)))
    {
        error_msg("Missing count line in UPF-1 PP_DIJ");
    }
    long long n_nonzero_tmp = 0;
    if (sscanf(line_buf, "%lld", &n_nonzero_tmp) != 1 || n_nonzero_tmp < 0)
    {
        error_msg("Invalid nonzero entry count in UPF-1 PP_DIJ");
    }
    ND_int n_nonzero = n_nonzero_tmp;

    for (ND_int k = 0; k < n_nonzero; ++k)
    {
        if (!read_upf_line(&dptr, line_buf, sizeof(line_buf)))
        {
            error_msg("Unexpected EOF in UPF-1 PP_DIJ entries");
        }
        long long i1_tmp = 0;
        long long i2_tmp = 0;
        char dval_tok[64] = "";
        ELPH_float dval = 0.0;
        if (sscanf(line_buf, "%lld %lld %63s", &i1_tmp, &i2_tmp, dval_tok) !=
                3 ||
            i1_tmp < 1 || i1_tmp > nbeta || i2_tmp < 1 || i2_tmp > nbeta ||
            parse_upf_floats(dval_tok, &dval, 1, NULL) != 1)
        {
            error_msg("Invalid entry in UPF-1 PP_DIJ");
        }
        ND_int i1 = i1_tmp;
        ND_int i2 = i2_tmp;
        dij[(i1 - 1) * nbeta + (i2 - 1)] = dval;
        dij[(i2 - 1) * nbeta + (i1 - 1)] = dval;
    }

    canonicalize_kb_projectors(kb, ngrid, beta_raw, dij, loc_pseudo->has_so);

    free(dij);
    free(beta_raw);
}

// ===================================================================================

static void parse_upf2(FILE* fp, struct upf_parse_flags flags,
                       struct local_pseudo* loc_pseudo)
{
    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    ezxml_t upfFP = ezxml_parse_fp(fp);
    if (upfFP == NULL)
    {
        error_msg("Reading from pseudo potential file failed");
    }

    ezxml_t header = ezxml_get(upfFP, "PP_HEADER", -1);
    if (header == NULL)
    {
        error_msg("Reading header from pseudo potential file failed");
    }

    const char* xml_attr = ezxml_attr(header, "z_valence");
    if (!xml_attr)
    {
        error_msg("Reading z_valence from pseudo potential file failed");
    }
    ELPH_float Zval = atof(xml_attr);

    xml_attr = ezxml_attr(header, "mesh_size");
    if (!xml_attr)
    {
        error_msg("Reading mesh_size from pseudo potential file failed");
    }
    ND_int ngrid = atoll(xml_attr);

    xml_attr = ezxml_attr(header, "pseudo_type");
    if (!xml_attr)
    {
        error_msg("Reading pseudo_type from pseudo potential file failed");
    }
    char pseudo_type[32] = "";
    trim_attr_copy(xml_attr, pseudo_type, sizeof(pseudo_type));
    if (strcmp(pseudo_type, "NC") && strcmp(pseudo_type, "SL") &&
        strcmp(pseudo_type, "NCPP"))
    {
        error_msg("Pseudo potential is not norm conserving");
    }

    if (parse_upf_bool_attr(ezxml_attr(header, "is_ultrasoft")))
    {
        error_msg("Pseudo potential is ultrasoft (only NC supported)");
    }

    if (parse_upf_bool_attr(ezxml_attr(header, "is_paw")))
    {
        error_msg("Pseudo potential is PAW (only NC supported)");
    }

    loc_pseudo->has_so = parse_upf_bool_attr(ezxml_attr(header, "has_so"));

    xml_attr = ezxml_attr(header, "number_of_wfc");
    ND_int nwfc = xml_attr ? atoll(xml_attr) : 0;

    xml_attr = ezxml_attr(header, "number_of_proj");
    ND_int nbeta = xml_attr ? atoll(xml_attr) : 0;

    parse_upf_common_mesh_vloc(upfFP, loc_pseudo, ngrid, Zval, "upf-2");

    if (flags.want_atomic)
    {
        parse_upf2_atomic(upfFP, loc_pseudo, nwfc);
    }
    if (flags.want_kb)
    {
        parse_upf2_kb(upfFP, loc_pseudo, nbeta);
    }

    ezxml_free(upfFP);
}

static void parse_upf1(FILE* fp, struct upf_parse_flags flags,
                       struct local_pseudo* loc_pseudo)
{
    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    char* xml_buf = malloc(1000);
    CHECK_ALLOC(xml_buf);

    ELPH_float Zval = -1.0;
    int ngrid = -1;
    bool read_header = false;
    while (fgets(xml_buf, 1000, fp))
    {
        if (strstr(xml_buf, "<PP_HEADER>"))
        {
            read_header = true;
            break;
        }
    }
    if (!read_header)
    {
        error_msg("Unable to parse header info from upf file");
    }

    fgets(xml_buf, 1000, fp);  // version number
    fgets(xml_buf, 1000, fp);  // element label
    fgets(xml_buf, 1000, fp);  // pseudo type
    if (!strstr(xml_buf, "NC"))
    {
        error_msg("Pseudo potential is not norm conserving");
    }

    fgets(xml_buf, 1000, fp);  // nlcc
    fgets(xml_buf, 1000, fp);  // XC info
    fgets(xml_buf, 1000, fp);  // Valence electrons
    char* tmp_token = strtok(xml_buf, " \t\r\n");
    if (!tmp_token || parse_upf_floats(tmp_token, &Zval, 1, NULL) != 1)
    {
        error_msg("Error parsing Zval from UPF-1 header");
    }
    fgets(xml_buf, 1000, fp);  // total energy
    fgets(xml_buf, 1000, fp);  // suggested cutoff
    fgets(xml_buf, 1000, fp);  // max l
    fgets(xml_buf, 1000, fp);  // max nmesh
    tmp_token = strtok(xml_buf, " ");
    sscanf(tmp_token, "%d", &ngrid);

    ND_int nwfc = 0;
    ND_int nbeta = 0;
    if (fgets(xml_buf, 1000, fp))
    {
        long long nwfc_tmp = 0;
        long long nbeta_tmp = 0;
        if (sscanf(xml_buf, "%lld %lld", &nwfc_tmp, &nbeta_tmp) == 2)
        {
            nwfc = nwfc_tmp;
            nbeta = nbeta_tmp;
        }
    }
    loc_pseudo->has_so = false;

    free(xml_buf);
    xml_buf = NULL;

    if (fseek(fp, 0, SEEK_END) != 0)
    {
        error_msg("error setting the end seek for upf file");
    }

    long file_len = ftell(fp);
    if (file_len < 0)
    {
        error_msg("error getting the lenght of total upf file");
    }

    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    const size_t file_bytes = file_len;
    xml_buf = malloc(file_bytes + 16);
    CHECK_ALLOC(xml_buf);

    strcpy(xml_buf, "<root>\n");
    if (fread(xml_buf + 7, 1, file_bytes, fp) != file_bytes)
    {
        error_msg("Reading loading data from pseudo potential file failed");
    }
    strcpy(xml_buf + 7 + file_bytes, "</root>");

    ezxml_t upfFP = ezxml_parse_str(xml_buf, file_bytes + 14);
    if (upfFP == NULL)
    {
        error_msg("Reading from pseudo potential file failed");
    }

    parse_upf_common_mesh_vloc(upfFP, loc_pseudo, ngrid, Zval, "upf-1");

    loc_pseudo->has_so = parse_upf1_addinfo(upfFP, nwfc, NULL);

    if (flags.want_atomic)
    {
        parse_upf1_atomic(upfFP, loc_pseudo, nwfc);
    }
    if (flags.want_kb)
    {
        parse_upf1_kb(upfFP, loc_pseudo, nbeta);
    }

    ezxml_free(upfFP);
    free(xml_buf);
}

static int get_upf_version(FILE* fp)
{
    int upf_version = 0;
    char start_str[100];
    fgets(start_str, 100, fp);
    if (strstr(start_str, "<PP_INFO>"))
    {
        upf_version = 1;
    }
    else if (strstr(start_str, "<UPF version"))
    {
        upf_version = 2;
    }
    else
    {
        error_msg("Only UPF-1 or UPF-2 file formats supported");
    }

    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }
    return upf_version;
}
