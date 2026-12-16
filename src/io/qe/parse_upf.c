/*
This file contains functions that parses upf data from pseudo pots .
Only Local part, grids , valance electron info are read rest are available in
yambo
*/

#include "parse_upf.h"

#include <ctype.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/dtypes.h"
#include "common/error.h"
#include "common/string_func.h"
#include "elphC.h"
#include "io/ezxml/ezxml.h"

static void alloc_upf_wfc_arrays(struct local_pseudo* loc_pseudo,
                                 const ND_int nwfc, const ND_int ngrid);

static void normalize_orbital_label(char* label);

static void parse_upf2_pswfc(ezxml_t upfFP, struct local_pseudo* loc_pseudo);

static void parse_upf1_pswfc(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
                             const ND_int nwfc);

static void parse_upf2(FILE* fp, struct local_pseudo* loc_pseudo);

static void parse_upf1(FILE* fp, struct local_pseudo* loc_pseudo);

static int get_upf_version(FILE* fp);
// ===================================================================================

void parse_upf(const char* filename, struct local_pseudo* loc_pseudo)
{
    FILE* fp = fopen(filename, "r");
    if (fp == NULL)
    {
        error_msg("Unable to open the upf file");
    }

    int upf_version = get_upf_version(fp);

    if (upf_version == 1)
    {
        parse_upf1(fp, loc_pseudo);
    }
    else if (upf_version == 2)
    {
        parse_upf2(fp, loc_pseudo);
    }
    else
    {
        error_msg("Only UPF-1 or UPF-2 file formats supported");
    }
    fclose(fp);
}

static void alloc_upf_wfc_arrays(struct local_pseudo* loc_pseudo,
                                 const ND_int nwfc, const ND_int ngrid)
{
    loc_pseudo->nwfc = nwfc;
    if (nwfc <= 0)
    {
        loc_pseudo->wfc_l = NULL;
        loc_pseudo->wfc_ngrid = NULL;
        loc_pseudo->wfc_occ = NULL;
        loc_pseudo->wfc_j = NULL;
        loc_pseudo->wfc_label = NULL;
        loc_pseudo->wfc_chi = NULL;
        return;
    }

    loc_pseudo->wfc_l = calloc(nwfc, sizeof(int));
    CHECK_ALLOC(loc_pseudo->wfc_l);

    loc_pseudo->wfc_ngrid = calloc(nwfc, sizeof(ND_int));
    CHECK_ALLOC(loc_pseudo->wfc_ngrid);

    loc_pseudo->wfc_occ = calloc(nwfc, sizeof(ELPH_float));
    CHECK_ALLOC(loc_pseudo->wfc_occ);

    loc_pseudo->wfc_j = calloc(nwfc, sizeof(ELPH_float));
    CHECK_ALLOC(loc_pseudo->wfc_j);

    loc_pseudo->wfc_label = calloc(nwfc * 16, sizeof(char));
    CHECK_ALLOC(loc_pseudo->wfc_label);

    loc_pseudo->wfc_chi = calloc(nwfc * ngrid, sizeof(ELPH_float));
    CHECK_ALLOC(loc_pseudo->wfc_chi);
}

static void normalize_orbital_label(char* label)
{
    if (!label)
    {
        return;
    }
    for (size_t i = 0; label[i] != '\0'; ++i)
    {
        label[i] = (char)toupper((unsigned char)label[i]);
    }
}

static void parse_upf2_pswfc(ezxml_t upfFP, struct local_pseudo* loc_pseudo)
{
    if (loc_pseudo->nwfc <= 0)
    {
        return;
    }

    ezxml_t pswfc = ezxml_get(upfFP, "PP_PSWFC", -1);
    if (pswfc == NULL)
    {
        error_msg("Reading PP_PSWFC from UPF-2 pseudo potential file failed");
    }

    const ND_int ngrid = loc_pseudo->ngrid;
    const ND_int nwfc = loc_pseudo->nwfc;
    alloc_upf_wfc_arrays(loc_pseudo, nwfc, ngrid);

    char chi_tag[64];
    for (ND_int iw = 0; iw < nwfc; ++iw)
    {
        snprintf(chi_tag, sizeof(chi_tag), "PP_CHI.%lld", (long long)(iw + 1));
        ezxml_t chi = ezxml_get(pswfc, chi_tag, -1);
        if (chi == NULL)
        {
            chi = ezxml_get(pswfc, "PP_CHI", (int)iw, -1);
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
        loc_pseudo->wfc_l[iw] = atoi(attr_l);

        const char* attr_occ = ezxml_attr(chi, "occupation");
        loc_pseudo->wfc_occ[iw] = attr_occ ? atof(attr_occ) : 0.0;

        const char* attr_label = ezxml_attr(chi, "label");
        if (attr_label)
        {
            strlcpy_custom(loc_pseudo->wfc_label + iw * 16, attr_label, 16);
            normalize_orbital_label(loc_pseudo->wfc_label + iw * 16);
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
        loc_pseudo->wfc_ngrid[iw] = chi_size;

        if (parse_floats_from_string(chi->txt, loc_pseudo->wfc_chi + iw * ngrid,
                                     chi_size) != chi_size)
        {
            error_msg("Parsing atomic wavefunction data from UPF-2 failed");
        }
    }

    if (loc_pseudo->has_so)
    {
        ezxml_t spin_orb = ezxml_get(upfFP, "PP_SPIN_ORB", -1);
        if (spin_orb)
        {
            for (ND_int iw = 0; iw < nwfc; ++iw)
            {
                snprintf(chi_tag, sizeof(chi_tag), "PP_RELWFC.%lld",
                         (long long)(iw + 1));
                ezxml_t relwfc = ezxml_get(spin_orb, chi_tag, -1);
                if (relwfc)
                {
                    const char* attr_j = ezxml_attr(relwfc, "jchi");
                    if (attr_j)
                    {
                        loc_pseudo->wfc_j[iw] = atof(attr_j);
                    }
                }
            }
        }
    }
}

static void parse_upf1_pswfc(ezxml_t upfFP, struct local_pseudo* loc_pseudo,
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
    alloc_upf_wfc_arrays(loc_pseudo, nwfc, ngrid);

    const char* ptr = pswfc->txt;
    if (!ptr)
    {
        error_msg("Empty PP_PSWFC in UPF-1 pseudo potential file");
    }

    for (ND_int iw = 0; iw < nwfc; ++iw)
    {
        while (*ptr != '\0' && isspace((unsigned char)*ptr))
        {
            ++ptr;
        }
        if (*ptr == '\0')
        {
            error_msg("Unexpected EOF in UPF-1 PP_PSWFC header");
        }

        const char* line_end = strchr(ptr, '\n');
        size_t line_len = line_end ? (size_t)(line_end - ptr) : strlen(ptr);
        char line_buf[256];
        size_t copy_len =
            line_len < sizeof(line_buf) - 1 ? line_len : sizeof(line_buf) - 1;
        memcpy(line_buf, ptr, copy_len);
        line_buf[copy_len] = '\0';

        char wfc_lbl[16] = "";
        int lval = -1;
        double occ_val = 0.0;
        if (sscanf(line_buf, "%15s %d %lf", wfc_lbl, &lval, &occ_val) < 2)
        {
            error_msg("Error parsing orbital header line in UPF-1 PP_PSWFC");
        }
        strlcpy_custom(loc_pseudo->wfc_label + iw * 16, wfc_lbl, 16);
        normalize_orbital_label(loc_pseudo->wfc_label + iw * 16);
        loc_pseudo->wfc_l[iw] = lval;
        loc_pseudo->wfc_occ[iw] = occ_val;
        loc_pseudo->wfc_ngrid[iw] = ngrid;

        if (!line_end)
        {
            error_msg("Unexpected end of UPF-1 PP_PSWFC block");
        }
        ptr = line_end + 1;

        ELPH_float* chi_ptr = loc_pseudo->wfc_chi + iw * ngrid;
        for (ND_int ir = 0; ir < ngrid; ++ir)
        {
            char* endptr = NULL;
            double val = strtod(ptr, &endptr);
            if (endptr == ptr)
            {
                error_msg("Parsing atomic wavefunction data from UPF-1 failed");
            }
            chi_ptr[ir] = val;
            ptr = endptr;
        }
    }

    ezxml_t addinfo = ezxml_get(upfFP, "PP_ADDINFO", -1);
    if (addinfo && addinfo->txt)
    {
        const char* aptr = addinfo->txt;
        bool valid_addinfo = true;
        for (ND_int iw = 0; iw < nwfc; ++iw)
        {
            while (*aptr != '\0' && isspace((unsigned char)*aptr))
            {
                ++aptr;
            }
            const char* line_end = strchr(aptr, '\n');
            size_t line_len =
                line_end ? (size_t)(line_end - aptr) : strlen(aptr);
            char line_buf[256];
            size_t copy_len = line_len < sizeof(line_buf) - 1
                                  ? line_len
                                  : sizeof(line_buf) - 1;
            memcpy(line_buf, aptr, copy_len);
            line_buf[copy_len] = '\0';

            char lbl_tmp[16] = "";
            int nchi_tmp = 0;
            int lchi_tmp = 0;
            double jchi_tmp = 0.0;
            double oc_tmp = 0.0;
            if (sscanf(line_buf, "%15s %d %d %lf %lf", lbl_tmp, &nchi_tmp,
                       &lchi_tmp, &jchi_tmp, &oc_tmp) >= 4)
            {
                loc_pseudo->wfc_j[iw] = jchi_tmp;
            }
            else
            {
                valid_addinfo = false;
                break;
            }
            if (!line_end)
            {
                break;
            }
            aptr = line_end + 1;
        }
        loc_pseudo->has_so = valid_addinfo;
    }
}

// ===================================================================================

static void parse_upf2(FILE* fp, struct local_pseudo* loc_pseudo)
{
    // parses upf format 2
    /*
    This function initiates and allocates memory for Vloc, r_grid, rab_grid
    */
    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    ezxml_t upfFP = ezxml_parse_fp(fp);
    if (upfFP == NULL)
    {
        error_msg("Reading from pseudo potential file failed");
    }

    /* Read header details */
    ezxml_t header = ezxml_get(upfFP, "PP_HEADER", -1);
    if (header == NULL)
    {
        error_msg("Reading header from pseudo potential file failed");
    }

    const char* xml_attr;

    xml_attr = ezxml_attr(header, "z_valence");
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
    if (strcmp(xml_attr, "NC") && strcmp(xml_attr, "SL") &&
        strcmp(xml_attr, "NCPP"))
    {
        error_msg("Pseudo potential is not norm conserving");
    }

    xml_attr = ezxml_attr(header, "is_ultrasoft");
    if (xml_attr && (xml_attr[0] == 'T' || xml_attr[0] == 't'))
    {
        error_msg("Pseudo potential is ultrasoft (only NC supported)");
    }

    xml_attr = ezxml_attr(header, "is_paw");
    if (xml_attr && (xml_attr[0] == 'T' || xml_attr[0] == 't'))
    {
        error_msg("Pseudo potential is PAW (only NC supported)");
    }

    xml_attr = ezxml_attr(header, "has_so");
    loc_pseudo->has_so =
        (xml_attr && (xml_attr[0] == 'T' || xml_attr[0] == 't'));

    xml_attr = ezxml_attr(header, "number_of_wfc");
    ND_int nwfc = xml_attr ? atoll(xml_attr) : 0;
    loc_pseudo->nwfc = nwfc;

    /* Parse mesh grid*/
    ezxml_t mesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_R", -1);
    if (mesh == NULL)
    {
        error_msg("Reading radial mesh from pseudo potential file failed");
    }

    /* parse rab */
    ezxml_t dmesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_RAB", -1);
    if (dmesh == NULL)
    {
        error_msg("Reading radial rab from pseudo potential file failed");
    }

    /* parse local potential */
    ezxml_t loc_pot = ezxml_get(upfFP, "PP_LOCAL", -1);
    if (loc_pot == NULL)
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

    if (parse_floats_from_string(loc_pot->txt, loc_pseudo->Vloc_atomic,
                                 ngrid) != ngrid)
    {
        error_msg("Parsing local potential from upf-2 failed");
    }
    if (parse_floats_from_string(mesh->txt, loc_pseudo->r_grid, ngrid) != ngrid)
    {
        error_msg("Parsing radial mesh from upf-2 failed");
    }
    if (parse_floats_from_string(dmesh->txt, loc_pseudo->rab_grid, ngrid) !=
        ngrid)
    {
        error_msg("Parsing Rab from upf-2 failed");
    }

    parse_upf2_pswfc(upfFP, loc_pseudo);

    ezxml_free(upfFP);
}

static void parse_upf1(FILE* fp, struct local_pseudo* loc_pseudo)
{
    // parses upf 1
    /*
    This function initiates and allocates memory for Vloc, r_grid, rab_grid
    */
    // upf1 does not confine to XML format, so we make some kind of xml format
    // FILE* fp = fopen(filename, "r");
    // if (fp == NULL)
    //     error_msg("Unable to open the upf file");

    // header details cannot be read like XML
    // parse line by line and read the required header details
    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    char* xml_buf = malloc(1000);
    CHECK_ALLOC(xml_buf);

    float Zval = -1;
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

    // Now read line by line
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
    char* tmp_token = strtok(xml_buf, " ");
    sscanf(tmp_token, "%f", &Zval);
    fgets(xml_buf, 1000, fp);  // total energy
    fgets(xml_buf, 1000, fp);  // suggested cutoff
    fgets(xml_buf, 1000, fp);  // max l
    fgets(xml_buf, 1000, fp);  // max nmesh
    tmp_token = strtok(xml_buf, " ");

    sscanf(tmp_token, "%d", &ngrid);

    long long nwfc_ll = 0;
    if (fgets(xml_buf, 1000, fp))
    {
        sscanf(xml_buf, "%lld", &nwfc_ll);
    }
    ND_int nwfc = (ND_int)nwfc_ll;
    loc_pseudo->has_so = false;
    loc_pseudo->nwfc = nwfc;

    free(xml_buf);
    xml_buf = NULL;

    if (fseek(fp, 0, SEEK_END) != 0)
    {
        error_msg("error setting the end seek for upf file");
    }

    long length = ftell(fp);

    if (length < 0)
    {
        error_msg("error getting the lenght of total upf file");
    }

    if (fseek(fp, 0, SEEK_SET) != 0)
    {
        error_msg("error setting the start seek for upf file");
    }

    length += 15;  // to add root elements and one for null terminator

    xml_buf = malloc(length + 1);
    CHECK_ALLOC(xml_buf);

    xml_buf[length] = '\0';
    strcpy(xml_buf, "<root>");
    xml_buf[6] = '\n';

    if (fread(xml_buf + 7, 1, length - 15, fp) != (size_t)(length - 15))
    {
        error_msg("Reading loading data from pseudo potential file failed");
    }

    strcpy(xml_buf + length - 8, "</root>");

    ezxml_t upfFP = ezxml_parse_str(xml_buf, length - 15);
    if (upfFP == NULL)
    {
        error_msg("Reading from pseudo potential file failed");
    }

    /* Parse mesh grid*/
    ezxml_t mesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_R", -1);
    if (mesh == NULL)
    {
        error_msg("Reading radial mesh from pseudo potential file failed");
    }

    /* parse rab */
    ezxml_t dmesh = ezxml_get(upfFP, "PP_MESH", 0, "PP_RAB", -1);
    if (dmesh == NULL)
    {
        error_msg("Reading radial rab from pseudo potential file failed");
    }

    /* parse local potential */
    ezxml_t loc_pot = ezxml_get(upfFP, "PP_LOCAL", -1);
    if (loc_pot == NULL)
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

    if (parse_floats_from_string(loc_pot->txt, loc_pseudo->Vloc_atomic,
                                 ngrid) != ngrid)
    {
        error_msg("Parsing local potential from upf-1 failed");
    }
    if (parse_floats_from_string(mesh->txt, loc_pseudo->r_grid, ngrid) != ngrid)
    {
        error_msg("Parsing radial mesh from upf-1 failed");
    }
    if (parse_floats_from_string(dmesh->txt, loc_pseudo->rab_grid, ngrid) !=
        ngrid)
    {
        error_msg("Parsing Rab from upf-1 failed");
    }

    parse_upf1_pswfc(upfFP, loc_pseudo, nwfc);

    ezxml_free(upfFP);
    free(xml_buf);
}

//----
static int get_upf_version(FILE* fp)
{
    // This funtion must rewind(fp)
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

//----
