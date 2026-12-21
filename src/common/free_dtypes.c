#include "free_dtypes.h"

#include <mpi.h>
#include <stdlib.h>

#include "dtypes.h"
#include "elphC.h"
#include "nonloc/fcoeff.h"

void free_wfc_type(struct WFC* Wfc)
{
    if (!Wfc)
    {
        return;
    }

    free(Wfc->wfc);
    free(Wfc->gvec);
    free(Wfc->Fk);

    Wfc->wfc = NULL;
    Wfc->gvec = NULL;
    Wfc->Fk = NULL;
}

void free_lattice_type(struct Lattice* lattice)
{
    if (!lattice)
    {
        return;
    }

    free(lattice->atomic_pos);
    free(lattice->atom_type);
    free(lattice->kpt_iredBZ);
    free(lattice->kpt_fullBZ);
    free(lattice->kpt_fullBZ_crys);
    free(lattice->kmap);
    free(lattice->syms);

    lattice->atomic_pos = NULL;
    lattice->atom_type = NULL;
    lattice->kpt_iredBZ = NULL;
    lattice->kpt_fullBZ = NULL;
    lattice->kpt_fullBZ_crys = NULL;
    lattice->kmap = NULL;
    lattice->syms = NULL;
    return;
}

void free_phonon_type(struct Phonon* phonon)
{
    if (!phonon)
    {
        return;
    }

    free(phonon->qpts_iBZ);
    free(phonon->qpts_BZ);
    free(phonon->ph_syms);
    free(phonon->qmap);
    free(phonon->nqstar);
    free(phonon->epsilon);
    free(phonon->Zborn);
    free(phonon->Qpole);

    phonon->qpts_iBZ = NULL;
    phonon->qpts_BZ = NULL;
    phonon->ph_syms = NULL;
    phonon->qmap = NULL;
    phonon->nqstar = NULL;
    phonon->epsilon = NULL;
    phonon->Zborn = NULL;
    phonon->Qpole = NULL;

    return;
}

void free_Vloc_table_type(struct Vloc_table* vloc_tab)
{
    if (!vloc_tab)
    {
        return;
    }
    // free the allocate Vloc_table
    free(vloc_tab->g_co);
    free(vloc_tab->vlocg);
    free(vloc_tab->vploc_co);

    vloc_tab->g_co = NULL;
    vloc_tab->vlocg = NULL;
    vloc_tab->vploc_co = NULL;

    return;
}

void free_Radial_proj_set_type(struct Radial_proj_set* proj_set)
{
    if (!proj_set)
    {
        return;
    }
    free(proj_set->l);
    free(proj_set->ngrid);
    free(proj_set->weight);
    free(proj_set->j);
    free(proj_set->label);
    free(proj_set->radial);

    proj_set->nchan = 0;
    proj_set->l = NULL;
    proj_set->ngrid = NULL;
    proj_set->weight = NULL;
    proj_set->j = NULL;
    proj_set->label = NULL;
    proj_set->radial = NULL;

    return;
}

void free_Radial_proj_table_type(struct Radial_proj_table* proj_tab)
{
    if (!proj_tab)
    {
        return;
    }
    free(proj_tab->q_co);
    free(proj_tab->fk);
    free(proj_tab->dfk);
    free(proj_tab->tabulated);

    proj_tab->qmax = 0.0;
    proj_tab->dq = 0.0;
    proj_tab->npts_co = 0;
    proj_tab->ntype = 0;
    proj_tab->nchan_max = 0;
    proj_tab->q_co = NULL;
    proj_tab->fk = NULL;
    proj_tab->dfk = NULL;
    proj_tab->tabulated = NULL;

    return;
}

void free_Hubbard_type(struct Hubbard* hubbard)
{
    if (!hubbard)
    {
        return;
    }
    free(hubbard->species_has_hubbard);
    free(hubbard->U);
    free(hubbard->J0);
    free(hubbard->effU);
    free(hubbard->n);
    free(hubbard->l);
    free(hubbard->upf_proj_idx);
    free(hubbard->upf_proj_idx2);
    free(hubbard->ns);
    free(hubbard->band_occ);

    hubbard->is_hubbard = false;
    hubbard->noinv = false;
    hubbard->lda_plus_u_kind = 0;
    hubbard->proj_type[0] = '\0';
    hubbard->ntype = 0;
    hubbard->species_has_hubbard = NULL;
    hubbard->U = NULL;
    hubbard->J0 = NULL;
    hubbard->effU = NULL;
    hubbard->n = NULL;
    hubbard->l = NULL;
    hubbard->upf_proj_idx = NULL;
    hubbard->upf_proj_idx2 = NULL;
    hubbard->lmax = -1;
    hubbard->ldim = 0;
    hubbard->nspin_hub = 0;
    hubbard->ns = NULL;
    hubbard->has_occ = false;
    hubbard->band_occ = NULL;

    return;
}

void free_local_pseudo_type(struct local_pseudo* lpseudo)
{
    if (!lpseudo)
    {
        return;
    }
    free(lpseudo->Vloc_atomic);
    free(lpseudo->r_grid);
    free(lpseudo->rab_grid);
    for (int ikind = 0; ikind < RADIAL_PROJ_NUM_KINDS; ++ikind)
    {
        free_Radial_proj_set_type(lpseudo->radial_proj + ikind);
    }

    lpseudo->Vloc_atomic = NULL;
    lpseudo->r_grid = NULL;
    lpseudo->rab_grid = NULL;

    return;
}

void free_Pseudo_type(struct Pseudo* pseudo)
{
    if (!pseudo)
    {
        return;
    }

    free_f_Coeff(pseudo);
    free(pseudo->fCoeff);
    free_Vloc_table_type(pseudo->vloc_table);
    for (int ikind = 0; ikind < RADIAL_PROJ_NUM_KINDS; ++ikind)
    {
        free_Radial_proj_table_type(pseudo->proj_tables + ikind);
    }
    free_Hubbard_type(pseudo->hubbard);
    free(pseudo->Fsign);
    free(pseudo->PP_table);

    if (pseudo->loc_pseudo)
    {
        for (ND_int itype = 0; itype < pseudo->ntype; ++itype)
        {
            free_local_pseudo_type(pseudo->loc_pseudo + itype);
        }
    }
    free(pseudo->loc_pseudo);

    pseudo->loc_pseudo = NULL;
    pseudo->PP_table = NULL;
    pseudo->Fsign = NULL;
    pseudo->fCoeff = NULL;
    return;
}
