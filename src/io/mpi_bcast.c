#include "mpi_bcast.h"

#include <limits.h>
#include <mpi.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#include "common/dtypes.h"
#include "common/error.h"
#include "elphC.h"

#ifdef MPI_Aint_diff
#define MPI_Aint_diff_stub(addr1, addr2) MPI_Aint_diff(addr1, addr2)
#else
#define MPI_Aint_diff_stub(addr1, addr2) \
    ((MPI_Aint)((char*)(addr1) - (char*)(addr2)))
#endif

void Bcast_wfc(struct WFC* wfc, const struct Lattice* lattice,
               const struct Pseudo* pseudo, bool alloc_mem, int root,
               MPI_Comm comm)
{
    // lattice and pseudo must be on all process
    int mpi_error;
    int my_rank;

    mpi_error = MPI_Comm_rank(comm, &my_rank);

    // npw_total
    mpi_error = MPI_Bcast(&(wfc->npw_total), 1, ELPH_MPI_ND_INT, root, comm);
    // npw_loc
    mpi_error = MPI_Bcast(&(wfc->npw_loc), 1, ELPH_MPI_ND_INT, root, comm);
    /*
    Bcast wfc
    */
    int nspin = lattice->nspin;
    int nbnds = lattice->nbnds;
    int nspinor = lattice->nspinor;

    ND_int nltimesj = pseudo->nltimesj;
    ND_int ntype = pseudo->ntype;

    ND_int wfc_size = nspin * nbnds * nspinor * wfc->npw_loc;
    ND_int gvec_size = 3 * wfc->npw_loc;
    ND_int Fk_size = nltimesj * ntype * wfc->npw_loc;

    if (alloc_mem && (my_rank != root))
    {
        wfc->wfc = malloc(sizeof(ELPH_cmplx) * wfc_size);
        CHECK_ALLOC(wfc->wfc);

        wfc->gvec = malloc(sizeof(ELPH_float) * gvec_size);
        CHECK_ALLOC(wfc->gvec);

        wfc->Fk = malloc(sizeof(ELPH_float) * Fk_size);
        CHECK_ALLOC(wfc->Fk);
    }

    mpi_error = MPI_Bcast(wfc->wfc, wfc_size, ELPH_MPI_cmplx, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(wfc->gvec, gvec_size, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(wfc->Fk, Fk_size, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);
}

void Bcast_symmetries(ND_int nsyms, struct symmetry* symms, int root,
                      MPI_Comm comm)
{
    // This function will Bcast struct symmetrys
    // Note this will not create any data so pass allocated array

    int mpi_error;
    struct symmetry dummy;
    memset(&dummy, 0, sizeof(dummy));

    int lengths[3] = {9, 3, 1};
    MPI_Aint displacements[3], base_address;

    // get address of members
    mpi_error = MPI_Get_address(&dummy, &base_address);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Get_address(dummy.Rmat, &displacements[0]);  // 9
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Get_address(dummy.tau, &displacements[1]);  // 3
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Get_address(&dummy.time_rev, &displacements[2]);  // 1
    MPI_error_msg(mpi_error);

    for (int i = 0; i < 3; ++i)
    {
        displacements[i] = MPI_Aint_diff_stub(displacements[i], base_address);
    }

    MPI_Datatype types[3] = {ELPH_MPI_float, ELPH_MPI_float, MPI_C_BOOL};

    MPI_Datatype symm_type;
    mpi_error =
        MPI_Type_create_struct(3, lengths, displacements, types, &symm_type);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Type_commit(&symm_type);
    MPI_error_msg(mpi_error);

    // Bcast
    mpi_error = MPI_Bcast(symms, nsyms, symm_type, root, comm);
    MPI_error_msg(mpi_error);

    // free the type
    mpi_error = MPI_Type_free(&symm_type);
    MPI_error_msg(mpi_error);
}

void Bcast_local_pseudo(struct local_pseudo* loc_pseudo, bool alloc_mem,
                        int root, MPI_Comm comm)
{
    // First get the ngrid
    int mpi_error;
    int my_rank;

    mpi_error = MPI_Comm_rank(comm, &my_rank);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&loc_pseudo->ngrid, 1, ELPH_MPI_ND_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&loc_pseudo->Zval, 1, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&loc_pseudo->has_so, 1, MPI_C_BOOL, root, comm);
    MPI_error_msg(mpi_error);

    if (alloc_mem && (my_rank != root))
    {
        loc_pseudo->Vloc_atomic =
            malloc(sizeof(ELPH_float) * loc_pseudo->ngrid);
        CHECK_ALLOC(loc_pseudo->Vloc_atomic);

        loc_pseudo->r_grid = malloc(sizeof(ELPH_float) * loc_pseudo->ngrid);
        CHECK_ALLOC(loc_pseudo->r_grid);

        loc_pseudo->rab_grid = malloc(sizeof(ELPH_float) * loc_pseudo->ngrid);
        CHECK_ALLOC(loc_pseudo->rab_grid);
    }

    mpi_error = MPI_Bcast(loc_pseudo->Vloc_atomic, loc_pseudo->ngrid,
                          ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(loc_pseudo->r_grid, loc_pseudo->ngrid, ELPH_MPI_float,
                          root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(loc_pseudo->rab_grid, loc_pseudo->ngrid,
                          ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    for (int ikind = 0; ikind < RADIAL_PROJ_NUM_KINDS; ++ikind)
    {
        struct Radial_proj_set* proj = loc_pseudo->radial_proj + ikind;
        mpi_error = MPI_Bcast(&proj->nchan, 1, ELPH_MPI_ND_INT, root, comm);
        MPI_error_msg(mpi_error);

        if (proj->nchan <= 0)
        {
            continue;
        }

        if (alloc_mem && (my_rank != root))
        {
            proj->l = malloc(sizeof(int) * proj->nchan);
            CHECK_ALLOC(proj->l);

            proj->ngrid = malloc(sizeof(ND_int) * proj->nchan);
            CHECK_ALLOC(proj->ngrid);

            proj->weight = malloc(sizeof(ELPH_float) * proj->nchan);
            CHECK_ALLOC(proj->weight);

            proj->j = malloc(sizeof(ELPH_float) * proj->nchan);
            CHECK_ALLOC(proj->j);

            proj->label = malloc(sizeof(char) * proj->nchan * 16);
            CHECK_ALLOC(proj->label);

            proj->radial =
                malloc(sizeof(ELPH_float) * proj->nchan * loc_pseudo->ngrid);
            CHECK_ALLOC(proj->radial);
        }

        mpi_error = MPI_Bcast(proj->l, proj->nchan, MPI_INT, root, comm);
        MPI_error_msg(mpi_error);

        mpi_error =
            MPI_Bcast(proj->ngrid, proj->nchan, ELPH_MPI_ND_INT, root, comm);
        MPI_error_msg(mpi_error);

        mpi_error =
            MPI_Bcast(proj->weight, proj->nchan, ELPH_MPI_float, root, comm);
        MPI_error_msg(mpi_error);

        mpi_error = MPI_Bcast(proj->j, proj->nchan, ELPH_MPI_float, root, comm);
        MPI_error_msg(mpi_error);

        mpi_error =
            MPI_Bcast(proj->label, proj->nchan * 16, MPI_CHAR, root, comm);
        MPI_error_msg(mpi_error);

        mpi_error = MPI_Bcast(proj->radial, proj->nchan * loc_pseudo->ngrid,
                              ELPH_MPI_float, root, comm);
        MPI_error_msg(mpi_error);
    }
}

void Bcast_hubbard_params(struct Hubbard* hubbard, bool alloc_mem, int root,
                          MPI_Comm comm)
{
    int mpi_error;
    int my_rank;

    mpi_error = MPI_Comm_rank(comm, &my_rank);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->is_hubbard, 1, MPI_C_BOOL, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->noinv, 1, MPI_C_BOOL, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->lda_plus_u_kind, 1, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->proj_type, sizeof(hubbard->proj_type),
                          MPI_CHAR, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->ntype, 1, ELPH_MPI_ND_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->lmax, 1, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(&hubbard->ldim, 1, ELPH_MPI_ND_INT, root, comm);
    MPI_error_msg(mpi_error);

    if (!hubbard->is_hubbard)
    {
        return;
    }

    ND_int ntype = hubbard->ntype;
    if (alloc_mem && (my_rank != root))
    {
        hubbard->species_has_hubbard = calloc(ntype, sizeof(bool));
        CHECK_ALLOC(hubbard->species_has_hubbard);

        hubbard->U = calloc(ntype, sizeof(ELPH_float));
        CHECK_ALLOC(hubbard->U);

        hubbard->J0 = calloc(ntype, sizeof(ELPH_float));
        CHECK_ALLOC(hubbard->J0);

        hubbard->effU = calloc(ntype, sizeof(ELPH_float));
        CHECK_ALLOC(hubbard->effU);

        hubbard->n = malloc(sizeof(int) * ntype);
        CHECK_ALLOC(hubbard->n);

        hubbard->l = malloc(sizeof(int) * ntype);
        CHECK_ALLOC(hubbard->l);

        hubbard->upf_proj_idx = malloc(sizeof(int) * ntype);
        CHECK_ALLOC(hubbard->upf_proj_idx);

        hubbard->upf_proj_idx2 = malloc(sizeof(int) * ntype);
        CHECK_ALLOC(hubbard->upf_proj_idx2);
    }

    mpi_error =
        MPI_Bcast(hubbard->species_has_hubbard, ntype, MPI_C_BOOL, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->U, ntype, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->J0, ntype, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->effU, ntype, ELPH_MPI_float, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->n, ntype, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->l, ntype, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->upf_proj_idx, ntype, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);

    mpi_error = MPI_Bcast(hubbard->upf_proj_idx2, ntype, MPI_INT, root, comm);
    MPI_error_msg(mpi_error);
}
