#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int shape_sweeps_enabled(void) {
    static int enabled = -1;
    if (enabled < 0) {
        const char *setting = getenv("CUBE_EARTH128_SHAPE_SWEEPS");
        enabled = setting != NULL && strcmp(setting, "1") == 0;
    }
    return enabled;
}

extern void __real_lfm_cube_hydro_flux_(const int *ni, const int *nj, const int *ng, void *dt, void *gamma, void *cfl, void *pdm, void *base, void *pred, void *vol, void *area, void *frame, void *bn, void *background, void *flux, void *acc, void *status);
extern void earth128_16_24_lfm_cube_hydro_flux_(const int *ni, const int *nj, const int *ng, void *dt, void *gamma, void *cfl, void *pdm, void *base, void *pred, void *vol, void *area, void *frame, void *bn, void *background, void *flux, void *acc, void *status);
extern void earth128_24_16_lfm_cube_hydro_flux_(const int *ni, const int *nj, const int *ng, void *dt, void *gamma, void *cfl, void *pdm, void *base, void *pred, void *vol, void *area, void *frame, void *bn, void *background, void *flux, void *acc, void *status);
extern void earth128_24_24_lfm_cube_hydro_flux_(const int *ni, const int *nj, const int *ng, void *dt, void *gamma, void *cfl, void *pdm, void *base, void *pred, void *vol, void *area, void *frame, void *bn, void *background, void *flux, void *acc, void *status);

void __wrap_lfm_cube_hydro_flux_(const int *ni, const int *nj, const int *ng, void *dt, void *gamma, void *cfl, void *pdm, void *base, void *pred, void *vol, void *area, void *frame, void *bn, void *background, void *flux, void *acc, void *status) {
    if (shape_sweeps_enabled() && *ng == 4) {
        if (*ni == 16 && *nj == 24) {
            static int reported_16_24 = 0;
            if (!reported_16_24) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS hydro_flux 16x24");
                    fflush(stdout);
                }
                reported_16_24 = 1;
            }
            earth128_16_24_lfm_cube_hydro_flux_(ni, nj, ng, dt, gamma, cfl, pdm, base, pred, vol, area, frame, bn, background, flux, acc, status);
            return;
        }
        if (*ni == 24 && *nj == 16) {
            static int reported_24_16 = 0;
            if (!reported_24_16) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS hydro_flux 24x16");
                    fflush(stdout);
                }
                reported_24_16 = 1;
            }
            earth128_24_16_lfm_cube_hydro_flux_(ni, nj, ng, dt, gamma, cfl, pdm, base, pred, vol, area, frame, bn, background, flux, acc, status);
            return;
        }
        if (*ni == 24 && *nj == 24) {
            static int reported_24_24 = 0;
            if (!reported_24_24) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS hydro_flux 24x24");
                    fflush(stdout);
                }
                reported_24_24 = 1;
            }
            earth128_24_24_lfm_cube_hydro_flux_(ni, nj, ng, dt, gamma, cfl, pdm, base, pred, vol, area, frame, bn, background, flux, acc, status);
            return;
        }
    }
    __real_lfm_cube_hydro_flux_(ni, nj, ng, dt, gamma, cfl, pdm, base, pred, vol, area, frame, bn, background, flux, acc, status);
}

extern void __real_lfm_cube_bfield_(const int *ni, const int *nj, const int *ng, void *base, void *pred, void *xyz, void *edge, void *frame, void *area, void *normal, void *bface, void *bpred, void *background, void *emf, void *status);
extern void earth128_16_24_lfm_cube_bfield_(const int *ni, const int *nj, const int *ng, void *base, void *pred, void *xyz, void *edge, void *frame, void *area, void *normal, void *bface, void *bpred, void *background, void *emf, void *status);
extern void earth128_24_16_lfm_cube_bfield_(const int *ni, const int *nj, const int *ng, void *base, void *pred, void *xyz, void *edge, void *frame, void *area, void *normal, void *bface, void *bpred, void *background, void *emf, void *status);
extern void earth128_24_24_lfm_cube_bfield_(const int *ni, const int *nj, const int *ng, void *base, void *pred, void *xyz, void *edge, void *frame, void *area, void *normal, void *bface, void *bpred, void *background, void *emf, void *status);

void __wrap_lfm_cube_bfield_(const int *ni, const int *nj, const int *ng, void *base, void *pred, void *xyz, void *edge, void *frame, void *area, void *normal, void *bface, void *bpred, void *background, void *emf, void *status) {
    if (shape_sweeps_enabled() && *ng == 4) {
        if (*ni == 16 && *nj == 24) {
            static int reported_16_24 = 0;
            if (!reported_16_24) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS bfield 16x24");
                    fflush(stdout);
                }
                reported_16_24 = 1;
            }
            earth128_16_24_lfm_cube_bfield_(ni, nj, ng, base, pred, xyz, edge, frame, area, normal, bface, bpred, background, emf, status);
            return;
        }
        if (*ni == 24 && *nj == 16) {
            static int reported_24_16 = 0;
            if (!reported_24_16) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS bfield 24x16");
                    fflush(stdout);
                }
                reported_24_16 = 1;
            }
            earth128_24_16_lfm_cube_bfield_(ni, nj, ng, base, pred, xyz, edge, frame, area, normal, bface, bpred, background, emf, status);
            return;
        }
        if (*ni == 24 && *nj == 24) {
            static int reported_24_24 = 0;
            if (!reported_24_24) {
                const char *rank = getenv("OMPI_COMM_WORLD_RANK");
                if (rank && strcmp(rank, "0") == 0) {
                    puts("CUBE_EARTH128_SHAPE_SWEEPS bfield 24x24");
                    fflush(stdout);
                }
                reported_24_24 = 1;
            }
            earth128_24_24_lfm_cube_bfield_(ni, nj, ng, base, pred, xyz, edge, frame, area, normal, bface, bpred, background, emf, status);
            return;
        }
    }
    __real_lfm_cube_bfield_(ni, nj, ng, base, pred, xyz, edge, frame, area, normal, bface, bpred, background, emf, status);
}
