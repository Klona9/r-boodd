#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>
#include <Rmath.h>
#include <math.h>

/* The fill/reconstruct routines below write into a buffer received from R.
 * R objects must not be modified when another reference to them may exist
 * (for instance a copy kept by the user's 'func'), so the buffer is
 * duplicated when it is shared. Callers must PROTECT the result. */
static SEXP boodd_writable(SEXP x) {
    return MAYBE_SHARED(x) ? duplicate(x) : x;
}

SEXP boodd_native_version(void) {
    return ScalarString(mkChar("boodd native interface 0.1"));
}

SEXP boodd_fill_tiles_3d(SEXP narr, SEXP arr,
                         SEXP tile_start1, SEXP tile_start2,
                         SEXP tile_start3, SEXP block_start1,
                         SEXP block_start2, SEXP block_start3,
                         SEXP blens) {
    if (!isReal(narr) || !isReal(arr)) {
        error("boodd_fill_tiles_3d expects numeric arrays");
    }
    narr = PROTECT(boodd_writable(narr));

    SEXP narr_dim = getAttrib(narr, R_DimSymbol);
    SEXP arr_dim = getAttrib(arr, R_DimSymbol);
    if (LENGTH(narr_dim) != 3 || LENGTH(arr_dim) != 3) {
        error("boodd_fill_tiles_3d expects 3D arrays");
    }

    const int *ndim = INTEGER(narr_dim);
    const int *adim = INTEGER(arr_dim);
    const int b1 = INTEGER(blens)[0];
    const int b2 = INTEGER(blens)[1];
    const int b3 = INTEGER(blens)[2];
    const R_xlen_t narr_stride2 = (R_xlen_t) ndim[0];
    const R_xlen_t narr_stride3 = (R_xlen_t) ndim[0] * ndim[1];
    const R_xlen_t arr_stride2 = (R_xlen_t) adim[0];
    const R_xlen_t arr_stride3 = (R_xlen_t) adim[0] * adim[1];
    const int tnum = LENGTH(tile_start1);

    double *nptr = REAL(narr);
    const double *aptr = REAL(arr);
    const int *ts1 = INTEGER(tile_start1);
    const int *ts2 = INTEGER(tile_start2);
    const int *ts3 = INTEGER(tile_start3);
    const int *bs1 = INTEGER(block_start1);
    const int *bs2 = INTEGER(block_start2);
    const int *bs3 = INTEGER(block_start3);

    for (int tile = 0; tile < tnum; ++tile) {
        const R_xlen_t nbase = (R_xlen_t) (ts1[tile] - 1) +
            narr_stride2 * (R_xlen_t) (ts2[tile] - 1) +
            narr_stride3 * (R_xlen_t) (ts3[tile] - 1);
        const R_xlen_t abase = (R_xlen_t) (bs1[tile] - 1) +
            arr_stride2 * (R_xlen_t) (bs2[tile] - 1) +
            arr_stride3 * (R_xlen_t) (bs3[tile] - 1);

        for (int k3 = 0; k3 < b3; ++k3) {
            const R_xlen_t noff3 = nbase + narr_stride3 * (R_xlen_t) k3;
            const R_xlen_t aoff3 = abase + arr_stride3 * (R_xlen_t) k3;
            for (int k2 = 0; k2 < b2; ++k2) {
                const R_xlen_t noff = noff3 + narr_stride2 * (R_xlen_t) k2;
                const R_xlen_t aoff = aoff3 + arr_stride2 * (R_xlen_t) k2;
                for (int k1 = 0; k1 < b1; ++k1) {
                    nptr[noff + k1] = aptr[aoff + k1];
                }
            }
        }
    }

    UNPROTECT(1);
    return narr;
}

SEXP boodd_fill_tiles_3d_random(SEXP narr, SEXP arr,
                                SEXP tile_start1, SEXP tile_start2,
                                SEXP tile_start3, SEXP origin_start1,
                                SEXP origin_start2, SEXP origin_start3,
                                SEXP blens) {
    if (!isReal(narr) || !isReal(arr)) {
        error("boodd_fill_tiles_3d_random expects numeric arrays");
    }
    if (!isInteger(origin_start1) || !isInteger(origin_start2) ||
        !isInteger(origin_start3)) {
        error("origin starts must be integer vectors");
    }
    narr = PROTECT(boodd_writable(narr));

    SEXP narr_dim = getAttrib(narr, R_DimSymbol);
    SEXP arr_dim = getAttrib(arr, R_DimSymbol);
    if (LENGTH(narr_dim) != 3 || LENGTH(arr_dim) != 3) {
        error("boodd_fill_tiles_3d_random expects 3D arrays");
    }

    const int *ndim = INTEGER(narr_dim);
    const int *adim = INTEGER(arr_dim);
    const int b1 = INTEGER(blens)[0];
    const int b2 = INTEGER(blens)[1];
    const int b3 = INTEGER(blens)[2];
    const R_xlen_t narr_stride2 = (R_xlen_t) ndim[0];
    const R_xlen_t narr_stride3 = (R_xlen_t) ndim[0] * ndim[1];
    const R_xlen_t arr_stride2 = (R_xlen_t) adim[0];
    const R_xlen_t arr_stride3 = (R_xlen_t) adim[0] * adim[1];
    const int tnum = LENGTH(tile_start1);
    const int n1 = LENGTH(origin_start1);
    const int n2 = LENGTH(origin_start2);
    const int n3 = LENGTH(origin_start3);

    double *nptr = REAL(narr);
    const double *aptr = REAL(arr);
    const int *ts1 = INTEGER(tile_start1);
    const int *ts2 = INTEGER(tile_start2);
    const int *ts3 = INTEGER(tile_start3);
    const int *os1 = INTEGER(origin_start1);
    const int *os2 = INTEGER(origin_start2);
    const int *os3 = INTEGER(origin_start3);

    GetRNGstate();
    for (int tile = 0; tile < tnum; ++tile) {
        const R_xlen_t nbase = (R_xlen_t) (ts1[tile] - 1) +
            narr_stride2 * (R_xlen_t) (ts2[tile] - 1) +
            narr_stride3 * (R_xlen_t) (ts3[tile] - 1);
        const int bs1 = os1[(int) R_unif_index((double) n1)];
        const int bs2 = os2[(int) R_unif_index((double) n2)];
        const int bs3 = os3[(int) R_unif_index((double) n3)];
        const R_xlen_t abase = (R_xlen_t) (bs1 - 1) +
            arr_stride2 * (R_xlen_t) (bs2 - 1) +
            arr_stride3 * (R_xlen_t) (bs3 - 1);

        for (int k3 = 0; k3 < b3; ++k3) {
            const R_xlen_t noff3 = nbase + narr_stride3 * (R_xlen_t) k3;
            const R_xlen_t aoff3 = abase + arr_stride3 * (R_xlen_t) k3;
            for (int k2 = 0; k2 < b2; ++k2) {
                const R_xlen_t noff = noff3 + narr_stride2 * (R_xlen_t) k2;
                const R_xlen_t aoff = aoff3 + arr_stride2 * (R_xlen_t) k2;
                for (int k1 = 0; k1 < b1; ++k1) {
                    nptr[noff + k1] = aptr[aoff + k1];
                }
            }
        }
    }
    PutRNGstate();

    UNPROTECT(1);
    return narr;
}

SEXP boodd_regen_atom_fill(SEXP nx, SEXP x, SEXP starts, SEXP lens,
                           SEXP draws) {
    if (!isInteger(starts) || !isInteger(lens) || !isInteger(draws)) {
        error("starts, lens, and draws must be integer vectors");
    }
    if (TYPEOF(nx) != TYPEOF(x)) {
        error("nx and x must have the same type");
    }
    nx = PROTECT(boodd_writable(nx));

    const R_xlen_t nx_len = XLENGTH(nx);
    const R_xlen_t x_len = XLENGTH(x);
    const int *startp = INTEGER(starts);
    const int *lenp = INTEGER(lens);
    const int *drawp = INTEGER(draws);
    const R_xlen_t ndraw = XLENGTH(draws);
    R_xlen_t pos = 0;

    for (R_xlen_t d = 0; d < ndraw; ++d) {
        const int bi = drawp[d] - 1;
        const R_xlen_t start = (R_xlen_t) startp[bi] - 1;
        const R_xlen_t len = (R_xlen_t) lenp[bi];
        if (start < 0 || start + len > x_len || pos + len > nx_len) {
            error("invalid regenerative block bounds");
        }

        switch (TYPEOF(x)) {
        case REALSXP: {
            const double *xp = REAL(x);
            double *np = REAL(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case INTSXP: {
            const int *xp = INTEGER(x);
            int *np = INTEGER(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case LGLSXP: {
            const int *xp = LOGICAL(x);
            int *np = LOGICAL(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case STRSXP:
            for (R_xlen_t j = 0; j < len; ++j) {
                SET_STRING_ELT(nx, pos + j, STRING_ELT(x, start + j));
            }
            break;
        case CPLXSXP: {
            const Rcomplex *xp = COMPLEX(x);
            Rcomplex *np = COMPLEX(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case RAWSXP: {
            const Rbyte *xp = RAW(x);
            Rbyte *np = RAW(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        default:
            error("unsupported vector type");
        }

        pos += len;
    }

    UNPROTECT(1);
    return nx;
}

SEXP boodd_regen_atom_draw_fill(SEXP nx, SEXP x, SEXP starts, SEXP lens,
                                SEXP n_sexp) {
    if (!isInteger(starts) || !isInteger(lens)) {
        error("starts and lens must be integer vectors");
    }
    if (TYPEOF(nx) != TYPEOF(x)) {
        error("nx and x must have the same type");
    }
    nx = PROTECT(boodd_writable(nx));

    const R_xlen_t nx_len = XLENGTH(nx);
    const R_xlen_t x_len = XLENGTH(x);
    const int *startp = INTEGER(starts);
    const int *lenp = INTEGER(lens);
    const int nb = LENGTH(lens);
    const R_xlen_t target_len = (R_xlen_t) asReal(n_sexp);
    R_xlen_t pos = 0;

    GetRNGstate();
    while (pos < target_len) {
        const int bi = (int) R_unif_index((double) nb);
        const R_xlen_t start = (R_xlen_t) startp[bi] - 1;
        const R_xlen_t len = (R_xlen_t) lenp[bi];
        if (start < 0 || start + len > x_len || pos + len > nx_len) {
            PutRNGstate();
            error("invalid regenerative block bounds");
        }

        switch (TYPEOF(x)) {
        case REALSXP: {
            const double *xp = REAL(x);
            double *np = REAL(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case INTSXP: {
            const int *xp = INTEGER(x);
            int *np = INTEGER(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case LGLSXP: {
            const int *xp = LOGICAL(x);
            int *np = LOGICAL(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case STRSXP:
            for (R_xlen_t j = 0; j < len; ++j) {
                SET_STRING_ELT(nx, pos + j, STRING_ELT(x, start + j));
            }
            break;
        case CPLXSXP: {
            const Rcomplex *xp = COMPLEX(x);
            Rcomplex *np = COMPLEX(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        case RAWSXP: {
            const Rbyte *xp = RAW(x);
            Rbyte *np = RAW(nx);
            for (R_xlen_t j = 0; j < len; ++j) {
                np[pos + j] = xp[start + j];
            }
            break;
        }
        default:
            PutRNGstate();
            error("unsupported vector type");
        }

        pos += len;
    }
    PutRNGstate();

    UNPROTECT(1);
    return nx;
}

SEXP boodd_genmm1_path(SEXP U, SEXP DT, SEXP out, SEXP n2) {
    if (!isReal(U) || !isReal(DT)) {
        error("boodd_genmm1_path expects numeric U and DT");
    }

    const R_xlen_t n = XLENGTH(U);
    if (XLENGTH(DT) != n) {
        error("U and DT must have the same length");
    }

    const int mid = asInteger(n2);
    const int has_out = !isNull(out);
    double out_value = 0.0;
    if (has_out) {
        if (!isReal(out) || XLENGTH(out) < 1) {
            error("out must be numeric");
        }
        out_value = REAL(out)[0];
    }

    SEXP ans = PROTECT(allocMatrix(REALSXP, n + 1, 1));
    double *xp = REAL(ans);
    const double *up = REAL(U);
    const double *dtp = REAL(DT);
    xp[0] = 0.0;

    for (R_xlen_t i = 0; i < n; ++i) {
        const double next = xp[i] + up[i] - dtp[i];
        xp[i + 1] = next > 0.0 ? next : 0.0;
        if (has_out && (int) (i + 1) == mid) {
            xp[mid] = out_value;
        }
    }

    UNPROTECT(1);
    return ans;
}

SEXP boodd_genetarch_path(SEXP Z, SEXP alpha1, SEXP alpha2, SEXP beta) {
    if (!isReal(Z) || !isReal(alpha1) || !isReal(alpha2) || !isReal(beta)) {
        error("boodd_genetarch_path expects numeric inputs");
    }

    const R_xlen_t n = XLENGTH(Z);
    const double a1 = REAL(alpha1)[0];
    const double a2 = REAL(alpha2)[0];
    const double b = REAL(beta)[0];
    const double *zp = REAL(Z);

    SEXP ans = PROTECT(allocMatrix(REALSXP, n + 1, 1));
    double *xp = REAL(ans);
    xp[0] = 0.0;

    for (R_xlen_t i = 0; i < n; ++i) {
        const double prev = xp[i];
        const double prev2 = prev * prev;
        xp[i + 1] = (a1 + a2 * exp(-prev2)) * prev +
            pow(1.0 + b * prev2, 0.5) * zp[i];
    }

    UNPROTECT(1);
    return ans;
}

SEXP boodd_theta_rb_submax(SEXP X, SEXP atom) {
    if (!isReal(X) || !isReal(atom)) {
        error("boodd_theta_rb_submax expects numeric inputs");
    }

    const R_xlen_t xlen = XLENGTH(X);
    if (xlen < 2) {
        error(" Not enough regeneration blocks : check the atom");
    }

    const double *xp = REAL(X);
    const double a = REAL(atom)[0];
    const R_xlen_t n = xlen - 1;
    int l_n = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
        if (xp[i] == a) {
            ++l_n;
        }
    }

    const int last_regen = xp[n] == a;
    const int nb = last_regen ? l_n : l_n - 1;
    if (nb <= 0) {
        error(" Not enough regeneration blocks : check the atom");
    }

    SEXP submax = PROTECT(allocVector(REALSXP, nb));
    double *sp = REAL(submax);
    for (int i = 0; i < nb; ++i) {
        sp[i] = R_NegInf;
    }

    int block = 0;
    for (R_xlen_t i = 0; i < xlen; ++i) {
        if (block >= 1 && block <= nb && xp[i] > sp[block - 1]) {
            sp[block - 1] = xp[i];
        }
        if (i < n && xp[i] == a) {
            ++block;
        }
    }

    UNPROTECT(1);
    return submax;
}

static double boodd_sum_unroll4(const double *x, R_xlen_t n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    R_xlen_t i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += x[i];
        s1 += x[i + 1];
        s2 += x[i + 2];
        s3 += x[i + 3];
    }
    double s = (s0 + s1) + (s2 + s3);
    for (; i < n; ++i) {
        s += x[i];
    }
    return s;
}

static double boodd_dot_unroll4(const double *x, const double *y, R_xlen_t n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    R_xlen_t i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += x[i] * y[i];
        s1 += x[i + 1] * y[i + 1];
        s2 += x[i + 2] * y[i + 2];
        s3 += x[i + 3] * y[i + 3];
    }
    double s = (s0 + s1) + (s2 + s3);
    for (; i < n; ++i) {
        s += x[i] * y[i];
    }
    return s;
}

SEXP boodd_naradamar_direct(SEXP Sx, SEXP Sy, SEXP x, SEXP bandwidth) {
    if (!isReal(Sx) || !isReal(Sy) || !isReal(x) || !isReal(bandwidth)) {
        error("boodd_naradamar_direct expects numeric inputs");
    }

    const R_xlen_t lx = XLENGTH(Sx);
    const R_xlen_t ly = XLENGTH(Sy);
    const R_xlen_t xlen = XLENGTH(x);
    if (xlen < 2) {
        error("x must contain at least two observations");
    }

    const R_xlen_t n = xlen - 1;
    const double h = REAL(bandwidth)[0];
    const double *sx = REAL(Sx);
    const double *sy = REAL(Sy);
    const double *xp = REAL(x);

    SEXP ans = PROTECT(allocMatrix(REALSXP, lx, ly));
    SEXP ky = PROTECT(allocMatrix(REALSXP, n, ly));
    double *out = REAL(ans);
    double *kyp = REAL(ky);

    for (R_xlen_t l = 0; l < ly; ++l) {
        double *col = kyp + n * l;
        const double y = sy[l];
        for (R_xlen_t i = 0; i < n; ++i) {
            col[i] = dnorm4((y - xp[i + 1]) / h, 0.0, 1.0, 0);
        }
    }

    for (R_xlen_t k = 0; k < lx; ++k) {
        SEXP kx = PROTECT(allocVector(REALSXP, n));
        double *kxp = REAL(kx);
        const double grid_x = sx[k];
        for (R_xlen_t i = 0; i < n; ++i) {
            const double kval = dnorm4((grid_x - xp[i]) / h, 0.0, 1.0, 0);
            kxp[i] = kval;
        }
        const double denom_sum = boodd_sum_unroll4(kxp, n);
        for (R_xlen_t l = 0; l < ly; ++l) {
            const double *kycol = kyp + n * l;
            const double num_sum = boodd_dot_unroll4(kxp, kycol, n);
            out[k + lx * l] = num_sum / denom_sum / h;
        }
        UNPROTECT(1);
    }

    UNPROTECT(2);
    return ans;
}

SEXP boodd_epsilon_stats(SEXP S, SEXP f, SEXP x, SEXP s, SEXP eps,
                         SEXP p_XiXip1) {
    if (!isReal(S) || !isReal(f) || !isReal(x) || !isReal(s) ||
        !isReal(eps) || !isReal(p_XiXip1)) {
        error("boodd_epsilon_stats expects numeric inputs");
    }

    SEXP f_dim = getAttrib(f, R_DimSymbol);
    if (LENGTH(f_dim) != 2) {
        error("f must be a matrix");
    }

    const int nr = INTEGER(f_dim)[0];
    const int nc = INTEGER(f_dim)[1];
    const R_xlen_t leps = XLENGTH(eps);
    const R_xlen_t xlen = XLENGTH(x);
    if (xlen < 2) {
        error("x must contain at least two observations");
    }

    const R_xlen_t n = xlen - 1;
    const double center = REAL(s)[0];
    const double *sp = REAL(S);
    const double *fp = REAL(f);
    const double *xp = REAL(x);
    const double *ep = REAL(eps);
    const double *pp = REAL(p_XiXip1);

    SEXP delta = PROTECT(allocVector(REALSXP, leps));
    SEXP N_eps = PROTECT(allocVector(REALSXP, leps));
    double *dp = REAL(delta);
    double *np = REAL(N_eps);

    for (R_xlen_t j = 0; j < leps; ++j) {
        const double e = ep[j];
        const double lower = center - e;
        const double upper = center + e;
        int l_eps = 0;
        int u_eps = 0;

        for (int i = 0; i < nr; ++i) {
            if (sp[i] <= lower) {
                ++l_eps;
            }
            if (sp[i] <= upper) {
                ++u_eps;
            }
        }
        if (l_eps < 1) {
            l_eps = 1;
        }
        if (u_eps > nc) {
            u_eps = nc;
        }

        double min_f = R_PosInf;
        for (int col = l_eps - 1; col <= u_eps - 1; ++col) {
            const R_xlen_t col_off = (R_xlen_t) nr * col;
            for (int row = l_eps - 1; row <= u_eps - 1; ++row) {
                const double val = fp[col_off + row];
                if (val < min_f) {
                    min_f = val;
                }
            }
        }
        dp[j] = min_f;

        double count = 0.0;
        for (R_xlen_t i = 0; i < n; ++i) {
            if (xp[i] >= lower && xp[i] <= upper &&
                xp[i + 1] >= lower && xp[i + 1] <= upper) {
                count += 1.0 / pp[i];
            }
        }
        np[j] = min_f * count;
    }

    SEXP ans = PROTECT(allocVector(VECSXP, 2));
    SET_VECTOR_ELT(ans, 0, delta);
    SET_VECTOR_ELT(ans, 1, N_eps);
    SEXP names = PROTECT(allocVector(STRSXP, 2));
    SET_STRING_ELT(names, 0, mkChar("delta"));
    SET_STRING_ELT(names, 1, mkChar("N_eps"));
    setAttrib(ans, R_NamesSymbol, names);

    UNPROTECT(4);
    return ans;
}

SEXP boodd_theta_submax(SEXP x, SEXP regen, SEXP lower, SEXP upper) {
    if (!isReal(x) || !isReal(lower) || !isReal(upper)) {
        error("boodd_theta_submax expects numeric x and thresholds");
    }
    if (!isLogical(regen) && !isInteger(regen) && !isReal(regen)) {
        error("regen must be logical, integer, or numeric");
    }

    const R_xlen_t n_regen = XLENGTH(regen);
    const R_xlen_t xlen = XLENGTH(x);
    if (xlen != n_regen + 1) {
        error("x length must be length(regen) + 1");
    }

    const double *xp = REAL(x);
    const double lo = REAL(lower)[0];
    const double hi = REAL(upper)[0];

    int last_regen = 0;
    if (isLogical(regen)) {
        last_regen = LOGICAL(regen)[n_regen - 1] == TRUE;
    } else if (isInteger(regen)) {
        last_regen = INTEGER(regen)[n_regen - 1] != 0;
    } else {
        last_regen = REAL(regen)[n_regen - 1] != 0.0;
    }

    int max_block = 0;
    int bnum = 0;
    for (R_xlen_t i = 0; i < n_regen; ++i) {
        if (bnum > max_block) {
            max_block = bnum;
        }
        int r = 0;
        if (isLogical(regen)) {
            r = LOGICAL(regen)[i] == TRUE;
        } else if (isInteger(regen)) {
            r = INTEGER(regen)[i] != 0;
        } else {
            r = REAL(regen)[i] != 0.0;
        }
        if (r) {
            ++bnum;
        }
    }

    const int NN = last_regen ? max_block : max_block - 1;
    if (NN <= 0) {
        error(" Not enough regeneration blocks : check stationarity or the choice of the small-set");
    }

    SEXP submax = PROTECT(allocVector(REALSXP, NN));
    double *sp = REAL(submax);
    for (int i = 0; i < NN; ++i) {
        sp[i] = R_NegInf;
    }

    bnum = 0;
    for (R_xlen_t i = 0; i < n_regen; ++i) {
        if (bnum >= 1 && bnum <= NN) {
            const double val = xp[i];
            if (val <= hi && val >= lo && val > sp[bnum - 1]) {
                sp[bnum - 1] = val;
            }
        }
        int r = 0;
        if (isLogical(regen)) {
            r = LOGICAL(regen)[i] == TRUE;
        } else if (isInteger(regen)) {
            r = INTEGER(regen)[i] != 0;
        } else {
            r = REAL(regen)[i] != 0.0;
        }
        if (r) {
            ++bnum;
        }
    }

    UNPROTECT(1);
    return submax;
}

SEXP boodd_sieve_reconstruct(SEXP xstar, SEXP x, SEXP phi, SEXP eps_star,
                             SEXP order) {
    if (!isReal(xstar) || !isReal(x) || !isReal(phi) || !isReal(eps_star)) {
        error("boodd_sieve_reconstruct expects numeric inputs");
    }

    const int ln = asInteger(order);
    const R_xlen_t n = XLENGTH(xstar);
    if (ln <= 0 || n <= ln) {
        error("invalid sieve order");
    }
    if (XLENGTH(x) < n || XLENGTH(eps_star) < n || XLENGTH(phi) < ln) {
        error("incompatible input lengths");
    }

    xstar = PROTECT(boodd_writable(xstar));
    double *out = REAL(xstar);
    const double *xp = REAL(x);
    const double *phip = REAL(phi);
    const double *eps = REAL(eps_star);

    for (int i = 0; i < ln; ++i) {
        out[i] = xp[i];
    }

    for (R_xlen_t t = ln; t < n; ++t) {
        double ar_sum = 0.0;
        for (int j = 0; j < ln; ++j) {
            ar_sum += phip[j] * out[t - j - 1];
        }
        out[t] = ar_sum + eps[t];
    }

    UNPROTECT(1);
    return xstar;
}

SEXP boodd_seasonal_acf_default(SEXP x, SEXP tau, SEXP period,
                                SEXP muhat, SEXP w) {
    if (!isReal(x) || !isReal(muhat)) {
        error("boodd_seasonal_acf_default expects numeric x and muhat");
    }

    const int p = asInteger(period);
    const int nw = asInteger(w);
    const R_xlen_t lh = XLENGTH(tau);
    if (p <= 0 || nw < 0 || XLENGTH(muhat) < p) {
        error("invalid seasonal ACF dimensions");
    }

    const double *xp = REAL(x);
    const double *mp = REAL(muhat);
    SEXP ans = PROTECT(allocMatrix(REALSXP, lh, p));
    double *out = REAL(ans);

    for (R_xlen_t i = 0; i < lh; ++i) {
        int h;
        if (isInteger(tau)) {
            h = INTEGER(tau)[i];
        } else if (isReal(tau)) {
            h = (int) REAL(tau)[i];
        } else {
            UNPROTECT(1);
            error("tau must be integer or numeric");
        }
        if (h < 0) {
            UNPROTECT(1);
            error("tau must be non-negative");
        }

        for (int s = 0; s < p; ++s) {
            const double mus = mp[s];
            const double mush = mp[(s + h) % p];
            double acc = 0.0;
            for (int k = 0; k < nw; ++k) {
                const R_xlen_t idx = (R_xlen_t) k * p + s;
                acc += (xp[idx] - mus) * (xp[idx + h] - mush);
            }
            out[i + (R_xlen_t) lh * s] = acc / nw;
        }
    }

    UNPROTECT(1);
    return ans;
}

SEXP boodd_mark_boot_path(SEXP xstar, SEXP x, SEXP h_sexp) {
    if (!isReal(xstar) || !isReal(x)) {
        error("boodd_mark_boot_path expects numeric inputs");
    }

    const R_xlen_t n = XLENGTH(x);
    if (XLENGTH(xstar) < n || n <= 0) {
        error("invalid mark_boot dimensions");
    }

    xstar = PROTECT(boodd_writable(xstar));
    double *out = REAL(xstar);
    const double *xp = REAL(x);
    const double h = asReal(h_sexp);
    if (!R_FINITE(h) || h <= 0.0) {
        error("invalid bandwidth");
    }

    GetRNGstate();
    int start = (int) R_unif_index((double) n);
    double x0 = xp[start] + h * norm_rand();

    for (R_xlen_t i = 0; i < n; ++i) {
        double sumw = 0.0;
        for (R_xlen_t j = 0; j < n; ++j) {
            const double z = (x0 - xp[j]) / h;
            sumw += exp(-0.5 * z * z);
        }

        const double threshold = unif_rand() * sumw;
        double csum = 0.0;
        R_xlen_t ind = n - 1;
        for (R_xlen_t j = 0; j < n; ++j) {
            const double z = (x0 - xp[j]) / h;
            csum += exp(-0.5 * z * z);
            if (csum >= threshold) {
                ind = j;
                break;
            }
        }

        if (ind < n - 1) {
            out[i] = xp[ind] + h * norm_rand();
        } else {
            out[i] = xp[n - 1];
        }
        x0 = out[i];
    }
    PutRNGstate();

    UNPROTECT(1);
    return xstar;
}

SEXP boodd_blockboot_fixed_draw_fill(SEXP nx, SEXP x, SEXP count_sexp,
                                     SEXP block_len_sexp,
                                     SEXP n_blocks_sexp,
                                     SEXP nonoverlap_sexp) {
    if (!isReal(nx) || !isReal(x)) {
        error("boodd_blockboot_fixed_draw_fill expects numeric inputs");
    }

    const R_xlen_t xlen = XLENGTH(x);
    const int count = asInteger(count_sexp);
    const int block_len = asInteger(block_len_sexp);
    const int n_blocks = asInteger(n_blocks_sexp);
    const int nonoverlap = asLogical(nonoverlap_sexp);

    if (count <= 0 || block_len <= 0 || n_blocks <= 0) {
        error("invalid blockboot dimensions");
    }
    if (XLENGTH(nx) < (R_xlen_t) block_len * n_blocks) {
        error("output buffer is too small");
    }

    nx = PROTECT(boodd_writable(nx));
    double *out = REAL(nx);
    const double *xp = REAL(x);

    GetRNGstate();
    R_xlen_t pos = 0;
    for (int block = 0; block < n_blocks; ++block) {
        const int draw = (int) R_unif_index((double) count);
        const R_xlen_t start = nonoverlap ?
            (R_xlen_t) draw * block_len : (R_xlen_t) draw;
        if (start < 0 || start + block_len > xlen) {
            PutRNGstate();
            error("drawn block is out of range");
        }
        for (int k = 0; k < block_len; ++k) {
            out[pos++] = xp[start + k];
        }
    }
    PutRNGstate();

    UNPROTECT(1);
    return nx;
}

static int boodd_draw_field_origin(int method, int dim_len, int block_len) {
    if (method == 1) {
        const int count = dim_len - block_len + 1;
        if (count <= 0) {
            error("invalid moving-block dimensions");
        }
        return (int) R_unif_index((double) count);
    }
    if (method == 2) {
        const int count = dim_len / block_len;
        if (count <= 0) {
            error("invalid non-overlapping dimensions");
        }
        return (int) R_unif_index((double) count) * block_len;
    }
    if (method == 3) {
        if (dim_len <= 0) {
            error("invalid circular dimensions");
        }
        return (int) R_unif_index((double) dim_len);
    }
    error("invalid fieldbootP method code");
    return 0;
}

SEXP boodd_fieldbootP_random_fill(SEXP narr, SEXP arr, SEXP dlens,
                                  SEXP blens, SEXP method_sexp) {
    if (!isReal(narr) || !isReal(arr)) {
        error("boodd_fieldbootP_random_fill expects numeric arrays");
    }
    if (!isInteger(dlens) || !isInteger(blens)) {
        error("dlens and blens must be integer vectors");
    }

    SEXP narr_dim = getAttrib(narr, R_DimSymbol);
    SEXP arr_dim = getAttrib(arr, R_DimSymbol);
    const int nd = LENGTH(narr_dim);
    if (nd != LENGTH(arr_dim) || nd != LENGTH(dlens) || nd != LENGTH(blens)) {
        error("inconsistent fieldbootP dimensions");
    }
    if (nd != 2 && nd != 3) {
        error("boodd_fieldbootP_random_fill expects 2D or 3D arrays");
    }

    const int *ndim = INTEGER(narr_dim);
    const int *adim = INTEGER(arr_dim);
    const int *d = INTEGER(dlens);
    const int *b = INTEGER(blens);
    const int method = asInteger(method_sexp);
    narr = PROTECT(boodd_writable(narr));
    double *out = REAL(narr);
    const double *in = REAL(arr);

    if (b[0] <= 0 || b[1] <= 0 || b[0] > d[0] || b[1] > d[1]) {
        error("invalid 2D block dimensions");
    }

    const int nt1 = ndim[0] / b[0];
    const int nt2 = ndim[1] / b[1];
    const R_xlen_t nstride2 = (R_xlen_t) ndim[0];
    const R_xlen_t astride2 = (R_xlen_t) adim[0];

    GetRNGstate();
    if (nd == 2) {
        for (int t2 = 0; t2 < nt2; ++t2) {
            for (int t1 = 0; t1 < nt1; ++t1) {
                const int o1 = boodd_draw_field_origin(method, d[0], b[0]);
                const int o2 = boodd_draw_field_origin(method, d[1], b[1]);
                const R_xlen_t nbase = (R_xlen_t) t1 * b[0] +
                    nstride2 * (R_xlen_t) t2 * b[1];
                const R_xlen_t abase = (R_xlen_t) o1 + astride2 * (R_xlen_t) o2;
                for (int k2 = 0; k2 < b[1]; ++k2) {
                    const R_xlen_t noff = nbase + nstride2 * (R_xlen_t) k2;
                    const R_xlen_t aoff = abase + astride2 * (R_xlen_t) k2;
                    for (int k1 = 0; k1 < b[0]; ++k1) {
                        out[noff + k1] = in[aoff + k1];
                    }
                }
            }
        }
    } else {
        if (b[2] <= 0 || b[2] > d[2]) {
            PutRNGstate();
            error("invalid 3D block dimensions");
        }
        const int nt3 = ndim[2] / b[2];
        const R_xlen_t nstride3 = (R_xlen_t) ndim[0] * ndim[1];
        const R_xlen_t astride3 = (R_xlen_t) adim[0] * adim[1];
        for (int t3 = 0; t3 < nt3; ++t3) {
            for (int t2 = 0; t2 < nt2; ++t2) {
                for (int t1 = 0; t1 < nt1; ++t1) {
                    const int o1 = boodd_draw_field_origin(method, d[0], b[0]);
                    const int o2 = boodd_draw_field_origin(method, d[1], b[1]);
                    const int o3 = boodd_draw_field_origin(method, d[2], b[2]);
                    const R_xlen_t nbase = (R_xlen_t) t1 * b[0] +
                        nstride2 * (R_xlen_t) t2 * b[1] +
                        nstride3 * (R_xlen_t) t3 * b[2];
                    const R_xlen_t abase = (R_xlen_t) o1 +
                        astride2 * (R_xlen_t) o2 +
                        astride3 * (R_xlen_t) o3;
                    for (int k3 = 0; k3 < b[2]; ++k3) {
                        const R_xlen_t noff3 = nbase + nstride3 * (R_xlen_t) k3;
                        const R_xlen_t aoff3 = abase + astride3 * (R_xlen_t) k3;
                        for (int k2 = 0; k2 < b[1]; ++k2) {
                            const R_xlen_t noff = noff3 + nstride2 * (R_xlen_t) k2;
                            const R_xlen_t aoff = aoff3 + astride2 * (R_xlen_t) k2;
                            for (int k1 = 0; k1 < b[0]; ++k1) {
                                out[noff + k1] = in[aoff + k1];
                            }
                        }
                    }
                }
            }
        }
    }
    PutRNGstate();

    UNPROTECT(1);
    return narr;
}

SEXP boodd_seasonal_block_draw_fill(SEXP nx, SEXP x, SEXP seasons,
                                    SEXP base_counts, SEXP period_sexp,
                                    SEXP block_len_sexp,
                                    SEXP circular_sexp) {
    if (!isReal(nx) || !isReal(x)) {
        error("boodd_seasonal_block_draw_fill expects numeric inputs");
    }
    if (!isInteger(seasons) || !isInteger(base_counts)) {
        error("seasons and base_counts must be integer vectors");
    }

    const int period = asInteger(period_sexp);
    const int block_len = asInteger(block_len_sexp);
    const int circular = asLogical(circular_sexp);
    const int nblocks = LENGTH(seasons);
    if (period <= 0 || block_len <= 0 || nblocks <= 0) {
        error("invalid seasonal block dimensions");
    }
    if (LENGTH(base_counts) < period) {
        error("base_counts is too short");
    }
    if (XLENGTH(nx) < (R_xlen_t) nblocks * block_len) {
        error("output buffer is too small");
    }

    nx = PROTECT(boodd_writable(nx));
    double *out = REAL(nx);
    const double *xp = REAL(x);
    const int *sptr = INTEGER(seasons);
    const int *bptr = INTEGER(base_counts);
    const R_xlen_t xlen = XLENGTH(x);

    GetRNGstate();
    R_xlen_t pos = 0;
    for (int block = 0; block < nblocks; ++block) {
        const int season = sptr[block];
        if (season < 1 || season > period) {
            PutRNGstate();
            error("invalid season index");
        }
        const int count = bptr[season - 1];
        if (count <= 0) {
            PutRNGstate();
            error("invalid seasonal base count");
        }
        const int draw = (int) R_unif_index((double) count);
        const R_xlen_t start = (R_xlen_t) (season - 1) +
            (R_xlen_t) draw * period;
        if (!circular && start + block_len > xlen) {
            PutRNGstate();
            error("drawn seasonal block is out of range");
        }
        if (circular && start + block_len > xlen) {
            PutRNGstate();
            error("circular input was not extended enough");
        }
        for (int k = 0; k < block_len; ++k) {
            out[pos++] = xp[start + k];
        }
    }
    PutRNGstate();

    UNPROTECT(1);
    return nx;
}

SEXP boodd_blockboot_stationary_draw_fill(SEXP nx, SEXP x,
                                          SEXP n_starts_sexp,
                                          SEXP target_len_sexp,
                                          SEXP p_sexp) {
    if (!isReal(nx) || !isReal(x)) {
        error("boodd_blockboot_stationary_draw_fill expects numeric inputs");
    }

    const int n_starts = asInteger(n_starts_sexp);
    const R_xlen_t target_len = (R_xlen_t) asInteger(target_len_sexp);
    const double p = asReal(p_sexp);
    if (n_starts <= 0 || target_len <= 0 || !(p > 0.0 && p < 1.0)) {
        error("invalid stationary bootstrap parameters");
    }
    if (XLENGTH(nx) < target_len || XLENGTH(x) < (R_xlen_t) n_starts * 2) {
        error("invalid stationary bootstrap buffer sizes");
    }

    nx = PROTECT(boodd_writable(nx));
    double *out = REAL(nx);
    const double *xp = REAL(x);

    GetRNGstate();
    R_xlen_t pos = 0;
    while (pos < target_len) {
        const double len_d = rgeom(p);
        if (!R_FINITE(len_d) || len_d <= 0.0) {
            continue;
        }
        const R_xlen_t block_len = (R_xlen_t) len_d;
        const R_xlen_t start = (R_xlen_t) R_unif_index((double) n_starts);
        const R_xlen_t remaining = target_len - pos;
        const R_xlen_t take = block_len < remaining ? block_len : remaining;
        if (start + take > XLENGTH(x)) {
            PutRNGstate();
            error("stationary block exceeds circular input buffer");
        }
        for (R_xlen_t k = 0; k < take; ++k) {
            out[pos + k] = xp[start + k];
        }
        pos += take;
    }
    PutRNGstate();

    UNPROTECT(1);
    return nx;
}
