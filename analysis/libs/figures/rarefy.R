# Multivariate hypergeometric subsample of `depth` counts (sequential rhyper),
# the same distribution as drawing `depth` reads without replacement.
# ceiling: static libstdc++ because the C++ compiler on PATH is newer than the
# R env's runtime; upgrade: build with the R env's own toolchain.
Sys.setenv(PKG_LIBS = "-static-libstdc++ -static-libgcc")
Rcpp::cppFunction('IntegerVector rarefy_col(IntegerVector x, int depth) {
    double rem = 0;
    for (int i = 0; i < x.size(); ++i) rem += x[i];
    if (rem <= depth) return clone(x);
    IntegerVector out(x.size());
    double need = depth;
    for (int i = 0; i < x.size() && need > 0; ++i) {
        if (x[i] == 0) continue;
        double k = R::rhyper(x[i], rem - x[i], need);
        out[i] = k;
        need -= k;
        rem -= x[i];
    }
    return out;
}')
