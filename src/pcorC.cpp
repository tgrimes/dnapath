#include <Rcpp.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

// Note: The linear algebra in this file is written with explicit loops rather
// than calls into BLAS/LAPACK. Some multi-threaded BLAS/LAPACK libraries (for 
// example, Apple's Accelerate) are not safe to use inside of a forked process
// after the parent process has used them, which is what happens when dnapath()
// is run with `mc.cores > 1`. The matrices here are pathway-sized, so plain 
// loops are fast enough and avoid that problem. It also means that the 
// package does not need to link against BLAS, LAPACK, or Fortran libraries.

// A minimal dense matrix stored by column.
struct Mat {
  size_t n_rows;
  size_t n_cols;
  std::vector<double> values;
  
  Mat() : n_rows(0), n_cols(0) {}
  Mat(size_t n, size_t p) : n_rows(n), n_cols(p), values(n * p, 0.0) {}
  
  double* col(size_t j) { return &values[j * n_rows]; }
  const double* col(size_t j) const { return &values[j * n_rows]; }
  double& operator()(size_t i, size_t j) { return values[j * n_rows + i]; }
  double operator()(size_t i, size_t j) const { return values[j * n_rows + i]; }
};

// Dot product of two arrays of length n.
static inline double dot(const double* a, const double* b, size_t n) {
  double total = 0;
  for(size_t i = 0; i < n; i++) {
    total += a[i] * b[i];
  }
  return total;
}

// In-place Cholesky decomposition A = L L' of a symmetric positive definite 
// matrix. Only the lower triangle of A is read, and it is overwritten by L.
// Returns false if A is not (numerically) positive definite.
static bool chol_lower(Mat& A) {
  const size_t n = A.n_rows;
  for(size_t j = 0; j < n; j++) {
    double* col_j = A.col(j);
    for(size_t k = 0; k < j; k++) {
      const double* col_k = A.col(k);
      const double l_jk = col_k[j];
      if(l_jk != 0) {
        for(size_t i = j; i < n; i++) {
          col_j[i] -= col_k[i] * l_jk;
        }
      }
    }
    const double d = col_j[j];
    if(!(d > 0) || !std::isfinite(d)) {
      return false;
    }
    const double root = std::sqrt(d);
    for(size_t i = j; i < n; i++) {
      col_j[i] /= root;
    }
  }
  return true;
}

// Solves L y = b in place, where L is lower triangular (stored in the lower
// triangle of `L`) and b is an array of length L.n_rows. The first `start` 
// elements of b are assumed to be zero.
static void forward_solve(const Mat& L, double* b, size_t start = 0) {
  const size_t n = L.n_rows;
  for(size_t k = start; k < n; k++) {
    const double* col_k = L.col(k);
    b[k] /= col_k[k];
    const double b_k = b[k];
    if(b_k != 0) {
      for(size_t i = k + 1; i < n; i++) {
        b[i] -= col_k[i] * b_k;
      }
    }
  }
}

// Packages up the result of pcor_shrinkC(): the matrix of partial 
// correlations, with the shrinkage intensity and status as attributes. (A
// matrix is returned, rather than a list containing the matrix, so that the
// caller can modify it without R first making a copy.)
static Rcpp::NumericMatrix pcor_result(Rcpp::NumericMatrix pcor, double lambda, 
                                       bool ok) {
  pcor.attr("lambda") = lambda;
  pcor.attr("ok") = ok;
  return pcor;
}

//' C++ implementation of shrinkage partial correlations
//' 
//' Computes the partial correlation matrix from the shrinkage estimate of 
//' the correlation matrix \insertCite{schafer05}{dnapath}. The estimate 
//' shrinks the (weighted) sample correlation matrix \eqn{R} towards the 
//' identity matrix, \eqn{R^* = (1 - \lambda) R + \lambda I}, where the 
//' shrinkage intensity \eqn{\lambda} is estimated analytically from the data.
//' The partial correlations are obtained by inverting \eqn{R^*} and 
//' standardizing: \eqn{-\Omega_{ij} / \sqrt{\Omega_{ii} \Omega_{jj}}} with
//' \eqn{\Omega = (R^*)^{-1}}.
//' 
//' This gives the same estimate as \code{\link[corpcor]{pcor.shrink}}, but
//' is computed from a Cholesky decomposition instead of a singular value 
//' decomposition, which is faster for pathway-sized problems. If there are 
//' more genes than samples (p > n), the Woodbury identity is used so that 
//' only an n by n matrix needs to be decomposed.
//' @param x A n by p matrix of gene expression data (n samples and p genes).
//' @param weights A vector of non-negative weights, one for each sample that
//' is used. These are rescaled to sum to one.
//' @param rows (Optional) The indices of the rows of `x` to use. If empty, all 
//' rows are used. This allows a subset of the samples to be analyzed without 
//' making a copy of `x`.
//' @param cols (Optional) The indices of the columns of `x` to use. If empty,
//' all columns are used.
//' @return The p by p matrix of partial correlations with zeroes on the 
//' diagonal. It has two attributes: `lambda`, the estimated shrinkage 
//' intensity; and `ok`, which is FALSE if the estimate could not be computed 
//' directly (fewer than three samples, or a singular correlation matrix with 
//' no shrinkage). If `ok` is FALSE then the matrix should not be used.
//' @references 
//' \insertRef{schafer05}{dnapath}
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericMatrix pcor_shrinkC(const Rcpp::NumericMatrix& x, 
                                 const Rcpp::NumericVector& weights,
                                 const Rcpp::IntegerVector& rows, 
                                 const Rcpp::IntegerVector& cols) {
  const bool all_rows = (rows.size() == 0);
  const bool all_cols = (cols.size() == 0);
  const size_t n = all_rows ? x.nrow() : rows.size();
  const size_t p = all_cols ? x.ncol() : cols.size();
  
  // Check that the (1-based) indices are valid.
  for(size_t k = 0; k < n && !all_rows; k++) {
    if(rows[k] < 1 || rows[k] > x.nrow()) Rcpp::stop("Invalid row index.");
  }
  for(size_t j = 0; j < p && !all_cols; j++) {
    if(cols[j] < 1 || cols[j] > x.ncol()) Rcpp::stop("Invalid column index.");
  }
  Rcpp::NumericMatrix pcor(p, p);
  
  if(n < 3 || (size_t) weights.size() != n) {
    return pcor_result(pcor, NA_REAL, false);
  }
  
  std::vector<double> w(n);
  std::vector<double> sqrt_w(n);
  double weight_total = 0;
  for(size_t k = 0; k < n; k++) weight_total += weights[k];
  for(size_t k = 0; k < n; k++) {
    w[k] = weights[k] / weight_total;
    sqrt_w[k] = std::sqrt(w[k]);
  }
  const double w2 = dot(w.data(), w.data(), n);
  const double h1 = 1.0 / (1.0 - w2);   // Bias correction for the variance.
  const double h1w2 = w2 / (1.0 - w2);
  
  // Center and scale each column using the weighted mean and variance, then 
  // multiply each row by the square root of its weight. The result, `xsw`, 
  // satisfies: h1 * xsw' xsw = the weighted sample correlation matrix.
  // While doing so, accumulate the sums needed for the shrinkage intensity:
  //   row_sum[k]    = sum_j xs[k, j]^2
  //   row_sum_sq[k] = sum_j xs[k, j]^4
  Mat xsw(n, p);
  std::vector<double> row_sum(n, 0.0);
  std::vector<double> row_sum_sq(n, 0.0);
  std::vector<double> col_norm(p);   // col_norm[j] = sum_k w[k] xs[k, j]^2
  size_t n_zeros = 0;
  for(size_t j = 0; j < p; j++) {
    const int col = all_cols ? (int) j : cols[j] - 1;
    double* xsw_j = xsw.col(j);
    // Copy the selected rows of this column, then center.
    double center = 0;
    double lo = R_PosInf;
    double hi = R_NegInf;
    for(size_t k = 0; k < n; k++) {
      xsw_j[k] = x(all_rows ? (int) k : rows[k] - 1, col);
      center += w[k] * xsw_j[k];
      if(xsw_j[k] < lo) lo = xsw_j[k];
      if(xsw_j[k] > hi) hi = xsw_j[k];
    }
    double var = 0;
    for(size_t k = 0; k < n; k++) {
      xsw_j[k] -= center;
      var += w[k] * xsw_j[k] * xsw_j[k];
    }
    const double scale = std::sqrt(h1 * var);
    // A column is treated as constant if its range is negligible. (Checking 
    // only for a variance of exactly zero is not enough: rounding error in 
    // the mean can leave a constant column with a tiny nonzero variance, 
    // which would then be scaled up into noise.)
    if(scale == 0 || !((hi - lo) > 1e-8)) {
      // A gene with no variation has zero association with all other genes.
      for(size_t k = 0; k < n; k++) xsw_j[k] = 0;
      col_norm[j] = 0;
      n_zeros += 1;
    } else {
      double norm = 0;
      for(size_t k = 0; k < n; k++) {
        const double xs = xsw_j[k] / scale;
        const double xs2 = xs * xs;
        row_sum[k] += xs2;
        row_sum_sq[k] += xs2 * xs2;
        xsw_j[k] = xs * sqrt_w[k];
        norm += xsw_j[k] * xsw_j[k];
      }
      col_norm[j] = norm;
    }
  }
  
  // The shrinkage intensity is the sum of the estimated variances of the 
  // off-diagonal correlations (sER2 - sE2R, up to a constant) divided by the 
  // sum of the squared off-diagonal correlations (sE2R). The latter requires
  // the sum of squares of S = xsw' xsw, which is equal to the sum of squares
  // of G = xsw xsw'. The smaller of the two matrices is computed, and it is 
  // then reused to obtain the inverse.
  const bool use_woodbury = (p > n);
  Mat S;   // p by p; used if p <= n.
  Mat G;   // n by n; used if p > n.
  double sum_sq = 0;
  if(use_woodbury) {
    G = Mat(n, n);
    for(size_t j = 0; j < p; j++) {
      const double* a = xsw.col(j);
      for(size_t c = 0; c < n; c++) {
        const double a_c = a[c];
        if(a_c != 0) {
          double* G_c = G.col(c);
          for(size_t r = c; r < n; r++) {
            G_c[r] += a[r] * a_c;
          }
        }
      }
    }
    for(size_t c = 0; c < n; c++) {
      sum_sq += G(c, c) * G(c, c);
      for(size_t r = c + 1; r < n; r++) {
        sum_sq += 2 * G(r, c) * G(r, c);
      }
    }
  } else {
    S = Mat(p, p);
    for(size_t j = 0; j < p; j++) {
      S(j, j) = col_norm[j];
      sum_sq += col_norm[j] * col_norm[j];
      for(size_t i = j + 1; i < p; i++) {
        const double val = dot(xsw.col(i), xsw.col(j), n);
        S(i, j) = val;
        sum_sq += 2 * val * val;
      }
    }
  }
  const double sE2R = sum_sq - dot(col_norm.data(), col_norm.data(), p);
  double sER2 = 0;
  for(size_t k = 0; k < n; k++) {
    sER2 += w[k] * (row_sum[k] * row_sum[k] - row_sum_sq[k]);
  }
  
  double lambda = 1;
  if(sE2R != 0) {
    lambda = (sER2 - sE2R) / sE2R * h1w2;
    if(lambda < 0) lambda = 0;
    if(lambda > 1) lambda = 1;
  }
  if(!std::isfinite(lambda)) {
    return pcor_result(pcor, NA_REAL, false);
  }
  
  if(lambda == 1) {
    // Full shrinkage to the identity matrix; all partial correlations are 0.
    return pcor_result(pcor, lambda, true);
  }
  
  // The shrunken correlation matrix is R* = lambda I + scale * xsw' xsw.
  const double scale = (1.0 - lambda) * h1;
  bool ok = true;
  
  if(lambda == 0 && (n - 1) < (p - n_zeros)) {
    // No shrinkage and a rank deficient correlation matrix.
    ok = false;
  } else if(use_woodbury) {
    // Woodbury identity: with M = (lambda / scale) I + xsw xsw' (n by n),
    //   (R*)^{-1} = (I - xsw' M^{-1} xsw) / lambda.
    // Writing M = L L' and B = L^{-1} xsw, the inverse is (I - B'B) / lambda,
    // and the factor of 1 / lambda cancels in the partial correlations.
    for(size_t c = 0; c < n; c++) {
      G(c, c) += lambda / scale;
    }
    ok = chol_lower(G);
    if(ok) {
      Mat& B = xsw; // xsw is not needed again, so it is overwritten.
      std::vector<double> omega_diag(p);
      for(size_t j = 0; j < p; j++) {
        forward_solve(G, B.col(j));
        omega_diag[j] = 1.0 - dot(B.col(j), B.col(j), n);
        if(!(omega_diag[j] > 0)) ok = false;
      }
      if(ok) {
        for(size_t j = 0; j < p; j++) omega_diag[j] = std::sqrt(omega_diag[j]);
        for(size_t j = 0; j < p; j++) {
          for(size_t i = j + 1; i < p; i++) {
            const double val = dot(B.col(i), B.col(j), n) / 
              (omega_diag[i] * omega_diag[j]);
            pcor(i, j) = val;
            pcor(j, i) = val;
          }
        }
      }
    }
  } else {
    // Invert R* directly: with R* = L L' and Y = L^{-1}, (R*)^{-1} = Y'Y.
    for(size_t j = 0; j < p; j++) {
      double* S_j = S.col(j);
      S_j[j] = 1.0;
      for(size_t i = j + 1; i < p; i++) {
        S_j[i] *= scale;
      }
    }
    ok = chol_lower(S);
    if(ok) {
      Mat Y(p, p);
      for(size_t j = 0; j < p; j++) {
        Y(j, j) = 1.0;
        forward_solve(S, Y.col(j), j);
      }
      std::vector<double> omega_diag(p);
      for(size_t j = 0; j < p; j++) {
        omega_diag[j] = std::sqrt(dot(Y.col(j) + j, Y.col(j) + j, p - j));
      }
      for(size_t j = 0; j < p; j++) {
        for(size_t i = j + 1; i < p; i++) {
          // Column i of Y is zero above row i, and i > j.
          const double val = -dot(Y.col(i) + i, Y.col(j) + i, p - i) / 
            (omega_diag[i] * omega_diag[j]);
          pcor(i, j) = val;
          pcor(j, i) = val;
        }
      }
    }
  }
  
  if(ok) {
    for(R_xlen_t k = 0; k < pcor.size() && ok; k++) {
      if(!std::isfinite(pcor[k])) ok = false;
    }
  }
  
  return pcor_result(pcor, lambda, ok);
}
