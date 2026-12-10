#include <Rcpp.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

// The differential connectivity (DC) score of a set of edges E is defined in 
// Grimes, Potter, and Datta (2019) as 
//   ( (1 / |E|) * sum_{(i, j) in E} |S1_ij - S2_ij|^lp )^(1 / lp),   lp >= 1,
// with the outer 1 / lp exponent removed if 0 < lp < 1. The pathway score 
// uses all edges in the pathway, the score for a gene uses the edges that 
// contain that gene, and the score for an edge uses only that edge.

// Computes |d|^lp, avoiding the general pow() for the two most common cases.
inline double abs_pow(double d, double lp) {
  if(lp == 2) return d * d;
  if(lp == 1) return std::abs(d);
  return std::pow(std::abs(d), lp);
}

// Turns the sum of |d|^lp over a set of `n_edges` edges into the DC score.
inline double dc_score(double total, double n_edges, double lp) {
  const double mean = total / n_edges;
  if(lp == 2) return std::sqrt(mean);
  if(lp > 1) return std::pow(mean, 1 / lp);
  return mean;
}

// The DC score of a single edge. With one edge the outer exponent cancels the
// inner one, so that the score is |d| if lp >= 1 and |d|^lp otherwise.
inline double edge_score(double d, double lp) {
  if(lp >= 1) return std::abs(d);
  return std::pow(std::abs(d), lp);
}

//' C++ implementation of d_edges
//' 
//' Calculates differential network score for each edge in a network. With 
//' the association scores \eqn{S^1} and \eqn{S^2} of the two networks, the 
//' score for the edge between genes i and j is 
//' \eqn{|S^1_{ij} - S^2_{ij}|} if `lp` is at least 1, and 
//' \eqn{|S^1_{ij} - S^2_{ij}|^{lp}} otherwise \insertCite{grimes19}{dnapath}. 
//' @param nw1 The association scores for network 1
//' @param nw2 The association scores for network 2
//' @param lp The lp value to use.
//' @return A vector of differential network scores for the edges, ordered as
//' the lower triangle of the association matrix (read by column).
//' @references 
//' \insertRef{grimes19}{dnapath}
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericVector d_edgesC(const Rcpp::NumericMatrix& nw1, const Rcpp::NumericMatrix& nw2, 
                             double lp) {
  int p = nw1.ncol();
  int N = p * (p - 1) / 2;
  Rcpp::NumericVector diff(N);
  
  int k = 0;
  for(int j = 0; j < p - 1; j++) {
    for(int i = j + 1; i < p; i++) {
      diff[k] = edge_score(nw1(j, i) - nw2(j, i), lp);
      k += 1;
    }
  }
  
  return diff;
}

//' C++ implementation of d_pathway
//' 
//' Calculates differential network score for an entire pathway. With the 
//' association scores \eqn{S^1} and \eqn{S^2} of the two networks and 
//' \eqn{E} the set of all pairs of genes in the pathway, the score is 
//' \deqn{\left(\frac{1}{|E|} \sum_{(i, j) \in E} |S^1_{ij} - S^2_{ij}|^{lp}\right)^{1 / lp}}{(sum_E |S1_ij - S2_ij|^lp / |E|)^(1 / lp)}
//' if `lp` is at least 1; if `lp` is below 1, the outer exponent is removed
//' \insertCite{grimes19}{dnapath}. 
//' @param nw1 The association scores for network 1
//' @param nw2 The association scores for network 2
//' @param lp The lp value to use.
//' @return The differential network score for the pathway.
//' @references 
//' \insertRef{grimes19}{dnapath}
//' @keywords internal
//[[Rcpp::export]]
double d_pathwayC(const Rcpp::NumericMatrix& nw1, const Rcpp::NumericMatrix& nw2, double lp) {
  int p = nw1.ncol();
  int N = p * (p - 1) / 2;
  
  double total = 0;
  for(int j = 0; j < p; j++) {
    for(int i = 0; i < j; i++) {
      total += abs_pow(nw1(i, j) - nw2(i, j), lp);
    }
  }
  
  return dc_score(total, (double) N, lp);
}

//' C++ implementation of d_genes
//' 
//' Calculates differential network score for a set of genes. The score for a
//' gene is defined in the same way as the pathway score (see 
//' \code{\link{d_pathwayC}}), but using only the edges that contain that gene
//' \insertCite{grimes19}{dnapath}. 
//' @param nw1 The association scores for network 1
//' @param nw2 The association scores for network 2
//' @param lp The lp value to use.
//' @return A vector of differential network scores for the genes.
//' @references 
//' \insertRef{grimes19}{dnapath}
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericVector d_genesC(const Rcpp::NumericMatrix& nw1, const Rcpp::NumericMatrix& nw2, 
                             double lp) {
  int p = nw1.ncol();
  Rcpp::NumericVector diff(p);
  
  // Loop over columns first so that the matrices are read in memory order.
  for(int j = 0; j < p; j++) {
    for(int i = 0; i < p; i++) {
      if(i != j) {
        diff[i] += abs_pow(nw1(i, j) - nw2(i, j), lp);
      }
    }
  }
  
  for(int i = 0; i < p; i++) {
    diff[i] = dc_score(diff[i], (double) (p - 1), lp);
  }
  return diff;
}

//' Differential network scores for a pathway, its genes, and its edges
//' 
//' Calculates all three levels of differential connectivity scores in a 
//' single pass over the two association matrices. The results are identical 
//' to calling \code{\link{d_pathwayC}}, \code{\link{d_genesC}}, and 
//' \code{\link{d_edgesC}} separately.
//' @param nw1 The association scores for network 1
//' @param nw2 The association scores for network 2
//' @param lp The lp value to use.
//' @return A list containing `pathway`, the differential network score for the
//' pathway; `genes`, a vector of scores for the genes; and `edges`, a vector
//' of scores for the edges.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List dc_scoresC(const Rcpp::NumericMatrix& nw1, const Rcpp::NumericMatrix& nw2, double lp) {
  int p = nw1.ncol();
  int N = p * (p - 1) / 2;
  Rcpp::NumericVector edges(N);
  Rcpp::NumericVector genes(p);
  double total = 0;
  
  for(int j = 0; j < p; j++) {
    for(int i = 0; i < p; i++) {
      if(i != j) {
        const double d = nw1(i, j) - nw2(i, j);
        const double val = abs_pow(d, lp);
        genes[i] += val;
        if(i < j) {
          total += val;
          // Position of edge (i, j) when the upper triangle is read by row.
          edges[i * p - i * (i + 1) / 2 + (j - i - 1)] = edge_score(d, lp);
        }
      }
    }
  }
  
  for(int i = 0; i < p; i++) {
    genes[i] = dc_score(genes[i], (double) (p - 1), lp);
  }
  
  return Rcpp::List::create(Rcpp::Named("pathway") = dc_score(total, (double) N, lp),
                            Rcpp::Named("genes") = genes,
                            Rcpp::Named("edges") = edges);
}

//' Find the columns of a matrix that are not constant
//' 
//' A column is considered to have variability if the difference between its 
//' largest and smallest values is above `tol`. Columns containing missing
//' values are not returned.
//' @param x A numeric matrix.
//' @param tol The smallest range (max minus min) for a column to be 
//' considered as non-constant.
//' @return A vector containing the indices of the non-constant columns.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::IntegerVector variable_colsC(const Rcpp::NumericMatrix& x, 
                                   double tol = 1e-8) {
  const int n = x.nrow();
  const int p = x.ncol();
  std::vector<int> index;
  index.reserve(p);
  
  for(int j = 0; j < p; j++) {
    if(n == 0) break;
    const double* col = &x(0, j);
    double lo = col[0];
    double hi = col[0];
    bool has_na = ISNAN(col[0]);
    for(int i = 1; i < n && !has_na; i++) {
      const double val = col[i];
      if(ISNAN(val)) {
        has_na = true;
      } else if(val < lo) {
        lo = val;
      } else if(val > hi) {
        hi = val;
      }
    }
    if(!has_na && (hi - lo) > tol) {
      index.push_back(j + 1);
    }
  }
  
  return Rcpp::wrap(index);
}

//' Update the permutation test counts for one permutation
//' 
//' This is an internal function used by \code{\link{dna_pathway}}. Given the
//' two networks estimated from one permutation of the data, it computes the 
//' permuted differential connectivity scores and compares them to the 
//' observed scores. Each count is increased by one wherever the permuted 
//' score is at least as large as the observed score.
//' 
//' Two sets of counts are kept for the genes and for the edges. The first 
//' compares each permuted score to its own observed score. The second is used 
//' for the step-down (monotonized) p-values: the observed scores are visited 
//' from smallest to largest, and each one is compared to the largest permuted 
//' score seen so far, that is, to the maximum of the permuted scores over 
//' all genes (or edges) whose observed score is no larger than its own.
//' @param nw1 The association scores for network 1 (from permuted data).
//' @param nw2 The association scores for network 2 (from permuted data).
//' @param lp The lp value to use.
//' @param d_path The observed pathway score.
//' @param d_genes The observed gene scores.
//' @param d_edges The observed edge scores.
//' @param gene_up The indices of the genes in increasing order of `d_genes`.
//' @param edge_up The indices of the edges in increasing order of `d_edges`.
//' @param count_genes,count_edges The current counts for the genes and edges.
//' @param count_genes_mono,count_edges_mono The current counts for the 
//' step-down procedure.
//' @return A list containing `path`, which is 1 if the permuted pathway score 
//' is at least as large as the observed score and 0 otherwise, along with the
//' four updated vectors of counts (`genes`, `edges`, `genes_mono`, and 
//' `edges_mono`).
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List update_countsC(const Rcpp::NumericMatrix& nw1, 
                          const Rcpp::NumericMatrix& nw2, double lp, 
                          double d_path,
                          const Rcpp::NumericVector& d_genes,
                          const Rcpp::NumericVector& d_edges,
                          const Rcpp::IntegerVector& gene_up,
                          const Rcpp::IntegerVector& edge_up,
                          const Rcpp::NumericVector& count_genes,
                          const Rcpp::NumericVector& count_edges,
                          const Rcpp::NumericVector& count_genes_mono,
                          const Rcpp::NumericVector& count_edges_mono) {
  const int p = nw1.ncol();
  const int N = p * (p - 1) / 2;
  if(d_genes.size() != p || gene_up.size() != p || count_genes.size() != p ||
     count_genes_mono.size() != p || d_edges.size() != N || 
     edge_up.size() != N || count_edges.size() != N || 
     count_edges_mono.size() != N) {
    Rcpp::stop("The observed scores and counts do not match the network size.");
  }
  
  // Scores for the permuted data.
  std::vector<double> genes(p, 0.0);
  std::vector<double> edges(N, 0.0);
  double total = 0;
  for(int j = 0; j < p; j++) {
    for(int i = 0; i < p; i++) {
      if(i != j) {
        const double d = nw1(i, j) - nw2(i, j);
        const double val = abs_pow(d, lp);
        genes[i] += val;
        if(i < j) {
          total += val;
          edges[i * p - i * (i + 1) / 2 + (j - i - 1)] = edge_score(d, lp);
        }
      }
    }
  }
  for(int i = 0; i < p; i++) {
    genes[i] = dc_score(genes[i], (double) (p - 1), lp);
  }
  const double path = dc_score(total, (double) N, lp);
  
  Rcpp::NumericVector new_genes = Rcpp::clone(count_genes);
  Rcpp::NumericVector new_edges = Rcpp::clone(count_edges);
  Rcpp::NumericVector new_genes_mono = Rcpp::clone(count_genes_mono);
  Rcpp::NumericVector new_edges_mono = Rcpp::clone(count_edges_mono);
  
  for(int i = 0; i < p; i++) {
    if(genes[i] >= d_genes[i]) new_genes[i] += 1;
  }
  for(int k = 0; k < N; k++) {
    if(edges[k] >= d_edges[k]) new_edges[k] += 1;
  }
  
  // Step-down: running max of the permuted scores, in increasing order of 
  // the observed scores.
  double running_max = R_NegInf;
  for(int k = 0; k < p; k++) {
    const int i = gene_up[k] - 1;
    if(i < 0 || i >= p) Rcpp::stop("Invalid gene index.");
    if(genes[i] > running_max) running_max = genes[i];
    if(running_max >= d_genes[i]) new_genes_mono[i] += 1;
  }
  running_max = R_NegInf;
  for(int k = 0; k < N; k++) {
    const int i = edge_up[k] - 1;
    if(i < 0 || i >= N) Rcpp::stop("Invalid edge index.");
    if(edges[i] > running_max) running_max = edges[i];
    if(running_max >= d_edges[i]) new_edges_mono[i] += 1;
  }
  
  return Rcpp::List::create(Rcpp::Named("path") = (path >= d_path) ? 1.0 : 0.0,
                            Rcpp::Named("genes") = new_genes,
                            Rcpp::Named("edges") = new_edges,
                            Rcpp::Named("genes_mono") = new_genes_mono,
                            Rcpp::Named("edges_mono") = new_edges_mono);
}

//' C++ implementation of the weighted correlation matrix
//' 
//' Computes the weighted Pearson correlation between all pairs of columns in
//' a matrix. The weighted correlation of two genes is their weighted 
//' covariance divided by the product of their weighted standard deviations; 
//' if all of the weights are equal, this is the usual Pearson correlation.
//' @param x A n by p matrix of gene expression data (n samples and p genes).
//' @param weights A vector of non-negative weights, one for each sample that
//' is used. 
//' @param rows (Optional) The indices of the rows of `x` to use. If empty, all 
//' rows are used. This allows a subset of the samples to be analyzed without 
//' making a copy of `x`.
//' @param cols (Optional) The indices of the columns of `x` to use. If empty,
//' all columns are used.
//' @return A matrix of correlations with zeroes on the diagonal. Genes that 
//' have no (weighted) variation are given a correlation of zero with all 
//' other genes.
//' @keywords internal
// [[Rcpp::export]]
Rcpp::NumericMatrix cor_weightedC(const Rcpp::NumericMatrix& x, 
                                  const Rcpp::NumericVector& weights,
                                  const Rcpp::IntegerVector& rows, 
                                  const Rcpp::IntegerVector& cols) {
  const bool all_rows = (rows.size() == 0);
  const bool all_cols = (cols.size() == 0);
  const int n = all_rows ? x.nrow() : rows.size();
  const int p = all_cols ? x.ncol() : cols.size();
  if(weights.size() != n) {
    Rcpp::stop("The number of weights does not match the number of samples.");
  }
  for(int k = 0; k < n && !all_rows; k++) {
    if(rows[k] < 1 || rows[k] > x.nrow()) Rcpp::stop("Invalid row index.");
  }
  for(int j = 0; j < p && !all_cols; j++) {
    if(cols[j] < 1 || cols[j] > x.ncol()) Rcpp::stop("Invalid column index.");
  }
  
  double weight_total = 0;
  for(int k = 0; k < n; k++) weight_total += weights[k];
  
  // Center each column by its weighted mean, multiply each row by the square
  // root of its weight, and scale each column to unit length. The 
  // correlation matrix is then the cross-product of the columns.
  std::vector<double> z((size_t) n * p);
  std::vector<bool> is_constant(p, false);
  for(int j = 0; j < p; j++) {
    const int col = all_cols ? j : cols[j] - 1;
    double* z_j = &z[(size_t) j * n];
    double center = 0;
    double lo = R_PosInf;
    double hi = R_NegInf;
    for(int k = 0; k < n; k++) {
      z_j[k] = x(all_rows ? k : rows[k] - 1, col);
      center += weights[k] * z_j[k];
      if(z_j[k] < lo) lo = z_j[k];
      if(z_j[k] > hi) hi = z_j[k];
    }
    center /= weight_total;
    double norm = 0;
    for(int k = 0; k < n; k++) {
      z_j[k] = (z_j[k] - center) * std::sqrt(weights[k]);
      norm += z_j[k] * z_j[k];
    }
    norm = std::sqrt(norm);
    // A column is treated as constant if its range is negligible; rounding 
    // error in the mean can leave a constant column with a tiny nonzero norm.
    if(!(norm > 0) || !std::isfinite(norm) || !((hi - lo) > 1e-8)) {
      is_constant[j] = true;
    } else {
      for(int k = 0; k < n; k++) z_j[k] /= norm;
    }
  }
  
  Rcpp::NumericMatrix mat(p, p);
  for(int j = 0; j < p; j++) {
    if(is_constant[j]) continue;
    const double* z_j = &z[(size_t) j * n];
    for(int i = j + 1; i < p; i++) {
      if(is_constant[i]) continue;
      const double* z_i = &z[(size_t) i * n];
      double val = 0;
      for(int k = 0; k < n; k++) val += z_i[k] * z_j[k];
      // Guard against rounding slightly outside of [-1, 1].
      if(val > 1) val = 1;
      if(val < -1) val = -1;
      mat(i, j) = val;
      mat(j, i) = val;
    }
  }
  
  return mat;
}
