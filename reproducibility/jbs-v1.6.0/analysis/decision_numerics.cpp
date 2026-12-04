#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
using namespace Rcpp;

double logistic(double x) {
  if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
  double e = std::exp(x);
  return e / (1.0 + e);
}

double positive_power(double x, double exponent) {
  if (exponent == 1.0) return x;
  if (exponent == 2.0) return x * x;
  return std::pow(x, exponent);
}



NumericMatrix hermites(NumericVector z, int degree) {
  NumericMatrix h(z.size(), degree + 1);
  for (int i = 0; i < z.size(); ++i) {
    h(i, 0) = 1.0;
    h(i, 1) = z[i];
    for (int k = 1; k < degree; ++k)
      h(i, k + 1) = (z[i] * h(i, k) - std::sqrt(k) * h(i, k - 1)) / std::sqrt(k + 1.0);
  }
  return h;
}


List decision_spectrum(NumericMatrix mt, NumericMatrix me, NumericVector st,
                       NumericVector se, NumericMatrix rho, NumericVector z,
                       NumericVector w, double alpha, double beta, double lambda,
                       bool reference = true, double pad = 1e-8) {
  int draws = mt.nrow(), doses = mt.ncol();
  if (me.nrow() != draws || me.ncol() != doses || st.size() != draws ||
      se.size() != draws || rho.nrow() != draws || rho.ncol() != doses ||
      z.size() != w.size() || z.size() < 5 || pad < 0)
    stop("Inconsistent spectral quadrature dimensions");
  NumericMatrix h = hermites(z, 4);
  NumericMatrix independent(draws, doses), first(draws, doses), fourth(draws, doses);
  NumericMatrix rb0(draws, doses), rb1(draws, doses), rb4(draws, doses);
  NumericMatrix exact(draws, doses);
  int points = z.size();
  std::vector<double> t(points), e(points);
  for (int j = 0; j < doses; ++j) for (int i = 0; i < draws; ++i) {
    double r = rho(i, j);
    if (!std::isfinite(r) || std::abs(r) >= 1.0 || st[i] <= 0 || se[i] <= 0)
      stop("Invalid Gaussian scales or correlation");
    double a[5] = {}, b[5] = {};
    double t2 = 0, e2 = 0;
    for (int q = 0; q < points; ++q) {
      t[q] = std::exp(-lambda * positive_power(logistic(mt(i, j) + st[i] * z[q]), beta));
      e[q] = positive_power(logistic(me(i, j) + se[i] * z[q]), alpha);
      double wt = w[q] * t[q], we = w[q] * e[q];
      t2 += wt * t[q];
      e2 += we * e[q];
      for (int k = 0; k <= 4; ++k) {
        a[k] += wt * h(q, k);
        b[k] += we * h(q, k);
      }
    }
    double trunc = 0, power = 1;
    for (int k = 0; k <= 4; ++k) {
      trunc += power * a[k] * b[k];
      t2 -= a[k] * a[k];
      e2 -= b[k] * b[k];
      power *= r;
      double radius = std::abs(power) * std::sqrt(std::max(0.0, t2) * std::max(0.0, e2)) + pad;
      if (k == 0) {
        independent(i, j) = trunc;
        rb0(i, j) = radius;
      }
      if (k == 1) {
        first(i, j) = trunc;
        rb1(i, j) = radius;
      }
      if (k == 4) {
        fourth(i, j) = trunc;
        rb4(i, j) = radius;
      }
    }
    if (reference) {
      double v = 0, om = std::sqrt(1.0 - r * r);
      for (int q = 0; q < points; ++q) {
        double inner = 0, base = me(i, j) + se[i] * r * z[q];
        for (int k = 0; k < points; ++k)
          inner += w[k] * positive_power(logistic(base + se[i] * om * z[k]), alpha);
        v += w[q] * t[q] * inner;
      }
      exact(i, j) = v;
    }
  }
  return List::create(_["independent"] = independent, _["first"] = first,
                      _["fourth"] = fourth, _["r0"] = rb0, _["r1"] = rb1,
                      _["r4"] = rb4, _["reference"] = exact);
}




List decision_reweight(NumericMatrix mt, NumericMatrix me, NumericVector st,
                       NumericVector se, NumericVector rho, NumericMatrix utility,
                       LogicalMatrix toxic, LogicalMatrix inactive, LogicalMatrix gross,
                       int first, NumericMatrix yt1, NumericMatrix ye1,
                       IntegerVector second, NumericMatrix yt2, NumericMatrix ye2) {
  int draws = mt.nrow(), doses = mt.ncol(), futures = yt1.nrow();
  if (first < 1 || first > doses || second.size() != futures ||
      ye1.nrow() != futures || yt2.nrow() != futures || ye2.nrow() != futures ||
      yt1.ncol() != 3 || ye1.ncol() != 3 || yt2.ncol() != 3 || ye2.ncol() != 3)
    stop("Inconsistent cohort dimensions");
  NumericMatrix mean_u(futures, doses), p_t(futures, doses), p_e(futures, doses), p_g(futures, doses);
  NumericVector effective(futures);
  std::vector<double> inv_t(draws), inv_e(draws), inv_2om(draws), norm(draws), lw(draws);
  for (int i = 0; i < draws; ++i) {
    double om = 1.0 - rho[i] * rho[i];
    if (om <= 0 || st[i] <= 0 || se[i] <= 0) stop("Invalid posterior draw");
    inv_t[i] = 1.0 / st[i];
    inv_e[i] = 1.0 / se[i];
    inv_2om[i] = 0.5 / om;
    norm[i] = -3.0 * (std::log(st[i]) + std::log(se[i]) + 0.5 * std::log(om));
  }
  auto cohort_log_likelihood = [&](int i, int f, int dose, const NumericMatrix &yt,
                                   const NumericMatrix &ye) {
    double sum = 0.0;
    for (int k = 0; k < 3; ++k) {
      double t = (yt(f, k) - mt(i, dose)) * inv_t[i];
      double e = (ye(f, k) - me(i, dose)) * inv_e[i];
      sum += t * t - 2.0 * rho[i] * t * e + e * e;
    }
    return norm[i] - inv_2om[i] * sum;
  };
  for (int f = 0; f < futures; ++f) {
    if (second[f] < 0 || second[f] > doses) stop("Invalid second allocation");
    double top = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < draws; ++i) {
      double v = cohort_log_likelihood(i, f, first - 1, yt1, ye1);
      if (second[f] > 0) v += cohort_log_likelihood(i, f, second[f] - 1, yt2, ye2);
      lw[i] = v;
      top = std::max(top, v);
    }
    double sw = 0, sw2 = 0;
    for (int i = 0; i < draws; ++i) {
      double weight = std::exp(lw[i] - top);
      lw[i] = weight;
      sw += weight;
      sw2 += weight * weight;
    }
    effective[f] = sw * sw / sw2;
    for (int j = 0; j < doses; ++j) {
      double u = 0, t = 0, e = 0, g = 0;
      for (int i = 0; i < draws; ++i) {
        u += lw[i] * utility(i, j);
        t += lw[i] * toxic(i, j);
        e += lw[i] * inactive(i, j);
        g += lw[i] * gross(i, j);
      }
      mean_u(f, j) = u / sw;
      p_t(f, j) = t / sw;
      p_e(f, j) = e / sw;
      p_g(f, j) = g / sw;
    }
  }
  return List::create(_["utility"] = mean_u, _["toxic"] = p_t,
                      _["inactive"] = p_e, _["gross"] = p_g, _["ess"] = effective);
}
