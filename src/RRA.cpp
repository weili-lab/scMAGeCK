/*
 *  RRA.cpp
 *  Implementation of Robust Rank Aggregation (RRA)
 *
 *  Created by Han Xu and Wei Li.
 *  Modified by Wei Li.
 *  Copyright 2017 Dana-Farber Cancer Institute.
 *  Modifications for scMAGeCK copyright Children's National Hospital and
 *  University of Maryland.
 *
 *  Part of MAGeCK (https://sourceforge.net/projects/mageck/), which is
 *  released under the BSD license. Distributed with scMAGeCK under the
 *  BSD 2-Clause License; see the LICENSE file of the scMAGeCK package.
 *
 */

/*
 *  The original program read a ranking file and wrote a result file. In
 *  scMAGeCK it is called directly from R: rra_core() takes the values and
 *  group memberships as R vectors and returns the gene-level results as a
 *  list, with no file input/output and no console output.
 */

#include <Rcpp.h>
#include <vector>
#include <map>
#include <algorithm>
#include "math_api.h"

// maximum error in the beta CDF estimation
#define CDF_MAX_ERROR 1E-10
// default number of permutation rounds per gene
#define RAND_PASS_NUM 100
// half-width of the window used to match a value in a sorted array
#define MATCH_EPS 0.000000001

// Multiplicative linear congruential generator (Lehmer / Park-Miller,
// multiplier 48271, modulus 2^31 - 1), as in MAGeCK's rngs.c. Stream 0 is
// seeded with 123456 on every call, so results do not depend on R's RNG.
class LehmerRng {
public:
  explicit LehmerRng(long seed) : state(seed % MODULUS) {}
  double uniform() {
    const long q = MODULUS / MULTIPLIER;
    const long r = MODULUS % MULTIPLIER;
    long t = MULTIPLIER * (state % q) - r * (state / q);
    state = (t > 0) ? t : t + MODULUS;
    return (double) state / MODULUS;
  }
private:
  static const long MODULUS = 2147483647;
  static const long MULTIPLIER = 48271;
  long state;
};

// Lo-value (RRA score) of a set of percentiles: the minimum over the ranks k
// of the beta CDF P(U_(k) <= x_(k)), taken over the percentiles that pass
// the [minPercentile, maxPercentile] filter. Sorts `pct` in place.
static double computeLoValue(std::vector<double> &pct, int num,
                             double minPercentile, double maxPercentile,
                             int &goodsgrna) {
  goodsgrna = 0;
  if (num == 0) return 1.0;
  std::sort(pct.begin(), pct.begin() + num);
  double loValue = 1.0;
  for (int i = 0; i < num; i++) {
    if ((pct[i] > maxPercentile) || (pct[i] < minPercentile)) {
      // the first percentile is always scored, even above the cutoff
      if (i > 0) break;
    } else {
      goodsgrna++;
    }
    double f = BetaNoncentralCdf((double)(i + 1), (double)(num - i), 0.0,
                                 pct[i], CDF_MAX_ERROR);
    if (f < loValue) loValue = f;
  }
  return loValue;
}

// Position of `value` in the ascending array `a`, averaged over a small
// window, as a fraction in (0, 1].
static double fractionalRank(double value, std::vector<double> &a) {
  int hi = (int) a.size() - 1;
  int i1 = bTreeSearchingF(value - MATCH_EPS, a.data(), 0, hi);
  int i2 = bTreeSearchingF(value + MATCH_EPS, a.data(), 0, hi);
  return ((double) i1 + i2 + 1) / 2 / a.size();
}

// Benjamini-Hochberg adjustment.
static std::vector<double> adjustFDR(const std::vector<double> &p) {
  size_t n = p.size();
  std::vector<double> out(n);
  if (n == 0) return out;
  std::vector<std::pair<double, int> > s(n);
  for (size_t i = 0; i < n; i++) s[i] = std::make_pair(p[i], (int) i);
  std::sort(s.begin(), s.end());
  for (size_t i = 0; i < n; i++) s[i].first = s[i].first / (i + 1.0) * (int) n;
  if (s[n - 1].first > 1.0) s[n - 1].first = 1.0;
  for (int i = (int) n - 2; i >= 0; i--) {
    if (s[i].first > s[i + 1].first) s[i].first = s[i + 1].first;
  }
  for (size_t i = 0; i < n; i++) out[s[i].second] = s[i].first;
  return out;
}

// Robust rank aggregation of items (cells) into groups (genes).
//
// values:        one value per item; small values rank first.
// member_item,
// member_group:  1-based item and group indices, one entry per membership
//                (an item may belong to several groups).
// n_groups:      number of groups.
// control_items: 1-based indices of negative-control items, in the order
//                used to draw from them. If empty, the permutation null
//                uses uniform percentiles instead.
// skip_group:    groups excluded from the permutation (p = 1). Groups made
//                only of control items are always skipped.
// max_percentile:   percentile cutoff for the lo-value.
// max_perm_size:    group sizes above this reuse the null distribution of
//                   the largest permuted size.
// [[Rcpp::export]]
Rcpp::List rra_core(Rcpp::NumericVector values, Rcpp::IntegerVector member_item,
                    Rcpp::IntegerVector member_group, int n_groups,
                    Rcpp::IntegerVector control_items,
                    Rcpp::LogicalVector skip_group, double max_percentile,
                    int max_perm_size) {
  const int n = values.size();
  const double minPercentile = -1.0;
  if (n == 0) Rcpp::stop("no values to rank");
  if (n_groups <= 0) Rcpp::stop("no groups to rank");
  if (member_item.size() != member_group.size())
    Rcpp::stop("member_item and member_group differ in length");
  if (skip_group.size() != n_groups)
    Rcpp::stop("skip_group must have one entry per group");
  if (!(max_percentile >= 0.0 && max_percentile <= 1.0))
    Rcpp::stop("max_percentile must be between 0 and 1");
  if (max_perm_size <= 0) Rcpp::stop("max_perm_size must be positive");
  for (int i = 0; i < n; i++) {
    if (!R_finite(values[i])) Rcpp::stop("values must be finite");
  }

  // percentile of each item among all items
  std::vector<double> sorted(values.begin(), values.end());
  std::sort(sorted.begin(), sorted.end());
  std::vector<double> pct(n);
  for (int i = 0; i < n; i++) pct[i] = fractionalRank(values[i], sorted);

  // items of each group, and control items
  std::vector<std::vector<int> > items(n_groups);
  for (int m = 0; m < member_item.size(); m++) {
    int it = member_item[m], g = member_group[m];
    if (it == NA_INTEGER || it < 1 || it > n || g == NA_INTEGER || g < 1 ||
        g > n_groups)
      Rcpp::stop("member index out of range");
    items[g - 1].push_back(it - 1);
  }
  std::vector<bool> isControl(n, false);
  std::vector<double> controlPct;
  for (int c = 0; c < control_items.size(); c++) {
    int it = control_items[c];
    if (it == NA_INTEGER || it < 1 || it > n)
      Rcpp::stop("control index out of range");
    isControl[it - 1] = true;
    controlPct.push_back(pct[it - 1]);
  }
  const bool useControl = !controlPct.empty();
  const int nControl = (int) controlPct.size();

  // observed lo-values
  Rcpp::IntegerVector itemNum(n_groups), goodsgrna(n_groups),
      controlsgs(n_groups);
  Rcpp::NumericVector loValue(n_groups), pvalue(n_groups, 1.0);
  Rcpp::LogicalVector skipped(n_groups);
  int maxItemNum = 0;
  std::vector<double> tmp;
  for (int g = 0; g < n_groups; g++) {
    int num = (int) items[g].size();
    itemNum[g] = num;
    if (num > maxItemNum) maxItemNum = num;
    tmp.assign(num, 0.0);
    int nctrl = 0;
    for (int k = 0; k < num; k++) {
      tmp[k] = pct[items[g][k]];
      if (isControl[items[g][k]]) nctrl++;
    }
    controlsgs[g] = nctrl;
    int good = 0;
    loValue[g] = computeLoValue(tmp, num, minPercentile, max_percentile, good);
    goodsgrna[g] = good;
    skipped[g] = (skip_group[g] == TRUE) || (useControl && nctrl == num);
  }

  // permutation null, computed separately for each group size
  int randPassNum = RAND_PASS_NUM;
  if (randPassNum * n_groups < 100000) randPassNum = 100000 / n_groups + 1;
  const int scanPass = randPassNum + 1;
  const int nNull = n_groups * scanPass;
  std::map<int, int> sizes;
  for (int g = 0; g < n_groups; g++) {
    if (!skipped[g]) sizes[itemNum[g]]++;
  }
  LehmerRng rng(123456);
  std::vector<double> null(nNull);
  bool haveNull = false;
  tmp.assign(std::max(maxItemNum, max_perm_size), 0.0);
  for (std::map<int, int>::iterator it = sizes.begin(); it != sizes.end();
       ++it) {
    int size = it->first;
    if (size <= max_perm_size || !haveNull) {
      int permSize = std::min(size, max_perm_size);
      for (int r = 0; r < nNull; r++) {
        if ((r & 1023) == 0) Rcpp::checkUserInterrupt();
        for (int k = 0; k < permSize; k++) {
          double u = rng.uniform();
          if (useControl) {
            int idx = (int)(nControl * u);
            if (idx >= nControl) idx = nControl - 1;
            tmp[k] = controlPct[idx];
          } else {
            tmp[k] = u;
          }
        }
        int good = 0;
        null[r] = computeLoValue(tmp, permSize, minPercentile, max_percentile,
                                 good);
      }
      std::sort(null.begin(), null.end());
      haveNull = true;
    }
    for (int g = 0; g < n_groups; g++) {
      if (itemNum[g] != size || skipped[g]) continue;
      pvalue[g] = fractionalRank(loValue[g], null);
    }
  }

  std::vector<double> fdr = adjustFDR(Rcpp::as<std::vector<double> >(pvalue));

  return Rcpp::List::create(
      Rcpp::Named("items_in_group") = itemNum,
      Rcpp::Named("lo_value") = loValue, Rcpp::Named("p") = pvalue,
      Rcpp::Named("FDR") = Rcpp::wrap(fdr),
      Rcpp::Named("goodsgrna") = goodsgrna,
      Rcpp::Named("controlsgs") = controlsgs,
      Rcpp::Named("skipped") = skipped);
}
