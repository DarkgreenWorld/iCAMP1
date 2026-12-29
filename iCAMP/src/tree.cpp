// Tree paths, tip-to-tip distances, bin merging, maximum of a big matrix.
// [[Rcpp::depends(BH, bigmemory)]]
#include <Rcpp.h>
#include <bigmemory/MatrixAccessor.hpp>
#include "null.h"
#include <climits>
using namespace Rcpp;

namespace {
struct Tree {
  int nn;                    // number of nodes, nodes are 1..nn
  std::vector<int> par;      // parent, 0 for the root
  std::vector<double> len;   // length of the edge above the node
  Tree(const IntegerMatrix &edge, const NumericVector &el) {
    int m = edge.nrow();
    if (m < 1 || edge.ncol() != 2) stop("the tree has no edge matrix.");
    if (el.size() != m) stop("the tree has no complete edge.length.");
    nn = 0;
    for (int e = 0; e < m; e++) for (int k = 0; k < 2; k++) {
      if (edge(e, k) == NA_INTEGER || edge(e, k) < 1) stop("the tree has a wrong node number.");
      nn = std::max(nn, edge(e, k));
    }
    if (nn > 10.0 * m + 1e7) stop("the tree has a wrong node number.");       // before memory is reserved for all nodes
    par.assign(nn + 1, 0);
    len.assign(nn + 1, 0.0);
    for (int e = 0; e < m; e++) {
      int c = edge(e, 1);
      if (par[c]) stop("the tree has a node with more than one parent.");
      par[c] = edge(e, 0);
      len[c] = el[e];
    }
    std::vector<int> seen(nn + 1, 0);  // guard against cycles: seen in the walk starting at node i
    for (int i = 1; i <= nn; i++)
      for (int v = i; v && seen[v] != -1; v = par[v]) {
        if (seen[v] == i) stop("the tree has a cycle.");
        seen[v] = i;
        if (par[v] == 0 || seen[par[v]] == -1) { for (int u = i; u && seen[u] == i; u = par[u]) seen[u] = -1; break; }
      }
  }
  int depth(int v) const { int d = 0; while (par[v]) { v = par[v]; d++; } return d; }
};

// Distance as in the R code: edge lengths are summed separately from each tip up to the most
// recent common ancestor (long double, tip first), rounded to double, then the two are added.
struct TipDist {
  const Tree &tr;
  int nt;
  std::vector<int> order, start, end;           // tips of node v are order[start[v]..end[v])
  std::vector<size_t> off;                      // offset of node v in up[]
  std::vector<double> up;                       // up[off[v]+j]: tip order[start[v]+j] -> v
  bool table;
  TipDist(const Tree &t, int ntip, double max_cells) : tr(t), nt(ntip) {
    int nn = tr.nn;
    if (nt > nn) stop("the tree has more tips than nodes.");
    std::vector<int> ptr(nn + 2, 0), child(nn), pos;
    for (int v = 1; v <= nn; v++) if (tr.par[v]) ptr[tr.par[v] + 1]++;
    for (int v = 1; v <= nn + 1; v++) ptr[v] += ptr[v - 1];
    pos = ptr;
    for (int v = 1; v <= nn; v++) if (tr.par[v]) child[pos[tr.par[v]]++] = v;
    start.assign(nn + 1, 0); end.assign(nn + 1, 0); order.reserve(nt);
    std::vector<int> st, it(nn + 1, 0);
    double cells = 0; int roots = 0;
    for (int r = 1; r <= nn; r++) if (!tr.par[r]) {
      if ((r <= nt || ptr[r] < ptr[r + 1]) && ++roots > 1) stop("the tree is not connected, it has more than one root.");
      st.push_back(r); start[r] = (int)order.size();
      while (!st.empty()) {
        int v = st.back();
        if (it[v] == 0 && v <= nt) order.push_back(v);
        if (ptr[v] + it[v] < ptr[v + 1]) {
          int c = child[ptr[v] + it[v]++];
          start[c] = (int)order.size();
          st.push_back(c);
        } else {
          end[v] = (int)order.size(); st.pop_back();
          cells += end[v] - start[v];
        }
      }
    }
    table = cells <= max_cells;
    if (!table) return;
    off.assign(nn + 2, 0);
    for (int v = 1; v <= nn; v++) off[v + 1] = off[v] + (end[v] - start[v]);
    up.assign(off[nn + 1], 0.0);
    for (int j = 0; j < nt; j++) {
      LD s = 0;
      for (int v = order[j]; v; v = tr.par[v]) { up[off[v] + (j - start[v])] = (double)s; s += tr.len[v]; }
    }
  }
  // distances from tip m to all tips, out[n-1]
  void column(int m, double *out) const {
    if (table) {
      LD s = tr.len[m];
      int a = start[m], b = end[m];
      for (int v = tr.par[m]; v; v = tr.par[v]) {
        const double um = (double)s, *u = &up[off[v]] - start[v];
        for (int j = start[v]; j < a; j++) out[order[j] - 1] = um + u[j];
        for (int j = b; j < end[v]; j++) out[order[j] - 1] = um + u[j];
        a = start[v]; b = end[v]; s += tr.len[v];
      }
    } else {
      std::vector<double> um(tr.nn + 1, -1.0);
      std::vector<char> anc(tr.nn + 1, 0);
      LD s = tr.len[m];
      for (int v = tr.par[m]; v; v = tr.par[v]) { anc[v] = 1; um[v] = (double)s; s += tr.len[v]; }
      for (int n = 1; n <= nt; n++) if (n != m) {
        LD t = tr.len[n]; int v = tr.par[n];
        while (v && !anc[v]) { t += tr.len[v]; v = tr.par[v]; }
        out[n - 1] = um[v] + (double)t;
      }
    }
    out[m - 1] = 0.0;
  }
};
}  // namespace

// TRUE for a complete tree with one root, nodes 1..edges+1, tips 1..ntip without children, in which all nodes of
// `range` have a parent
// [[Rcpp::export(name=".tree_ok_cpp")]]
bool tree_ok_cpp(IntegerMatrix edge, NumericVector el, int ntip, IntegerVector range) {
  try {
    const int m = edge.nrow();
    for (int k = 0; k < 2 * m; k++) if (edge[k] == NA_INTEGER || edge[k] < 1 || edge[k] > m + 1) return false;
    Tree tr(edge, el);                         // m edges with m different children among m + 1 nodes: one node, the root, is left
    if (tr.nn != m + 1 || ntip > m) return false;
    for (int e = 0; e < m; e++) if (edge(e, 0) <= ntip) return false;
    std::vector<char> has(tr.nn + 1, 0);
    for (int e = 0; e < m; e++) has[edge(e, 0)] = 1;
    for (int v = ntip + 1; v <= tr.nn; v++) if (!has[v]) return false;
    for (int v : range) if (v == NA_INTEGER || v < 1 || v > tr.nn || !tr.par[v]) return false;
    return true;
  } catch (...) { return false; }
}

// path of each node in `range`: list(ancestors, edge lengths[, cumulated from root][, from tip])
// [[Rcpp::export(name=".tree_path_cpp")]]
List tree_path_cpp(IntegerMatrix edge, NumericVector el, IntegerVector range, int cum) {
  Tree tr(edge, el);
  int n = range.size();
  List out(n);
  for (int i = 0; i < n; i++) {
    int v0 = range[i];
    if (v0 < 1 || v0 > tr.nn || !tr.par[v0]) stop("no path to the root for node %d. If the edges of the tree are not in cladewise order, use ape::reorder.phylo(tree, \"cladewise\") first.", v0);
    int d = tr.depth(v0), k = 0;
    IntegerVector a(d); NumericVector l(d);
    for (int v = v0; tr.par[v]; v = tr.par[v], k++) { a[k] = tr.par[v]; l[k] = tr.len[v]; }
    if ((i & 1023) == 0) checkUserInterrupt();
    if (cum == 0) { out[i] = List::create(a, l); continue; }
    NumericVector fr(d), ft(d);
    LD s = 0; for (k = d - 1; k >= 0; k--) { s += l[k]; fr[k] = (double)s; }
    s = 0; for (k = 0; k < d; k++) { s += l[k]; ft[k] = (double)s; }
    if (cum == 1) out[i] = List::create(a, l, fr);
    else if (cum == 2) out[i] = List::create(a, l, ft);
    else out[i] = List::create(a, l, fr, ft);
  }
  return out;
}

// all tip-to-tip distances into a file-backed big.matrix of double
// [[Rcpp::export(name=".pdist_big_cpp")]]
void pdist_big_cpp(IntegerMatrix edge, NumericVector el, int ntip, SEXP address, int nthread) {
  XPtr<BigMatrix> bm(address);
  if (bm->matrix_type() != 8 || bm->nrow() != ntip || bm->ncol() != ntip || bm->separated_columns())
    stop("unexpected big.matrix.");
  Tree tr(edge, el);
  TipDist td(tr, ntip, 2.5e8);
  double *base = reinterpret_cast<double *>(bm->matrix());
  const size_t N = ntip;
  int nt = n_threads(nthread);
  Guard gd;
  for (int b = 0; b < ntip; b += 512) {
    int e = std::min(ntip, b + 512);
#pragma omp parallel for schedule(dynamic, 8) num_threads(nt)
    for (int m = b; m < e; m++) gd.run([&] { td.column(m + 1, base + N * m); });
    gd.rethrow();
    checkUserInterrupt();
  }
}

// distances between the given tips (1-based), as an ordinary matrix
// [[Rcpp::export(name=".pdist_mat_cpp")]]
NumericMatrix pdist_mat_cpp(IntegerMatrix edge, NumericVector el, int ntip, IntegerVector tips, int nthread) {
  Tree tr(edge, el);
  int k = tips.size();
  for (int i = 0; i < k; i++) if (tips[i] == NA_INTEGER || tips[i] < 1 || tips[i] > tr.nn) stop("wrong tip number.");
  NumericMatrix out(k, k);
  double *o = out.begin();
  Guard gd;
  bool all = k == ntip;
  for (int i = 0; all && i < k; i++) if (tips[i] != i + 1) all = false;
  int nt = n_threads(nthread);
  if (all) {
    TipDist td(tr, ntip, 2.5e8);
    for (int b = 0; b < ntip; b += 512) {
      const int e = std::min(ntip, b + 512);
#pragma omp parallel for schedule(dynamic, 8) num_threads(nt)
      for (int m = b; m < e; m++) gd.run([&] { td.column(m + 1, o + (size_t)ntip * m); });
      gd.rethrow();
      checkUserInterrupt();
    }
    return out;
  }
  for (int b = 0; b < k; b += 512) {
  const int e = std::min(k, b + 512);
#pragma omp parallel num_threads(nt)
  {
    std::vector<double> um;
    std::vector<int> anc;
#pragma omp for schedule(dynamic, 4)
    for (int x = b; x < e; x++) gd.run([&] {
      if (anc.empty()) { um.assign(tr.nn + 1, 0.0); anc.assign(tr.nn + 1, -1); }
      int m = tips[x];
      LD s = tr.len[m];
      for (int v = tr.par[m]; v; v = tr.par[v]) { anc[v] = x; um[v] = (double)s; s += tr.len[v]; }
      for (int y = 0; y < k; y++) if (tips[y] != m) {
        LD t = tr.len[tips[y]]; int v = tr.par[tips[y]];
        while (v && anc[v] != x) { t += tr.len[v]; v = tr.par[v]; }
        o[(size_t)k * x + y] = um[v] + (double)t;
      }
    });
  }
  gd.rethrow();
  checkUserInterrupt();
  }
  return out;
}

// maximum and all its positions (column-major order), NA ignored
// pos: number of positions of the maximum to give, column by column; all of them if negative
// [[Rcpp::export(name=".maxbig_cpp")]]
List maxbig_cpp(SEXP address, int nthread, int pos) {
  XPtr<BigMatrix> bm(address);
  if (bm->matrix_type() != 8 || bm->separated_columns()) stop("unexpected big.matrix.");
  const size_t nr = bm->total_rows(), ro = bm->row_offset(), co = bm->col_offset();
  const int R = bm->nrow(), C = bm->ncol();
  const double *base = reinterpret_cast<double *>(bm->matrix());
  std::vector<double> cm(C, R_NegInf);
  std::vector<int> none(C, 1);      // columns with nothing but NA
  int nt = n_threads(nthread);
#pragma omp parallel for schedule(static) num_threads(nt)
  for (int j = 0; j < C; j++) {
    const double *x = base + nr * (co + j) + ro;
    double m = -HUGE_VAL;
    for (int i = 0; i < R; i++) m = x[i] > m ? x[i] : m;
    cm[j] = m;
    if (m > -HUGE_VAL) none[j] = 0;
    else for (int i = 0; i < R; i++) if (!ISNAN(x[i])) { none[j] = 0; break; }
  }
  double mx = *std::max_element(cm.begin(), cm.end());
  // half of all pairs of species or more may have the maximum (ultrametric trees): count them first
  long long num = 0;
  if (pos != 0) {
#pragma omp parallel for schedule(static) num_threads(nt) reduction(+:num)
    for (int j = 0; j < C; j++) if (cm[j] == mx) {
      const double *x = base + nr * (co + j) + ro;
      for (int i = 0; i < R; i++) num += x[i] == mx;
    }
    if (pos > 0 && num > pos) num = pos;
  }
  if (num > INT_MAX) stop("too many positions of the maximum.");
  NumericMatrix rc((int)num, 2);
  double *rp = rc.begin(), *cp = rp + num;
  long long k = 0;
  for (int j = 0; j < C && k < num; j++) if (cm[j] == mx) {
    const double *x = base + nr * (co + j) + ro;
    for (int i = 0; i < R && k < num; i++) if (x[i] == mx) { rp[k] = i + 1; cp[k++] = j + 1; }
  }
  if (k < num) {      // another process has changed the file in the meantime
    NumericMatrix r2((int)k, 2);
    std::copy(rp, rp + k, r2.begin()); std::copy(cp, cp + k, r2.begin() + k);
    rc = r2;
  }
  colnames(rc) = CharacterVector::create("row", "col");
  return List::create(_["max.value"] = mx, _["row.col"] = rc, _["nothing"] = LogicalVector(none.begin(), none.end()));
}

// Merge small bins into the nearest bin; a port of the loop over `drank` in taxa.binphy.big.
// tipbin: strict bin (node number) of each tip; good/small: node numbers of the strict bins;
// drank: internal nodes, the farthest from the root first; limit: bin.size.limit.
// legacy: a small strict bin is represented by its first tip (as in v1.9.1), otherwise by its node.
// [[Rcpp::export(name=".merge_bins_cpp")]]
IntegerVector merge_bins_cpp(IntegerMatrix edge, NumericVector el, IntegerVector tipbin, IntegerVector good,
                             IntegerVector small, IntegerVector drank, int limit, bool legacy, IntegerMatrix member, double each) {
  Tree tr(edge, el);
  const int nt = tipbin.size(), nn = tr.nn;
  int root = edge(0, 0);
  if (tr.par[root]) stop("the first edge of the tree does not start at the root.");
  if (nt > nn) stop("the tree has more tips than nodes.");
  auto chk = [&](const IntegerVector &x) { for (int v : x) if (v == NA_INTEGER || v < 1 || v > nn) stop("wrong node number."); };
  chk(tipbin); chk(good); chk(small); chk(drank);
  // preorder intervals of all nodes
  std::vector<int> ptr(nn + 2, 0), child(nn), pre(nn + 1), last(nn + 1), it(nn + 1, 0), st;
  for (int v = 1; v <= nn; v++) if (tr.par[v]) ptr[tr.par[v] + 1]++;
  for (int v = 1; v <= nn + 1; v++) ptr[v] += ptr[v - 1];
  { std::vector<int> p = ptr; for (int v = 1; v <= nn; v++) if (tr.par[v]) child[p[tr.par[v]]++] = v; }
  int clock = 0;
  st.push_back(root); pre[root] = clock++;
  while (!st.empty()) {
    int v = st.back();
    if (ptr[v] + it[v] < ptr[v + 1]) { int c = child[ptr[v] + it[v]++]; pre[c] = clock++; st.push_back(c); }
    else { last[v] = clock - 1; st.pop_back(); }
  }
  { int used = 1; for (int v = 1; v <= nn; v++) used += tr.par[v] != 0;
    if (used != clock) stop("the tree is not connected, it has more than one root."); }
  struct Bin { int node, from; bool small, alive; };   // node: label; from: where its path starts
  std::vector<Bin> bin;                                 // in the order of the R lists
  std::vector<std::vector<int>> at(clock);              // preorder position -> bins starting there
  std::vector<std::vector<int>> tips(nn + 1);           // label -> tips
  for (int i = 0; i < nt; i++) tips[tipbin[i]].push_back(i);
  // species of each label in the pool of each metacommunity (taxa.binphy.big.cm)
  const int G = member.ncol(); const bool cm = G > 0; int none = 0;
  if (cm && member.nrow() != nt) stop("dimensions do not match.");
  std::vector<int> cnt(cm ? (size_t)(nn + 1) * G : 0, 0);
  for (int g = 0; g < G; g++) for (int i = 0; i < nt; i++) cnt[(size_t)tipbin[i] * G + g] += member(i, g) != 0;
  auto metamin = [&](int l) {                           // smallest number above zero; without any: Inf, as min() of nothing
    double m = R_PosInf;
    for (int g = 0; g < G; g++) { const int k = cnt[(size_t)l * G + g]; if (k > 0 && k < m) m = k; }
    none += m == R_PosInf;
    return m;
  };
  std::vector<int> fs(clock + 1, 0), fg(clock + 1, 0);  // Fenwick trees: small / good bins
  auto upd = [&](std::vector<int> &f, int p, int d) { for (p++; p <= clock; p += p & -p) f[p] += d; };
  auto qry = [&](const std::vector<int> &f, int v) {
    int s = 0;
    for (int p = last[v] + 1; p > 0; p -= p & -p) s += f[p];
    for (int p = pre[v]; p > 0; p -= p & -p) s -= f[p];
    return s;
  };
  auto add = [&](int node, int from, bool sm) {
    bin.push_back({node, from, sm, true});
    at[pre[from]].push_back((int)bin.size() - 1);
    upd(sm ? fs : fg, pre[from], 1);
  };
  for (int i = 0; i < good.size(); i++) add(good[i], good[i], false);
  for (int i = 0; i < small.size(); i++) {
    int nd = small[i];
    if (tips[nd].empty()) stop("empty bin.");
    add(nd, legacy ? tips[nd][0] + 1 : nd, true);
  }
  int nsmall = small.size();
  for (int q = 0; q < drank.size() && nsmall > 0; q++) {
    int v = drank[q], ns = qry(fs, v);
    if (ns == 0 || ns + qry(fg, v) < 2) continue;
    std::vector<int> ids, idg;
    for (int p = pre[v]; p <= last[v]; p++)
      for (int b : at[p]) if (bin[b].alive) (bin[b].small ? ids : idg).push_back(b);
    std::sort(ids.begin(), ids.end()); std::sort(idg.begin(), idg.end());
    auto dist = [&](int b) { LD s = 0; for (int u = bin[b].from; u != v; u = tr.par[u]) s += tr.len[u]; return (double)s; };
    double bg = R_PosInf, bs = R_PosInf; int gmin = -1;
    for (int b : idg) { double d = dist(b); if (gmin < 0 || d < bg) { bg = d; gmin = b; } }
    for (int b : ids) bs = std::min(bs, dist(b));
    auto drop = [&]() { for (int b : ids) { bin[b].alive = false; upd(fs, pre[bin[b].from], -1); } nsmall -= (int)ids.size(); };
    auto move = [&](int from, int to) {
      if (from == to) return;
      tips[to].insert(tips[to].end(), tips[from].begin(), tips[from].end()); tips[from].clear();
      for (int g = 0; g < G; g++) { cnt[(size_t)to * G + g] += cnt[(size_t)from * G + g]; cnt[(size_t)from * G + g] = 0; }
    };
    auto kill = [&](int b) { bin[b].alive = false; upd(fg, pre[bin[b].from], -1); };
    std::vector<int> lab; for (int b : ids) lab.push_back(bin[b].node);
    if (gmin >= 0 && bg <= bs) {                        // which.min(c(good, small)): ties go to good
      const int gl = bin[gmin].node;
      for (int l : lab) move(l, gl);
      drop();
      if (cm && metamin(gl) < each) {                    // too few species of a metacommunity: no longer a good bin
        if (v == root) stop("too few species in the pool of a metacommunity.");
        move(gl, v); kill(gmin); add(v, v, true); nsmall++;
      }
    } else {
      for (int l : lab) move(l, v);
      drop();
      const bool few = cm && metamin(v) < each;
      if (few || (int)tips[v].size() < limit) {
        if (idg.empty()) {
          if (v == root) stop("all taxa together are fewer than bin.size.limit.");
          add(v, v, true); nsmall++;
        } else {
          const int gl = bin[gmin].node, from = bin[gmin].from;
          move(v, gl);
          if (cm && metamin(gl) < each) { kill(gmin); add(gl, from, true); nsmall++; }
        }
      } else add(v, v, false);
    }
    if ((q & 255) == 0) checkUserInterrupt();
  }
  if (nsmall > 0) stop("something must be wrong. the small bins still exist.");
  IntegerVector out(nt);
  for (int v = 1; v <= nn; v++) for (int i : tips[v]) out[i] = v;
  if (cm) out.attr("none") = none;                       // number of bins looked at without any species of a pool
  return out;
}

const double *big_ptr(SEXP address, int &S) {
  XPtr<BigMatrix> bm(address);
  if (bm->matrix_type() != 8 || bm->nrow() != bm->ncol() || bm->nrow() != bm->total_rows() || bm->ncol() != bm->total_columns() ||
      bm->separated_columns()) stop("unexpected big.matrix.");
  S = (int)bm->nrow();
  return reinterpret_cast<double *>(bm->matrix());
}

// Can the C++ core read this big.matrix (square, double, one block), and are the distances among
// the given species finite and symmetric? cols: 1-based positions of the species; per: mean number
// of species per sample
// [[Rcpp::export(name=".big_ok_cpp")]]
bool big_ok_cpp(SEXP address, IntegerVector cols, double per, int nthread) {
  XPtr<BigMatrix> bm(address);
  if (bm->matrix_type() != 8 || bm->separated_columns() || bm->nrow() != bm->ncol() || bm->nrow() != bm->total_rows() ||
      bm->ncol() != bm->total_columns() || bm->nrow() > INT_MAX) return false;
  const int S = (int)bm->nrow();
  const double *D = reinterpret_cast<double *>(bm->matrix());
  std::vector<int> c;
  if (knn_pays(per, S)) for (int j = 0; j < S; j++) c.push_back(j);      // the neighbour table reads all of it
  else for (int j : cols) { if (j == NA_INTEGER || j < 1 || j > S) return false; c.push_back(j - 1); }
  std::atomic<bool> ok{true};
  const int nt = n_threads(nthread), n = (int)c.size(), W = 128, nb = (n + W - 1) / W;
  for (int b = 0; b < nb; b += 8) {                                      // blocks of the upper triangle, 8 block columns at a time
  std::vector<std::pair<int, int>> bl;
  for (int j = b; j < std::min(nb, b + 8); j++) for (int i = 0; i <= j; i++) bl.push_back({i, j});
#pragma omp parallel for schedule(dynamic, 4) num_threads(nt)
  for (int k = 0; k < (int)bl.size(); k++) {
    if (!ok) continue;
    const int a0 = bl[k].first * W, b0 = bl[k].second * W, a1 = std::min(n, a0 + W), b1 = std::min(n, b0 + W);
    double z = 0; bool same = true, tiny = false;
    for (int b = b0; b < b1; b++) {
      const double *x = D + (size_t)S * c[b];
      for (int a = a0; a < std::min(a1, b + 1); a++) {
        const double u = x[c[a]];
        z += u - u;                                                      // NaN if any value is not finite
        same &= u == D[(size_t)S * c[a] + c[b]];
        tiny |= (u > 0) & (u < 1e-40);                                   // see .good_dis in core.R
      }
    }
    if (z != 0 || !same || tiny) ok = false;
  }
  if (!ok) return false;
  checkUserInterrupt();
  }
  return true;
}
