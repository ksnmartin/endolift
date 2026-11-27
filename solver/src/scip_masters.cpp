#include "scip_masters.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <scip/cons_linear.h>
#include <scip/scip.h>
#include <scip/scipdefplugins.h>

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

namespace {

#define SC(x) do { SCIP_RETCODE rc_ = (x); if (rc_ != SCIP_OKAY) { std::fprintf(stderr, "SCIP error %d at %s:%d\n", (int)rc_, __FILE__, __LINE__); std::exit(3); } } while (0)

// Everything the constraint handler needs. One object per run; the SCIP conshdlr data points at it.
struct Ctx {
  const Instance& inst; DualSet& ds; CutPool& pool; BncStats& st; const BncOptions& opt;
  bool linked;                  // false: MC-B (y, theta); true: C2L (y, Y pairs, e0, ep, em)
  int n, S, m, P = 0;
  // original variables, then their transformed counterparts (filled in CONSINITSOL)
  std::vector<SCIP_VAR*> y, th, Yp, ep, em, ty, tth, tYp, tep, tem;
  std::vector<int> pidx;        // (j*n + l) -> pair index, j < l
  std::vector<double> yv, thv, Yv;   // scratch: y (n), theta/e0 (S), full lifted matrix (n*n)
  std::vector<double> epv, emv;      // scratch: ep (S*n), em (S*n)
  double tol_viol = 1e-6, t0 = 0.0;
  long rows_added = 0, sep_calls = 0, enfo_calls = 0;
  Ctx(const Instance& i, DualSet& d, CutPool& p, BncStats& s, const BncOptions& o, bool lk)
      : inst(i), ds(d), pool(p), st(s), opt(o), linked(lk), n(i.n), S(i.S), m(i.m) {}

  int pair(int j, int l) const { return pidx[(size_t)std::min(j, l) * n + std::max(j, l)]; }

  void read_point(SCIP* scip, SCIP_SOL* sol) {
    yv.resize(n); thv.resize(S);
    for (int j = 0; j < n; ++j) yv[j] = std::min(1.0, std::max(0.0, SCIPgetSolVal(scip, sol, y[j])));
    for (int s = 0; s < S; ++s) thv[s] = SCIPgetSolVal(scip, sol, th[s]);
    if (!linked) return;
    Yv.assign((size_t)n * n, 0.0);
    for (int j = 0; j < n; ++j) Yv[(size_t)j * n + j] = yv[j];
    for (int j = 0; j < n; ++j) for (int l = j + 1; l < n; ++l) {
      double v = std::min(std::min(yv[j], yv[l]), std::max(0.0, SCIPgetSolVal(scip, sol, Yp[pair(j, l)])));
      v = std::max(v, std::max(0.0, yv[j] + yv[l] - 1.0));
      Yv[(size_t)j * n + l] = Yv[(size_t)l * n + j] = v;
    }
    epv.resize((size_t)S * n); emv.resize((size_t)S * n);
    for (int s = 0; s < S; ++s) for (int j = 0; j < n; ++j) {
      epv[(size_t)s * n + j] = SCIPgetSolVal(scip, sol, ep[(size_t)s * n + j]);
      emv[(size_t)s * n + j] = SCIPgetSolVal(scip, sol, em[(size_t)s * n + j]);
    }
  }
  bool viol(double q, double e) const { return q - e > tol_viol * std::max(1.0, std::fabs(q)); }

  // One cut: lhs <= sum coef_i var_i, added as a global, non-removable LP row (forced into the LP).
  SCIP_RETCODE add_row(SCIP* scip, SCIP_CONSHDLR* h, const char* name, double lhs, const std::vector<SCIP_VAR*>& vars,
                       const std::vector<double>& coef, bool& infeasible) {
    SCIP_ROW* row; SCIP_Bool inf = FALSE;
    SCIP_CALL(SCIPcreateEmptyRowConshdlr(scip, &row, h, name, lhs, SCIPinfinity(scip), FALSE, FALSE, FALSE));
    SCIP_CALL(SCIPcacheRowExtensions(scip, row));
    for (size_t i = 0; i < vars.size(); ++i) if (coef[i] != 0.0) SCIP_CALL(SCIPaddVarToRow(scip, row, vars[i], coef[i]));
    SCIP_CALL(SCIPflushRowExtensions(scip, row));
    SCIP_CALL(SCIPaddRow(scip, row, TRUE, &inf));
    SCIP_CALL(SCIPreleaseRow(scip, &row));
    infeasible = infeasible || inf; ++rows_added;
    return SCIP_OKAY;
  }

  // ---- MC-B: S recourse LPs at y, a Benders row for every scenario whose theta_s is below Q_s(y).
  SCIP_RETCODE separate_mcb(SCIP* scip, SCIP_CONSHDLR* h, SCIP_SOL* sol, bool add, bool& added, bool& violated) {
    read_point(scip, sol);
    std::vector<DualVertex> V(S); std::vector<double> Qv(S);
    double t1 = now();
    for_each_scenario(S, ds, [&](int s, RecourseDual& dual) { Qv[s] = dual.Q(s, yv.data(), V[s].alpha, V[s].beta); });
    st.sep_time += now() - t1; st.sep_lps += S;
    added = false; violated = false; bool inf = false;
    for (int s = 0; s < S; ++s) {
      if (!viol(Qv[s], thv[s])) continue;
      violated = true;
      if (!add) continue;
      pool.add(s, V[s].alpha, V[s].beta);
      double ad = 0.0; for (int k = 0; k < m; ++k) ad += V[s].alpha[k] * inst.ds(s)[k];
      std::vector<SCIP_VAR*> vars; std::vector<double> coef;
      vars.push_back(tth[s]); coef.push_back(1.0);
      for (int j = 0; j < n; ++j) { double g = V[s].beta[j] * inst.cap[j]; if (std::fabs(g) > 1e-12) { vars.push_back(ty[j]); coef.push_back(g); } }
      SCIP_CALL(add_row(scip, h, "benders", ad, vars, coef, inf));
      added = true;
    }
    return SCIP_OKAY;
  }

  // ---- C2L: the three factor cuts (6)-(8) of every scenario. At a fractional point every factor is separated with its
  // own recourse LP, S(1+2n) LPs; at an integral point the S LPs at y suffice and the vertex found there gives all
  // 1+2n rows of the scenario (the factor rows reduce to the e0 row or to 0 >= 0 there, but the rows are what makes
  // the relaxation exact at the point once it is cut off, Proposition 1).
  SCIP_RETCODE separate_c2l(SCIP* scip, SCIP_CONSHDLR* h, SCIP_SOL* sol, bool add, bool& added, bool& violated, bool integral) {
    read_point(scip, sol);
    added = false; violated = false; bool inf = false;
    struct Found { int kind, j; DualVertex v; double q; };   // kind 0: e0, 1: ep_j, 2: em_j
    std::vector<std::vector<Found>> found(S);
    double t1 = now();
    for_each_scenario(S, ds, [&](int s, RecourseDual& dual) {
      std::vector<double> al, be, r(m), c(n);
      double q0 = dual.Q(s, yv.data(), al, be);
      if (viol(q0, thv[s])) found[s].push_back({0, -1, {al, be}, q0});
      if (integral) {   // the e0 vertex serves every factor at a binary point
        for (int j = 0; j < n; ++j) {
          double lp = yv[j] * q0, lm = (1.0 - yv[j]) * q0;
          if (viol(lp, epv[(size_t)s * n + j])) found[s].push_back({1, j, {al, be}, lp});
          if (viol(lm, emv[(size_t)s * n + j])) found[s].push_back({2, j, {al, be}, lm});
        }
        return;
      }
      for (int j = 0; j < n; ++j) {
        // factor y_j Q_s(y): demand y_j d_s, capacity cap o Y_j
        for (int k = 0; k < m; ++k) r[k] = yv[j] * inst.ds(s)[k];
        for (int l = 0; l < n; ++l) c[l] = inst.cap[l] * Yv[(size_t)j * n + l];
        double qp = dual.solve(r.data(), c.data(), al, be);
        if (viol(qp, epv[(size_t)s * n + j])) found[s].push_back({1, j, {al, be}, qp});
        // factor (1 - y_j) Q_s(y): demand (1 - y_j) d_s, capacity cap o (y - Y_j)
        for (int k = 0; k < m; ++k) r[k] = (1.0 - yv[j]) * inst.ds(s)[k];
        for (int l = 0; l < n; ++l) c[l] = inst.cap[l] * (yv[l] - Yv[(size_t)j * n + l]);
        double qm = dual.solve(r.data(), c.data(), al, be);
        if (viol(qm, emv[(size_t)s * n + j])) found[s].push_back({2, j, {al, be}, qm});
      }
    });
    st.sep_time += now() - t1; st.sep_lps += integral ? S : (long)S * (1 + 2 * n);
    for (int s = 0; s < S; ++s) for (const Found& f : found[s]) {
      violated = true;
      if (!add) continue;
      pool.add(s, f.v.alpha, f.v.beta);
      double ad = 0.0; for (int k = 0; k < m; ++k) ad += f.v.alpha[k] * inst.ds(s)[k];
      std::vector<double> g(n); for (int l = 0; l < n; ++l) g[l] = f.v.beta[l] * inst.cap[l];
      std::vector<SCIP_VAR*> vars; std::vector<double> coef;
      if (f.kind == 0) {                       // e0_s + g.y >= ad
        vars.push_back(tth[s]); coef.push_back(1.0);
        for (int l = 0; l < n; ++l) if (g[l] != 0.0) { vars.push_back(ty[l]); coef.push_back(g[l]); }
        SCIP_CALL(add_row(scip, h, "lift0", ad, vars, coef, inf));
      } else if (f.kind == 1) {                // ep_sj - ad y_j + g_j y_j + sum_{l != j} g_l Y_jl >= 0
        int j = f.j;
        vars.push_back(tep[(size_t)s * n + j]); coef.push_back(1.0);
        vars.push_back(ty[j]); coef.push_back(g[j] - ad);
        for (int l = 0; l < n; ++l) if (l != j && g[l] != 0.0) { vars.push_back(tYp[pair(j, l)]); coef.push_back(g[l]); }
        SCIP_CALL(add_row(scip, h, "liftp", 0.0, vars, coef, inf));
      } else {                                 // em_sj + ad y_j + sum_{l != j} g_l (y_l - Y_jl) >= ad
        int j = f.j;
        vars.push_back(tem[(size_t)s * n + j]); coef.push_back(1.0);
        vars.push_back(ty[j]); coef.push_back(ad);
        for (int l = 0; l < n; ++l) if (l != j && g[l] != 0.0) { vars.push_back(ty[l]); coef.push_back(g[l]); vars.push_back(tYp[pair(j, l)]); coef.push_back(-g[l]); }
        SCIP_CALL(add_row(scip, h, "liftm", ad, vars, coef, inf));
      }
      added = true;
    }
    return SCIP_OKAY;
  }

  SCIP_RETCODE separate(SCIP* scip, SCIP_CONSHDLR* h, SCIP_SOL* sol, bool add, bool& added, bool& violated, bool integral) {
    return linked ? separate_c2l(scip, h, sol, add, added, violated, integral) : separate_mcb(scip, h, sol, add, added, violated);
  }
  bool integral_point(SCIP* scip, SCIP_SOL* sol) {
    for (int j = 0; j < n; ++j) { double v = SCIPgetSolVal(scip, sol, y[j]); if (std::fabs(v - std::nearbyint(v)) > 1e-6) return false; }
    return true;
  }
  void transform(SCIP* scip) {
    auto tr = [&](const std::vector<SCIP_VAR*>& a, std::vector<SCIP_VAR*>& b) { b.resize(a.size()); for (size_t i = 0; i < a.size(); ++i) SC(SCIPgetTransformedVar(scip, a[i], &b[i])); };
    tr(y, ty); tr(th, tth); if (linked) { tr(Yp, tYp); tr(ep, tep); tr(em, tem); }
  }
};

}  // namespace

struct SCIP_ConshdlrData { Ctx* ctx; };

static SCIP_DECL_CONSINITSOL(initsolLazy) {
  (void)conss; (void)nconss;
  SCIPconshdlrGetData(conshdlr)->ctx->transform(scip);
  return SCIP_OKAY;
}
static SCIP_DECL_CONSENFOLP(enfolpLazy) {
  (void)conss; (void)nconss; (void)nusefulconss; (void)solinfeasible;
  Ctx* c = SCIPconshdlrGetData(conshdlr)->ctx; ++c->enfo_calls;
  if (c->st.root_time == 0.0 && SCIPgetDepth(scip) > 0) c->st.root_time = now() - c->t0;
  bool added = false, violated = false;
  SCIP_CALL(c->separate(scip, conshdlr, nullptr, true, added, violated, c->integral_point(scip, nullptr)));
  *result = added ? SCIP_SEPARATED : (violated ? SCIP_INFEASIBLE : SCIP_FEASIBLE);
  return SCIP_OKAY;
}
static SCIP_DECL_CONSENFORELAX(enforelaxLazy) {
  (void)conss; (void)nconss; (void)nusefulconss; (void)solinfeasible;
  Ctx* c = SCIPconshdlrGetData(conshdlr)->ctx;
  bool added = false, violated = false;
  SCIP_CALL(c->separate(scip, conshdlr, sol, true, added, violated, c->integral_point(scip, sol)));
  *result = added ? SCIP_SEPARATED : (violated ? SCIP_INFEASIBLE : SCIP_FEASIBLE);
  return SCIP_OKAY;
}
static SCIP_DECL_CONSENFOPS(enfopsLazy) {
  (void)scip; (void)conshdlr; (void)conss; (void)nconss; (void)nusefulconss; (void)solinfeasible; (void)objinfeasible;
  *result = SCIP_SOLVELP;   // the cuts live in the LP: have it solved
  return SCIP_OKAY;
}
static SCIP_DECL_CONSCHECK(checkLazy) {
  (void)conss; (void)nconss; (void)checkintegrality; (void)checklprows; (void)printreason; (void)completely;
  Ctx* c = SCIPconshdlrGetData(conshdlr)->ctx;
  bool added = false, violated = false;
  SCIP_CALL(c->separate(scip, conshdlr, sol, false, added, violated, c->integral_point(scip, sol)));
  *result = violated ? SCIP_INFEASIBLE : SCIP_FEASIBLE;
  return SCIP_OKAY;
}
// The lazy cuts bound every epigraph variable from below and involve y in both directions; the locks tell SCIP's
// presolve and dual reductions so (one constraint of this handler carries them).
static SCIP_DECL_CONSLOCK(lockLazy) {
  (void)cons;
  Ctx* c = SCIPconshdlrGetData(conshdlr)->ctx;
  for (auto* v : c->y) SCIP_CALL(SCIPaddVarLocksType(scip, v, locktype, nlockspos + nlocksneg, nlockspos + nlocksneg));
  for (auto* v : c->th) SCIP_CALL(SCIPaddVarLocksType(scip, v, locktype, nlockspos, nlocksneg));
  for (auto* v : c->ep) SCIP_CALL(SCIPaddVarLocksType(scip, v, locktype, nlockspos, nlocksneg));
  for (auto* v : c->em) SCIP_CALL(SCIPaddVarLocksType(scip, v, locktype, nlockspos, nlocksneg));
  for (auto* v : c->Yp) SCIP_CALL(SCIPaddVarLocksType(scip, v, locktype, nlockspos + nlocksneg, nlockspos + nlocksneg));
  return SCIP_OKAY;
}
static SCIP_DECL_CONSSEPALP(sepalpLazy) {
  (void)conss; (void)nconss; (void)nusefulconss;
  Ctx* c = SCIPconshdlrGetData(conshdlr)->ctx; ++c->sep_calls;
  if (c->st.root_time == 0.0 && SCIPgetDepth(scip) > 0) c->st.root_time = now() - c->t0;
  bool added = false, violated = false;
  SCIP_CALL(c->separate(scip, conshdlr, nullptr, true, added, violated, c->integral_point(scip, nullptr)));
  *result = added ? SCIP_SEPARATED : SCIP_DIDNOTFIND;
  return SCIP_OKAY;
}

namespace {

BncStats run_scip(const Instance& inst, const BncOptions& opt, bool frac_sep, bool linked) {
  const double t0 = now();
  const int n = inst.n, S = inst.S, m = inst.m;
  BncStats st; st.name = inst.name; st.n = n; st.m = m; st.S = S; st.endo = inst.endo; st.workers = opt.workers; st.opt = opt;
  DualSet ds(inst, opt.workers);
  CutPool pool(S);
  Ctx ctx(inst, ds, pool, st, opt, linked);
  ctx.tol_viol = 1e-6; ctx.t0 = t0;

  // initial vertices: the duals at y = 1 and y = 0 (also the static bounds of MC-B)
  std::vector<double> ones(n, 1.0), zeros(n, 0.0), Qmin(S), Qmax(S);
  std::vector<DualVertex> v1(S), v0(S);
  for (int s = 0; s < S; ++s) {
    Qmin[s] = ds.duals[0]->Q(s, ones.data(), v1[s].alpha, v1[s].beta); pool.add(s, v1[s].alpha, v1[s].beta);
    ds.duals[0]->Q(s, zeros.data(), v0[s].alpha, v0[s].beta); pool.add(s, v0[s].alpha, v0[s].beta);
    Qmax[s] = 0.0; for (int k = 0; k < m; ++k) Qmax[s] += inst.pen * inst.ds(s)[k];
  }

  SCIP* scip; SC(SCIPcreate(&scip)); SC(SCIPincludeDefaultPlugins(scip));
  SC(SCIPcreateProbBasic(scip, linked ? "c2l" : "mcb"));
  SC(SCIPsetIntParam(scip, "display/verblevel", opt.verbose ? 4 : 0));
  if (opt.wall > 0) SC(SCIPsetRealParam(scip, "limits/time", opt.wall));
  if (opt.mem_mb > 0) SC(SCIPsetRealParam(scip, "limits/memory", opt.mem_mb));
  SC(SCIPsetRealParam(scip, "limits/gap", opt.tol));
  char nm[64];
  auto var = [&](const char* name, double lo, double hi, double obj, SCIP_VARTYPE t) {
    SCIP_VAR* v; SC(SCIPcreateVarBasic(scip, &v, name, lo, hi, obj, t)); SC(SCIPaddVar(scip, v)); return v;
  };
  auto lin = [&](const char* name, std::vector<SCIP_VAR*> vars, std::vector<double> coef, double lhs, double rhs) {
    SCIP_CONS* c; SC(SCIPcreateConsBasicLinear(scip, &c, name, (int)vars.size(), vars.data(), coef.data(), lhs, rhs));
    SC(SCIPaddCons(scip, c)); SC(SCIPreleaseCons(scip, &c));
  };
  const double INF = SCIPinfinity(scip);
  for (int j = 0; j < n; ++j) { std::snprintf(nm, sizeof nm, "y%d", j); ctx.y.push_back(var(nm, 0, 1, inst.f[j], SCIP_VARTYPE_BINARY)); }
  long nvar = n, ncons = 0;
  if (!linked) {
    // ---- MC-B: theta_s in [Qmin, Qmax] with cost b_s; z_sj in [0, Qmax] with cost a_sj and the four envelope rows
    for (int s = 0; s < S; ++s) { std::snprintf(nm, sizeof nm, "th%d", s); ctx.th.push_back(var(nm, Qmin[s], Qmax[s], inst.b[s], SCIP_VARTYPE_CONTINUOUS)); ++nvar; }
    for (int s = 0; s < S; ++s) for (int j = 0; j < n; ++j) {
      double a = inst.a(s, j); if (a == 0.0) continue;
      std::snprintf(nm, sizeof nm, "z%d_%d", s, j); SCIP_VAR* z = var(nm, 0.0, Qmax[s], a, SCIP_VARTYPE_CONTINUOUS); ++nvar;
      lin("mc1", {z, ctx.y[j]}, {1.0, -Qmin[s]}, 0.0, INF);                       // z >= Qmin y
      lin("mc2", {z, ctx.y[j]}, {1.0, -Qmax[s]}, -INF, 0.0);                      // z <= Qmax y
      lin("mc3", {z, ctx.th[s], ctx.y[j]}, {1.0, -1.0, -Qmax[s]}, -Qmax[s], INF); // z >= th - Qmax (1 - y)
      lin("mc4", {z, ctx.th[s], ctx.y[j]}, {1.0, -1.0, -Qmin[s]}, -INF, -Qmin[s]); // z <= th - Qmin (1 - y)
      ncons += 4;
      SC(SCIPreleaseVar(scip, &z));
    }
    for (int s = 0; s < S; ++s) for (const DualVertex* v : {&v1[s], &v0[s]}) {   // initial Benders rows
      double ad = 0.0; for (int k = 0; k < m; ++k) ad += v->alpha[k] * inst.ds(s)[k];
      std::vector<SCIP_VAR*> vars{ctx.th[s]}; std::vector<double> coef{1.0};
      for (int j = 0; j < n; ++j) { double g = v->beta[j] * inst.cap[j]; if (std::fabs(g) > 1e-12) { vars.push_back(ctx.y[j]); coef.push_back(g); } }
      lin("benders0", vars, coef, ad, INF); ++ncons;
    }
  } else {
    // ---- C2L: pairs Y_jl in [0,1] with the McCormick rows; e0_s (cost bpos_s), ep_sj (cost max(a,0)), em_sj (cost max(-a,0)); linking rows
    ctx.pidx.assign((size_t)n * n, -1);
    for (int j = 0; j < n; ++j) for (int l = j + 1; l < n; ++l) {
      ctx.pidx[(size_t)j * n + l] = ctx.P++;
      std::snprintf(nm, sizeof nm, "Y%d_%d", j, l); SCIP_VAR* Y = var(nm, 0.0, 1.0, 0.0, SCIP_VARTYPE_CONTINUOUS); ctx.Yp.push_back(Y); ++nvar;
      lin("bq1", {Y, ctx.y[j]}, {1.0, -1.0}, -INF, 0.0);
      lin("bq2", {Y, ctx.y[l]}, {1.0, -1.0}, -INF, 0.0);
      lin("bq3", {Y, ctx.y[j], ctx.y[l]}, {1.0, -1.0, -1.0}, -1.0, INF);
      ncons += 3;
    }
    for (int s = 0; s < S; ++s) { std::snprintf(nm, sizeof nm, "e0_%d", s); ctx.th.push_back(var(nm, 0.0, INF, inst.bpos[s], SCIP_VARTYPE_CONTINUOUS)); ++nvar; }
    for (int s = 0; s < S; ++s) for (int j = 0; j < n; ++j) {
      double a = inst.a(s, j);
      std::snprintf(nm, sizeof nm, "ep%d_%d", s, j); ctx.ep.push_back(var(nm, 0.0, INF, std::max(a, 0.0), SCIP_VARTYPE_CONTINUOUS));
      std::snprintf(nm, sizeof nm, "em%d_%d", s, j); ctx.em.push_back(var(nm, 0.0, INF, std::max(-a, 0.0), SCIP_VARTYPE_CONTINUOUS));
      nvar += 2;
      lin("link", {ctx.th[s], ctx.ep.back(), ctx.em.back()}, {1.0, -1.0, -1.0}, 0.0, 0.0); ++ncons;
    }
    for (int s = 0; s < S; ++s) for (const DualVertex* v : {&v1[s], &v0[s]}) {   // initial e0 rows
      double ad = 0.0; for (int k = 0; k < m; ++k) ad += v->alpha[k] * inst.ds(s)[k];
      std::vector<SCIP_VAR*> vars{ctx.th[s]}; std::vector<double> coef{1.0};
      for (int j = 0; j < n; ++j) { double g = v->beta[j] * inst.cap[j]; if (std::fabs(g) > 1e-12) { vars.push_back(ctx.y[j]); coef.push_back(g); } }
      lin("lift0_0", vars, coef, ad, INF); ++ncons;
    }
  }

  // ---- the lazy-constraint handler
  SCIP_CONSHDLR* h = nullptr; SCIP_ConshdlrData hd{&ctx};
  SC(SCIPincludeConshdlrBasic(scip, &h, "lazycuts", "recourse cuts separated lazily", -1000000, -1000000, 1, TRUE,
                              enfolpLazy, enfopsLazy, checkLazy, lockLazy, &hd));
  SC(SCIPsetConshdlrInitsol(scip, h, initsolLazy));
  SC(SCIPsetConshdlrEnforelax(scip, h, enforelaxLazy));
  if (frac_sep) SC(SCIPsetConshdlrSepa(scip, h, sepalpLazy, nullptr, 1, 1000000, FALSE));
  {   // one constraint of the handler: it carries the variable locks and makes the callbacks run
    SCIP_CONS* lc;
    SC(SCIPcreateCons(scip, &lc, "lazy", h, nullptr, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE));
    SC(SCIPaddCons(scip, lc)); SC(SCIPreleaseCons(scip, &lc));
  }

  if (opt.verbose) std::printf("  [%s] SCIP %d.%d.%d, %ld columns, %ld rows, frac_sep %d, %d recourse threads\n", linked ? "c2l-scip" : "mcb-scip",
                               SCIPmajorVersion(), SCIPminorVersion(), SCIPtechVersion(), nvar, ncons, (int)frac_sep, opt.workers);
  SC(SCIPsolve(scip));

  SCIP_STATUS status = SCIPgetStatus(scip);
  SCIP_SOL* best = SCIPgetBestSol(scip);
  st.lb = SCIPgetDualbound(scip);
  if (best) {
    st.y.resize(n); for (int j = 0; j < n; ++j) st.y[j] = std::nearbyint(SCIPgetSolVal(scip, best, ctx.y[j]));
    // F(y) exactly, from S recourse LPs
    std::vector<double> Qv(S);
    for_each_scenario(S, ds, [&](int s, RecourseDual& dual) { std::vector<double> al, be; Qv[s] = dual.Q(s, st.y.data(), al, be); });
    st.OPT = 0.0; for (int j = 0; j < n; ++j) st.OPT += inst.f[j] * st.y[j];
    for (int s = 0; s < S; ++s) st.OPT += inst.p(s, st.y.data()) * Qv[s];
    st.n_open = (int)std::count(st.y.begin(), st.y.end(), 1.0);
  }
  st.proven = status == SCIP_STATUS_OPTIMAL || status == SCIP_STATUS_GAPLIMIT;   // gap limit = our tolerance: proven to tol; MEMLIMIT / TIMELIMIT / USERINTERRUPT: unproven
  if (status == SCIP_STATUS_MEMLIMIT) std::fprintf(stderr, "note: SCIP stopped at its memory limit (%.0f MB)\n", opt.mem_mb);
  if (st.proven) st.lb = std::min(st.lb, st.OPT);
  st.nodes = SCIPgetNNodes(scip); st.lps = SCIPgetNLPs(scip);
  // root_value: SCIP's dual bound at the end of its root node (after its own cutting planes). SCIP returns -infinity
  // when it has no such bound (observed once, on n25 s3, after a restart); the root gap is then left blank in Table 3.
  double rb = SCIPgetDualboundRoot(scip);
  st.root_value = (std::isfinite(rb) && std::fabs(rb) < 1e15) ? rb : NAN;
  if (!std::isfinite(st.root_value)) std::fprintf(stderr, "note: SCIP reported no root dual bound (runs=%d); root gap left blank\n", SCIPgetNRuns(scip));
  st.root_iters = (int)ctx.sep_calls; st.root_cuts = (long)pool.total();
  if (st.root_time == 0.0) st.root_time = st.total_time = now() - t0;   // never left the root
  st.cuts = (long)pool.total(); st.rows = ctx.rows_added; st.vars = nvar; st.max_rows = SCIPgetNLPRows(scip);
  st.lp_time = SCIPgetSolvingTime(scip) - st.sep_time;
  st.total_time = now() - t0;
  if (opt.verbose) std::printf("  [%s] status %d, %ld nodes, %ld lazy rows, %ld sep calls, %ld enfo calls, pool %zu, %.0fs\n", linked ? "c2l-scip" : "mcb-scip",
                               (int)status, st.nodes, ctx.rows_added, ctx.sep_calls, ctx.enfo_calls, pool.total(), st.total_time);
  for (auto* v : ctx.y) SC(SCIPreleaseVar(scip, &v));
  for (auto* v : ctx.th) SC(SCIPreleaseVar(scip, &v));
  for (auto* v : ctx.Yp) SC(SCIPreleaseVar(scip, &v));
  for (auto* v : ctx.ep) SC(SCIPreleaseVar(scip, &v));
  for (auto* v : ctx.em) SC(SCIPreleaseVar(scip, &v));
  SC(SCIPfree(&scip));
  return st;
}

}  // namespace

BncStats mcb_scip(const Instance& inst, const BncOptions& opt, bool frac_sep) { return run_scip(inst, opt, frac_sep, false); }
BncStats c2l_scip(const Instance& inst, const BncOptions& opt, bool frac_sep) { return run_scip(inst, opt, frac_sep, true); }
