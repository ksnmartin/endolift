// The McCormick master and the linked lifted-cut master inside SCIP, with the cuts as lazy constraints.
//
// Both masters are handed to the SCIP branch-and-cut as MILPs whose cuts are separated by a constraint handler:
// at every LP solution of the tree (CONSSEPALP, optional) and at every integral one (CONSENFOLP) the recourse LPs are
// solved and the violated cuts are added as global rows; CONSCHECK rejects a candidate solution whose epigraph
// variables sit below the recourse values. SCIP's own presolve, cutting planes, heuristics, node selection and
// branching are used unchanged. This is the comparison a reviewer asked for: the two relaxations in the same
// off-the-shelf solver, so that nothing but the cuts differs.
//
//   mcb_scip: MC-B of Section 3 (theta_s >= Q_s(y) by Benders cuts; z_sj in the static McCormick envelope).
//   c2l_scip: the monolithic linked master C2L of Section 4 over (y, Y, theta, z+, z-), its lifted cuts separated with
//             S(1+2n) recourse LPs at fractional points and S at integral ones.
#pragma once
#include "bnc.h"

// frac_sep: also separate at fractional LP solutions (every node); otherwise only integral solutions are cut off.
BncStats mcb_scip(const Instance& inst, const BncOptions& opt, bool frac_sep);
BncStats c2l_scip(const Instance& inst, const BncOptions& opt, bool frac_sep);
