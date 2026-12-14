#!/usr/bin/env python3
"""
Exact Symbolic & Full-Graph Sparse Verifier for Counterexamples to
Cazenave (arXiv:2611.03879v2, Dec 5, 2026) Table 1, Rows 38 and 39:
  - Row 38: rk(L) <= lambda_1^(2 + rad)
  - Row 39: R     <= lambda_1^(1 + rad)

Verifies:
  1. Exact algebraic Perron-Frobenius eigenvalues via equitable-partition
     quotient matrices (SymPy exact arithmetic, zero floating-point trust).
  2. Exact symbolic inequality violations for T(26,26,26,26), T(31,15,16,31),
     T(16,16,16,16), and T(22,11,16,11).
  3. Full vertex-by-vertex and edge-by-edge sparse adjacency construction
     (connectivity, tree edge count m = n - 1, exact 2-BFS diameter & radius,
     positive Perron eigenvector residual ||Ax - lambda_1 x||_inf < 1e-13,
     and direct edge-by-edge Randic index summation).
"""
import math
import time
import sympy as sp
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, breadth_first_order


def verify_tree_symbolic(branching, name):
    """Exact SymPy verification of quotient charpoly, Perron eigenvector, and invariants."""
    r = len(branching)
    levels = [1]
    for d in branching:
        levels.append(levels[-1] * d)
    n = sum(levels)
    rk_L = n - 1
    rad = r

    B = sp.zeros(r + 1, r + 1)
    for i in range(r):
        B[i, i + 1] = branching[i]
        B[i + 1, i] = 1
    x = sp.Symbol("x")
    charpoly = sp.factor(B.charpoly(x).as_expr())

    lam_rad = sp.simplify(max(sp.solve(B.charpoly(x).as_expr(), x)))

    v = [sp.Integer(1), lam_rad / branching[0]]
    for k in range(1, r):
        v.append(sp.simplify((lam_rad * v[k] - v[k - 1]) / branching[k]))
    v_mat = sp.Matrix(v)
    res_vec = sp.simplify(B * v_mat - lam_rad * v_mat)
    assert all(entry == 0 for entry in res_vec), f"Eigenvector residual nonzero for {name}"
    assert all(sp.N(entry, 50) > 0 for entry in v), f"Eigenvector not strictly positive for {name}"

    degs = [branching[0]] + [1 + branching[i] for i in range(1, r)] + [1]
    R_exact = sp.Integer(0)
    for i in range(r):
        edges_i = levels[i + 1]
        R_exact += sp.Rational(edges_i, 1) / sp.sqrt(degs[i] * degs[i + 1])
    R_exact = sp.simplify(R_exact)

    rhs38 = sp.simplify(lam_rad ** (2 + rad))
    rhs39 = sp.simplify(lam_rad ** (1 + rad))
    margin38 = sp.N(rk_L - rhs38, 30)
    margin39 = sp.N(R_exact - rhs39, 30)

    print(f"\n[{name}] n = {n:,}, rk(L) = {rk_L:,}, rad = {rad}")
    print(f"  Quotient charpoly : {charpoly}")
    print(f"  Exact lambda_1    : {lam_rad} (~ {float(sp.N(lam_rad, 20)):.12f})")
    print(f"  Perron eigenvec>0 : VERIFIED EXACTLY (B v = lambda_1 v)")
    print(f"  Row 38 (rk(L) <= lambda_1^(2+rad)): rk(L)={rk_L:,}, RHS={sp.N(rhs38, 15)}, margin={float(margin38):+.6f}")
    print(f"  Row 39 (R     <= lambda_1^(1+rad)): R={sp.N(R_exact, 15)}, RHS={sp.N(rhs39, 15)}, margin={float(margin39):+.6f}")
    return n, rk_L, rad, lam_rad, v, R_exact, margin38, margin39


def verify_tree_sparse_full(branching, lam_rad, v_sym, R_exact, name):
    """Build full n-vertex graph explicitly as scipy.sparse.csr_matrix and verify everything."""
    t0 = time.time()
    levels = [1]
    for d in branching:
        levels.append(levels[-1] * d)
    n = sum(levels)
    offsets = [0]
    for sz in levels[:-1]:
        offsets.append(offsets[-1] + sz)

    rows = []
    cols = []
    for lvl, d in enumerate(branching):
        p_start = offsets[lvl]
        c_start = offsets[lvl + 1]
        parents = np.repeat(np.arange(p_start, p_start + levels[lvl], dtype=np.int32), d)
        children = np.arange(c_start, c_start + levels[lvl + 1], dtype=np.int32)
        rows.append(parents)
        cols.append(children)
        rows.append(children)
        cols.append(parents)
    row_idx = np.concatenate(rows)
    col_idx = np.concatenate(cols)
    data = np.ones(len(row_idx), dtype=np.float64)
    A = csr_matrix((data, (row_idx, col_idx)), shape=(n, n))

    n_comp, _ = connected_components(A, directed=False)
    m_edges = A.nnz // 2
    assert n_comp == 1 and m_edges == n - 1, f"Not a connected tree: comp={n_comp}, m={m_edges}, n={n}"

    def bfs_farthest(start):
        order, pred = breadth_first_order(A, i_start=start, directed=False, return_predecessors=True)
        dist = np.full(n, -1, dtype=np.int32)
        dist[start] = 0
        for u in order[1:]:
            dist[u] = dist[pred[u]] + 1
        far = int(np.argmax(dist))
        return far, int(dist[far])

    u1, _ = bfs_farthest(0)
    _, diam = bfs_farthest(u1)
    rad = (diam + 1) // 2
    assert diam == 2 * len(branching) and rad == len(branching)

    x_full = np.empty(n, dtype=np.float64)
    for lvl, sz in enumerate(levels):
        x_full[offsets[lvl]:offsets[lvl] + sz] = float(sp.N(v_sym[lvl], 30))
    assert np.all(x_full > 0.0)
    lam_f = float(sp.N(lam_rad, 30))
    residual = float(np.max(np.abs(A.dot(x_full) - lam_f * x_full)))
    assert residual < 1e-13, f"Residual too large: {residual}"

    deg = np.asarray(A.sum(axis=1)).ravel()
    upper = row_idx < col_idx
    R_direct = float(np.sum(1.0 / np.sqrt(deg[row_idx[upper]] * deg[col_idx[upper]])))
    R_sym_f = float(sp.N(R_exact, 25))
    assert abs(R_direct - R_sym_f) < 1e-9, f"Randic mismatch: {R_direct} vs {R_sym_f}"

    print(
        f"  Full-graph sparse audit ({name}): connected tree (m={m_edges:,}), "
        f"diam={diam}, rad={rad}, ||Ax-lam x||_inf={residual:.2e}, "
        f"|R_direct - R_exact|={abs(R_direct - R_sym_f):.2e}  [PASS in {time.time()-t0:.2f}s]"
    )


def main():
    print("=== VERIFYING CAZENAVE (arXiv:2611.03879v2) TABLE 1 REFUTATIONS ===")
    cases = [
        ((26, 26, 26, 26), "T(26,26,26,26)", True, True),
        ((31, 15, 16, 31), "T(31,15,16,31)", True, True),
        ((16, 16, 16, 16), "T(16,16,16,16)", False, True),
        ((22, 11, 16, 11), "T(22,11,16,11)", False, True),
    ]
    for br, name, expect38, expect39 in cases:
        n, rk_L, rad, lam_rad, v_sym, R_exact, m38, m39 = verify_tree_symbolic(br, name)
        if expect38:
            assert m38 > 0, f"Expected Row 38 violation for {name}"
        if expect39:
            assert m39 > 0, f"Expected Row 39 violation for {name}"
        verify_tree_sparse_full(br, lam_rad, v_sym, R_exact, name)

    print("\nALL SYMBOLIC AND FULL-GRAPH SPARSE AUDITS PASSED (0 ERRORS).")


if __name__ == "__main__":
    main()
